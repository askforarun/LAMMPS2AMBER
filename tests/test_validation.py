"""Term comparison, and energy and force checks against real engines."""

from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from lammps2openmm import convert, validate
from lammps2openmm.validation import (
    compare_terms,
    mixing_is_equivalent,
    net_charge_limit,
    source_terms,
)

FIXTURE = Path(__file__).resolve().parents[1] / "examples" / "binary_mixture.data"
TEXT = FIXTURE.read_text()
BLOCKS = [(4, "ALK", 3), (4, "ETH", 1)]


def lammps_runs():
    executable = shutil.which("lmp")
    return bool(executable) and subprocess.run(
        [executable, "-h"], stdin=subprocess.DEVNULL, capture_output=True
    ).returncode == 0


def test_compare_terms_finds_one_missing_or_changed_term():
    source = source_terms(TEXT.splitlines())
    counts, failures = compare_terms(source, source)
    assert not failures
    assert {name: count["lammps"] for name, count in counts.items()} == {
        "bond": 12, "angle": 8, "torsion": 8}

    reverse = {name: [(atoms[::-1], values) for atoms, values in reversed(terms)]
               for name, terms in source.items()}
    assert not compare_terms(source, reverse)[1]

    missing = dict(source, torsion=source["torsion"][1:])
    assert compare_terms(source, missing)[1] == ["torsion term count: LAMMPS 8, OpenMM 7"]

    atoms, (length, strength) = source["bond"][0]
    changed = dict(source, bond=[(atoms, (length, strength + 0.1))] + source["bond"][1:])
    assert compare_terms(source, changed)[1] == ["bond atoms or parameters differ in 1 terms"]


def test_net_charge_limit_covers_prmtop_rounding():
    # From the 347,550-atom network: 44,100 equal charges with the same rounding error.
    charges = np.array([-0.6258] * 44100 + [0.0])
    stored = np.array([float(f"{q * 18.2223:.8E}") / 18.2223 for q in charges])
    error = abs(stored.sum() - charges.sum())
    assert 1e-5 < error <= net_charge_limit(charges) < 2e-4
    assert net_charge_limit(np.full(16, 0.15)) < 1.01e-5


def test_mixing_rules_agree_only_for_equal_sigma():
    assert mixing_is_equivalent(TEXT.splitlines(), "arithmetic")
    assert not mixing_is_equivalent(TEXT.splitlines(), "geometric")
    same = TEXT.replace("2 0.1700 3.00001", "2 0.1700 3.39967")
    assert mixing_is_equivalent(same.splitlines(), "geometric")


@pytest.fixture(scope="module")
def engines():
    pytest.importorskip("openmm")
    if not lammps_runs():
        pytest.skip("needs a working lmp executable")


def check(tmp_path, text=TEXT, **options):
    snapshot = tmp_path / "input.data"
    snapshot.write_text(text)
    convert(snapshot, tmp_path / "amber", BLOCKS)
    return validate(snapshot, tmp_path / "amber", tmp_path / "energy", kspace="ewald", **options)


def test_example_passes(engines, tmp_path):
    report = check(tmp_path)
    assert report["comparison_passed"] and report["failures"] == []
    assert report["lammps_settings_source"] == "assumed"
    assert report["max_abs_force_error_kcal_per_mol_angstrom"] < 1e-3


def test_example_passes_with_confirmed_settings(engines, tmp_path):
    report = check(tmp_path, mix="arithmetic", special_bonds="amber")
    assert report["comparison_passed"] and report["lammps_settings_source"] == "user"


def test_zero_epsilon_type_accepts_arbitrary_reader_sigma(engines, tmp_path):
    # AMBER A=B=0 stores no radius information. The oxygen charges still
    # interact, but a reader's placeholder sigma cannot affect its LJ energy.
    report = check(tmp_path, TEXT.replace("2 0.1700 3.00001", "2 0.0 0.0"))
    assert report["comparison_passed"], report["failures"]


def test_multiterm_torsions_pass(engines, tmp_path):
    report = check(tmp_path, TEXT.replace(
        "1 2 0.15 3 0.0 0.25 1 180.0", "1 3 0.15 3 0.0 0.25 1 180.0 0.7 2 180.0"))
    assert report["comparison_passed"]
    assert report["term_counts"]["torsion"] == {"lammps": 12, "openmm": 12}


def test_snapshot_without_dihedrals_passes(engines, tmp_path):
    text = TEXT[:TEXT.index("\nDihedrals\n")].replace("4 dihedrals", "0 dihedrals")
    assert check(tmp_path, text)["comparison_passed"]


def test_snapshot_without_dihedral_types_passes(engines, tmp_path):
    text = TEXT[:TEXT.index("\nDihedrals\n")].replace("4 dihedrals\n", "")
    text = text.replace("1 dihedral types\n", "").replace(
        "Dihedral Coeffs # fourier\n\n1 2 0.15 3 0.0 0.25 1 180.0\n\n", "")
    assert check(tmp_path, text)["comparison_passed"]


def test_different_one_four_scaling_fails(engines, tmp_path):
    report = check(tmp_path, special_bonds="lj/coul 0 0 0.5")
    assert not report["comparison_passed"]
    assert any("force component" in failure for failure in report["failures"])


def test_different_mixing_fails(engines, tmp_path):
    report = check(tmp_path, mix="geometric")
    assert not report["comparison_passed"]
    assert any("arithmetic mixing" in failure for failure in report["failures"])


def test_special_bonds_rejects_extra_commands(tmp_path):
    with pytest.raises(ValueError, match="plain arguments"):
        validate(FIXTURE, tmp_path, tmp_path / "out", special_bonds="amber\nshell ls")
