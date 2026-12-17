"""GLYCAM scaling and the pinned finite-chain I-beta integration fixture."""

from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import parmed
import pytest

from lammps2openmm import convert, validate
from lammps2openmm.cli import main
from lammps2openmm.percolation import read_lammps_data, analyze_percolation

REPO = Path(__file__).resolve().parents[1]
SMALL = REPO / "examples/binary_mixture.data"
CELLULOSE = REPO / "examples/cellulose_ibeta_finite/system.data"
BLOCKS = [(4, "ALK", 3), (4, "ETH", 1)]


def pairij_text():
    text = SMALL.read_text()
    cross = np.sqrt(.1094 * .1700)
    text = text.replace("Pair Coeffs # lj/cut/coul/long\n\n1 0.1094 3.39967\n2 0.1700 3.00001",
                        f"PairIJ Coeffs # lj/cut/coul/long\n\n1 1 .1094 3.39967\n1 2 {cross:.17g} 3.19984\n2 2 .1700 3.00001")
    return text.replace("0 40 zlo zhi", "0 40 zlo zhi\n0 0 0 xy xz yz # redundant")


def test_explicit_pairs_and_zero_tilt_preserve_physics(tmp_path):
    source = tmp_path / "input.data"
    source.write_text(pairij_text())
    convert(source, tmp_path / "explicit", BLOCKS, one_four_scaling="glycam")
    convert(SMALL, tmp_path / "ordinary", BLOCKS, one_four_scaling="glycam")
    p = parmed.amber.AmberParm(str(tmp_path / "explicit/epoxy.prmtop"))
    q = parmed.amber.AmberParm(str(tmp_path / "ordinary/epoxy.prmtop"))
    for flag in ["CHARGE", "MASS", "LENNARD_JONES_ACOEF", "LENNARD_JONES_BCOEF"]:
        assert p.parm_data[flag] == q.parm_data[flag]
    assert set(p.parm_data["SCEE_SCALE_FACTOR"]) == {1.0}
    assert set(p.parm_data["SCNB_SCALE_FACTOR"]) == {1.0}
    assert source.read_text() == pairij_text()


@pytest.mark.parametrize("change, message", [
    (lambda s: s.replace("1 2 ", "1 2 9 # ", 1), "require"),
    (lambda s: s.replace("1 1 .1094", "1 1 .2094"), "differ from arithmetic"),
    (lambda s: "\n".join(l for l in s.splitlines() if not l.startswith("1 2 ")), "every defined type pair"),
    (lambda s: s.replace("0 0 0 xy xz yz", "1 0 0 xy xz yz"), "orthorhombic"),
])
def test_pair_overrides_incomplete_tables_and_real_tilt_are_rejected(tmp_path, change, message):
    source = tmp_path / "input.data"
    source.write_text(change(pairij_text()))
    with pytest.raises(ValueError, match=message):
        convert(source, tmp_path / "amber", BLOCKS)
    assert not (tmp_path / "amber").exists()


def test_glycam_cli_records_convention(tmp_path):
    bundle = tmp_path / "amber"
    assert main(["convert", str(SMALL), "--residue-block", "4:ALK:3", "--residue-block", "4:ETH:1",
                 "--one-four-scaling", "glycam", "--out", str(bundle)]) == 0
    manifest = json.loads((bundle / "conversion.json").read_text())
    assert manifest["one_four_scaling"] == "glycam"
    assert manifest["assumed_lammps_settings"]["special_bonds"] == "lj/coul 0 0 1"


def test_cellulose_provenance_and_finite_connectivity():
    provenance = json.loads((CELLULOSE.parent / "provenance.json").read_text())
    assert provenance["repository"] == "https://github.com/askforarun/cellulose-forge"
    assert provenance["commit"] == "652ff761f08a0f8a715d0ae360f65eaad3c964df"
    assert sha256(CELLULOSE.read_bytes()).hexdigest() == provenance["files_sha256"]["system.data"]
    data = read_lammps_data(str(CELLULOSE))
    components = analyze_percolation(data.atom_data, data.bond_list, data.neighbors,
                                     data.box, data.bond_translations)
    assert len(components) == 18
    assert {c["n_atoms"] for c in components.values()} == {171}
    assert {c["percolation_dim"] for c in components.values()} == {0}


def test_forge_preparation_preserves_terms_and_rejects_weighted_torsions():
    from importlib.util import module_from_spec, spec_from_file_location
    spec = spec_from_file_location("cellulose_generate", CELLULOSE.parent / "generate.py")
    generator = module_from_spec(spec)
    spec.loader.exec_module(generator)
    raw = (CELLULOSE.parent / "forge_native/system.data").read_text()
    prepared, count = generator.fourier_snapshot(raw)
    assert prepared == CELLULOSE.read_text()
    assert count == 19
    # Nonzero CHARMM weights carry extra 1-4 interactions and cannot be dropped.
    with pytest.raises(ValueError, match="Nonzero CHARMM"):
        generator.fourier_snapshot("Dihedral Coeffs\n\n1 1.08 1 0 0.5\n")


def test_cellulose_native_scaling_and_reference_parameters(tmp_path):
    convert(CELLULOSE, tmp_path / "amber", [(171, "CEL", 18)], one_four_scaling="glycam")
    p = parmed.amber.AmberParm(str(tmp_path / "amber/epoxy.prmtop"))
    reference = parmed.amber.AmberParm(str(CELLULOSE.parent / "reference.prmtop"))
    assert len(p.atoms) == 3078
    assert len(p.bonds) == 3204
    assert set(p.parm_data["SCEE_SCALE_FACTOR"]) == {1.0}
    assert set(p.parm_data["SCNB_SCALE_FACTOR"]) == {1.0}
    assert np.allclose([a.charge for a in p.atoms], [a.charge for a in reference.atoms], atol=5e-9, rtol=0)
    assert np.allclose([a.sigma for a in p.atoms], [a.sigma for a in reference.atoms], atol=1e-7, rtol=0)
    assert np.allclose([a.epsilon for a in p.atoms], [a.epsilon for a in reference.atoms], atol=1e-8, rtol=0)


@pytest.fixture(scope="module")
def engines():
    pytest.importorskip("openmm")
    executable = shutil.which("lmp")
    if executable is None or subprocess.run([executable, "-h"], capture_output=True).returncode:
        pytest.skip("needs a working LAMMPS executable")


def test_cellulose_engines_and_independent_reference(engines, tmp_path):
    bundle = tmp_path / "amber"
    convert(CELLULOSE, bundle, [(171, "CEL", 18)], one_four_scaling="glycam")
    r = validate(CELLULOSE, bundle, tmp_path / "energy", mix="arithmetic",
                 special_bonds="lj/coul 0 0 1", lj_tail=False)
    assert r["comparison_passed"], r["failures"]
    assert r["lj_tail_correction"] is False
    assert "tail no" in (tmp_path / "energy/in.energy").read_text()
    assert r["term_counts"] == {"bond": {"lammps": 3204, "openmm": 3204},
                                "angle": {"lammps": 5922, "openmm": 5922},
                                "torsion": {"lammps": 11232, "openmm": 11232}}
    from importlib.util import module_from_spec, spec_from_file_location
    spec = spec_from_file_location("cellulose_reference", CELLULOSE.parent / "check_reference.py")
    reference = module_from_spec(spec)
    spec.loader.exec_module(reference)
    from parmed.amber import Rst7
    coordinates = Rst7.open(str(CELLULOSE.parent / "reference.inpcrd"))
    xyz = reference.intact_positions(coordinates.box, coordinates.natom)
    expected, _ = reference.openmm_energy(CELLULOSE.parent / "reference.prmtop", xyz, coordinates.box)
    found, _ = reference.openmm_energy(bundle / "epoxy.prmtop", xyz, coordinates.box)
    assert all(abs(expected[k] - found[k]) < .002 for k in expected)


def test_cellulose_reference_in_native_sander(engines, tmp_path):
    if shutil.which("sander") is None:
        pytest.skip("needs native AmberTools sander executable")
    bundle = tmp_path / "amber"
    convert(CELLULOSE, bundle, [(171, "CEL", 18)], one_four_scaling="glycam")
    report = tmp_path / "reference.json"
    subprocess.run([sys.executable, str(CELLULOSE.parent / "check_reference.py"),
                    "--amber", str(bundle), "--engine", "sander", "--out", str(report)], check=True)
    result = json.loads(report.read_text())
    assert result["comparison_passed"]
    assert result["total_difference_rounding_bound_kcal_per_mol"] == 7e-4
    assert abs(result["converted_minus_reference_kcal_per_mol"]["potential"]) < .002


@pytest.mark.parametrize("flag, factor", [("LENNARD_JONES_ACOEF", 10),
                                         ("SCNB_SCALE_FACTOR", 1.001), ("MASS", 2)])
def test_parameter_corruption_is_detected_independently_of_energy(engines, tmp_path, flag, factor):
    source = tmp_path / "input.data"
    source.write_text(pairij_text())
    bundle = tmp_path / "amber"
    convert(source, bundle, BLOCKS, one_four_scaling="glycam")
    parm = parmed.amber.AmberFormat(str(bundle / "epoxy.prmtop"))
    parm.parm_data[flag] = [v * factor for v in parm.parm_data[flag]]
    parm.write_parm(str(bundle / "epoxy.prmtop"))
    manifest = json.loads((bundle / "conversion.json").read_text())
    manifest["files_sha256"]["epoxy.prmtop"] = sha256((bundle / "epoxy.prmtop").read_bytes()).hexdigest()
    (bundle / "conversion.json").write_text(json.dumps(manifest))
    r = validate(source, bundle, tmp_path / "energy", kspace="ewald", lj_tail=False)
    assert not r["comparison_passed"]
    assert any(word in failure for failure in r["failures"] for word in ("LJ", "1-4", "masses"))
