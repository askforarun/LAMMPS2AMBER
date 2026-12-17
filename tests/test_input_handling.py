"""Valid snapshots that must convert, and unsupported ones that must not."""

from pathlib import Path

import parmed
import pytest

from lammps2openmm import convert
from lammps2openmm._lammps_to_gro import detect_element_from_mass
from lammps2openmm.cli import main

FIXTURE = Path(__file__).resolve().parents[1] / "examples" / "binary_mixture.data"
TEXT = FIXTURE.read_text()
BLOCKS = [(4, "ALK", 3), (4, "ETH", 1)]
NO_DIHEDRALS = TEXT[:TEXT.index("\nDihedrals\n")].replace("4 dihedrals", "0 dihedrals")


def convert_text(tmp_path, text, **options):
    snapshot = tmp_path / "input.data"
    snapshot.write_text(text)
    manifest = convert(snapshot, tmp_path / "amber", BLOCKS, **options)
    return manifest, parmed.load_file(str(tmp_path / "amber" / "epoxy.prmtop"))


def test_unused_dihedral_coefficients(tmp_path):
    _, topology = convert_text(tmp_path, NO_DIHEDRALS)
    assert len(topology.bonds) == 12
    # AMBER stores 1-4 scaling on zero-strength torsions, so some are expected.
    assert all(dihedral.type.phi_k == 0 for dihedral in topology.dihedrals)


def test_no_bonded_sections(tmp_path):
    text = TEXT[:TEXT.index("\nBonds\n")]
    start, end = text.index("Bond Coeffs"), text.index("Atoms # full")
    _, topology = convert_text(tmp_path, text[:start] + text[end:])
    assert len(topology.atoms) == 16 and not topology.bonds


def test_missing_coefficients_are_rejected(tmp_path):
    text = TEXT.replace("Dihedral Coeffs # fourier\n\n1 2 0.15 3 0.0 0.25 1 180.0\n\n", "")
    assert text != TEXT
    with pytest.raises(ValueError, match="missing Dihedral Coeffs"):
        convert_text(tmp_path, text)


@pytest.mark.parametrize("title", ["Atoms of a mixture", "Atoms", "Masses", "Bonds # x"])
def test_title_is_not_a_section(tmp_path, title):
    _, topology = convert_text(tmp_path, title + TEXT[TEXT.index("\n"):])
    assert len(topology.atoms) == 16


def test_per_type_cutoff_is_rejected(tmp_path):
    text = TEXT.replace("1 0.1094 3.39967", "1 0.1094 3.39967 5.0")
    with pytest.raises(ValueError, match="Per-type cutoffs"):
        convert_text(tmp_path, text)
    assert not (tmp_path / "amber").exists()


def test_pair_coefficient_comment_is_not_a_cutoff(tmp_path):
    convert_text(tmp_path, TEXT.replace("1 0.1094 3.39967", "1 0.1094 3.39967 # c3 carbon"))


def test_explicit_element_for_repartitioned_mass(tmp_path):
    text = TEXT.replace("1 12.01\n", "1 10.0\n")
    with pytest.raises(ValueError, match="--element TYPE:SYMBOL"):
        convert_text(tmp_path, text)
    manifest, topology = convert_text(tmp_path, text, elements={1: "C"})
    assert manifest["elements"] == {"1": "C"}
    assert topology.atoms[0].atomic_number == 6
    assert topology.atoms[0].mass == pytest.approx(10.0)


@pytest.mark.parametrize("elements", [{1: "Qq"}, {9: "C"}])
def test_bad_explicit_element(tmp_path, elements):
    with pytest.raises(ValueError):
        convert_text(tmp_path, TEXT, elements=elements)


def test_element_inference():
    assert detect_element_from_mass(28.086) == "SI"
    for united_atom in (14.027, 16.043):
        with pytest.raises(ValueError):
            detect_element_from_mass(united_atom)


def test_cli_element_option(tmp_path):
    snapshot = tmp_path / "input.data"
    snapshot.write_text(TEXT.replace("1 12.01\n", "1 10.0\n"))
    arguments = ["convert", str(snapshot), "--residue-block", "4:ALK:3",
                 "--residue-block", "4:ETH:1", "--out", str(tmp_path / "amber")]
    assert main(arguments) == 1
    assert main(arguments + ["--element", "1:C"]) == 0
