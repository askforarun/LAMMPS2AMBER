"""Regression coverage for repeated residue blocks and charge preservation."""

from pathlib import Path

import parmed
import pytest

REPO = Path(__file__).resolve().parents[1]
from lammps2openmm import convert

FIXTURE = REPO / "examples" / "binary_mixture.data"
BLOCKS = [(4, "ALK", 3), (4, "ETH", 1)]


def test_convert_repeated_residues_preserves_small_charge_residual(tmp_path):
    snapshot = tmp_path / "rounded.data"
    snapshot.write_text(FIXTURE.read_text().replace(
        "1 1 1 -0.15 39.20", "1 1 1 -0.149995 39.20", 1
    ))
    output = tmp_path / "amber"
    manifest = convert(snapshot, output, BLOCKS)
    topology = parmed.load_file(str(output / "epoxy.prmtop"))

    assert manifest["atoms"] == 16
    assert manifest["source_net_charge_e"] == pytest.approx(5e-6)
    assert [res.name for res in topology.residues] == ["ALK", "ALK", "ALK", "ETH"]
    assert [len(res.atoms) for res in topology.residues] == [4, 4, 4, 4]
    assert len({id(bond.type) for bond in topology.bonds}) == 2
    assert topology.atoms[0].charge == pytest.approx(-0.149995, abs=5e-8)


def test_convert_rejects_nonneutral_snapshot(tmp_path):
    snapshot = tmp_path / "charged.data"
    snapshot.write_text(FIXTURE.read_text().replace(
        "1 1 1 -0.15 39.20", "1 1 1 -0.14 39.20", 1
    ))
    output = tmp_path / "amber"

    with pytest.raises(ValueError, match=r"Snapshot net charge is 0.01 e"):
        convert(snapshot, output, BLOCKS)
    assert not output.exists()
