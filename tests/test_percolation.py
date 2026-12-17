"""Percolation dimension and data-file parsing."""

import pytest

from lammps2openmm.percolation import (
    analyze_percolation,
    compute_report,
    format_report,
    read_lammps_data,
    write_component_type_data_file,
)

DIAGONAL = ([(1, 1, 1), (4, 4, 4), (8, 8, 8)], [(1, 2), (2, 3), (3, 1)])
# One atom at the origin with a chain winding along each axis.
NETWORK = (
    [(0, 0, 0), (3, 0, 0), (6, 0, 0), (0, 3, 0), (0, 6, 0), (0, 0, 3), (0, 0, 6)],
    [(1, 2), (2, 3), (3, 1), (1, 4), (4, 5), (5, 1), (1, 6), (6, 7), (7, 1)],
)
# Three separate chains, each winding along a different axis.
SEPARATE = (
    [(0, 0, 0), (3, 0, 0), (6, 0, 0), (5, 1, 5), (5, 4, 5), (5, 7, 5),
     (2, 5, 1), (2, 5, 4), (2, 5, 7)],
    [(1, 2), (2, 3), (3, 1), (4, 5), (5, 6), (6, 4), (7, 8), (8, 9), (9, 7)],
)


def write(path, atoms, bonds, title="test", gap="\n", tilt=""):
    path.write_text(
        f"{title}\n\n{len(atoms)} atoms\n{len(bonds)} bonds\n1 atom types\n\n"
        f"0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n{tilt}\nAtoms # full\n{gap}"
        + "".join(f"{i} 1 1 0 {x} {y} {z}\n" for i, (x, y, z) in enumerate(atoms, 1))
        + f"\nBonds\n{gap}"
        + "".join(f"{i} 1 {a} {b}\n" for i, (a, b) in enumerate(bonds, 1))
    )
    return str(path)


def analyze(path):
    data = read_lammps_data(path)
    components = analyze_percolation(
        data.atom_data, data.bond_list, data.neighbors, data.box, data.bond_translations
    )
    return components, compute_report(components)


@pytest.mark.parametrize("system, dimension, full", [
    (DIAGONAL, 1, False), (SEPARATE, 1, False), (NETWORK, 3, True),
])
def test_full_percolation_needs_rank_three(tmp_path, system, dimension, full):
    _, report = analyze(write(tmp_path / "in.data", *system))
    assert list(report["system_percolates"]) == [True] * 3
    assert report["largest_component_percolation_dim"] == dimension
    assert report["largest_component_spans_xyz"] is full
    assert report["fully_percolated"] is full
    line = next(line for line in format_report(report) if "Fully percolated" in line)
    assert line.endswith("YES" if full else "NO")


@pytest.mark.parametrize("options", [{"gap": "\n\n"}, {"title": "Atoms"}, {"title": "Bonds"}])
def test_blank_lines_and_title(tmp_path, options):
    path = write(tmp_path / "in.data", *NETWORK, **options)
    components, report = analyze(path)
    assert report["total_atoms"] == 7 and report["fully_percolated"]
    output = str(tmp_path / "out.data")
    write_component_type_data_file(path, output, components)
    assert len(read_lammps_data(output).atom_data) == 7


def test_tilted_box_is_rejected(tmp_path):
    path = write(tmp_path / "in.data", *NETWORK, tilt="1 0 0 xy xz yz\n")
    with pytest.raises(ValueError, match="orthorhombic"):
        read_lammps_data(path)
