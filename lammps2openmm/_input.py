"""Normalize equivalent LAMMPS encodings without changing their physics."""

from itertools import combinations_with_replacement
from math import isclose, isfinite, sqrt

from ._lammps_to_gro import read_section, section_name, SECTION_HEADERS

ONE_FOUR_SCALING = {"amber": (0.5, 1 / 1.2), "glycam": (1.0, 1.0)}


def orthorhombic_lines(lines):
    """Accept redundant zero tilt factors, but reject genuinely tilted cells."""
    result = []
    for index, line in enumerate(lines):
        parts = line.partition("#")[0].split()
        if index and parts[-3:] == ["xy", "xz", "yz"]:
            if len(parts) != 6 or any(float(value) != 0 for value in parts[:3]):
                raise ValueError("The converter requires an orthorhombic box")
            continue
        if index and parts[-1:] in (["avec"], ["bvec"], ["cvec"]):
            raise ValueError("The converter requires an orthorhombic box")
        if index and parts[2:] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
            line = " ".join(parts)
        result.append(line)
    return result


def _rows(lines, section):
    return [line.partition("#")[0].split() for line in read_section(lines, section)
            if line.partition("#")[0].strip()]


def pair_coefficients(lines):
    """Return diagonal LJ coefficients, verifying every supplied cross pair.

    Explicit PairIJ tables are accepted only if complete and equivalent to
    Lorentz-Berthelot mixing. Arbitrary pair overrides require another backend.
    """
    ordinary, explicit = _rows(lines, "Pair Coeffs"), _rows(lines, "PairIJ Coeffs")
    if ordinary and explicit:
        raise ValueError("Supply either Pair Coeffs or PairIJ Coeffs, not both")
    if not explicit:
        for row in ordinary:
            if len(row) != 3:
                raise ValueError("Per-type cutoffs are not supported in Pair Coeffs; expected type epsilon sigma")
        diagonal = {int(row[0]): (float(row[1]), float(row[2])) for row in ordinary}
        values = diagonal.values()
    else:
        pairs = {}
        for row in explicit:
            if len(row) != 4:
                raise ValueError("PairIJ Coeffs require: type1 type2 epsilon sigma (no per-pair cutoffs)")
            i, j = sorted(map(int, row[:2]))
            if (i, j) in pairs:
                raise ValueError(f"Duplicate PairIJ coefficient for types {i}, {j}")
            pairs[i, j] = float(row[2]), float(row[3])
        types = sorted(int(row[0]) for row in _rows(lines, "Masses"))
        if set(pairs) != set(combinations_with_replacement(types, 2)):
            raise ValueError("PairIJ Coeffs must contain every defined type pair exactly once")
        diagonal = {i: pairs[i, i] for i in types}
        values = pairs.values()
    if any(not isfinite(value) or value < 0 for pair in values for value in pair):
        raise ValueError("LJ epsilon and sigma must be finite and nonnegative")
    if explicit:
        for (i, j), (epsilon, sigma) in pairs.items():
            ei, si = diagonal[i]
            ej, sj = diagonal[j]
            if not (isclose(epsilon, sqrt(ei * ej), rel_tol=1e-10, abs_tol=1e-12)
                    and isclose(sigma, (si + sj) / 2, rel_tol=1e-10, abs_tol=1e-12)):
                raise ValueError(f"PairIJ Coeffs for {i}, {j} differ from arithmetic LJ mixing; pair overrides are unsupported")
    return diagonal


def normalized_snapshot(lines):
    """Build a private translator input; the original bytes remain untouched."""
    lines = orthorhombic_lines(lines)
    diagonal = pair_coefficients(lines)
    if not _rows(lines, "PairIJ Coeffs"):
        return lines
    result, skipping = [], False
    for index, line in enumerate(lines):
        name = section_name(line)
        if index and name == "PairIJ Coeffs":
            annotation = line.partition("#")[2].strip()
            result.extend(["Pair Coeffs" + (" # " + annotation if annotation else ""), ""])
            result.extend(f"{i} {e:.17g} {s:.17g}" for i, (e, s) in sorted(diagonal.items()))
            result.append("")
            skipping = True
        elif skipping and name not in SECTION_HEADERS:
            continue
        else:
            skipping = False
            result.append(line)
    return result
