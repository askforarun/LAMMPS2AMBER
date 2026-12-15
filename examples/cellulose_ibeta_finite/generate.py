"""Regenerate the pristine fixture with the pinned CellulosePatina checkout.

Requires AmberTools25 (tleap), ParmEd and the upstream package dependencies.
Run with --source pointing to cellulose-patina at the commit recorded below.
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

COMMIT = "12c93f144303ea9ab3b52342256fb6ddcc91a4ff"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tleap", default="tleap")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be a new directory")
    head = subprocess.check_output(["git", "-C", str(args.source), "rev-parse", "HEAD"], text=True).strip()
    if head != COMMIT:
        parser.error(f"Source checkout must be at {COMMIT}, found {head}")
    changed = subprocess.check_output(["git", "-C", str(args.source), "diff", "HEAD", "--", "src"], text=True)
    if changed:
        parser.error("Source checkout has modified package files")
    sys.path.insert(0, str(args.source.resolve() / "src"))
    from cellulose_patina.build import build_substrate
    from cellulose_patina.glycam_system import build_glycam_system
    from cellulose_patina.lammps import write_glycam_lammps
    from cellulose_patina.models import SlabRequest
    import parmed

    request = SlabRequest(layers=3, chains_per_layer=6, degree_polymerization=8,
                          chain_boundary="finite", padding_longitudinal_angstrom=12.0,
                          vacuum_angstrom=30.0, surface_side="both")
    crystal = build_substrate(request)
    build_glycam_system(crystal, args.out, tleap=args.tleap)
    _, settings = write_glycam_lammps(args.out, args.out / "lammps", coulomb_table=False)
    reference = parmed.load_file(str(args.out / "system.top"), xyz=str(args.out / "system.gro"))
    reference.save(str(args.out / "reference.prmtop"))
    reference.save(str(args.out / "reference.inpcrd"))
    record = {"repository": "https://github.com/askforarun/cellulose-patina", "commit": COMMIT,
              "request": request.to_dict(), "lammps": settings, "parmed_version": parmed.__version__,
              "files_sha256": {str(p.relative_to(args.out)): sha256(p.read_bytes()).hexdigest()
                               for p in args.out.rglob("*") if p.is_file()}}
    (args.out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
