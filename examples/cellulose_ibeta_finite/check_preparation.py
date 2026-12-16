"""Compare raw Forge CHARMM torsions and prepared Fourier torsions in LAMMPS.

Runs the same single-point, no-tail model with PPPM 1e-6 and analytic Coulomb.
Both source files are retained unchanged; output must be a new directory.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent


def evaluate(source, style, directory, executable):
    directory.mkdir()
    shutil.copyfile(source, directory / "system.data")
    (directory / "in.energy").write_text(f"""units real
atom_style full
boundary p p p
bond_style harmonic
angle_style harmonic
dihedral_style {style}
pair_style lj/cut/coul/long 10
pair_modify mix arithmetic tail no table 0
special_bonds lj/coul 0 0 1
read_data system.data
kspace_style pppm 1e-6
thermo_modify norm no
run 0
print "$(ebond:%.15g) $(eangle:%.15g) $(edihed:%.15g) $(evdwl:%.15g) $(ecoul:%.15g) $(elong:%.15g) $(pe:%.15g)" file energy.txt screen no
write_dump all custom forces.txt id fx fy fz modify sort id format float %.15g
""")
    with (directory / "lammps.stdout").open("w") as log:
        subprocess.run([executable, "-in", "in.energy"], cwd=directory,
                       env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    energy = np.loadtxt(directory / "energy.txt")
    forces = np.loadtxt(directory / "forces.txt", skiprows=9)[:, 1:]
    return energy, forces


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--lmp", default="lmp")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be new")
    executable = shutil.which(args.lmp)
    if executable is None:
        parser.error("LAMMPS executable not found")
    args.out.mkdir(parents=True)
    raw = HERE / "forge_native/system.data"
    prepared = HERE / "system.data"
    a, fa = evaluate(raw, "charmm", args.out / "native", executable)
    b, fb = evaluate(prepared, "fourier", args.out / "prepared", executable)
    delta = b - a
    names = ["bond", "angle", "torsion", "lj", "coulomb", "reciprocal", "potential"]
    record = {"source_sha256": sha256(raw.read_bytes()).hexdigest(),
              "prepared_sha256": sha256(prepared.read_bytes()).hexdigest(),
              "native_kcal_per_mol": dict(zip(names, a.tolist())),
              "prepared_minus_native_kcal_per_mol": dict(zip(names, delta.tolist())),
              "max_abs_force_difference_kcal_per_mol_angstrom": float(np.max(np.abs(fb - fa))),
              "energy_tolerance_kcal_per_mol": 1e-8,
              "force_tolerance_kcal_per_mol_angstrom": 1e-8,
              "comparison_passed": bool(np.isfinite(delta).all() and np.isfinite(fb-fa).all()
                                        and np.max(np.abs(delta)) <= 1e-8 and np.max(np.abs(fb-fa)) <= 1e-8)}
    (args.out / "preparation_report.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))
    return 0 if record["comparison_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
