"""Compare a LAMMPS2OpenMM bundle with the independent GLYCAM AMBER reference.

The same intact-chain geometry is used for both parameter sets. OpenMM uses no
dispersion correction; --engine sander uses the native executable and its PME defaults (including
dispersion correction) instead. Each check compares topologies within one
engine, and does not imply equality of totals across different engine settings.
All energies are kcal/mol. This is a single-point check, not a dynamics test.
"""

import argparse
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def intact_positions(box, count):
    lines = (HERE / "system.data").read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.partition("#")[0].strip() == "Atoms")
    rows = [line.split() for line in lines[start + 1:] if line.partition("#")[0].strip()][:count]
    rows.sort(key=lambda row: int(row[0]))
    return np.array([list(map(float, row[4:7])) for row in rows]) + np.array(
        [list(map(int, row[7:10])) for row in rows]) * np.array(box[:3])


def openmm_energy(prmtop, xyz, box):
    import openmm as mm
    from openmm import app, unit

    vectors = tuple(mm.Vec3(*(box[d] if d == i else 0 for d in range(3)))
                    for i in range(3)) * unit.angstrom
    topology = app.AmberPrmtopFile(str(prmtop), periodicBoxVectors=vectors)
    system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=10 * unit.angstrom,
                                   ewaldErrorTolerance=1e-6, constraints=None,
                                   rigidWater=False, removeCMMotion=False)
    groups = {mm.HarmonicBondForce: "bond", mm.HarmonicAngleForce: "angle",
              mm.PeriodicTorsionForce: "torsion", mm.NonbondedForce: "nonbonded"}
    for f in system.getForces():
        if type(f) not in groups:
            raise ValueError(f"Unexpected force: {type(f).__name__}")
        f.setForceGroup(list(groups).index(type(f)))
        if isinstance(f, mm.NonbondedForce):
            f.setUseDispersionCorrection(False)
            f.setExceptionsUsePeriodicBoundaryConditions(True)
        else:
            f.setUsesPeriodicBoundaryConditions(True)
    integrator = mm.VerletIntegrator(.001)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "1"})
    context.setPositions(xyz * unit.angstrom)
    energies = {name: context.getState(getEnergy=True, groups=1 << i).getPotentialEnergy().value_in_unit(
        unit.kilocalories_per_mole) for i, name in enumerate(groups.values())}
    energies["potential"] = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    return energies, mm.version.version


def sander_energy(prmtop, xyz, box, output, executable):
    from parmed.amber import Rst7

    executable = shutil.which(executable)
    if executable is None:
        raise FileNotFoundError("Native sander executable not found; use --sander /path/to/sander")
    output.mkdir(parents=True, exist_ok=False)
    restart = Rst7(natom=len(xyz))
    restart.coordinates, restart.box = xyz, box
    restart.write(str(output / "coordinates.inpcrd"))
    (output / "energy.in").write_text(
        "Single-point evaluation; no minimization steps\n"
        "&cntrl imin=1, maxcyc=0, ntb=1, cut=10.0, ntc=1, ntf=1, /\n")
    with (output / "stdout.log").open("w") as log:
        subprocess.run([executable, "-O", "-i", "energy.in", "-o", "energy.out",
                        "-p", str(prmtop.resolve()), "-c", "coordinates.inpcrd",
                        "-r", "restart.inpcrd", "-inf", "mdinfo"], cwd=output,
                       env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    text = (output / "energy.out").read_text()
    def term(name):
        values = re.findall(re.escape(name) + r"\s*=\s*([-+0-9.Ee]+)", text)
        if not values:
            raise ValueError(f"Missing sander energy term: {name}")
        return float(values[0])
    energies = {"bond": term("BOND"), "angle": term("ANGLE"), "torsion": term("DIHED"),
                "nonbonded": math.fsum(term(n) for n in ["VDWAALS", "EEL", "1-4 VDW", "1-4 EEL"])}
    if term("HBOND") != 0 or term("RESTRAINT") != 0:
        raise ValueError("Unexpected extra energy terms in sander output")
    energies["potential"] = math.fsum(energies.values())
    banner = re.search(r"Amber\s+\d+\s+SANDER[^\n]*", text)
    if banner is None:
        raise ValueError("Missing native sander version banner")
    return energies, banner.group(0).strip() + "; energies summed from 4-decimal output"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amber", type=Path, required=True, help="Directory made by lammps2openmm convert")
    parser.add_argument("--engine", choices=("openmm", "sander"), default="openmm")
    parser.add_argument("--out", type=Path, required=True, help="New JSON result file")
    parser.add_argument("--sander", default="sander", help="Native AMBER executable for --engine sander")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be new")
    from parmed.amber import Rst7
    coordinates = Rst7.open(str(HERE / "reference.inpcrd"))
    from lammps2openmm.conversion import read_snapshot
    _, _, source_box = read_snapshot((HERE / "system.data").read_bytes())
    xyz = intact_positions(source_box, coordinates.natom)
    if args.engine == "sander":
        logs = args.out.with_suffix("")
        reference, version = sander_energy(HERE / "reference.prmtop", xyz, source_box,
                                           logs / "reference", args.sander)
        converted, _ = sander_energy(args.amber / "epoxy.prmtop", xyz, source_box,
                                      logs / "converted", args.sander)
    else:
        reference, version = openmm_energy(HERE / "reference.prmtop", xyz, source_box)
        converted, _ = openmm_energy(args.amber / "epoxy.prmtop", xyz, source_box)
    delta = {name: converted[name] - reference[name] for name in reference}
    limits = {name: coordinates.natom * (1e-4 if name in ("nonbonded", "potential") else 1e-5)
              for name in reference}
    report = {"engine": args.engine, "version": version, "atoms": coordinates.natom,
              "geometry": "Identical intact chains, using source image flags, for both topologies",
              "lj_tail_correction": args.engine == "sander", "cutoff_angstrom": 10,
              "scope": "Converted versus reference topology in the same engine; not a cross-engine comparison",
              "reference_kcal_per_mol": reference, "converted_kcal_per_mol": converted,
              "converted_minus_reference_kcal_per_mol": delta,
              "tolerance_kcal_per_mol": limits,
              "comparison_passed": all(np.isfinite(delta[name]) and abs(delta[name]) <= limits[name]
                                       for name in delta)}
    if args.engine == "sander":
        report["printed_component_resolution_kcal_per_mol"] = 1e-4
        report["total_difference_rounding_bound_kcal_per_mol"] = 7e-4
        report["note"] = "Total sums seven printed terms; agreement below the rounding bound is unresolved. Raw inputs and logs are retained beside this JSON."
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if report["comparison_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
