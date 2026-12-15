"""Compare a LAMMPS2AMBER bundle with the independent GLYCAM AMBER reference.

The same intact-chain geometry is used for both parameter sets. OpenMM uses no
dispersion correction; --engine sander uses AmberTools PME defaults (including
dispersion correction) instead. Each check compares topologies within one
engine, and does not imply equality of totals across different engine settings.
All energies are kcal/mol. This is a single-point check, not a dynamics test.
"""

import argparse
import json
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


def sander_energy(prmtop, xyz, box):
    import sander

    settings = sander.pme_input()
    settings.cut = 10.0
    with sander.setup(str(prmtop), xyz, box, settings):
        e, _ = sander.energy_forces()
    return {"bond": e.bond, "angle": e.angle, "torsion": e.dihedral,
            "nonbonded": e.vdw + e.vdw_14 + e.elec + e.elec_14 + e.disp,
            "potential": e.tot}, "AmberTools sander Python API (installed version)"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amber", type=Path, required=True, help="Directory made by lammps2amber convert")
    parser.add_argument("--engine", choices=("openmm", "sander"), default="openmm")
    parser.add_argument("--out", type=Path, required=True, help="New JSON result file")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be new")
    from parmed.amber import Rst7
    coordinates = Rst7.open(str(HERE / "reference.inpcrd"))
    xyz = intact_positions(coordinates.box, coordinates.natom)
    evaluate = openmm_energy if args.engine == "openmm" else sander_energy
    reference, version = evaluate(HERE / "reference.prmtop", xyz, coordinates.box)
    converted, _ = evaluate(args.amber / "epoxy.prmtop", xyz, coordinates.box)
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
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if report["comparison_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
