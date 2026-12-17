"""Measurements on the PVA-glutaraldehyde network reported in the preprint.

Usage: network_checks.py SNAPSHOT AMBER_DIRECTORY OUTPUT_JSON
"""
import json
from hashlib import sha256
from datetime import datetime, timezone
import logging
import os
from pathlib import Path
import resource
import sys

# OpenMM reads this on import. Its CPU platform crashed here with more threads.
os.environ["OPENMM_CPU_THREADS"] = "1"

import numpy as np
import openmm as mm
from openmm import app, unit

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from lammps2openmm._lammps_to_gro import find_1_4_pairs_bfs, iter_data_lines, read_section
from lammps2openmm.percolation import analyze_percolation, compute_report, read_lammps_data

logging.disable(logging.INFO)
snapshot, bundle, output = map(Path, sys.argv[1:])
KCAL = unit.kilocalories_per_mole
NAMES = {"HarmonicBondForce": "bond", "HarmonicAngleForce": "angle",
         "PeriodicTorsionForce": "torsion", "NonbondedForce": "nonbonded"}
results = {"openmm_version": mm.version.version,
           "measured_at_utc": datetime.now(timezone.utc).isoformat(),
           "snapshot_sha256": sha256(snapshot.read_bytes()).hexdigest(),
           "prmtop_sha256": sha256((bundle / "epoxy.prmtop").read_bytes()).hexdigest(),
           "inpcrd_sha256": sha256((bundle / "epoxy.inpcrd").read_bytes()).hexdigest()}

coordinates = app.AmberInpcrdFile(str(bundle / "epoxy.inpcrd"))
topology = app.AmberPrmtopFile(str(bundle / "epoxy.prmtop"),
                               periodicBoxVectors=coordinates.boxVectors)
system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                               ewaldErrorTolerance=1e-6, constraints=None,
                               rigidWater=False, removeCMMotion=False)
forces = {NAMES[type(force).__name__]: force for force in system.getForces()}
results["openmm_default_periodic"] = {
    name: (force.getExceptionsUsePeriodicBoundaryConditions() if name == "nonbonded"
           else force.usesPeriodicBoundaryConditions()) for name, force in forces.items()}
for index, force in enumerate(forces.values()):
    force.setForceGroup(index)


def energies(bonded, exceptions):
    print("energies: periodic bonded terms", bonded, "periodic 1-4 pairs", exceptions, flush=True)
    for name, force in forces.items():
        if name == "nonbonded":
            force.setExceptionsUsePeriodicBoundaryConditions(exceptions)
            force.setUseDispersionCorrection(True)
        else:
            force.setUsesPeriodicBoundaryConditions(bonded)
    integrator = mm.VerletIntegrator(0.001)
    context = mm.Context(system, integrator,
                         mm.Platform.getPlatformByName("CPU"), {"Threads": "1"})
    context.setPositions(coordinates.positions)
    values = {name: context.getState(getEnergy=True, groups=1 << index)
              .getPotentialEnergy().value_in_unit(KCAL) for index, name in enumerate(forces)}
    values["potential"] = sum(values.values())
    del context
    return values


results["energies_kcal_per_mol"] = {
    "periodic": energies(True, True),
    "default": energies(False, False),
    "bonded_periodic_only": energies(True, False),
}

# Geometry: bonds whose stored endpoints lie in different periodic images.
box = np.diag(coordinates.boxVectors.value_in_unit(unit.angstrom))
xyz = np.array(coordinates.positions.value_in_unit(unit.angstrom))
bond = forces["bond"]
pairs = np.array([bond.getBondParameters(i)[:2] for i in range(bond.getNumBonds())])
delta = xyz[pairs[:, 1]] - xyz[pairs[:, 0]]
nearest = delta - box * np.round(delta / box)
results["bonds"] = {
    "count": len(pairs),
    "crossing_boundary": int((np.round(delta / box) != 0).any(axis=1).sum()),
    "longest_stored_angstrom": float(np.linalg.norm(delta, axis=1).max()),
    "longest_minimum_image_angstrom": float(np.linalg.norm(nearest, axis=1).max()),
}

# Lennard-Jones parameters and charges, atom by atom, and the 1-4 pairs.
lines = snapshot.read_text().splitlines()
coefficients = {row[0]: (float(row[1]), float(row[2])) for row in
                (line.split() for line in iter_data_lines(read_section(lines, "Pair Coeffs")))}
atoms = sorted((line.split() for line in iter_data_lines(read_section(lines, "Atoms"))),
               key=lambda row: int(row[0]))
charge = np.array([float(row[3]) for row in atoms])
epsilon, sigma = np.array([coefficients[row[2]] for row in atoms]).T
nonbonded = forces["nonbonded"]
found = np.array([[q.value_in_unit(unit.elementary_charge), s.value_in_unit(unit.angstrom),
                   e.value_in_unit(KCAL)] for q, s, e in
                  (nonbonded.getParticleParameters(i) for i in range(len(atoms)))])
masses = {row[0]: float(row[1]) for row in
          (line.split() for line in iter_data_lines(read_section(lines, "Masses")))}
results["max_abs_mass_error_dalton"] = max(
    abs(system.getParticleMass(i).value_in_unit(unit.dalton) - masses[row[2]])
    for i, row in enumerate(atoms))
active = epsilon > 0
results["lennard_jones"] = {
    "atoms": len(atoms), "atoms_with_zero_epsilon": int((~active).sum()),
    "max_abs_sigma_error_angstrom": float(np.abs(found[active, 1] - sigma[active]).max()),
    "max_abs_epsilon_error_kcal_per_mol": float(np.abs(found[:, 2] - epsilon).max()),
}
edges = [tuple(map(int, line.split()[2:4])) for line in iter_data_lines(read_section(lines, "Bonds"))]
expected = {(i - 1, j - 1) for i, j in find_1_4_pairs_bfs(len(atoms), edges)}
scaled, excluded, error_q, error_e, error_s = set(), 0, 0.0, 0.0, 0.0
for index in range(nonbonded.getNumExceptions()):
    i, j, qq, s, e = nonbonded.getExceptionParameters(index)
    qq = qq.value_in_unit(unit.elementary_charge**2)
    e, s = e.value_in_unit(KCAL), s.value_in_unit(unit.angstrom)
    if qq == 0 and e == 0:
        excluded += 1
        continue
    scaled.add((min(i, j), max(i, j)))
    error_q = max(error_q, abs(qq - charge[i] * charge[j] / 1.2))
    target = np.sqrt(epsilon[i] * epsilon[j]) / 2
    error_e = max(error_e, abs(e - target))
    if target > 0:
        error_s = max(error_s, abs(s - (sigma[i] + sigma[j]) / 2))
results["one_four_pairs"] = {
    "lammps_bond_graph": len(expected), "openmm": len(scaled), "identical": expected == scaled,
    "fully_excluded_pairs": excluded, "max_abs_charge_product_error_e2": error_q,
    "max_abs_epsilon_error_kcal_per_mol": error_e, "max_abs_sigma_error_angstrom": error_s,
}

# How much energy does a single torsion term carry, relative to a per-atom limit?
torsion = forces["torsion"]
values = []
for index in range(torsion.getNumTorsions()):
    *_, n, phase, k = torsion.getTorsionParameters(index)
    values.append(k.value_in_unit(KCAL))
results["torsion_terms"] = {
    "count_including_zero_strength_carriers": len(values),
    "nonzero_count": sum(k != 0 for k in values), "largest_possible_energy_kcal_per_mol": 2 * max(map(abs, values)),
    "per_atom_limit_for_system_kcal_per_mol": 1e-5 * len(atoms),
}

data = read_lammps_data(str(snapshot))
report = compute_report(analyze_percolation(data.atom_data, data.bond_list, data.neighbors,
                                            data.box, data.bond_translations))
results["percolation"] = {
    "components": report["n_components"], "largest_component_atoms": report["largest_size"],
    "winding_rank": report["largest_component_percolation_dim"],
    "fully_percolated": bool(report["fully_percolated"]),
}
results["peak_memory_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2
output.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
