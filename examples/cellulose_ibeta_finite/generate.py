"""Build the fixture directly with pinned CelluloseForge 1.2.0 and AmberTools.

Preserve native exports and prepare equivalent Fourier torsions for the
released LAMMPS2OpenMM input domain. No CelluloseForge source is copied here.
"""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

COMMIT = "652ff761f08a0f8a715d0ae360f65eaad3c964df"
REPOSITORY = "https://github.com/askforarun/cellulose-forge"


def fourier_snapshot(text):
    """Rewrite only CHARMM torsions with zero 1-4 weights into Fourier form.

    Both use K*(1+cos(n*phi-d)). A nonzero CHARMM weight adds a separate
    nonbonded term, so it must never be discarded by this preparation step.
    """
    result, in_coefficients, count = [], False, 0
    for line in text.splitlines():
        body = line.partition("#")[0].strip()
        if body == "Dihedral Coeffs":
            in_coefficients = True
            result.append("Dihedral Coeffs # fourier")
            continue
        if in_coefficients and body and body[0].isalpha():
            in_coefficients = False
        if in_coefficients and body:
            row = body.split()
            if len(row) != 5:
                raise ValueError("Expected CHARMM coefficients: id K n phase weight")
            atom_type, k, n, phase, weight = row
            if not all(math.isfinite(float(v)) for v in row):
                raise ValueError("Nonfinite CHARMM coefficients")
            if float(weight) != 0:
                raise ValueError("Nonzero CHARMM 1-4 weights cannot be discarded")
            if int(atom_type) <= 0 or float(n) != int(n) or int(n) <= 0 or float(phase) != int(phase):
                raise ValueError("Expected positive integer type/multiplicity and integer phase")
            result.append(f"{atom_type} 1 {k} {n} {phase}")
            count += 1
        else:
            result.append(line)
    if count == 0:
        raise ValueError("No CHARMM coefficients found")
    return "\n".join(result) + "\n", count


def prepare(native, output, command):
    import parmed

    raw = output / "forge_native"
    raw.mkdir(parents=True)
    for old, new in [("system.data", "system.data"), ("in.cellulose", "in.lammps"),
                     ("build_report.json", "build_report.json"),
                     ("structure.prmtop", "structure.prmtop"), ("structure.inpcrd", "structure.inpcrd")]:
        shutil.copyfile(native / old, raw / new)
    text, count = fourier_snapshot((native / "system.data").read_text())
    (output / "system.data").write_text(text)
    settings = (native / "in.cellulose").read_text()
    assert "dihedral_style charmm\n" in settings
    settings = settings.replace("dihedral_style charmm\n", "dihedral_style fourier\n")
    settings = settings.replace("pair_modify mix arithmetic tail no", "pair_modify mix arithmetic tail no table 0")
    settings = settings.replace("kspace_style pppm 1.0e-5", "kspace_style pppm 1.0e-6")
    (output / "in.lammps").write_text(settings)
    reference = parmed.load_file(str(native / "system.top"), xyz=str(native / "structure.gro"))
    reference.save(str(output / "reference.prmtop"))
    reference.save(str(output / "reference.inpcrd"))
    reference.save(str(output / "structure.pdb"), overwrite=True)
    report = json.loads((native / "build_report.json").read_text())
    record = {
        "repository": REPOSITORY, "version": "1.2.0", "tag": "v1.2.0", "commit": COMMIT,
        "generated_from_pinned_source": True, "prebuilt_data_downloaded": False,
        "build_command": command,
        "request": {"allomorph": "I-beta", "face": [1, 1, 0], "layers": 3,
                    "chains_per_layer": 6, "degree_polymerization": 8,
                    "chain_boundary": "finite", "vacuum_angstrom": 30.0,
                    "padding_longitudinal_angstrom": 12.0},
        "lammps": report["lammps_validation"],
        "preparation": {"source": "forge_native/system.data", "output": "system.data",
                        "torsion_types": count, "from": "charmm K n phase 0",
                        "to": "fourier 1 K n phase",
                        "identity": "K*(1+cos(n*phi-phase)); all CHARMM 1-4 weights exactly zero",
                        "coordinates_box_charges_connectivity_unchanged": True,
                        "input_settings": "Prepared input uses PPPM 1e-6 and analytic Coulomb (table 0)"},
        "reference_amber_origin": "Independent ParmEd export of CelluloseForge system.top and structure.gro; not LAMMPS2OpenMM output; untouched native AMBER export also retained under forge_native",
        "atom_count": len(reference.atoms), "residue_count": len(reference.residues),
        "box_angstrom_degrees": reference.box.tolist(), "parmed_version": parmed.__version__,
        "upstream_source_license": f"GPL-3.0-or-later; {REPOSITORY}/blob/{COMMIT}/LICENSE",
        "atom_order_note": "Source and reference share atom order; tutorial uses 18 whole-chain CEL residues, reference retains 162 GLYCAM/cap residues",
        "generation_script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "files_sha256": {str(p.relative_to(output)): sha256(p.read_bytes()).hexdigest()
                         for p in sorted(output.rglob("*")) if p.is_file()
                         and "native_build" not in p.relative_to(output).parts
                         and p.name != "provenance.json"},
    }
    (output / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")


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
    if subprocess.check_output(["git", "-C", str(args.source), "status", "--porcelain", "--", "src"], text=True).strip():
        parser.error("Source checkout has modified package files")
    args.out.mkdir(parents=True)
    native = args.out / "native_build"
    command = [sys.executable, "-m", "cellulose_forge.cli", "build", "--allomorph", "I-beta",
               "--shape", "slab", "--face", "1", "1", "0", "--layers", "3",
               "--chains-per-layer", "6", "--degree-polymerization", "8", "--chain-boundary", "finite",
               "--padding-longitudinal", "12", "--vacuum", "30", "--force-field", "glycam",
               "--md-engine", "gromacs", "--md-engine", "lammps", "--md-engine", "amber",
               "--tleap-executable", args.tleap, "--output", str(native.resolve())]
    environment = dict(os.environ, PYTHONPATH=str(args.source.resolve() / "src"), PYTHONDONTWRITEBYTECODE="1")
    subprocess.run(command, env=environment, check=True)
    prepare(native, args.out, command)


if __name__ == "__main__":
    main()
