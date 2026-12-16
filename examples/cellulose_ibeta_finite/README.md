# Finite-chain cellulose Iβ: LAMMPS → AMBER → OpenMM

![Atomistic view of the finite-chain cellulose Iβ slab; carbon is slate and oxygen red.](structure.png)

This unmodified cellulose Iβ (110) crystal slab contains **3,078 atoms in
18 capped chains**, with eight glucose units per chain. It is a finite-chain
slab in a periodic box: its chains do not form covalent connections to their
periodic images. The graph has 18 components, each with 171 atoms and winding
rank zero. The box is 35.7869 × 53.52 × 46.4391 Å, including a 12 Å gap along
the chain direction and 30 Å vacuum normal to the slab.

The crystalline model uses the [CelluloseForge builder](https://doi.org/10.26434/chemrxiv.15011884/v1).
Its GLYCAM export used AmberTools 25 and ParmEd 4.3.1; the exact export source
and commit are recorded in `provenance.json`. It is a constructed crystal geometry, without
energy minimization or equilibration. The picture uses its actual coordinates;
hydrogens are omitted for clarity.

## Convert and validate

Run from the LAMMPS2AMBER repository root in an environment with the validation
extra and a working LAMMPS executable. Use new output directories:

```bash
lammps2amber convert examples/cellulose_ibeta_finite/system.data \
  --residue-block 171:CEL:18 --one-four-scaling glycam \
  --out scratchpad/cellulose_amber

lammps2amber validate examples/cellulose_ibeta_finite/system.data \
  --amber scratchpad/cellulose_amber --out scratchpad/cellulose_energy \
  --mix arithmetic --special-bonds 'lj/coul 0 0 1' --no-lj-tail
```

`171:CEL:18` assigns one complete chain to each output residue named CEL.
Residue labels do not reassign chemical parameters. The independent reference
keeps its 162 original GLYCAM and end-cap residues, in the same atom order.

The original data file is used unchanged. Its explicit `PairIJ Coeffs` table
is checked in full against arithmetic sigma/geometric epsilon mixing before
an equivalent per-type table is passed to the internal translator. Nonmatching
pair overrides are rejected. The redundant all-zero tilt line is accepted;
a nonzero tilt remains unsupported.

**GLYCAM uses full 1–4 interactions.** `--one-four-scaling glycam` preserves
SCEE = SCNB = 1, rather than applying the default AMBER SCEE = 1.2 and SCNB = 2.
It selects the existing source convention, not a new force field. The native
source input uses a plain 10 Å LJ cutoff without a dispersion correction, so
validation must use `--no-lj-tail` in both engines. Its original single-point
LAMMPS input is included as `in.lammps`.

The Python API equivalent is:

```python
from lammps2amber import convert, validate

source = 'examples/cellulose_ibeta_finite/system.data'
convert(source, 'scratchpad/cellulose_api_amber', [(171, 'CEL', 18)],
        one_four_scaling='glycam')
report = validate(source, 'scratchpad/cellulose_api_amber',
                  'scratchpad/cellulose_api_energy', mix='arithmetic',
                  special_bonds='lj/coul 0 0 1', lj_tail=False)
assert report['comparison_passed'], report['failures']
```

When creating an OpenMM system directly, use the same 10 Å cutoff and call
`NonbondedForce.setUseDispersionCorrection(False)` to match this source model.
The current implementation supports a uniform native GLYCAM convention;
mixed GLYCAM–GAFF2 scaling and hybrid pair styles are not supported by this route.

## Compare with the independent AMBER reference

`reference.prmtop` and `reference.inpcrd` were exported separately from the
upstream GLYCAM `system.top` and `system.gro` with ParmEd. They were not created
by LAMMPS2AMBER. To compare the converted and independent reference parameters
at the same intact-chain geometry:

```bash
python examples/cellulose_ibeta_finite/check_reference.py \
  --amber scratchpad/cellulose_amber --out scratchpad/cellulose_reference.json
```

The checker uses OpenMM with no LJ tail correction. If AmberTools' `sander`
Python API is available, `--engine sander` runs both topologies in native AMBER
with its PME defaults, a 10 Å cutoff, and its default dispersion correction.
These are separate within-engine reference checks; their totals should not
be compared across different engine settings.

Recorded results are in
[the validation record](../../docs/validation/cellulose_ibeta.json):

| Comparison | Total energy difference (kcal/mol) |
| --- | ---: |
| OpenMM − LAMMPS, PPPM/PME, no LJ tail | −0.05561861 |
| Converted − independent reference, both in OpenMM | +0.00010516 |
| Converted − independent reference, both in AMBER `sander` | +0.00010516 |

The LAMMPS–OpenMM maximum force-component difference is **0.00134575 kcal/mol/Å**.
All 3,204 bonds, 5,922 angles and 11,232 nonzero Fourier torsion terms match.
The torsion-term count differs from the 9,504 dihedral records because some
records contain multiple Fourier terms. All checks pass the existing limits;
no tolerances were loosened for this example. These are single-point checks,
not validation of dynamics, equilibration or pressure coupling.

## Files and regeneration

- `system.data`, `in.lammps`: original upstream LAMMPS export and settings.
- `reference.prmtop`, `reference.inpcrd`: independent upstream AMBER reference.
- `structure.pdb`, `structure.png`: molecular viewing files.
- `provenance.json`: exact commit, build request, source metadata and checksums.
- `check_reference.py`: same-geometry AMBER-reference comparison.
- `generate.py`: regeneration using the pinned upstream checkout and AmberTools.
- `render.py`: coordinate-based figure generation (optional matplotlib dependency).

To regenerate, check out the exact upstream commit, install its dependencies,
make AmberTools 25 `tleap` available, then run:

```bash
python examples/cellulose_ibeta_finite/generate.py \
  --source /path/to/pinned-upstream-checkout --out scratchpad/cellulose_regenerated
```

The output directory must be new. The upstream source is GPL-3.0-or-later;
its license is linked in `provenance.json`. This example records the source
of the generated model separately from LAMMPS2AMBER's implementation.
