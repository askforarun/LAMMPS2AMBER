# Finite-chain cellulose Iβ: LAMMPS → AMBER → OpenMM

![Atomistic view of the finite-chain cellulose Iβ slab; carbon is slate and oxygen red.](structure.png)

This unmodified cellulose Iβ (110) crystal slab contains **3,078 atoms in
18 capped chains**, with eight glucose units per chain. It is a finite-chain
slab in a periodic box: its chains do not form covalent connections to their
periodic images. The graph has 18 components, each with 171 atoms and winding
rank zero. The box is 35.7869 × 53.52 × 46.4391 Å, including a 12 Å gap along
the chain direction and 30 Å vacuum normal to the slab.

The fixture was rebuilt directly with **CelluloseForge 1.2.0**, tag `v1.2.0`,
at commit [`652ff761f08a0f8a715d0ae360f65eaad3c964df`](https://github.com/askforarun/cellulose-forge/commit/652ff761f08a0f8a715d0ae360f65eaad3c964df),
using AmberTools 25 and ParmEd 4.3.1. Cite Sridhar and Bajada,
[*CelluloseForge: Crystallography-first construction of cellulose systems for molecular simulation*](https://doi.org/10.26434/chemrxiv.15011884/v1).
The geometry is constructed, without energy minimization or equilibration. The picture uses
its actual coordinates; hydrogens are omitted for clarity.

### Preparing Forge output for the supported input format

`forge_native/system.data` and `forge_native/in.lammps` retain the original
Forge export. Forge writes proper torsions as `charmm K n phase weight`,
with all weights zero for native GLYCAM. The supplied preparation script
rewrites each as `fourier 1 K n phase` in `system.data`. Both encode
`K * (1 + cos(n*phi - phase))`; no extra 1–4 contribution is discarded because
all weights are zero. Nonzero weights are rejected. Coordinates, box, charges,
LJ parameters and connectivity are unchanged.

The prepared `in.lammps` uses PPPM `1e-6` and analytic Coulomb (`table 0`)
to match the converter's validation settings. The original Forge input uses
PPPM `1e-5`. The equivalence check evaluates both data representations under
the same settings:

```bash
python examples/cellulose_ibeta_finite/check_preparation.py \
  --out scratchpad/cellulose_preparation
```

All energy-component and force-component differences are zero in the recorded
LAMMPS check. This preparation is explicit because the released converter
accepts Fourier torsions, not arbitrary CHARMM force fields.

The refreshed fixture is supplied in the GitHub repository and preprint package.
The previous `lammps2amber` converter from PyPI 0.1.1 also reads it, but its source archive predates
this fixture regeneration; use the files from this checkout.

## Convert and validate

Run from the LAMMPS2OpenMM repository root in an environment with the validation
extra and a working LAMMPS executable. Use new output directories:

```bash
lammps2openmm convert examples/cellulose_ibeta_finite/system.data \
  --residue-block 171:CEL:18 --one-four-scaling glycam \
  --out scratchpad/cellulose_amber

lammps2openmm validate examples/cellulose_ibeta_finite/system.data \
  --amber scratchpad/cellulose_amber --out scratchpad/cellulose_energy \
  --mix arithmetic --special-bonds 'lj/coul 0 0 1' --no-lj-tail
```

`171:CEL:18` assigns one complete chain to each output residue named CEL.
Residue labels do not reassign chemical parameters. The independent reference
keeps its 162 original GLYCAM and end-cap residues, in the same atom order.

The converter reads the prepared `system.data` unchanged. It contains ordinary
`Pair Coeffs` and a redundant all-zero tilt line; a nonzero tilt remains
unsupported. The converter also supports complete mixing-equivalent `PairIJ`
tables, but this Forge example does not require one.

**GLYCAM uses full 1–4 interactions.** `--one-four-scaling glycam` preserves
SCEE = SCNB = 1, rather than applying the default AMBER SCEE = 1.2 and SCNB = 2.
It selects the existing source convention, not a new force field. The native
source input uses a plain 10 Å LJ cutoff without a dispersion correction, so
validation must use `--no-lj-tail` in both engines. The prepared single-point
LAMMPS input is included as `in.lammps`.

The Python API equivalent is:

```python
from lammps2openmm import convert, validate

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
direct Forge GLYCAM `system.top` and `structure.gro` with ParmEd. They were not created
by LAMMPS2OpenMM. To compare the converted and independent reference parameters
at the same intact-chain geometry:

```bash
python examples/cellulose_ibeta_finite/check_reference.py \
  --amber scratchpad/cellulose_amber --out scratchpad/cellulose_reference.json
```

The checker uses OpenMM with no LJ tail correction. `--engine sander` uses the
native AMBER executable with PME defaults, a 10 Å cutoff and its default
dispersion correction. Use `--sander /path/to/sander` if it is not on `PATH`:

```bash
python examples/cellulose_ibeta_finite/check_reference.py \
  --amber scratchpad/cellulose_amber --engine sander \
  --out scratchpad/cellulose_reference_sander.json
```

The native check requests zero minimization cycles and evaluates the common
coordinates. It sums seven energy terms printed to four decimal places;
the total difference has a rounding bound of 0.0007 kcal/mol. Inputs and logs
are retained beside the JSON. The AmberTools Python API crashed for this
reference, so its results are not used.
These are separate within-engine reference checks; their totals should not
be compared across different engine settings.

Recorded results are in
[the validation record](../../docs/validation/cellulose_ibeta.json):

| Comparison | Total energy difference (kcal/mol) |
| --- | ---: |
| OpenMM − LAMMPS, PPPM/PME, no LJ tail | −0.05561861 |
| Converted − independent reference, both in OpenMM | +0.00010516 |
| Converted − independent reference, both in native AMBER `sander` | +0.0001 (printed precision; rounding bound 0.0007) |

The LAMMPS–OpenMM maximum force-component difference is **0.00134575 kcal/mol/Å**.
All 3,204 bonds, 5,922 angles and 11,232 nonzero Fourier torsion terms match.
The source has 11,232 dihedral records, each carrying one Fourier term. All checks pass the existing limits;
no tolerances were loosened for this example. These are single-point checks,
not validation of dynamics, equilibration or pressure coupling.

## Files and regeneration

- `system.data`, `in.lammps`: prepared, equivalent Fourier input and settings.
- `forge_native/`: untouched native Forge LAMMPS and AMBER exports and build report.
- `check_preparation.py`: native CHARMM versus prepared Fourier energy/force check.
- `reference.prmtop`, `reference.inpcrd`: independent upstream AMBER reference.
- `structure.pdb`, `structure.png`: molecular viewing files.
- `provenance.json`: exact commit, build request, source metadata and checksums.
- `check_reference.py`: same-geometry AMBER-reference comparison.
- `generate.py`: regeneration using the pinned upstream checkout and AmberTools.
- `render.py`: coordinate-based figure generation (optional matplotlib dependency).

To regenerate, clone and check out the pinned Forge source. Use an environment
with NumPy, ParmEd, OpenMM and AmberTools 25 `tleap` available:

```bash
git clone https://github.com/askforarun/cellulose-forge.git scratchpad/cellulose_forge_source
git -C scratchpad/cellulose_forge_source checkout --detach 652ff761f08a0f8a715d0ae360f65eaad3c964df
```

Run the generator from the LAMMPS2OpenMM root:

```bash
python examples/cellulose_ibeta_finite/generate.py \
  --source scratchpad/cellulose_forge_source --out scratchpad/cellulose_regenerated
```

The output directory must be new. The upstream source is GPL-3.0-or-later;
its license is linked in `provenance.json`. This example records the source
of the generated model separately from LAMMPS2OpenMM's implementation.
