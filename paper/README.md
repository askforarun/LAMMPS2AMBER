# LAMMPS2AMBER preprint submission files

**LAMMPS2AMBER: Converting LAMMPS Models to AMBER Files for OpenMM**

The draft covers a molecular mixture, a finite-chain cellulose Iβ crystalline
slab, and a periodically percolating poly(vinyl alcohol)–glutaraldehyde network.
The earlier periodic-boundary schematic (Figure 1) has been removed at the
author's request. No replacement figure is inserted.

## Contents

- `lammps2amber.tex`, `lammps2amber.bib`: manuscript and bibliography.
- `lammps2amber.pdf`: compiled manuscript.
- `data/*.json`: measured energy, parameter, geometry and provenance reports.
- `data/*_table.tex`, `data/results_macros.tex`: generated numerical content.
- `data/run_logs/`: separate-stage wall-time and maximum-resident-memory logs.
- `data/lammps2amber-source.tar.gz`: exact code/test/small-fixture source snapshot,
  with its own file manifest; source hash recorded in `software_provenance.json`.
- `scripts/`: benchmark, collection, table-generation and packaging scripts.
- `lammps2amber-preprint.zip`: manuscript and accompanying reproducibility package.

The 112 MB network input and large converted files are not duplicated in this
package. Their identifiers/hashes and the original workflow archive are
recorded in `data/network_archive.json`. The public versioned archive is
https://doi.org/10.5281/zenodo.24640469. Its compressed network member was
downloaded selectively and decompressed; its SHA-256 matches the benchmark
input exactly. Repeat that check with `python paper/scripts/check_network_archive.py`.

## Numerical provenance and scope

The network was freshly converted using the current conversion code in a
16 GiB Slurm allocation. Its initial refresh exposed a validator-only issue:
AMBER cannot encode a meaningful sigma when LJ epsilon is zero. The comparison
was corrected to ignore sigma only when both source and readback epsilon are
zero, and a real-engine regression test was added. The corrected validator and
periodic-settings experiment were rerun in a new 16 GiB allocation using the
same converted bundle. Conversion and validation timing logs therefore come
from separate successful processes. There are 47 passing tests after this fix.

`software_provenance.json` records exact implementation-file hashes. The source
snapshot is more precise provenance than the package version alone: this
working-tree implementation includes changes beyond the existing committed
revision. The regenerated reports and tables must remain hash-matched.

The cellulose reference comparisons are separate within-engine comparisons:
OpenMM uses the specified no-tail model, while the optional native `sander`
check uses its PME defaults including its dispersion correction. They do not
establish equality of absolute totals across those different settings.

The paper reports single-point validation and numerical sensitivity. It does
not claim validation of production dynamics, equilibration, NPT virials, mixed
GLYCAM–GAFF2 scaling, arbitrary cross-pair overrides, or primitive percolating
crystals with ambiguous image-labelled edges.

## Reproduce the network benchmark

From the repository root, activate an environment containing this checkout,
ParmEd, OpenMM and LAMMPS. On this cluster the supplied environment is:

```bash
W=$PWD/scratchpad/pva_glu_check
export PATH=$W/venv/bin:$PATH LD_LIBRARY_PATH=$W/venv/lib
export UCX_TLS=self PYTHONDONTWRITEBYTECODE=1
```

Run the large case only in a Slurm job with 16 GiB requested and new output
paths, for example:

```bash
mkdir -p scratchpad/preprint_new
sbatch --output=scratchpad/preprint_new/job.log paper/scripts/run_network.sh \
  /path/to/data.anisocompression_lammps \
  "$PWD/scratchpad/preprint_new/results"
```

After successful completion:

```bash
python paper/scripts/collect_network.py \
  scratchpad/preprint_new/results scratchpad/preprint_new/results
python paper/scripts/make_tables.py
```

For the refresh performed for this draft, conversion output is in
`scratchpad/preprint_refresh_20261215/results` and the successful corrected
validation and periodic experiment are in
`scratchpad/preprint_refresh_20261215/checked`. These two directories were passed
to the collector. The earlier failed validation is retained in scratch for
traceability and is not used as a successful result.

The small mixture uses the repository's README commands with new output paths;
copy its `energy_report.json` to `data/mixture_energy.json`. The cellulose record
is copied from `docs/validation/cellulose_ibeta.json` to
`data/cellulose_validation.json`. The two mutation records come from the saved
independent verifier's checksum-updated prmtop probes. Their scope and the
below-tolerance acceptance are stated explicitly in the text.

## Build and inspect the manuscript

After table generation, compile from `paper/` with a LaTeX distribution that
includes `achemso` and BibTeX, for example:

```bash
latexmk -pdf lammps2amber.tex
```

A Tectonic installation with the required bundle cached also works:

```bash
tectonic --only-cached --keep-logs lammps2amber.tex
```

The build used here places intermediates in `scratchpad/preprint_build/`.
The PDF is visually inspected after compilation. Rebuild the accompanying
source snapshot and ZIP from the repository root with:

```bash
python paper/scripts/make_package.py
```

## Author confirmations and remaining deposit tasks

Confirmed by the author on 15 December 2026:

- This work received no funding.
- The author declares no competing financial interests.

The acknowledgements disclose AI assistance. No computing acknowledgement has
been added without author confirmation. Editorial reminders have been removed
from the manuscript; the author should review and approve the submission files.

The public software repository is https://github.com/askforarun/LAMMPS2AMBER.
Commit `68e9732` contains the tested software and benchmark materials.

Upload `lammps2amber-preprint.zip` as the accompanying reproducibility material
where the submission service supports it. It contains the software snapshot;
the manuscript does not claim that this package already has a public DOI.
If a separate repository deposit is required by the target venue, deposit the
package and add its assigned identifier before completing that submission.

The related AMBER2LAMMPS DOI metadata was verified through Crossref. The
GLYCAM06 citation metadata was checked against the publisher/Crossref record.
The study uses the pinned CellulosePatina source commit recorded in the
fixture provenance. No publication, upload, push or external message was
performed as part of preparing these files.
