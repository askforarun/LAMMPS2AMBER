#!/bin/bash
#SBATCH --job-name=l2o_preprint
#SBATCH --partition=nodes
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:45:00
set -euo pipefail
# Run from the repository root. Pass a snapshot and a NEW output directory.
# Example: sbatch --output=scratchpad/preprint_refresh/job.log \
#   paper/scripts/run_network.sh /path/to/data.anisocompression_lammps \
#   /absolute/path/to/scratchpad/preprint_refresh/results
snapshot=$(realpath "$1")
benchmark_out=$2
if [[ -e "$benchmark_out" ]]; then
    echo "Output directory already exists: $benchmark_out" >&2
    exit 1
fi
mkdir -p "$benchmark_out"
export PYTHONDONTWRITEBYTECODE=1 OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
/usr/bin/time -v -o "$benchmark_out/convert.time" \
    lammps2openmm convert "$snapshot" \
    --residue-block 150:PVA:2100 --residue-block 31:GLU:1050 \
    --out "$benchmark_out/amber" > "$benchmark_out/convert.log" 2>&1
/usr/bin/time -v -o "$benchmark_out/validate.time" \
    lammps2openmm validate "$snapshot" --amber "$benchmark_out/amber" \
    --out "$benchmark_out/energy" --mix arithmetic --special-bonds amber \
    > "$benchmark_out/validate.log" 2>&1
/usr/bin/time -v -o "$benchmark_out/network_checks.time" \
    python paper/scripts/network_checks.py "$snapshot" "$benchmark_out/amber" \
    "$benchmark_out/network_checks.json" > "$benchmark_out/network_checks.log" 2>&1
