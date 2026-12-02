#!/bin/bash
# =============================================================================
# R/part3/part3_run_array.sh  --  PBS job array for the Part 3 experiment
#
# Submit FROM THE PROJECT ROOT (the folder that contains R/):
#   HPC smoke test : qsub -J 1-2   -v MODE=smoke R/part3/part3_run_array.sh
#   Plan A         : qsub -J 1-20  -v MODE=planA R/part3/part3_run_array.sh
#   Plan B (opt.)  : qsub -J 21-40 -v MODE=planB R/part3/part3_run_array.sh
#
# Local test of this script (no qsub, writes only to results/part3/local_test):
#   MODE=local_test PBS_ARRAY_INDEX=2 PBS_O_WORKDIR="$(pwd)" bash R/part3/part3_run_array.sh
#
# The R script rejects any job index outside the range allowed for MODE, so a
# wrong -J range fails loudly instead of writing results to the wrong place.
# =============================================================================
#PBS -N p3_invasion
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:mem=1gb
#PBS -J 1-20

# ===== CLUSTER-SPECIFIC (verify on Day 7 against the Imperial HPC docs) =====
# Copy the module line(s) that load R exactly as given in the course / RCS
# documentation, then remove the leading "#". Do not guess module names.
# module load <R module from the documentation>
# ============================================================================

echo "=== Part 3 array job ==="
echo "Start            : $(date)"
echo "Host             : $(hostname)"
echo "PBS_JOBID        : ${PBS_JOBID:-<unset>}"
echo "PBS_ARRAY_INDEX  : ${PBS_ARRAY_INDEX:-<unset>}"
echo "MODE             : ${MODE:-<unset>}"
echo "PBS_O_WORKDIR    : ${PBS_O_WORKDIR:-<unset>}"

if [ -z "${MODE:-}" ]; then
  echo "ERROR: MODE is not set. Submit with: qsub -v MODE=planA ..." >&2
  exit 2
fi
case "$MODE" in
  local_test|smoke|planA|planB) ;;
  *) echo "ERROR: unknown MODE '$MODE'" >&2; exit 2 ;;
esac
if [ -z "${PBS_ARRAY_INDEX:-}" ]; then
  echo "ERROR: PBS_ARRAY_INDEX is not set (was this submitted with -J?)" >&2
  exit 2
fi
if [ -z "${PBS_O_WORKDIR:-}" ]; then
  echo "ERROR: PBS_O_WORKDIR is not set" >&2
  exit 2
fi
cd "$PBS_O_WORKDIR" || { echo "ERROR: cannot cd to $PBS_O_WORKDIR" >&2; exit 2; }
if [ ! -f R/part3/part3_hpc_run.R ]; then
  echo "ERROR: R/part3/part3_hpc_run.R not found in $(pwd). Run qsub from the project root." >&2
  exit 2
fi
if ! command -v Rscript >/dev/null 2>&1; then
  echo "ERROR: Rscript not found. Check the module load line above." >&2
  exit 3
fi
echo "Working directory: $(pwd)"
echo "Rscript          : $(command -v Rscript)"
Rscript --version 2>&1

Rscript --vanilla R/part3/part3_hpc_run.R "$MODE" "$PBS_ARRAY_INDEX"
status=$?

echo "End              : $(date)"
echo "R exit status    : $status"
exit $status
