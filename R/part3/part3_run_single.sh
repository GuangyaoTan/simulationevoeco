#!/bin/bash
# =============================================================================
# R/part3/part3_run_single.sh  --  FALLBACK: one non-array PBS job
#
# Use only if job arrays (-J) cannot be submitted. Submit FROM THE PROJECT ROOT:
#   one job      : qsub -v MODE=planA,IDX=7 R/part3/part3_run_single.sh
#   all of Plan A: for i in $(seq 1 20); do qsub -v MODE=planA,IDX=$i R/part3/part3_run_single.sh; done
#   smoke test   : qsub -v MODE=smoke,IDX=1 R/part3/part3_run_single.sh
#
# Produces exactly the same result files as the array script (same seeds,
# same file names), so array and single-job results can never duplicate each
# other: an existing block file is skipped, never overwritten.
# =============================================================================
#PBS -N p3_single
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:mem=1gb

# ===== CLUSTER-SPECIFIC (verify on Day 7 against the Imperial HPC docs) =====
# module load <R module from the documentation>
# ============================================================================

echo "=== Part 3 single job ==="
echo "Start            : $(date)"
echo "Host             : $(hostname)"
echo "PBS_JOBID        : ${PBS_JOBID:-<unset>}"
echo "MODE             : ${MODE:-<unset>}"
echo "IDX              : ${IDX:-<unset>}"
echo "PBS_O_WORKDIR    : ${PBS_O_WORKDIR:-<unset>}"

if [ -z "${MODE:-}" ] || [ -z "${IDX:-}" ]; then
  echo "ERROR: submit with: qsub -v MODE=planA,IDX=1 R/part3/part3_run_single.sh" >&2
  exit 2
fi
case "$MODE" in
  local_test|smoke|planA|planB) ;;
  *) echo "ERROR: unknown MODE '$MODE'" >&2; exit 2 ;;
esac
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
Rscript --version 2>&1

# PBS_ARRAY_INDEX is deliberately unset so only IDX is used.
unset PBS_ARRAY_INDEX
Rscript --vanilla R/part3/part3_hpc_run.R "$MODE" "$IDX"
status=$?

echo "End              : $(date)"
echo "R exit status    : $status"
exit $status
