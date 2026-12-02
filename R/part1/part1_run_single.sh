#!/bin/bash
#PBS -N part1_single
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:mem=2gb
#PBS -j n
#
# Fallback: run ONE Part 1 task as an ordinary (non-array) PBS job.
# Use only if array submission fails. Submit from the project root:
#   qsub -v PART1_MODE=formal,PART1_TASK_ID=7 R/part1/part1_run_single.sh
# Repeat with PART1_TASK_ID=1..20 for the tasks you still need.
#
# The walltime/mem values above are conservative placeholders:
# CHECK them against the course HPC instructions before submitting.
#
# Local dry run (nothing is executed, no PBS needed):
#   PART1_DRY_RUN=1 PART1_MODE=smoke PART1_TASK_ID=3 \
#     PBS_O_WORKDIR="$PWD" bash R/part1/part1_run_single.sh

set -u

# CLUSTER-SPECIFIC: same meaning as in part1_run_array.sh.
# Leave empty if Rscript is already on PATH; otherwise put the exact
# module name found with `module avail R` / `module spider R`, and verify
# with: module load <name> && which Rscript && Rscript --version
R_MODULE="${PART1_R_MODULE:-}"

DRY_RUN="${PART1_DRY_RUN:-0}"
MODE="${PART1_MODE:-}"
TID="${PART1_TASK_ID:-}"

echo "=== Part 1 single job diagnostics ==="
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "User:          $(id -un)"
echo "PBS_JOBID:     ${PBS_JOBID:-<unset>}"
echo "PBS_O_WORKDIR: ${PBS_O_WORKDIR:-<unset>}"
echo "PART1_MODE:    ${MODE:-<unset>}"
echo "PART1_TASK_ID: ${TID:-<unset>}"
echo "Dry run:       ${DRY_RUN}"

case "$MODE" in
  formal|smoke|local_test) ;;
  *) echo "ERROR: PART1_MODE must be formal, smoke or local_test (got '${MODE}')." >&2
     exit 2 ;;
esac

case "$TID" in
  ''|*[!0-9]*) echo "ERROR: PART1_TASK_ID must be a whole number 1-20 (got '${TID}')." >&2
               exit 2 ;;
esac
if [ "$TID" -lt 1 ] || [ "$TID" -gt 20 ]; then
  echo "ERROR: PART1_TASK_ID must be 1-20 (got ${TID})." >&2
  exit 2
fi

if [ -z "${PBS_O_WORKDIR:-}" ] || [ ! -d "$PBS_O_WORKDIR" ]; then
  echo "ERROR: PBS_O_WORKDIR is unset or not a directory." >&2
  exit 2
fi

if [ "$MODE" = "formal" ] && [ "$DRY_RUN" != "1" ] && [ -z "${PBS_JOBID:-}" ]; then
  echo "ERROR: formal mode must run inside a PBS job (PBS_JOBID is empty)." >&2
  exit 2
fi

cd "$PBS_O_WORKDIR" || { echo "ERROR: cannot cd to $PBS_O_WORKDIR" >&2; exit 2; }
echo "Working dir:   $(pwd)"

if [ ! -f R/part1/04_extinction_batch.R ] || [ ! -f R/part1/Demographic_fixed.R ]; then
  echo "ERROR: R/part1 scripts not found under $(pwd). Submit from the project root." >&2
  exit 2
fi

if [ -n "$R_MODULE" ]; then
  echo "Loading module: $R_MODULE"
  if [ "$DRY_RUN" = "1" ]; then
    echo "[dry run] would run: module load $R_MODULE"
  else
    if ! type module >/dev/null 2>&1; then
      echo "ERROR: 'module' command not available in this shell." >&2
      exit 2
    fi
    module load "$R_MODULE" || { echo "ERROR: module load $R_MODULE failed." >&2; exit 2; }
  fi
fi

if ! command -v Rscript >/dev/null 2>&1; then
  if [ "$DRY_RUN" = "1" ]; then
    echo "WARNING: Rscript not found on PATH (dry run continues)."
  else
    echo "ERROR: Rscript not found. Set R_MODULE (see comments at top of this script)." >&2
    exit 2
  fi
else
  echo "Rscript:       $(command -v Rscript)"
  Rscript --version 2>&1 | head -n 1
fi

# This is not an array job: the task number comes from PART1_TASK_ID.
unset PBS_ARRAY_INDEX
if [ "$MODE" = "formal" ]; then
  unset N_REPS
fi
export PART1_MODE="$MODE"
export TASK_ID="$TID"

echo "Running task $TID in $MODE mode"
if [ "$DRY_RUN" = "1" ]; then
  echo "[dry run] would run: Rscript R/part1/04_extinction_batch.R"
  echo "=== Dry run finished (nothing executed) ==="
  exit 0
fi

Rscript R/part1/04_extinction_batch.R
RC=$?

echo "Rscript exit status: $RC"
echo "Finished: $(date)"
exit $RC
