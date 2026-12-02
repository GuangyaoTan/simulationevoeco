#!/bin/bash
#PBS -N part1_extinction
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:mem=2gb
#PBS -j n
#
# Part 1 extinction simulations: PBS array job (one array element = one task).
#
# DO NOT put "#PBS -J" in this file. Set the array range with qsub, e.g.:
#   formal : qsub -J 1-20 -v PART1_MODE=formal R/part1/part1_run_array.sh
#   smoke  : qsub -J 1-2  -v PART1_MODE=smoke  R/part1/part1_run_array.sh
# Submit from the project root (the folder that contains R/ and results/).
#
# The walltime/mem values above are conservative placeholders:
# CHECK them against the course HPC instructions before submitting.
#
# Logs: PBS writes part1_extinction.o<jobid>.<index> into the submit folder.
#
# Local dry run (nothing is executed, no PBS needed):
#   PART1_DRY_RUN=1 PART1_MODE=smoke PBS_ARRAY_INDEX=3 \
#     PBS_O_WORKDIR="$PWD" bash R/part1/part1_run_array.sh

set -u

# ---------------------------------------------------------------
# CLUSTER-SPECIFIC: how R is made available. Do NOT guess this.
# Leave empty if "Rscript" is already on PATH. Otherwise, on the
# HPC login node run:  module avail R   (or: module spider R)
# then put the exact module name printed there here (or pass it
# with: qsub -v PART1_MODE=formal,PART1_R_MODULE=<name> ...).
# Verify with: module load <name> && which Rscript && Rscript --version
# ---------------------------------------------------------------
R_MODULE="${PART1_R_MODULE:-}"

DRY_RUN="${PART1_DRY_RUN:-0}"
MODE="${PART1_MODE:-}"

echo "=== Part 1 array job diagnostics ==="
echo "Date:            $(date)"
echo "Host:            $(hostname)"
echo "User:            $(id -un)"
echo "PBS_JOBID:       ${PBS_JOBID:-<unset>}"
echo "PBS_JOBNAME:     ${PBS_JOBNAME:-<unset>}"
echo "PBS_ARRAY_INDEX: ${PBS_ARRAY_INDEX:-<unset>}"
echo "PBS_O_WORKDIR:   ${PBS_O_WORKDIR:-<unset>}"
echo "PART1_MODE:      ${MODE:-<unset>}"
echo "Dry run:         ${DRY_RUN}"

# --- Validate inputs ---
case "$MODE" in
  formal|smoke|local_test) ;;
  *) echo "ERROR: PART1_MODE must be formal, smoke or local_test (got '${MODE}')." >&2
     echo "       Submit with: qsub -J 1-20 -v PART1_MODE=formal $0" >&2
     exit 2 ;;
esac

IDX="${PBS_ARRAY_INDEX:-}"
case "$IDX" in
  ''|*[!0-9]*) echo "ERROR: PBS_ARRAY_INDEX must be a whole number (got '${IDX}'). Was this submitted with qsub -J?" >&2
               exit 2 ;;
esac
if [ "$IDX" -lt 1 ] || [ "$IDX" -gt 20 ]; then
  echo "ERROR: PBS_ARRAY_INDEX must be 1-20 (got ${IDX})." >&2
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
echo "Working dir:     $(pwd)"

if [ ! -f R/part1/04_extinction_batch.R ] || [ ! -f R/part1/Demographic_fixed.R ]; then
  echo "ERROR: R/part1 scripts not found under $(pwd). Submit from the project root." >&2
  exit 2
fi

# --- Make R available (cluster-specific) ---
if [ -n "$R_MODULE" ]; then
  echo "Loading module:  $R_MODULE"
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
  echo "Rscript:         $(command -v Rscript)"
  Rscript --version 2>&1 | head -n 1
fi

# --- Environment for the R script ---
# The array index is the only source of the task number.
unset TASK_ID
if [ "$MODE" = "formal" ]; then
  unset N_REPS   # formal mode always uses exactly 40 runs per size
fi
export PART1_MODE="$MODE"

echo "Running task $IDX in $MODE mode"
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
