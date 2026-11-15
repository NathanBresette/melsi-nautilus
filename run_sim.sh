#!/bin/bash
# Run one MeLSI simulation by index.
#
#   ./run_sim.sh table1 [index]
#   ./run_sim.sh table2 [index]
#
# On Hellbender the index came from SLURM_ARRAY_TASK_ID (1-based).
# In a Kubernetes Indexed Job it comes from JOB_COMPLETION_INDEX, which
# starts at 0, so 1 is added here. The R scripts seed with 42 + index,
# so the same index gives the same simulation on either system.
set -euo pipefail

TABLE="${1:?usage: run_sim.sh table1|table2 [index]}"
REPO_DIR="$(cd "$(dirname "$0")" && pwd)"

case "$TABLE" in
  table1) SCRIPT="table1_type1_error.R";    TOTAL=600 ;;  # 2 dataset types x 3 sample sizes x 100 sims
  table2) SCRIPT="table2_power_analysis.R"; TOTAL=450 ;;  # 3 effect sizes x 3 sample sizes x 50 sims
  *) echo "unknown table: $TABLE" >&2; exit 1 ;;
esac

if [ -n "${2:-}" ]; then
  INDEX="$2"
elif [ -n "${JOB_COMPLETION_INDEX:-}" ]; then
  INDEX=$((JOB_COMPLETION_INDEX + 1))
elif [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  INDEX="$SLURM_ARRAY_TASK_ID"
else
  echo "no index given and no JOB_COMPLETION_INDEX or SLURM_ARRAY_TASK_ID set" >&2
  exit 1
fi

# The R scripts write <table>_sim_<index>.csv into the working directory,
# so run from the results folder (the PVC on Nautilus).
OUT_DIR="${OUT_DIR:-$REPO_DIR/results/$TABLE}"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

echo "table=$TABLE index=$INDEX of $TOTAL out=$OUT_DIR"
Rscript "$REPO_DIR/simulations/$SCRIPT" "$INDEX" "$TOTAL"
