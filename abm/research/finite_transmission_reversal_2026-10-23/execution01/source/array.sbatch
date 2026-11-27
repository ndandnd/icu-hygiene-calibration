#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --signal=B:USR1@120
set -u
: "${SLURM_ARRAY_JOB_ID:?}" "${SLURM_ARRAY_TASK_ID:?}"
: "${ROBUST_PYTHON:?}" "${ROBUST_STUDY:?}" "${ROBUST_CONFIG:?}" "${ROBUST_OUTPUT:?}"
: "${ROBUST_TASKS:?}" "${ROBUST_SCONTROL:?}"
if [ "${SLURM_RESTART_COUNT:-0}" -gt 1 ]; then
  printf '%s\n' 'Restart limit reached; completed records retained.' >&2
  exit 75
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$ROBUST_PYTHON" -c 'import sys;sys.path.insert(0,sys.argv[1]);from freeze import verify;verify()' "$ROBUST_STUDY" || exit 2
pid=""; interrupted=0
forward_usr1(){ interrupted=1; if [ -n "$pid" ]; then kill -USR1 "$pid" 2>/dev/null || true; fi; }
forward_term(){ interrupted=1; if [ -n "$pid" ]; then kill -TERM "$pid" 2>/dev/null || true; fi; }
trap forward_usr1 USR1
trap forward_term TERM
"$ROBUST_PYTHON" "$ROBUST_STUDY/worker.py" --config "$ROBUST_CONFIG" --output "$ROBUST_OUTPUT" \
  --task-index "$SLURM_ARRAY_TASK_ID" --task-count "$ROBUST_TASKS" --wall-seconds 6900 &
pid=$!
while true; do
  interrupted=0; wait "$pid"; result=$?
  if [ "$interrupted" -eq 0 ]; then break; fi
done
"$ROBUST_PYTHON" -c 'import sys;sys.path.insert(0,sys.argv[1]);from freeze import verify;verify()' "$ROBUST_STUDY" || exit 2
if [ "$result" -eq 75 ]; then
  if [ "${SLURM_RESTART_COUNT:-0}" -ge 1 ]; then
    printf '%s\n' 'Restart limit reached; completed records retained.' >&2
    exit 75
  fi
  "$ROBUST_SCONTROL" requeue "${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
  exit $?
fi
exit "$result"
