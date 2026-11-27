#!/bin/bash
# Resources are fixed by the reviewed launcher for probe, selection and analysis.
set -eu
: "${ROBUST_PYTHON:?}" "${ROBUST_STUDY:?}" "${ROBUST_ROOT:?}" "${ROBUST_STAGE:?}"
if [ "${SLURM_RESTART_COUNT:-0}" -ne 0 ]; then
  printf '%s\n' 'Auxiliary jobs have no automatic retry.' >&2
  exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec "$ROBUST_PYTHON" "$ROBUST_STUDY/launch.py" --stage "$ROBUST_STAGE" --root "$ROBUST_ROOT"
