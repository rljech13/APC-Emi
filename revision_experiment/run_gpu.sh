#!/usr/bin/env bash
set -euo pipefail
APC_SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
APC_PYTHON="${APC_PYTHON:-$HOME/.venvs/apc-emi2-openmm/bin/python}"
APC_CUDA_SITE="${APC_CUDA_SITE:-$HOME/miniconda3/envs/qg_nn_tf/lib/python3.11/site-packages/nvidia}"
export CUDA_VISIBLE_DEVICES="${APC_GPU:-0}"
export OPENMM_CPU_THREADS="${APC_CPU_THREADS:-2}"
export OMP_NUM_THREADS="${APC_CPU_THREADS:-2}"
if [[ -d "$APC_CUDA_SITE" ]]; then
  for APC_LIB in "$APC_CUDA_SITE"/*/lib; do
    [[ -d "$APC_LIB" ]] && export LD_LIBRARY_PATH="$APC_LIB:${LD_LIBRARY_PATH:-}"
  done
  export PATH="$APC_CUDA_SITE/cuda_nvcc/bin:$PATH"
fi
# Prevent concurrent jobs from this project sharing one device. Never kill others.
mkdir -p "$HOME/.cache/apc-emi2"
exec 9>"$HOME/.cache/apc-emi2/gpu-${CUDA_VISIBLE_DEVICES}.lock"
flock -n 9 || { echo "GPU is already reserved by another project process" >&2; exit 2; }
if [[ "${1:-}" == "diagnose-system" ]]; then
  shift
  exec "$APC_PYTHON" "$APC_SCRIPT_DIR/diagnose_system.py" "$@"
fi
if [[ "${1:-}" == "check-code" ]]; then
  cd "$APC_SCRIPT_DIR"
  exec "$APC_PYTHON" -m unittest -v test_workflow
fi
exec "$APC_PYTHON" "$APC_SCRIPT_DIR/md_gpu.py" "$@"
