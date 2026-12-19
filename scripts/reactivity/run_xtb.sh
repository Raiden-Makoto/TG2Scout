#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
if [[ ! -x "$project_root/.conda/qm/bin/xtb" ]]; then
  echo "Create .conda/qm with environment.qm.yml first." >&2
  exit 1
fi
if [[ $# -eq 0 ]]; then
  echo "Usage: bash scripts/reactivity/run_xtb.sh <xtb arguments...>" >&2
  exit 1
fi
OMP_NUM_THREADS=4 MKL_NUM_THREADS=1 OMP_STACKSIZE=1G \
  "$project_root/.conda/qm/bin/xtb" "$@" 2>&1 | python3 "$project_root/scripts/common/path_privacy.py"
