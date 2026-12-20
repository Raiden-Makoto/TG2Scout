#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
if [[ ! -x "$project_root/.conda/md/bin/python" ]]; then
  echo "Create .conda/md with environment.md.yml first." >&2
  exit 1
fi
if [[ $# -eq 0 ]]; then
  echo "Usage: bash scripts/md/run_md.sh <command> [arguments...]" >&2
  exit 1
fi
PATH="$project_root/.conda/md/bin:$PATH" \
  AMBERHOME="$project_root/.conda/md" \
  "$@" 2>&1 | python3 "$project_root/scripts/common/path_privacy.py"
