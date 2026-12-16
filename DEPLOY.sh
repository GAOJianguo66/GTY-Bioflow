#!/usr/bin/env bash
set -euo pipefail
software_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec "${GTY_DEPLOY_PYTHON:-python3}" "$software_dir/deploy.py" "$@"
