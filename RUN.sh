#!/usr/bin/env bash
# Generic launcher: no project paths, sample IDs, or environment prefixes.
set -euo pipefail
software_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
python_bin=${GTY_PYTHON:-python3}
if [[ $# -eq 0 ]]; then
    set -- --help
fi
exec "$python_bin" "$software_dir/gty_pipeline.py" "$@"
