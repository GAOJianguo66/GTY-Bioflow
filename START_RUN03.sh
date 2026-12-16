#!/usr/bin/env bash
# Compatibility entry point; accepts the same explicit arguments as RUN.sh.
set -euo pipefail
software_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec bash "$software_dir/RUN.sh" "$@"
