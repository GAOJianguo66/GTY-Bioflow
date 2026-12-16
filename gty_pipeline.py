#!/usr/bin/env python3
import sys
# Keep installation read-only: no __pycache__ in the software directory.
sys.dont_write_bytecode = True
if sys.version_info < (3,10):
    raise SystemExit('GTY Bioflow requires Python >= 3.10')
try:
    import yaml
except ImportError:
    raise SystemExit('Launcher requires PyYAML 6.x. Use an existing Python environment with PyYAML; see README.md.')
from gty.cli import entry
if __name__ == '__main__':
    sys.exit(entry())
