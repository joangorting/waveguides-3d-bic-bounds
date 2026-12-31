#!/bin/bash
set -euo pipefail
root=$PWD
cp -R lean "$1/lean"
chmod -R u+w "$1/lean"
cd "$1/lean"
python3 -B "$root/audit/guard.py" pins .
lake --wfail build
lake env leanchecker --fresh Waveguides
names=$(awk "/^theorem / {print \"Waveguides.\" \$2}" Waveguides.lean)
lake env leanexport Waveguides -- $names >core.ndjson
python3 -B "$root/audit/guard.py" export core.ndjson
nanoda_bin nanoda.json
con-ron --verified --jobs=2 core.ndjson
python3 -B "$root/audit/guard.py" pins .
echo "PASS 3-kernel (4-invocation) Lean verification (lean, leanchecker, nanoda_bin, con-ron)"
