#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 022
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 MKL_NUM_THREADS=4 LEAN_NUM_THREADS=2
export TZ=UTC SOURCE_DATE_EPOCH=1700000000 LC_ALL=C PYTHONUTF8=1 UV_OFFLINE=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LEAN_PATH LEAN_SRC_PATH
export PATH="$HOME/.local/bin:$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"

scratch=$(mktemp -d /tmp/wg.verify.XXXXXXXX)
cleanup() {
    python3 -B -c 'import shutil,sys;shutil.rmtree(sys.argv[1])' "$scratch"
}
trap cleanup EXIT

echo '[1/6] Inventory and offline dependencies'
python3 -B audit/guard.py inventory
cp MANIFEST.sha256 "$scratch/original"
uv venv --offline --python 3.12 "$scratch/env"
uv pip install --offline --python "$scratch/env/bin/python" python-flint==0.9.0 numpy==2.6.0
export PATH="$scratch/env/bin:$PATH"
python3 -B -c 'import flint,numpy,sys;sys.exit(0 if flint.__version__=="0.9.0" and numpy.__version__=="2.6.0" and sys.version_info[:2]==(3,12) else 1)'

echo '[2/6] Lean replay across 3 independent kernels (4 checker invocations)'
audit/kernels.sh "$scratch"

echo '[3/6] C++20 -Werror and fatal ASan/UBSan builds'
export ASAN_OPTIONS=halt_on_error=1:abort_on_error=1:quarantine_size_mb=12:detect_leaks=0
export UBSAN_OPTIONS=halt_on_error=1:abort_on_error=1
audit/compile.sh "$scratch"

echo '[4/6] Reproducible Tectonic 0.17.0 typesetting and PDFKit check'
audit/paper.sh "$scratch"

echo '[5/6] Hostile fail-closed tamper suite (standard and -O modes)'
python3 -B audit/tamper.py "$scratch"
python3 -O -B audit/tamper.py "$scratch"

echo '[6/6] Full dual-verifier numerical verification (A, SA, B, SB)'
for name in A SA; do
    echo "Running Verifier $name (full 12 CR + 5 enclosures + L-bend)..."
    dest="$scratch/$name"
    /usr/bin/time -l "$scratch/$name" witness data/claims.tsv >"$dest.log" 2>"$dest.time" || {
        cat "$dest.log" "$dest.time"
        exit 1
    }
    cat "$dest.log"
    awk '/ real |maximum resident set size/ {print}
         /maximum resident set size/ {rss=$1}
         END {if (!(rss>0 && rss<3000000000)) exit 1}' "$dest.time"
    test "$(grep -c '^CR_A ' "$dest.log")" -eq 12
    test "$(grep -c '^ENC_A ' "$dest.log")" -eq 5
    grep -q '^LBEND_A ' "$dest.log"
    grep -q '^PASS_A ' "$dest.log"
done
cmp "$scratch/A.log" "$scratch/SA.log"
echo "A and fatal ASan/UBSan SA outputs are byte-identical!"

echo "Running Verifier B (full 12 CR + 5 enclosures + L-bend in 169-bit flint.arb/acb)..."
/usr/bin/time -l python3 -O -B b/verify_b.py witness data/claims.tsv "$scratch/B" >"$scratch/B.log" 2>"$scratch/B.time" || {
    cat "$scratch/B.log" "$scratch/B.time"
    exit 1
}
cat "$scratch/B.log"
awk '/ real |maximum resident set size/ {print}
     /maximum resident set size/ {rss=$1}
     END {if (!(rss>0 && rss<3000000000)) exit 1}' "$scratch/B.time"
test "$(grep -c '^CR_B ' "$scratch/B.log")" -eq 12
test "$(grep -c '^ENC_B ' "$scratch/B.log")" -eq 5
grep -q '^LBEND_B ' "$scratch/B.log"
grep -q '^PASS_B ' "$scratch/B.log"

echo "Running Verifier SB (fatal ASan/UBSan on all 12 CR matrices)..."
/usr/bin/time -l python3 -O -B b/verify_b.py witness data/claims.tsv "$scratch/SB" cr_only >"$scratch/SB.log" 2>"$scratch/SB.time" || {
    cat "$scratch/SB.log" "$scratch/SB.time"
    exit 1
}
cat "$scratch/SB.log"
awk '/ real |maximum resident set size/ {print}
     /maximum resident set size/ {rss=$1}
     END {if (!(rss>0 && rss<3000000000)) exit 1}' "$scratch/SB.time"
grep '^CR_B ' "$scratch/B.log" >"$scratch/B.cr"
grep '^CR_B ' "$scratch/SB.log" >"$scratch/SB.cr"
cmp "$scratch/B.cr" "$scratch/SB.cr"
echo "B and fatal ASan/UBSan SB CR outputs are byte-identical!"

cmp "$scratch/original" MANIFEST.sha256
python3 -B audit/guard.py inventory
echo 'PASS waveguides-3d-bic-bounds v1.0.0'
