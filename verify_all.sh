#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 022

QUICK=0
if [ "${1:-}" = "--quick" ]; then
    QUICK=1
elif [ "$#" -gt 0 ]; then
    echo "Usage: $0 [--quick]" >&2
    exit 2
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-$OMP_NUM_THREADS}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-$OMP_NUM_THREADS}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-$OMP_NUM_THREADS}"
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-2}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-2}"
export TZ=UTC SOURCE_DATE_EPOCH=1798675200 LC_ALL=C PYTHONUTF8=1 UV_OFFLINE=1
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

echo '[4/6] Reproducible Tectonic 0.17.0 typesetting and PDF text/page check'
audit/paper.sh "$scratch"

if [ "$QUICK" -eq 1 ]; then
    echo '[5/6] Quick hostile fail-closed tamper suite (standard and -O modes)'
    python3 -B audit/tamper.py "$scratch" --quick
    python3 -O -B audit/tamper.py "$scratch" --quick

    echo '[6/6] Quick dual-verifier verification (all 7 exclusions + 12 CR on A, SA, B, SB)'
    for name in A SA; do
        "$scratch/$name" witness data/claims.tsv excl_only >"$scratch/${name}_excl.log"
        cat "$scratch/${name}_excl.log"
        test "$(grep -c '^EXCL_A ' "$scratch/${name}_excl.log")" -eq 7
        "$scratch/$name" witness data/claims.tsv cr_only >"$scratch/${name}_cr.log"
        test "$(grep -c '^CR_A ' "$scratch/${name}_cr.log")" -eq 12
    done
    cmp "$scratch/A_excl.log" "$scratch/SA_excl.log"
    cmp "$scratch/A_cr.log" "$scratch/SA_cr.log"
    python3 -O -B b/verify_b.py witness data/claims.tsv "$scratch/B" excl_only >"$scratch/B_excl.log"
    cat "$scratch/B_excl.log"
    test "$(grep -c '^EXCL_B ' "$scratch/B_excl.log")" -eq 7
    python3 -O -B b/verify_b.py witness data/claims.tsv "$scratch/B" cr_only >"$scratch/B_cr.log"
    python3 -O -B b/verify_b.py witness data/claims.tsv "$scratch/SB" cr_only >"$scratch/SB_cr.log"
    test "$(grep -c '^CR_B ' "$scratch/B_cr.log")" -eq 12
    cmp "$scratch/B_cr.log" "$scratch/SB_cr.log"
    cmp "$scratch/original" MANIFEST.sha256
    python3 -B audit/guard.py inventory
    echo 'PASS waveguides-3d-bic-bounds v2.0.0 (--quick)'
    exit 0
fi

echo '[5/6] Hostile fail-closed tamper suite (standard and -O modes)'
python3 -B audit/tamper.py "$scratch"
python3 -O -B audit/tamper.py "$scratch"

echo '[6/6] Full dual-verifier numerical verification (A, SA, B, SB)'
for name in A SA; do
    echo "Running Verifier $name (full 12 CR + 5 enclosures + L-bend + 7 exclusions)..."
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
    test "$(grep -c '^EXCL_A ' "$dest.log")" -eq 7
    grep -q '^LBEND_A ' "$dest.log"
    grep -q '^PASS_A ' "$dest.log"
done
cmp "$scratch/A.log" "$scratch/SA.log"
echo "A and fatal ASan/UBSan SA outputs are byte-identical!"

echo "Running Verifier B (full 12 CR + 5 enclosures + L-bend + 7 exclusions in 169-bit flint.arb/acb)..."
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
test "$(grep -c '^EXCL_B ' "$scratch/B.log")" -eq 7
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
echo 'PASS waveguides-3d-bic-bounds v2.0.0'
