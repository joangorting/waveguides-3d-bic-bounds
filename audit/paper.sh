#!/bin/bash
set -euo pipefail
export TZ=UTC SOURCE_DATE_EPOCH=1798675200
root=$PWD
tectonic --version | grep -Fx 'Tectonic 0.17.0'
for n in 1 2; do
    dest="$1/paper$n"
    mkdir "$dest"
    cp paper/main.tex "$dest/"
    chmod u+w "$dest/main.tex"
    (
        cd "$dest"
        tectonic -C --keep-logs main.tex >transcript 2>&1 || { cat transcript; exit 1; }
        test -s transcript && test -s main.log
        grep -F '(11 pages,' main.log
        if grep -Ei 'warning:|latex warning|package .*warning|missing char|missing glyph|notdef|overfull|underfull|bad box|^!' main.log transcript; then exit 1; fi
        cmp "$root/paper/main.pdf" main.pdf
        echo "Build $n matches the distributed PDF with clean logs"
    )
done
cmp "$1/paper1/main.pdf" "$1/paper2/main.pdf"
python3 -B audit/guard.py pdf "$1/paper1/main.pdf" "$1/paper1"
shasum -a 256 paper/main.pdf
echo 'PASS two byte-identical PDFs'
