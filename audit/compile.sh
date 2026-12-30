#!/bin/bash
set -euo pipefail
out=$1
common=(-std=c++20 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off)
clang++ "${common[@]}" -O3 -ftrapv a/main.cpp -o "$out/A"
clang++ "${common[@]}" -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer a/main.cpp -o "$out/SA"
clang++ "${common[@]}" -O3 -ftrapv b/ldl_b.cpp -o "$out/B"
clang++ "${common[@]}" -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer b/ldl_b.cpp -o "$out/SB"
echo "Compiled A, SA, B, SB cleanly with -Werror and fatal ASan/UBSan"
