#!/usr/bin/env bash
set -euo pipefail
make -s -j4 out/mirch
objs=()
for f in src/*.cpp; do
    if [[ $f != src/main.cpp ]]; then
        objs+=("out/$(basename "$f" .cpp).o")
    fi
done
"${CXX:-c++}" -Isrc -O3 -std=c++20 bench/feed/run.cpp "${objs[@]}" -o out/feed-run
"${CXX:-c++}" -O3 -std=c++20 bench/feed/oracle.cpp -o out/feed-ref
