#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
rb_cxx="${CXX:-g++}"
"$rb_cxx" -O3 -march=native -fno-math-errno -fno-trapping-math -ffp-contract=off \
    -std=c++17 -fopenmp -shared -fPIC kernels.cpp -o bin/kernels.so
"$rb_cxx" -O3 -march=native -std=c++17 -fopenmp features.cpp -o bin/features
"$rb_cxx" -O3 -march=native -std=c++17 -fopenmp marker_seed.cpp -o bin/marker_seed
"${PYTHON:-python3}" build_hmm_backend.py --cc "${CC:-gcc}" --jobs 8
"${PYTHON:-python3}" markers.py --fetch
