#!/usr/bin/env bash
set -euo pipefail
TASK_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$TASK_DIR/bin"
g++ -O3 -std=c++17 -fopenmp "$TASK_DIR/k4_features.cpp" -o "$TASK_DIR/bin/k4_features"
g++ -O3 -std=c++17 -fopenmp -shared -fPIC "$TASK_DIR/soft_propagation.cpp" -o "$TASK_DIR/bin/soft_propagation.so"
