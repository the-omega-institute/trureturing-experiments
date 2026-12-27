#!/bin/sh
# Builds the shared library used by verify_tree.py.  No -ffast-math.
cd "$(dirname "$0")" || exit 1
g++ -O3 -march=native -mprefer-vector-width=512 -fopenmp -shared -fPIC -o verify.so verify.cpp || exit 1
