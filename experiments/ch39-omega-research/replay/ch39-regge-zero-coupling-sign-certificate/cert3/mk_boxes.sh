#!/bin/sh
# builds the programs into bin/ and the shuffled list of top boxes ; usage: mk_boxes.sh OUT
set -e
cd "$(dirname "$0")"
mkdir -p bin
for p in top cert pairs dumpleaf lwcmp; do g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -o "bin/$p" "$p.cpp"; done
./bin/top .35 "$1.tmp"
python3 - "$1" <<'PY'
import numpy as np, os, sys
a = np.fromfile(sys.argv[1] + '.tmp').reshape(-1, 20)
a[np.random.default_rng(155).permutation(len(a))].tofile(sys.argv[1])
os.remove(sys.argv[1] + '.tmp')
print('boxes', len(a))
PY
sha256sum "$1"
