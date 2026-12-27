#!/bin/sh
# the envelope of a leaf in extended precision (64 bit mantissa, no fast-math) : textual copy of the headers with double -> real
cd "$(dirname "$0")" || exit 1
mkdir -p cert2 env cert3
for f in cert2/geo.h cert2/geo2.h env/simplex.h cert3/qcell.h cert3/env3.h cert3/leaf.h; do sed -e 's/\bdouble\b/real/g' -e 's/3.14159265358979323846/3.14159265358979323846L/' "../../$f" > "$f"; done
sed -i '/^\/\/ sampling data of a leaf/,$d' cert3/leaf.h
sed -i 's/#pragma once/#pragma once\ntypedef long double real;/' env/simplex.h
g++ -O2 -o ldcheck ldcheck.cpp
