#!/bin/sh
# 把作者的头文件逐字抄一份：double 换成 long double，并去掉全部外向余量。只写 r24/ld/。用法：在本目录下 sh r24/build.sh
cd "$(dirname "$0")" || exit 1
rm -rf ld; mkdir -p ld/cert2 ld/env ld/cert3
for f in cert2/geo.h cert2/geo2.h env/simplex.h cert3/qcell.h cert3/env3.h cert3/leaf.h; do sed -e 's/\bdouble\b/real/g' -e 's/3.14159265358979323846/3.14159265358979323846L/' "../auth/$f" > "ld/$f"; done
sed -i '/^\/\/ sampling data of a leaf/,$d' ld/cert3/leaf.h
sed -i 's/#pragma once/#pragma once\ntypedef long double real;/' ld/env/simplex.h
cut1() { n=$(grep -cF -- "$1" ld/cert3/leaf.h); [ "$n" -ge 1 ] || { echo "没有找到余量：$1"; exit 1; }; awk -v a="$1" -v b="$2" '{ while((i=index($0,a))>0) $0=substr($0,1,i-1) b substr($0,i+length(a)); print }' ld/cert3/leaf.h > ld/tmp && mv ld/tmp ld/cert3/leaf.h; }
cut1 'T+=1e-9*sm;' ''
cut1 '/G[k]-1e-12)' '/G[k])'
cut1 '/(-G[k])+1e-12)' '/(-G[k]))'
cut1 '/(.5-G[k])+1e-12)' '/(.5-G[k]))'
cut1 'std::log(NB)+1e-9;' 'std::log(NB);'
cut1 'sl=sl*(1+1e-8)+1e-8;' ''
cut1 'std::sqrt(Dm)*(1-1e-9)' 'std::sqrt(Dm)'
cut1 '/std::sqrt(L2)*(1+1e-9)' '/std::sqrt(L2)'
