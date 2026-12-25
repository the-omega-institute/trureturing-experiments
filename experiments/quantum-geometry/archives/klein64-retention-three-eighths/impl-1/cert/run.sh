#!/bin/bash
# usage: cert/run.sh TAG REGION CLO CHI B [extra args...]   -> out/TAG_REGION.out ; prints the summary line
cd "$(dirname "$0")/.." || exit 2
tag=$1; R=$2; c0=$3; c1=$4; b=$5; shift 5
./cert/s14cert box $R c=$c0:$c1 b=$b tl=570 "$@" > out/${tag}_${R}.out
rc=$?
echo "$tag $R c=[$c0,$c1] b=$b $* rc=$rc :: $(grep 'tree nodes' out/${tag}_${R}.out)"
