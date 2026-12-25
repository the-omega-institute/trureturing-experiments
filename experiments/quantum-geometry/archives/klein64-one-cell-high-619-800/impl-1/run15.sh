#!/bin/bash
# 跑一段 cert15：run15.sh ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d g_n g_d [LSPLIT]
# x_lo = floor(256 x_+(c_a))/256 - XLOFF/256（默认 XLOFF=4）；LamW = 不小于 1/U_c(c_a) 的 n/4096（精确核对 omega >= 0）；
# W = ceil(64 * 4 (LamW - 1 - 3 x_lo))/64（l 的盒上界 W/4；sidecheck15 核对 W >= 4(LamW-1-3x_lo)）。
cd "$(dirname "$0")" || exit 2
export PYTHONDONTWRITEBYTECODE=1
read XL LWN WN <<< $(python3 -c "
import eng, win, math, os
from fractions import Fraction as Fr
ca=Fr($1,$2)
xl=math.floor(256*eng.xplus(float(ca)))-int(os.environ.get('XLOFF','4'))
LW=win.LamW_dyadic(ca, 4096)
W=math.ceil(64*4*(LW-1-3*Fr(xl,256)))
print(xl, LW.numerator*4096//LW.denominator, W)")
tag=$(printf "%s_%s" $(python3 -c "print(f'{$1/$2:.5f}'.replace('0.','')[:5])") $(python3 -c "print(f'{$3/$4:.5f}'.replace('0.','')[:5])"))
tag="${tag}_k$5o$6_T$7o$8"
if [ -n "${11}" ]; then export LSPLIT=${11}; tag="${tag}_L$(echo ${11} | tr / o)"; fi
[ -n "$NOWIN$NOGAP$NOPP" ] && tag="${tag}_MUT${NOWIN:+W}${NOGAP:+G}${NOPP:+P}"
CONTRACT=${CONTRACT:-1} PPFINE=${PPFINE:-1} timeout 595 ./cert15 $1 $2 $3 $4 $5 $6 $7 $8 $9 ${10} $XL 256 $WN 64 $LWN 4096 60 ${MAXSEC:-575} > cert15_$tag.out
tail -n 2 cert15_$tag.out | sed "s/^/[$tag] /"
if grep -q -- "-> TIMEOUT\|-> FAIL" cert15_$tag.out; then mv cert15_$tag.out cert15_${tag}_$(grep -o -- "-> [A-Z]*" cert15_$tag.out | tail -1 | cut -c4-).out; fi
