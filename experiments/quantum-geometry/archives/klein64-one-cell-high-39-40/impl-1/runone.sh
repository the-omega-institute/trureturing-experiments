#!/bin/bash
# runone.sh RECT CA_N CA_D CB_N CB_D MAXSEC OUT [ENV...]
# 常数取自 params17_copy.txt 的 RECT 行；c 段由命令行给出（可以是矩形的子段）。
# 其余环境变量（LSPLIT=i/n, SPLITMODE=k, 变异开关）由调用方 export。
cd "$(dirname "$0")" || exit 2
R=$1; an=$2; ad=$3; bn=$4; bd=$5; MS=$6; OUT=$7
read name a1 a2 b1 b2 kn kd xn xd wn wd ln ld tn td gn gd <<< "$(grep "^$R " params17_copy.txt)"
[ "$name" = "$R" ] || { echo "no rect $R"; exit 2; }
KN=${KN:-$kn}; KD=${KD:-$kd}; TN=${TN:-$tn}; TD=${TD:-$td}; GN=${GN:-$gn}; GD=${GD:-$gd}
CONTRACT=1 PPFINE=1 timeout $((MS+25)) ${BIN:-./src/cert15} $an $ad $bn $bd $KN $KD $TN $TD $GN $GD $xn $xd $wn $wd $ln $ld 60 $MS > "$OUT"
echo "rc=$?" >> "$OUT"
