#!/bin/sh
# 把 scan.tsv 里每一类的计数只在“终端文件沿 import 可达的模块”上再算一遍（去注释副本）。
# 用法：sh closure.sh > closure.tsv     先运行 scan.sh 与 imports.sh
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C.UTF-8; export LC_ALL
cd "$H/code"
printf '编号\t名称\t全部 813 文件/行/次\t导入闭包 %s 文件/行/次\n' "$(wc -l < "$H/reach.txt")"
awk -F'\t' '$1 ~ /^[A-IK][0-9][0-9]$/ { print $1 "\t" $2 "\t" $4 "\t" $5 }' "$H/scan.tsv" | while IFS="$(printf '\t')" read -r i n k r; do
  a=$( (xargs grep -lE -- "$r" < "$H/reach.txt" || true) | wc -l )
  b=$( (xargs grep -hE -- "$r" < "$H/reach.txt" || true) | wc -l )
  c=$( (xargs grep -ohE -- "$r" < "$H/reach.txt" || true) | wc -l )
  printf '%s\t%s\t%s\t%d/%d/%d\n' "$i" "$n" "$k" "$a" "$b" "$c"
done
