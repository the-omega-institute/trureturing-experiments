#!/bin/sh
# 从 scan.tsv 的某一类里等距抽样，供人工看误报。先运行 scan.sh。
# 用法：sh sample.sh 编号 抽多少行      例：sh sample.sh E04 20
# 按文件名、行号排好序，取第 1、1+k、1+2k……行（k = 总行数 / 抽样数，向下取整，至少 1）。输出是确定的。
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C.UTF-8; export LC_ALL
R=$(awk -F'\t' -v i="$1" '$1==i { print $5 }' "$H/scan.tsv")
[ -n "$R" ] || { echo "没有编号 $1" >&2; exit 1; }
cd "$H/code"
xargs grep -nE -- "$R" < "$H/files.txt" > "$H/sample.tmp" || true
N=$(wc -l < "$H/sample.tmp")
awk -v n="$N" -v m="$2" 'BEGIN { k=int(n/m); if (k<1) k=1 } (NR-1)%k==0 && c<m { c++; sub(/^D5\/S3\/Zeros\/GRH\//,""); print } END { printf "# 共 %d 行，每 %d 行取 1 行，抽 %d 行\n", n, k, c }' "$H/sample.tmp"
rm -f "$H/sample.tmp"
