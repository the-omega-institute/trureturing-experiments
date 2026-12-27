#!/bin/sh
# 有箭头的 113 个文件里，归纳与递归写法的逐行清单（去注释副本）。先运行 scan.sh、dist.sh。只读，输出确定。
# 用法：sh induct.sh > induct.txt
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C.UTF-8; export LC_ALL
cd "$H/code"
R='[iI]nduction|strongRec|[rR]ecOn|\brec\b|Rec\b|termination_by|WellFounded|generalizing'
LC_ALL=C sort "$H/f_arrow.txt" | xargs grep -nE -- "$R" | grep -vE ':[0-9]+: *(open|attribute) ' > "$H/i.tmp"
printf '# 正则 %s；%s 个文件 %s 行\n' "$R" "$(cut -d: -f1 "$H/i.tmp" | LC_ALL=C sort -u | wc -l)" "$(wc -l < "$H/i.tmp")"
sed 's/^D5\/S3\/Zeros\/GRH\///' "$H/i.tmp"
rm -f "$H/i.tmp"
