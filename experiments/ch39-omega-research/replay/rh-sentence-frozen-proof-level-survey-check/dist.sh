#!/bin/sh
# 三张文件清单与按目录的分布（去注释副本；正则取自 scan.tsv）。先运行 scan.sh。
# 用法：sh dist.sh > dist.tsv     另写 f_big.txt、f_arrow.txt、f_cat.txt
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C.UTF-8; export LC_ALL
cd "$H/code"
re() { awk -F'\t' -v i="$1" '$1==i { print $5 }' "$H/scan.tsv"; }
lst() { o=$1; shift; : > "$H/l.tmp"; for i in "$@"; do r=$(re "$i"); xargs grep -lE -- "$r" < "$H/files.txt" >> "$H/l.tmp" || true; done; LC_ALL=C sort -u "$H/l.tmp" > "$H/$o"; rm -f "$H/l.tmp"; }
lst f_big.txt D03 D04 D25
lst f_arrow.txt D04 D05 D06
lst f_cat.txt D01
dir() { sed 's/^D5\/S3\/Zeros\/GRH\///' "$1" | awk -F/ '{ d = (NF>=3) ? $1 "/" $2 : (NF==2 ? $1 : "（顶层）"); c[d]++ } END { for (x in c) print x "\t" c[x] }' | LC_ALL=C sort; }
printf '# 大范畴写法（[Category …]、⥤、本库测试范畴） %s 个文件；箭头（⥤、⟶、≫） %s 个；CategoryTheory 一词 %s 个\n' "$(wc -l < "$H/f_big.txt")" "$(wc -l < "$H/f_arrow.txt")" "$(wc -l < "$H/f_cat.txt")"
printf '# 有 CategoryTheory 而没有箭头：%s\n' "$(LC_ALL=C comm -13 "$H/f_arrow.txt" "$H/f_cat.txt" | sed 's/^D5\/S3\/Zeros\/GRH\///' | tr '\n' ' ')"
printf '目录\t文件\t大范畴\t箭头\tCategoryTheory\n'
dir "$H/files.txt" > "$H/a.tmp"; dir "$H/f_big.txt" > "$H/b.tmp"; dir "$H/f_arrow.txt" > "$H/c.tmp"; dir "$H/f_cat.txt" > "$H/d.tmp"
awk -F'\t' 'FILENAME==ARGV[1]{a[$1]=$2;k[++n]=$1;next} FILENAME==ARGV[2]{b[$1]=$2;next} FILENAME==ARGV[3]{c[$1]=$2;next} {d[$1]=$2} END {for(i=1;i<=n;i++) printf "%s\t%d\t%d\t%d\t%d\n",k[i],a[k[i]],b[k[i]],c[k[i]],d[k[i]]}' "$H/a.tmp" "$H/b.tmp" "$H/c.tmp" "$H/d.tmp"
rm -f "$H/a.tmp" "$H/b.tmp" "$H/c.tmp" "$H/d.tmp"
