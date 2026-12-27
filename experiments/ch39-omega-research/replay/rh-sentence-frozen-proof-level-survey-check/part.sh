#!/bin/sh
# 按箭头与站点把 813 个文件分成三份，再数概形字样与站点辅助名落在哪一份。先运行 scan.sh、dist.sh。只读，输出确定。
# 用法：sh part.sh > part.txt
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C.UTF-8; export LC_ALL
cd "$H/code"
T="$H/part.tmp"; mkdir -p "$T"
LC_ALL=C sort "$H/files.txt" > "$T/all"
LC_ALL=C sort "$H/f_big.txt" > "$T/big"
LC_ALL=C sort "$H/f_arrow.txt" > "$T/arrow"
LC_ALL=C comm -13 "$T/big" "$T/arrow" > "$T/mid"
LC_ALL=C comm -23 "$T/all" "$T/arrow" > "$T/none"
printf '# 甲：有 ⥤、[Category …] 或站点名；乙：有 ⟶ 或 ≫ 而不在甲；丙：没有任何箭头\n'
printf '甲\t%s\n乙\t%s\n丙\t%s\n' "$(wc -l < "$T/big")" "$(wc -l < "$T/mid")" "$(wc -l < "$T/none")"
printf '甲里没有箭头的\t%s\n' "$(LC_ALL=C comm -23 "$T/big" "$T/arrow" | wc -l)"
cnt() { # 名称 正则
  xargs grep -lE -- "$2" < "$T/all" | LC_ALL=C sort > "$T/hit" || true
  printf '%s\t甲 %s\t乙 %s\t丙 %s\n' "$1" "$(LC_ALL=C comm -12 "$T/hit" "$T/big" | wc -l)" "$(LC_ALL=C comm -12 "$T/hit" "$T/mid" | wc -l)" "$(LC_ALL=C comm -12 "$T/hit" "$T/none" | wc -l)"
}
cnt '概形字样（Scheme、Spec、Over、Under）' '\b(Scheme|Spec|Over|Under)\b'
printf '  乙里没有概形字样的：%s\n' "$(LC_ALL=C comm -23 "$T/mid" "$T/hit" | sed 's/^D5\/S3\/Zeros\/GRH\///' | tr '\n' ' ')"
printf '  丙里有概形字样的：%s\n' "$(LC_ALL=C comm -12 "$T/none" "$T/hit" | sed 's/^D5\/S3\/Zeros\/GRH\///' | tr '\n' ' ')"
cnt '站点辅助名（testIncl、reprBy、freeAb、IsProperOver 等）' '\b(testIncl|mapOnTests|reprBy|uliftCoyoneda|IsProperOver|HasCohomDenseImage|freeAb|relFreeAb|pointMap|HodgeH|TotalH)\b'
printf '  乙里有站点辅助名的：%s\n' "$(LC_ALL=C comm -12 "$T/mid" "$T/hit" | sed 's/^D5\/S3\/Zeros\/GRH\///' | tr '\n' ' ')"
rm -rf "$T"
