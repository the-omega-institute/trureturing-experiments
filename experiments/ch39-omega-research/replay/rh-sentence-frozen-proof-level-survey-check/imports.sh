#!/bin/sh
# 模块一级的 import 闭包（只读，输出确定）。
# 用法：sh imports.sh "模块 模块 …"    模块名省去前缀 D5.S3.Zeros.GRH.
# 输出：总数、从终端文件可达数、没有到达的模块（按名字排序）、到各给定模块的一条最短导入链。
# 另写 reach.txt：可达模块的文件路径，供 closure.sh 用。
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C; export LC_ALL
cd "$H/src"
sed 's/\.lean$//; s/\//./g' "$H/files.txt" | sort > "$H/mods.tmp"
xargs awk '
  FNR==1 { m=FILENAME; sub(/\.lean$/,"",m); gsub(/\//,".",m) }
  /^(public )?import / { x=$0; sub(/^(public )?import +(all +)?/,"",x); sub(/[ \t].*$/,"",x); if (x ~ /^D5\.S3\.Zeros\.GRH(\.|$)/) print m "\t" x }
' < "$H/files.txt" | sort -u > "$H/edges.tmp"
awk -F'\t' -v H="$H" -v R=D5.S3.Zeros.GRH -v W="${1:-}" '
  FILENAME==ARGV[1] { mod[++nm]=$1; ism[$1]=1; next }
  { e[$1]=e[$1] "\t" $2 }
  END {
    d[R]=0; q[1]=R; h=1; t=1
    while (h<=t) { x=q[h++]; k=split(e[x],a,"\t"); for (i=1;i<=k;i++) { y=a[i]; if (y!="" && (y in ism) && !(y in d)) { d[y]=d[x]+1; p[y]=x; q[++t]=y } } }
    printf "# 模块总数 %d；从终端文件沿 import 可达 %d\n", nm, t
    for (i=1;i<=nm;i++) { x=mod[i]; if (x in d) { f=x; gsub(/\./,"/",f); print f ".lean" > (H "/reach.txt") } else print "# 没有到达：" x }
    m=split(W,w," ")
    for (j=1;j<=m;j++) { y=R "." w[j]
      if (!(y in ism)) { print "## " w[j] "：没有这个模块"; continue }
      if (!(y in d)) { print "## " w[j] "：没有到达"; continue }
      s=w[j]; printf "## %s：%d 步\n", w[j], d[y]
      while (y in p) { y=p[y]; z=y; sub(/^D5\.S3\.Zeros\./,"",z); sub(/^GRH\./,"",z); s=s " ← " z }
      print "   " s }
  }' "$H/mods.tmp" "$H/edges.tmp"
rm -f "$H/edges.tmp" "$H/mods.tmp"
