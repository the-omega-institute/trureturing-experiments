#!/bin/sh
# 词面引用链。节点是 code/ 里的声明；边 X → Y 指 X 的正文里出现 Y 的末段名字。
# 只用“末段名字在本目录里唯一、纯 ASCII、至少 6 个字符”的声明作 Y，免得同名混淆；
# 看不见类型类推断、simp/aesop/grind 自动用到的引理、匿名构造子，所以链找不到不说明没有依赖。
# 用法：sh chain.sh "末段名字 …"      从终端文件的五条定理出发，给出到各名字的一条最短链，附每条边的文件与行号。
set -eu
H=$(cd "$(dirname "$0")" && pwd)
LC_ALL=C; export LC_ALL
cd "$H/code"
xargs awk '
  function flush() { cur="" }
  FNR==1 { cur="" }
  {
    s=$0
    t=s; gsub(/[^A-Za-z0-9_.@\[\]'"'"' ]/," ",t)
    u=s
    # 去掉行首的属性与修饰词
    while (match(u,/^[[:space:]]*(@\[[^]]*\]|noncomputable|private|protected|scoped|local|public|unsafe)[[:space:]]+/)) u=substr(u,RLENGTH+1)
    isd=0
    if (match(u,/^(lemma|theorem|def|abbrev|structure|class|inductive|instance)([[:space:]]|$)/)) {
      kw=u; sub(/[[:space:]].*$/,"",kw)
      v=substr(u,length(kw)+1); sub(/^[[:space:]]+/,"",v)
      if (kw=="class" && v ~ /^(inductive|abbrev|structure)[[:space:]]/) { sub(/^[a-z]+[[:space:]]+/,"",v) }
      nm=v; sub(/[[:space:]({\[:].*$/,"",nm); sub(/\.\{.*$/,"",nm)
      ascii = (nm ~ /^[A-Za-z0-9_.'"'"']+$/)
      last=nm; sub(/^.*\./,"",last)
      if (!ascii || nm=="") { last=""; nm="_anon" }
      cur=FILENAME ":" FNR ":" nm
      print "D\t" cur "\t" last "\t" kw
      isd=1
    } else if (u ~ /^(variable|open|end|namespace|section|attribute|universe|set_option|omit|include|deriving|local|suppress_compilation)([[:space:]]|$)/ && s !~ /^[[:space:]]/) { cur=(u ~ /^(omit|include|set_option)/) ? cur : "" }
    if (cur!="") {
      n=split(t,a,/[^A-Za-z0-9_'"'"']+/)
      for (i=1;i<=n;i++) if (length(a[i])>=3) print "U\t" cur "\t" a[i] "\t" FNR
    }
  }' < "$H/files.txt" > "$H/graph.tmp"
awk -F'\t' -v W="$1" '
  $1=="D" { nd++; last[$2]=$3; if ($3!="") { cnt[$3]++; who[$3]=$2 } ; next }
  { print > "/dev/stderr" }' "$H/graph.tmp" 2>/dev/null || true
awk -F'\t' -v W="$1" '
  NR==FNR { if ($1=="D") { nd++; if ($3!="") { cnt[$3]++; who[$3]=$2 } } ; next }
  $1=="U" { y=$3; if (length(y)>=6 && cnt[y]==1 && who[y]!=$2) { k=$2 SUBSEP who[y]; if (!(k in seen)) { seen[k]=$4; e[$2]=e[$2] "\t" who[y]; ne++ } }
            else if (y=="grh" && cnt[y]==1 && who[y]!=$2) { k=$2 SUBSEP who[y]; if (!(k in seen)) { seen[k]=$4; e[$2]=e[$2] "\t" who[y] } } }
  END {
    for (x in cnt) if (cnt[x]==1) uq++
    h=1; t=0
    for (x in e) if (x ~ /^D5\/S3\/Zeros\/GRH\.lean:/) { d[x]=0; q[++t]=x }
    # 次序固定：按名字排序起点
    for (i=2;i<=t;i++) for (j=i;j>1 && q[j]<q[j-1];j--) { z=q[j]; q[j]=q[j-1]; q[j-1]=z }
    while (h<=t) { x=q[h++]; k=split(e[x],a,"\t"); for (i=1;i<=k;i++) { y=a[i]; if (y!="" && !(y in d)) { d[y]=d[x]+1; p[y]=x; q[++t]=y } } }
    printf "# 声明 %d 条；末段名字唯一的 %d 个；词面边 %d 条；从终端文件可达 %d 条\n", nd, uq, ne, t
    m=split(W,w," ")
    for (j=1;j<=m;j++) { n=w[j]
      if (cnt[n]!=1) { printf "## %s：末段名字出现在 %d 条声明里，不作边\n", n, cnt[n]; continue }
      y=who[n]; if (!(y in d)) { printf "## %s：没有找到词面链\n", n; continue }
      printf "## %s：%d 步\n", n, d[y]
      while (y in p) { x=p[y]; fx=x; sub(/:[0-9]+:.*$/,"",fx); sub(/^D5\/S3\/Zeros\/GRH\//,"",fx); nx=x; sub(/^.*:/,"",nx); ny=y; sub(/^.*:/,"",ny); printf "   %s  ←  用在 %s:%s（%s）\n", ny, fx, seen[x SUBSEP y], nx; y=x }
    }
  }' "$H/graph.tmp" "$H/graph.tmp"
rm -f "$H/graph.tmp"
