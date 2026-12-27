#!/bin/sh
# 给作者头文件的副本各改错一处，看我的检验（r7、r8、r9、r10、r18）能不能发现。“0”是原样，应当全部通过；其余每个改错应当至少让一项失败。
# 用法（在本目录下，先 sh run_all.sh setup 与 build）：sh mutate.sh 编号...    例：sh mutate.sh 0 1 2 3 4 ； sh mutate.sh 5 6 7 8 9。只在 mut/ 里写文件，结束时删掉。
cd "$(dirname "$0")" || exit 1
FL="-O3 -march=native -mprefer-vector-width=512 -ffast-math"
bad=0; want=" $* "
try() { # 编号 名称 文件 原文 改后
  case "$want" in *" $1 "*) ;; *) return;; esac
  rm -rf mut; mkdir -p mut/auth; cp -r auth/cert3 auth/cert2 auth/env mut/auth/; cp r7_descend.cpp r8_tree.cpp r9_worst.cpp r10_second.cpp r18_leafint.cpp reader.h reader_pairs.h mut/
  grep -qF -- "$4" "mut/auth/cert3/$3" || { echo "改错没有落上：$2"; bad=1; return; }
  awk -v a="$4" -v b="$5" '{ i=index($0,a); if(i>0&&!d){ $0=substr($0,1,i-1) b substr($0,i+length(a)); d=1 } print }' "auth/cert3/$3" > "mut/auth/cert3/$3"
  ( cd mut && for p in r7_descend r8_tree r9_worst r10_second r18_leafint; do g++ $FL -o $p $p.cpp ../mine.o || exit 1; done ) || { echo "编译失败：$2"; bad=1; return; }
  v() { case "$1" in *"as stated"*) echo 通过;; *) echo 失败;; esac; }
  a=$(v "$(timeout 60 ./mut/r7_descend w0long.f64 4000 20 auth/top35s.bin m 2>&1 | tail -1)"); b=$(v "$(timeout 60 ./mut/r8_tree auth/top35s.bin 400 5 40 .02 2>&1 | tail -1)"); c=$(v "$(timeout 60 ./mut/r9_worst auth/top35s.bin 1500 6 40 .05 2 2>&1 | tail -1)"); s=$(v "$(timeout 60 ./mut/r10_second auth/top35s.bin 400 31 40 .05 6 2>&1 | tail -1)"); d=$(v "$(timeout 60 ./mut/r18_leafint w0long.f64 10 3000000 40000 9 50 2>&1 | tail -1)")
  echo "$1 $2：r7 $a，r8 $b，r9 $c，r10 $s，r18 $d"; case "$1:$a$b$c$s$d" in 0:*失败*) bad=1;; 0:*) ;; *失败*) ;; *) bad=1; echo "  没有一项检验发现这个改错";; esac
}
try 0 "原样" leaf.h "sl=sl*(1+1e-8)+1e-8;" "sl=sl*(1+1e-8)+1e-8;"
try 1 "去掉曲率余量 sum M w^2/8" leaf.h "sl=sl*(1+1e-8)+1e-8;" "sl=0;"
try 2 "二阶导的上界 M 减半" leaf.h "double x=M*sq(e.w[ed])/8;" "double x=.5*M*sq(e.w[ed])/8;"
try 3 "高的上界取中心值" env3.h "hi_lin(L.P,Pl,Ph)+hi_lin(L.Q,Ql,Qh)+hi_lin(L.R,Rl,Rh)" ".5*L.P*(Pl+Ph)+.5*L.Q*(Ql+Qh)+.5*L.R*(Rl+Rh)"
try 4 "判空门槛 .5 写成 .505" leaf.h "if(T<.5*q1) return 0;" "if(T<.505*q1) return 0;"
try 5 "收缩公式 .5 写成 .51" leaf.h "Te/(.5-G[k])" "Te/(.51-G[k])"
try 6 "行列式下界取大百分之一" leaf.h "std::sqrt(Dm)*(1-1e-9)" "std::sqrt(Dm)*1.01"
try 7 "质量里 -7.5 写成 -7" leaf.h "+lw-7.5*std::log(sp)" "+lw-7.0*std::log(sp)"
try 8 "N 的积分漏掉因子 2" env3.h "y=16*r2o*h" "y=8*r2o*h"
try 9 "对半分时漏一条窄缝" dfs.h "b.lo[k]=mid;" "b.lo[k]=mid*1.002;"
rm -rf mut
[ $bad = 0 ] && echo "RESULT: as stated" || echo "RESULT: FAILED"
