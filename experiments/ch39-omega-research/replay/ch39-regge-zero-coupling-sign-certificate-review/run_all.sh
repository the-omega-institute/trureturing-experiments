#!/bin/sh
# 重跑全部核对，输出写到 out/。用法（在本目录下）：sh run_all.sh setup ； sh run_all.sh build ； 检验点文件 *.f64 不在时再 sh run_all.sh points ； 然后 sh run_all.sh 1 … sh run_all.sh 12，每一段都在十分钟以内。
# P 是作者的程序目录，只读。C 是作者的数据目录：base_points.f64、logw0.f64、xbar.f64、leaves.f64、simp.i32、val.i32 不在仓库里，先按说明“归档与复算”一节生成，再放进 C。
# setup 把作者的源码抄到 auth/，用 mk_boxes.sh 编译并重建盒表 auth/top35s.bin。auth/ 里另外的重跑产物不在下面各段里重做（合计约二十分钟，r30 拿它们同作者的数据比对）。做法：在 auth/ 下运行
#   mkdir -p run; ./cert3/bin/cert 1.5 24 450 .25 20261227 top35s.bin 起 止 580 run/acc     起止依次为 0 14000、895504 905501、931541 941581、1085007 2000000
#   XOUT=xbar_re.f64 ./cert3/bin/pairs 1.5 24 16 20261228 5e-11 5e-11 $C/base_points.f64 > pairs_re.txt
cd "$(dirname "$0")" || exit 1
P=${P:-../ch39-regge-zero-coupling-sign-certificate}
C=${C:-$P/check}; T=auth/top35s.bin; mkdir -p out
G="g++ -O2 -march=native"; GF="g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math"
r() { n=$1; shift; echo "$n: $(date -u +%H:%M:%S)"; "$@" > "out/$n.txt" 2>&1; echo "   退出码 $?，$(tail -1 "out/$n.txt")"; }
case "$1" in
setup) mkdir -p auth && cp -r "$P/ais" "$P/cert2" "$P/cert3" "$P/env" auth/ && sh auth/cert3/mk_boxes.sh ../top35s.bin;;
build) $G -ffp-contract=off -c -o mine.o mine.cpp || exit 1
  $G -o s1 s1_points.cpp && $G -o s2 s2_extreme.cpp && g++ -O2 -o r3 r3_identity.cpp && $G -o r4 r4_base.cpp && $G -o r5 r5_pairs.cpp && $G -o r12 r12_B0.cpp && $G -o r13 r13_dist.cpp && $G -o r14 r14_station.cpp && g++ -O3 -march=native -o r15 r15_ais.cpp && $G -o r17 r17_block.cpp && $G -o r23 r23_logI.cpp || exit 1
  for p in r7:r7_descend r8:r8_tree r9:r9_worst r10:r10_second r18:r18_leafint r21:r21_top; do $GF -o "${p%%:*}" "${p#*:}.cpp" mine.o || exit 1; done
  sh r24/build.sh && $GF -o r24_dump r24_dump.cpp && g++ -O2 -o r24_ld r24_ld.cpp && $G -o r27 r27_leaves.cpp mine.o && $GF -o r28 r28_guard.cpp && $G -o r29 r29_direct.cpp || exit 1; echo built;;
# points 的最后一步会印 RESULT: FAILED，这是预期的：它说明 w0pts.f64 没有收敛，要的只是各走 6000 步之后的 w0long.f64
points) ./s1 0 2000 1500 100 20 11 w0pts.f64; ./s1 1 2000 1500 100 20 12 conepts.f64; ./s2 60000 4000 60 13 extpts.f64; ./r14 w0pts.f64 0 11000 6000 3 w0long.f64;;
1) r r01 python3 r1_lattice.py; r r02 python3 r2_simplex.py; r r03 ./r3; r r04 ./r4 "$C/base_points.f64" "$C/logw0.f64"; r r05 ./r5 "$C/base_points.f64" "$C/xbar.f64" 4; r r06 python3 r6_numbers.py "$C"; r r16 python3 r16_robust.py "$C"; r r20 python3 r20_optional.py; r r22 python3 r22_side.py;;
2) r r13 ./r13 w0long.f64 "$C/base_points.f64" 200; r r17 ./r17 w0long.f64 500 91 blockpts.f64; r r07_w0pts ./r7 w0pts.f64 200000 5 $T w0pts; r r07_cone ./r7 conepts.f64 200000 5 $T conepts; r r07_ext ./r7 extpts.f64 200000 5 $T extpts; r r07_bnd1 ./r7 conepts.f64 100000 5 $T conepts-boundary boundary; r r07_bnd2 ./r7 w0pts.f64 100000 5 $T w0pts-boundary boundary; r r07_long ./r7 w0long.f64 200000 10 $T w0long; r r07_block ./r7 blockpts.f64 200000 10 $T blockpts;;
3) r r08 timeout 590 ./r8 $T 30000 2026 520 .01;;
4) r r09 timeout 590 ./r9 $T 40000 99 540 .01 4;;
5) r r10 ./r10 $T 6000 31 200 .01 12; r r11 python3 r11_lemma.py; r r21 ./r21 $T 400000 718 180 .0015;;
6) r r12 ./r12 w0pts.f64 20000 60 3 12 72 1.5 9.45333 0.00256; r r19 python3 r19_window.py; r r26 python3 r26_winopt.py;;
7) r r15_table ./r15 0 0 100 1 10 "$C/simp.i32" "$C/val.i32"; r r15_l0 timeout 590 ./r15 0 8 25000 20270103 560;;
8) r r15_l15 timeout 590 ./r15 1.5 4 6000 77 420;;
9) r r18 ./r18 w0long.f64 60 6000000 60000 55 300; r r23_l15 ./r23 w0pts.f64 20000 60 3 4 5 1.5 12.4545 .1; r r23_l01 ./r23 w0pts.f64 20000 60 3 4 6 .1 0 0;;
10) r r14 ./r14 "$C/base_points.f64" 1 40000 600 3; r r14_all timeout 480 ./r14 "$C/base_points.f64" 1 153006 600 11;;
11) r r24_dump ./r24_dump $T 20000 41 .01 .02 r24/s; r r24_ld ./r24_ld r24/s; r r25 python3 r25_boxes.py $T w0long.f64 conepts.f64; r r27 ./r27 "$C/leaves.f64" 27 12; r r28 ./r28 $T 20000 28; r r30 python3 r30_repro.py "$C" "$P/cert3/run_ids.txt";;
12) r r29_l15 ./r29 30000 120 5 7 29 1.5 12.4545 .15; r r29_l01 ./r29 10000 100 4 4 30 .1 18.689 .15;;
*) echo "见文件开头的用法"; exit 2;;
esac
