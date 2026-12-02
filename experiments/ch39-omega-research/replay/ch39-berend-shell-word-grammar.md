# 十九点壳的坐标子群字语法与规范流

固定原十九态两臂 $C_3$ 哈密顿量和均衡有限复本热学。对四类坐标子群、两种投影、连续偶长度 $2,4,\ldots,2m$ 及可选空字，只有 **$m=1$、含空字、每字母独立取 $C_3$ 不变** 给出通过原规范流的 $T=29/21$。加入一次完整的一字层或交换奇偶源汇也没有新通过项。子群投影作用在通道字上。每份接受端仍保留原十九态热迹与重数 $(7,6,6)$。[原有限复本恒等式][word] · [复算][replay]

## 有限整数证书

非负整数平方范数为 867 的十九点壳记为 $S$，$V=\mathbb R^S$。固定点数为 $f_1=19$、$f_{(12)}=3$、$f_{(123)}=1$。轨道数为 $b=|S/G|$。 对长度 $2j$，逐字母空间 $(V^G)^{\otimes 2j}$ 的维数及反转迹分别是 $D_j=b^{2j}$、$H_j=b^j$。对角空间 $(V^{\otimes 2j})^G$ 的两数是
$$
D_j=\frac{1}{|G|}\sum_{g\in G}f_g^{2j}, \qquad H_j=\frac{1}{|G|}\sum_{g\in G} f_{g^2}^{j}.
$$
群平均与反转相交换。在反转和 $g$ 的复合下，每对镜像位置的首字母决定其搭档，且该首字母须为 $g^2$ 所固定。于是迹公式按 $j$ 对位置相乘。空字向总维数 $D$ 和总迹 $H$ 各加一。偶汇数 $r=(D+H)/2$，奇源数 $s=(D-H)/2$。每源预算为 $\lambda$，均衡列荷载为 $s/r$，微观温度为 $\lambda^2$，每源归一给 $T=r/s$。[原壳枚举][shell] · [热学恒等式][word]

| $G$ | $b$ | 逐字母二字层加空字 $r/s$ | 对角二字层加空字 $r/s$ |
| --- | ---: | ---: | ---: |
| $\{1\}$ | 19 | 191/171 | 191/171 |
| $C_2$ | 11 | 67/55 | 103/83 |
| $C_3$ | 7 | 29/21 | 65/57 |
| $S_3$ | 5 | 16/10 | 40/26 |

去空字让分子减一。任一投影的一字层均向偶维数加 $b$，奇维数保持原值。

对角 $C_3$ 的二字整数基为坐标作用的轨道和。除一个固定点对及 12 个固定点与循环的有序轨道和，还有 108 个
$$
E_{ab,k}=\sum_{i=0}^2 e_{p_{a,i}}\otimes e_{p_{b,i+k}},\qquad
a,b\in\{1,\ldots,6\},\quad k\in\mathbb Z/3 .
$$
其中 $p_{a,i}$ 为六条三点轨道。反转把 $E_{ab,k}$ 送到 $E_{ba,-k}$。支撑互不相交的 121 个轨道和构成整数不变格的基，其中七个为反转固定。逐字母空间在每个三维偏移块保留 $\sum_k E_{ab,k}$。额外二维空间由系数和为零给出。对 $a<b$，令 $v_k=E_{ab,k}-E_{ab,0}$（$k=1,2$），则 $v_k+Rv_k$ 和 $v_k-Rv_k$ 分别给两个偶、奇方向。对 $a=b$，偶方向为 $2E_{aa,0}-E_{aa,1}-E_{aa,2}$，奇方向为 $E_{aa,1}-E_{aa,2}$。因此额外偶、奇秩各为 $2\binom{6}{2}+6=36$。复化后，额外空间来自两个 36 维块 $V_\chi\otimes V_{\bar\chi}$ 和 $V_{\bar\chi}\otimes V_\chi$。反转互换两块，和、差各给 36 维。于是逐字母 $29/21$ 变为对角 $65/57$。

## 全部长度的上界

$T=(1+q)/(1-q)$ 随总迹比例 $q=H/D$ 增加。逐字母投影的 $q$ 是 $b^{-j}$ 的按维数加权平均，空字和一字层的比例均为 1。新增更长层严格降低平均，所以 $m\ge2$ 的最大值在 $m=2$。代入四种 $b$，有空字的标准语法上界为 $11/10$，加一字层的上界为 $173/155$，均在 $b=5$ 取得。

对角投影对 $j\ge2$ 有 $H_j\le 19^j$、$D_j\ge 19^{2j}/6$，因此长层比例至多为 $6/19^2$。短层总迹至多 $1+19=20$，若加一字层则至多 39。用 $D\ge19^4/6$ 得 $q\le6/19^2+6\cdot39/19^4$，从而 $T<26/25$。两种投影的所有 $m\ge2$ 都有 $T<1.297582$。任一长度和投影在交换源汇后有 $T=s/r<1$，也落入冷端排除带。

## 原规范流的全能窗

固定指定整周平坦首钟壁或满足原 $C^2$ 曲率条件的充分靠壁稳定味联络 $A$。沿 $e=(0,0,1,-1)$ 取有号角 $d$ 并对独立连续素数相位取极小。原场表为五座 Dirac 味塔、自旋 0011、七行两档共 168 个周期复标量分量及零标量 VEV。取 $M_0=M_{\rm KK}=2\cdot10^{16}$ GeV、质量 $10^9$ GeV 及 $\lambda=5\cdot10^{-8}$。1 TeV 的规范中心为 $g=(0.467453,0.63811,1.0583)$，顶输入带为 $y_t\in[0.8573,0.8659]$。$\Delta$ 是三个逆规范耦合的极差。[全温模型][temperature] · [原规范流及塔尾][flow]

对于 $T\le1.297582$，全温角证书给出 $9.27<10^9\lvert d_*\rvert<17.24958$。27 个闭角盒覆盖 $[9.27,73.82]$ 纳周恢复排除带。在全顶带和完整规范能窗 $10^{13}\le\mu/\mathrm{GeV}\le10^{15}$ 中，$\Delta>0.0035$。原平坦壁与充分靠壁的稳定谱隙都支持同一塔尾界。[全温选角][temperature] · [冷端全窗证书][restoring]

标准语法其余四个非冷排除值 $4/3,3/2,20/13,8/5$ 均在已公开的 483 项上限 28 普查中。下表重跑这四项，以及加入一字层后出现的全部非冷温比。[上限 28 普查][cap] · [逐项 Arb 复算][replay]

| $T$ | $10^9\lvert d_*\rvert$ 闭盒 | 切时 $\log(\mu/\mathrm{TeV})$ | 切时正差 | 全窗 $\Delta$ 严格下界 |
| ---: | --- | ---: | ---: | ---: |
| 4/3 | [8.204012, 8.204019] | 26.669412 | $D_{12}$ | 0.012957287 |
| 3/2 | [4.413123, 4.413127] | 26.624658 | $D_{23}$ | 0.015013671 |
| 20/13 | [3.981186, 3.981189] | 26.621928 | $D_{23}$ | 0.015359718 |
| 8/5 | [3.475760, 3.475764] | 26.620053 | $D_{23}$ | 0.014157985 |
| 113/83 | [7.354311, 7.354317] | 26.657825 | $D_{12}$ | 0.004764642 |
| 114/83 | [7.001901, 7.001907] | 26.653129 | $D_{12}$ | 0.001504219 |
| 7/5 | [6.279281, 6.279287] | 26.643868 | $D_{23}$ | 0.004565242 |
| 78/55 | [5.838052, 5.838058] | 26.638567 | $D_{23}$ | 0.007948467 |
| 5/3 | [3.090303, 3.090306] | 26.619832 | $D_{23}$ | 0.011757482 |
| 22/13 | [2.971947, 2.971949] | 26.620016 | $D_{23}$ | 0.010709072 |
| 12/7 | [2.880548, 2.880551] | 26.620249 | $D_{23}$ | 0.009786629 |
| 45/26 | [2.817295, 2.817297] | 26.620459 | $D_{23}$ | 0.009087585 |
| 2 | [2.166889, 2.166891] | 26.625361 | $D_{12}$ | 0.001380058 |
| 21/10 | [2.026973, 2.026975] | 26.627207 | $D_{12}$ | 0.004674145 |

闭角盒由势斜率严格异号得到。Arb 用三阶区间 Taylor 推进，步长 $1/64$ 并截到物理能窗上端。全塔余项的逐坐标强迫误差小于 $10^{-18}$。在规范窗口内 $D_{12},D_{23}$ 均严格下降。每项在切时证明一正一负，两差的绝对值都严格高于表中下界。切时及以前使用正差，切时及以后使用负差。这也覆盖每个输入各自选择能标的情况。[积分及尾界][flow] · [切时算法][cap]

$T=29/21$ 有角盒 $[6.790266,6.790273]$ 纳周。重跑原固定能标流，在同一 $\log(\mu/\mathrm{TeV})=26.65036$ 处对全顶带得 $\Delta<0.000385307$。连续窗 $[1.377061,1.383547]$ 是充分通过窗，排除依据为冷端定理与逐项全窗切时证书。上限 29 的普查还认证 $29/15$ 在另一尺度通过，该温比未由本语法产生。[固定尺度证书][fixed] · [另一通过支][cap]

## 适用范围

唯一性依赖给定壳、坐标子群、完整等计数的字层、反转、均衡列荷载、每源物质势归一、原十九态算子及原规范流。这里额外检验一份同权的一字层。不同长度权、额外不变子空间或改动反转需要各自的动力学分析。若接受端的壳或每源物质背景作为真实传播场复本，需要表示、质量谱、Wilson 谱及有质量阈值，以确定规范反馈。原充分靠壁邻域的宽度仍待量化。[热学归一][word] · [靠壁条件][temperature]

《OMEGA MATH》引用的冻结经典 RH 给出非平凡 $\zeta$ 零点的临界线位置。字空间计数和规范误差由有限整数算术与区间积分给出。实际原双钟实现最优角及连续相位极小仍需独立的零点编号和相位证据。正负角窄窗已有高度 $1.1\cdot 10^8$ 内 274,477,426 枚计重零点的差钟排除。指定未旋转素数 2、3 正等权时，另有高度 $10^{10}$ 内该窄角窗的两相位最大误差严格超过 $10^{-3}$ 弧度的有限证书。长期统一问题还需从同一主联络导出字语法、统计温标和阈值，确定实际离散真空、跨联络比较及径向和混合稳定性，并证明严格规范相等。[OMEGA MATH][omega] · [冻结 RH][rh] · [差钟前缀][prefix] · [两素数有限高度证书][phase] · [书中统一问题][book]

## 复算

在复算目录或 ZIP 解包根目录使用 Python 3.12.13、python-flint 0.9.0。

~~~sh
python3 -B -O ch39-berend-c3-all-temperature.py
python3 -B ch39-two-fixed-mass-restoring-band-all-scale.py
python3 -B -O ch39-berend-shell-word-grammar.py
~~~

全温脚本和冷端脚本的输出 SHA-256 分别为 d904d38a2b2cd6becb0d24df0822df7628cdcf3a14a719b956ae74ca9e5348fa 和 bdf3ef8c4bea54af173f6da280d0ed78236e6f0b98a15dd61c4f100cde2d4ab6。分类脚本在普通和优化模式都退出 0，输出逐字节相同，SHA-256 为 7693a9c25f0163b867e030d127d65810886db50a44648026751cbc2316902d80。[复算脚本][replay] · [下载包][zip]

[replay]: ch39-berend-shell-word-grammar.py
[zip]: ../ch39-omega-math-replay.zip
[shell]: ch39-nineteen-lattice-shells.py
[temperature]: https://github.com/the-omega-institute/trureturing-experiments/blob/76c281533f4ec7a846c6ea4cba7451985165ab1f/experiments/ch39-omega-research/replay/ch39-berend-c3-all-temperature.md
[restoring]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/a62b179eb5f4785ec5281399e74491355e9fdb67/experiments/ch39-omega-research/replay/ch39-c3-neutral-magnetic-radion.md
[word]: https://github.com/the-omega-institute/trureturing-experiments/blob/717c4132b0409a9e05c809bc839a7bf48db07de0/experiments/ch39-omega-research/replay/ch39-berend-c3-orbit-word-gibbs.md
[cap]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb1c7346640f933f10fadc6e2b84e48ad68ffb8c/experiments/ch39-omega-research/replay/ch39-berend-c3-minimum-count-temperature.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a8f6ce67b6129204c787cf702862a5dc3c51f53/experiments/ch39-omega-research/replay/ch39-signed-wilson-zero-prefix.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/f9d1dd981826ee214eb00f69e1d2ef15e3eeb103/experiments/ch39-omega-research/replay/ch39-two-prime-height-fixed-point.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
