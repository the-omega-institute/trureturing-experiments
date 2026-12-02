# 固定八份周期双态质量的两圈边际输入检验

在共同固有时热核的纯规范两圈方程中，固定原五座 Dirac 塔、自旋 $0011$、Wilson 角 $b=0$、九份 $10^9\,\mathrm{GeV}$ 周期复标量家族、八份周期复弱双态和 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。八份双态共用原一圈中心交点精确定义的质量 $m_H$，其夹区间为 $(13673.79465,13673.79467)\,\mathrm{GeV}$。在下列整个 1 TeV 输入盒内，对每个允许的光滑、保联络 $C_5$ 等变、自对偶荷三 $SU(2)$ 味联络和每个 $1\,\mathrm{TeV}\le\mu\le M_{\rm KK}$，三支逆耦合均为正，且

$$
\Delta=\max_i A_i-\min_i A_i>0.520,\qquad A_i=4\pi/g_i^2.
$$

输入盒为 $[0.467426,0.467480]\times[0.63808,0.63814]\times[1.0553,1.0613]$，取自 Antusch、Hinze、Saad 的 Table 2 中 $1\,\mathrm{TeV}$ 列，使用 $g_1=\sqrt{5/3}\,g_Y$。它是三条 SM 提取的一维边际区间的笛卡儿积，用来测量对外给边界的确定性敏感性。联合置信水平和新谱下的低能参数提取各需自己的证据。$m_H$ 在全盒保持固定。[原一圈质量][one] · [两圈方程][two] · [一圈边际盒][marginals] · [Table 2][table]

## 全盒证书

令 $t=\log(\mu/1\,\mathrm{TeV})$，$D_{ij}=A_i-A_j$。沿用两圈方程的二维残差 $(p,q)=(5D_{12}+2D_{23},D_{23})$，极差满足

$$
\Delta=\max\bigl(|D_{12}|,|q|,|D_{12}+q|\bigr),\qquad
D_{12}=\frac{p-2q}{5},\qquad |p|\le 5\Delta.
$$

固定味联络和质量后，向量场 $f$ 满足 $\partial f_i/\partial A_j=B_{ij}(t)/(8\pi^2 A_j^2)\ge 0$（$i\ne j$）。程序核对 SM、家族、双态和 Dirac 的各个非对角系数，热权皆非负。正区域内的常微分方程比较定理保留逐分量次序。$A_i(0)$ 随各自的 $g_i(0)$ 下降，所以全盒的解可由全部 $g_i$ 取上端与全部 $g_i$ 取下端的两条全谱解夹住。该比较针对共同固定的同一个味联络，两个端解的积分误差界对味联络一致。用端解包络各分量，再作带符号的线性组合。[原方程与区间积分器][two]

在 $0\le t\le28$，沿用二阶 Taylor 区间积分，步长 $1/512$，以全管三阶导数界局部余项，取所需的末步到达指定端点。管内 $A_j>10$。在这一正区域，利用周期动量尾、五塔半角色谱隙 $s(h)>0.12$ 和 $K_D(5)<4.1$，复算验证截掉非零周期动量与费米子塔后，每个 $A_i'$ 和 $p'$ 的遗漏小于 $10^{-8}$。截尾方程的行和 Lipschitz 界小于 $1/4$，用 $10^{-8}h e^{h/4}$ 包住单步长度 $h$ 的全谱扰动。区间也涵盖 $m_H$ 的整个夹区间。两个端解的正性及比较定理保证盒内所有解延续到 $t=28$。[半角色 Gram 界][gap] · [原积分器][two] · [复算程序][replay]

对三个残差线性组合，程序把截尾热权放入 $[0,1]$，利用两圈投影行的负列与 $1/A_j<1/10$ 求导数上界，再加上遗漏界。所得 $D_{12}'<-0.93$、$D_{23}'<-0.52$、$p'<-6.39$。在分割点 $t_*=24.5625$，交叉取两个端解的分量，所得 $D_{12}$ 下界的包络中心约 $0.520237$、半宽小于 $10^{-6}$，$D_{23}$ 上界的包络中心约 $-0.520336$、半宽小于 $10^{-6}$。复算直接验证 $D_{12}>0.520$ 和 $D_{23}<-0.520$。前一差覆盖 $[0,t_*]$，后一差覆盖 $[t_*,28]$。

在 $t=28$ 全盒有 $p<-21.91$。从端解的逐分量下界出发，原高端全谱证书用热迹右端和及首次到达 $A_i=13$ 的反证，验证 $28\le t\le\log(M_{\rm KK}/1\,\mathrm{TeV})$ 时 $A_i>13$ 且 $p'<-1.6$。因而此段 $\Delta>21.91/5$，包括 $\mu=M_{\rm KK}$。[高端热迹包络][two] · [复算程序][replay]

## 只调强耦合时的交点

固定 $g_1=0.467453,\ g_2=0.63811$，保持原 $m_H$。对 $1.0553\le g_3\le1.105$，同一比较法给出 $t=25.02$ 时 $D_{12}>0.0419$ 和 $D_{23}<-0.0412$。以两差的递减性覆盖至 $t=28$，再用 $p(28)<0$ 与同一个高端全谱证书覆盖至 $M_{\rm KK}$。

对闭盒 $g_3\in[1.105,1.115]$、$t\in[25.035,25.12]$，两个时间面上分别有 $p>0.077$ 与 $p<-0.106$。对每个固定味联络，严格递减的 $p$ 在该时间窗内给出唯一且随 $g_3$ 连续的投影零点。$g_3$ 的低面上整个时间窗有 $q<-0.076$，高面上有 $q>0.031$。沿投影零点用介值定理，每个固定允许味联络至少有一个真交点，且 $1.105<g_3<1.115$ 与 $25.035<t<25.12$。所需输入超过强支边际上端 $1.0613$ 至少 $0.0437$，即超过 $14.56$ 个所列边际半宽。证书给出盒内存在性，完整的盒外根分类与对全部味联络共同的精确 $g_3$ 仍待判定。[端面复算][replay]

## 证据范围与复算

`ac006593` 用中心耦合排除原质量交点，并在改动双态质量后恢复交汇。本实验在同一两圈处方、旧质量和全味联络中排除了整个边际盒。`fced2e4a` 的七份同型双态切面使用一圈差方程和可调质量。原相对势和周期标量绕行项支持所用的零角一圈真空。质量相关两圈阈值、有限匹配、Yukawa 与标量跑动，以及从主作用选出场谱和低能边界，仍是原统一问题的独立输入。[中心两圈][two] · [一圈七双态切面][marginals] · [书库 #5520][book] · [原费米子相对势][energy]

极差下界与交点盒由书面推导和 Arb 证书给出，无需 RH。Omega Math 第十五章、冻结 RH 及相位盒计数涉及实际零点的相位逼近。本实验固定零角，实际编号的非零角两圈匹配留作独立问题。[Omega Math 第十五章][omega] · [冻结 RH][rh] · [倍高窗盒计数][count]

在复算目录或 ZIP 解压目录，用 Python 3.12 和 python-flint 0.9.0 运行以下命令。

~~~sh
python3 -B ch39-periodic-scalars-two-loop-marginal-box.py
python3 -B -O ch39-periodic-scalars-two-loop-marginal-box.py
~~~

[one]: ch39-periodic-scalars-zero-wilson-crossing.md
[two]: ch39-periodic-scalars-two-loop-flow.md
[marginals]: ch39-periodic-scalars-marginal-input-box.md
[table]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[replay]: ch39-periodic-scalars-two-loop-marginal-box.py
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[count]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
