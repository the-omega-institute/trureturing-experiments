# 显式公式的零点振幅能否补足自然双源 CKM 相干量？

在第 9,246,927,185 与 17,407,131,733 枚正零点两侧各取 609 枚，保留原自然双源、1 TeV CKM 闭盒和精确平方质量谱 $(0,1/2500,1)$。允许任意按编号对称、随离锚距离不增的基础分布，再乘显式公式的单零点模长或其平方并归一。这两种修正使归一化复相干量最多移动 $1.252\times10^{-7}$，两个窗口仍与整个 CKM 相容集严格分离。高度和 CKM 分离输入来自同一份固定证书。[原证书与模型][base]

## 正重权能移动多远

令 $b_j\ge0$、$\sum_j b_j=1$，$r_j>0$，$\mu=\sum_j b_jr_j$，$w_j=b_jr_j/\mu$。记 $m=\min_jr_j$、$M=\max_jr_j$、$R=M/m$。任取复数 $|z_j|\le1$。$R=1$ 时两组权重相同。$R>1$ 时，$t\mapsto|t-\mu|$ 在 $[m,M]$ 上不超过端点割线，故
$$
\begin{aligned}
\left|\sum_j(w_j-b_j)z_j\right|
&\le \sum_j|w_j-b_j|=\frac{\sum_j b_j|r_j-\mu|}{\mu}\\
&\le \frac{2(M-\mu)(\mu-m)}{\mu(M-m)}\\
&=\frac{2}{M-m}\left(M+m-\mu-\frac{mM}{\mu}\right)\\
&\le \frac{2(\sqrt M-\sqrt m)}{\sqrt M+\sqrt m}
 =2\,\frac{\sqrt R-1}{\sqrt R+1}.
\end{aligned}
$$
最后一步用 $\mu+mM/\mu\ge 2\sqrt{mM}$。取等要求 $\mu=\sqrt{mM}$。此时 $m<\mu<M$，割线在内部严格高于绝对值函数，所以每个 $b_j>0$ 的点都须取端点 $r_j\in\{m,M\}$。$r_j=M$ 那一组的基础质量须恰为 $1/(1+\sqrt R)$。三角不等式取等要求两组上的 $z_j$ 分别为相反的单位向量，同组内方向一致。这些条件也足够。抽象相位下，令中心为 $m$ 组、左右紧邻两点为 $M$ 组并均分其质量，也能在对称单调基础分布中取等。实际零点相位和指定倾斜仍须服从各自约束。

## 从 CKM 距离到振幅门槛

原两列强度在 $K_{pq}/\sqrt{K_{pp}K_{qq}}$ 中约去，$z_j=\exp(i(\gamma_{n+j}-\gamma_n)\log(q/p))$，另一符号取共轭。将 $b_j$ 取为上述基础分布。任一固定符号的 $C_b=\sum_j b_jz_j$ 落在原证书的窗凸包中。两个锚的未截断距离下端分别严格大于 $\delta=0.601394712084$、$0.456458158909$，每锚的两个固定符号都满足同一个 $\delta$。若 $C_w$ 落入原相容集，则 $|C_w-C_b|>\delta$，故必须满足
$$
R>T_\delta,\qquad T_\delta=\left(\frac{2+\delta}{2-\delta}\right)^2.
$$
严格性来自原证书的未截断下端。十进端点均向外舍入，表中 $T_\delta$ 包围的是门槛本身。[原分离法向与区间][base]

| 锚编号 $n$ | $\delta$ | 门槛 $T_\delta$ 外包 |
| --- | ---: | --- |
| 9,246,927,185 | 0.601394712084 | $[3.459570414020454,\,3.459570414020455]$ |
| 17,407,131,733 | 0.456458158909 | $[2.532689380241149,\,2.532689380241150]$ |

## 显式公式的两种接法

写 $\rho=\tfrac12+i\gamma$。对同一实数 $x>1$，$x^{1/2}$ 是临界线上所有零点的共同正因子。直接将单零点正模 $|x^\rho/\rho|$ 乘入基础分布，归一后只留下 $r_j=|\rho_j|^{-1}$。若先把同一复因子 $x^{\rho_j}/\rho_j$ 乘到该零点两列，再逐零点取外积并作非相干求和，相位在每个外积内约去，归一后只留下 $r_j=|\rho_j|^{-2}$。这两种读出是明确的模型输入。

经典对数导数显式公式的零点项来自 $-(\zeta'/\zeta)(s)x^s/s$ 的留数。对 $x>1$ 的 Chebyshev 跳点取半权时，公式是
$$
\psi_0(x)=x-\lim_{U\to\infty}\sum_{|\Im\rho|\le U}\frac{x^\rho}{\rho}
          -\log(2\pi)-\tfrac12\log(1-x^{-2}),
$$
其中非平凡零点计重，采用对称高度截断的标准极限。完整零点和保留 $e^{i\gamma\log x}/\rho$ 的振荡相位。$x$ 来自 $s=1$ 的极点，常数项来自 $s=0$ 的积分核极点，末项来自平凡零点。平滑版本按测试函数另行决定零点权及其余项。若先相干求和再取功率，会出现不同零点之间的交叉项。上面的正权平均只描述两个逐零点模型读出。[经典显式公式 Theorem 8][formula]

## 有理外包与指数门槛

以 $\gamma_a=\gamma_{n-609}$、$\gamma_b=\gamma_{n+609}$ 表示各窗两端。原证书给出每窗 1,219 个严格有序正高度盒。$|\rho|^2=\gamma^2+1/4$ 随正高度递增，因此全窗的模长比由两个端点决定。设
$$
A=\sqrt{\frac{\gamma_b^2+1/4}{\gamma_a^2+1/4}}>1.
$$
幅模和谱功率的全窗比依次为 $A$、$A^2$。基础分布若有零权，实际支撑上的比至多为对应全窗比。

| 锚编号 | 幅模 $R=A$ 外包 | 功率 $R=A^2$ 外包 | 幅模位移严格上界 | 功率位移严格上界 |
| --- | --- | --- | ---: | ---: |
| 9,246,927,185 | $[1.00000012513939270411,\,1.00000012513939270412]$ | $[1.00000025027880106810,\,1.00000025027880106811]$ | $6.2569697\times10^{-8}$ | $1.25139401\times10^{-7}$ |
| 17,407,131,733 | $[1.00000006656803307052,\,1.00000006656803307053]$ | $[1.00000013313607057234,\,1.00000013313607057235]$ | $3.3284017\times10^{-8}$ | $6.6568036\times10^{-8}$ |

表中位移用 $2(\sqrt R-1)/(\sqrt R+1)=2(R-1)/(\sqrt R+1)^2<(R-1)/2$ 对 $R>1$ 向上包围。$R=1$ 时位移为零。

一般 $r_j=|\rho_j|^{-k}$ 在全窗的比为 $A^{|k|}$。必要条件为 $|k|>k_\star=\log T_\delta/\log A$。若 $|\log r_j-\log r_i|\le L|\gamma_{n+j}-\gamma_{n+i}|$，则 $\log R\le L(\gamma_b-\gamma_a)$，故还必须有 $L>L_\star=\log T_\delta/(\gamma_b-\gamma_a)$。

| 锚编号 | $k_\star$ 外包 | 整数 $|k|$ 至少 | $L_\star$ 外包（每单位真实高度） |
| --- | --- | ---: | --- |
| 9,246,927,185 | $[9918095.928086,\,9918095.928087]$ | 9,918,096 | $[0.003243936200946,\,0.003243936200947]$ |
| 17,407,131,733 | $[13959880.176233,\,13959880.176234]$ | 13,959,881 | $[0.002502234389236,\,0.002502234389237]$ |

这些均为必要条件。整窗达到相应比值也只满足通用位移界的前提，具体 CKM 可达性还取决于实际相位和基底权。

## 证据与复算

冻结声明 D5/S3/Zeros/GRH.riemannHypothesis 提供经典层的临界线位置。窗口编号、计重、相位分离和本页外包是两个指定有限窗口的算术证书。按《OMEGA MATH》的证据分级，正重权通用不等式在此给出书面证明，双源 Gram 接法、CKM 输入和初始窗形状属于模型设定。显式公式的完整复读出与共同物理作用如何选出味耦合权、素数对和半周 Wilson 真空仍有待推导。有限证书的量词覆盖这两个窗口。[冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega] · [统一问题研究图谱](../README.md#统一问题研究图谱)

复算只需 Python 标准库。程序按 SHA-256 固定原 JSON，核对全部高度盒的顺序及两种符号的严格距离，按有理数计算端点平方比，再用整数平方根外包开方。以 $Q=A^2$，$\log A=\operatorname{atanh}((Q-1)/(Q+1))$，而 $\log T_\delta=4\operatorname{atanh}(\delta/2)$。对 $0<u<1$ 取 $\operatorname{atanh}(u)$ 的前 24 个正项，尾项上界为 $u^{49}/(49(1-u^2))$。JSON 保留端点整数、开方和对数导出的有向结果以及整数指数下限。在复算目录运行以下命令。

~~~sh
python3 -B ch39-explicit-zero-amplitude-tilt.py > recomputed.json
cmp ch39-explicit-zero-amplitude-tilt.json recomputed.json
~~~

[复算源码](ch39-explicit-zero-amplitude-tilt.py) · [精确输入和区间证书](ch39-explicit-zero-amplitude-tilt.json) · [下载复算包](../ch39-omega-math-replay.zip)

[base]: https://github.com/the-omega-institute/trureturing-experiments/blob/cab0a4d8aecccd6aa8d10daee7c370fcfd08454d/experiments/ch39-omega-research/replay/ch39-actual-zero-phase-windows.md
[formula]: https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/#explicit-thm
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
