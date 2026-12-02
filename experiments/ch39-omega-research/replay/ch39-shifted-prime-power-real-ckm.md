# 同一黎曼零点移幂后的实双源 CKM 核

固定自然双素数连续三幂、原 1 TeV CKM 四角闭盒和归一平方质量谱 $(0,1/2500,1)$。对原来的三组实际零点，各自允许两列共用正整数起点 $m$，由这些素数幂给出全部相对相位。三组都存在实对称正定核，最小 $m$ 分别为 $267$、$288$ 和 $78$，三个最小见证均有正交叉项。[三组候选的枚举][enumeration] · [常数项起点的全盒排除][unshifted] · [有向证书][data]

| 零点编号 $n$ | $(p,q)$ | 最小实正定 $m$ | 最小非负交叉项 $m$ | $1\le m\le609$ 的全部命中 |
| --- | --- | ---: | ---: | --- |
| 9,246,927,185 | $(29,443)$ | 267 | 267 | $267^+,352^-$ |
| 17,407,131,733 | $(31,389)$ | 288 | 288 | $288^+,557^+$ |
| 1 | $(29,431)$ | 78 | 78 | $78^+,85^-,92^+,99^-,106^+,113^-,120^+,555^+,562^-,569^+,576^-,583^+,590^-,597^+$ |

上标为实交叉项的符号。常数项起点的逐格证书给出每个相容点上的 $\Im K_{pq}<0$，所以移幂后若实，交叉项必严格非零。表中三组命中集合两两不交，故在这三个固定组合中，$609$ 以内共用一个起点无法同时拟合任意两组。

## 相位方向与强度

写 $\alpha=p^{-1/2-i\gamma_n}$、$\beta=q^{-1/2-i\gamma_n}$，取 $p<q$。矩阵 $S_0$ 按 $(2,1,0)$ 的指数顺序对应 PDG 的 $u,c,t$ 行。设 $D_m=\operatorname{diag}(\alpha^m,\beta^m)$。由 $S_m=S_0D_m$ 及 $S_0$ 的满列秩，同一目标 Gram 的两个核满足
$$
K=D_m K_m D_m^\dagger,\qquad
(K_m)_{pq}=(pq)^{m/2}K_{pq}e^{-im\gamma_n\log(q/p)}.
$$
因此要检验 $f_m=\Im(K_{pq}e^{-im\gamma_n\log(q/p)})$。负号来自 $\overline{\alpha}^{\,m}\beta^m=(pq)^{-m/2}e^{-im\gamma_n\log(q/p)}$。程序独立比较了从两源相乘与从有号对数差得到的单步区间。若旋回后实部为 $r$，则 $\Im K_{pq}=r\sin(m\gamma_n\log(q/p))$，由原盒严格负号可独立核对交叉项符号。对角合同保持正定性，且
$$
(K_m)_{pp}=p^mK_{pp},\qquad (K_m)_{qq}=q^mK_{qq},\qquad
\frac{(K_m)_{pq}}{\sqrt{(K_m)_{pp}(K_m)_{qq}}}
=\frac{K_{pq}e^{-im\gamma_n\log(q/p)}}{\sqrt{K_{pp}K_{qq}}}.
$$

下表取各组首个见证，数值为近似读数，有向端点见 JSON。$p^m$ 与 $q^m$ 是精确的强度补偿因子。最后一列给出同一归一谱下两实际源核对角之比的十进对数，整体重标不改变它。

| $(n,m)$ | $\log_{10}p^m$ | $\log_{10}q^m$ | 归一化实相关 | $\log_{10}[(K_m)_{qq}/(K_m)_{pp}]$ |
| --- | ---: | ---: | ---: | ---: |
| $(9246927185,267)$ | 390.460265 | 706.589795 | +0.749029501 | 317.518923 |
| $(17407131733,288)$ | 429.512168 | 745.905485 | +0.779502318 | 317.772136 |
| $(1,78)$ | 114.067044 | 205.489227 | +0.690312929 | 93.042344 |

相位在每个 $(n,p,q,m)$ 固定以后由零点给定。强度和实相关来自 CKM 目标的核重构。尤其主候选要求 $29^{267}$ 和 $443^{267}$ 的对角补偿，且见证中的实际核对角约相差 $10^{317.519}$ 倍。直接用原整个闭盒的对角外包，在 $m=267$ 的任意可行点都得到 $317.504<\log_{10}[(K_m)_{qq}/(K_m)_{pp}]<317.529$。其他两组的首个起点也分别认证该对数位于 $(317.768,317.789)$ 与 $(93.026,93.065)$。

## 全闭盒排除与线段见证

沿用 $\theta_{12},\theta_{23},\theta_{13},\delta$ 的闭盒
$$
[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162].
$$
$S_m^\dagger$ 和 $S_0^\dagger$ 有同一核线。用轻列的 $|V_{ud}|^2,|V_{td}|^2$ 从 $(\theta_{23},\theta_{13})$ 恢复 $\theta_{12},\cos\delta$，再在正角支取 $\delta=\arccos(\cos\delta)$。原闭盒证书给出适用于全部相容点的 $K_{pq}$ 矩形。逐个整数旋回它，凡虚部严格离开零即排除。其余排除例逐格重算完整自由轴矩形。每个终止闭格由 $\theta_{12}$、$\cos\delta$ 或 $f_m$ 的严格区间分离排除。二分树核对叶格覆盖和内部节点数。正谱由投影重构给出，$\det K=(1/2500)/\det(S_0^\dagger S_0)>0$。[完整消元与重构][unshifted]

| 编号 | 原有矩形直接排除 | 重算闭盒排除 | 变号见证 | 未决 |
| --- | ---: | ---: | ---: | ---: |
| 9,246,927,185 | 602 | 5 | 2 | 0 |
| 17,407,131,733 | 601 | 6 | 2 | 0 |
| 1 | 582 | 13 | 14 | 0 |

主候选取 $\theta_{23}=2127/50000$，在有理闭段
$$
\theta_{13}\in
\left[\frac{7872508109}{2097152000000},\,\frac{15745016219}{4194304000000}\right]
$$
上消元。整个线段的角区间严格落在参考盒内部。重构 Gram 的两个正特征值固定，且 $\det K>0$。两端 $10^{18}f_{267}$ 分别包在 $[219077,219078]$ 与 $[-113965,-113963]$。连续性给出精确零，实相关在 $(0.7490295010,0.7490295014)$。JSON 中每个其余命中也有独立的有理闭段、整段角外包、端点异号与实相关区间。[逐项证书][data]

## 证据与剩余物理输入

冻结的 $\mathrm{D5.S3.Zeros.GRH.riemannHypothesis}$ 给出临界线位置。它属于经典分析层，冻结状态列出 Classical.choice、Quot.sound、propext。有限算术部分对首枚零点使用 Arb 零点函数，对两枚高编号重计全带端点、检查 Hardy 异号并二分，再用所得高度盒计算素数相位。CKM 盒、质量比、双源幂式、实核和自由对角强度属于模型输入。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega]

同一作用须给出素数角色、整数起点和源强度，并把这些数据接入 Wilson 势及规范耦合。原等权 609 模型已有同联络全局真空排除。主候选即使驻定，$+10.5$ 纳周仍低至少 $5.537253\times10^{-18}M_0^4$。作用如何生成本次重构的核，以及这个核与真空条件能否共存仍待推导。[原等权 609 真空比较][vacuum]

从复算目录运行 Python 3.12 与 python-flint 0.9.0。Arb 采用 192 位精度、单线程，JSON 有向整数端点统一除以 $10^{18}$，显式有理坐标和二进高度盒各用自身标度。前两行重算本证书，后两行重算其全盒输入。[复算程序][code] · [下载包][archive]

~~~sh
python3 -B ch39-shifted-prime-power-real-ckm.py > recomputed-shifts.json
cmp ch39-shifted-prime-power-real-ckm.json recomputed-shifts.json
python3 -B ch39-natural-two-source-cp-phase.py > recomputed-unshifted.json
cmp ch39-natural-two-source-cp-phase.json recomputed-unshifted.json
~~~

[enumeration]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[unshifted]: ch39-natural-two-source-cp-phase.md
[data]: ch39-shifted-prime-power-real-ckm.json
[code]: ch39-shifted-prime-power-real-ckm.py
[archive]: ../ch39-omega-math-replay.zip
[vacuum]: ch39-flavor-pair-609-vacuum.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
