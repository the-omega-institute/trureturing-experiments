# §22.3 素数时钟与有限欧拉乘积 · 第一阶段

## 音差、频闪与最短等待

对不同素数的非零整系数向量，按符号写成互素正整数的比值 $A/B$。唯一分解保证 $A\ne B$，并给出 $|\ln(A/B)|\ge\ln(1+1/\min(A,B))$。相差一个整数时取等。脚本直接用 `log1p` 计算极小下界，在 $24727/15601$ 处仍保留 $2.6996354\times 10^{-7444}$ 的正区间。

对 $\alpha=\ln 3/\ln 2$，逐次认证完全商的唯一整数部分。将 $1/1$ 编号为 $p_0/q_0$ 时，$24727/15601$ 是第 9 项，后续第 10、11 项为 $50508/31867$、$125743/79335$。第 12 项确定第 11 项误差所需的下一部分商。由连分数行列式公式，$|q_n\alpha-p_n|=1/(q_n\alpha_{n+1}+q_{n-1})$，而 $a_{n+1}<\alpha_{n+1}<a_{n+1}+1$，所以得到所用的严格夹界。整数方向为 $3^{665}>2^{1054}$，Lean 检查同一方向。

固定 $\tau=2\pi$ 后，若 $\sum k_j\ln p_j=m\in\mathbb Z$，则 $\prod p_j^{k_j}=e^m\in\mathbb Q$. 对 $m\ne0$，$e^m$ 的无理性排除该等式。它也可由 Hermite 的 $e$ 的超越性推出。$m=0$ 时由唯一分解得 $k=0$。已有环面定理遂给出稠密性。按 $m=1,2,\dots$ 枚举并用区间检查小于半径的命中，可给指定靶点的等待次数。反足靶点使 $\{m\ln p\}$ 与 $\{-m\ln p\}$ 的圆周距离相同。本文档的九个等待值经过对全部更早 $m$ 的逐项比较。

对排序后的 $x_i=\{m_i\ln 2\}$，星差异精确表达为 $\max_i\{i/N-x_i,\ x_i-(i-1)/N\}$。脚本认证严格排序及最大候选，并给出其索引和符号。$N D_N^*$ 在 $10,88,277,1649$ 处有严格相邻极小值。第 13 项的值 $0.98908665$ 高于第 12 项的 $0.95329850$。Weyl 和用几何级数得到 $|\sin(\pi N k\cdot\log p)|/(N|\sin(\pi k\cdot\log p)|)$，脚本检查 62 对共轭频率的代表。 [Kuipers–Niederreiter, *Uniform Distribution of Sequences*, Wiley, 1974](https://archive.org/details/uniformdistribut0000kuip) · [Crossref 书评记录](https://api.crossref.org/works/10.1137/1019028)

Baker 的对数线性形式给固定代数底数随系数高度 $H$ 的多项式型下界。LMN 的二对数估计提供显式常数的 $\exp[-O((\ln H)^2)]$ 型比较。Crossref 核实了 LMN 的作者、卷期和页码。出版社全文访问返回 403，本阶段保留定性比较。Hermite 的 1873 年论文为自然指数超越性提供历史原始来源。 [Baker 1966](https://api.crossref.org/works/10.1112/S0025579300003971) · [Laurent–Mignotte–Nesterenko 1995](https://api.crossref.org/works/10.1006/jnth.1995.1141) · [Hermite 论文重印](https://api.crossref.org/works/10.1017/CBO9780511702778.012)

## 有限乘积与 RH 条件下的极点归一化

记 $P_X(s)=\prod_{p\le X}(1-p^{-s})^{-1}$。其对数 $\ell_X(s)$ 取逐个因子幂级数之和。对实数 $s>1$，余项 $R_X=\zeta(s)-P_X(s)$，而 $\log(\zeta(s)/P_X(s))$ 是省略素数的 $-\log(1-p^{-s})$ 之和。逐项用 $p^{-s}<-\log(1-p^{-s})<p^{-s}/(1-p^{-s})$ 给出严格夹界。计算 $s=2$ 的左界时，对素数 ζ 级数做 Möbius 反演，并用几何级数上界包住整个剩余级数。对 $1\%$ 截止，有限乘积随入筛素数增加严格递增，故两相邻误差跨过阈值就认证最小性。

令 $E(u)=\pi(u)-\int_2^u dv/\ln v$。由 RH 的标准素数定理误差 $E(u)=O(\sqrt u\ln u)$，在 $\Re s>1$ 上分部求和得
$$
\ell_X(s)+E_1((s-1)\ln X)
=\log\zeta(s)+X^{-s}E(X)-s\int_X^\infty E(u)u^{-s-1}\,du-\sum_{p>X}\sum_{m\ge2}p^{-ms}/m .
$$
这里 $E_1$ 取 $\mathbb C\setminus(-\infty,0]$ 的主支，$\log\zeta$ 取从 $\Re s>1$ 续拓的支路。两个尾项在 $\Re s>1/2$ 局部一致绝对收敛。RH 确保 $\zeta$ 在右半平面无零点且只有 $s=1$ 的极点，故恒等式延伸至 $\Omega=\{\Re s>1/2\}\setminus(-\infty,1]$。令 $Q_X=e^{E_1((s-1)\ln X)}P_X$，则在该域 $Q_X\to\zeta$，误差 $O_s(X^{1/2-\Re s}\ln X)$，在紧集上可用实部的下界统一估计常数与指数。高次幂尾项仅以整数计数已是 $O_\sigma(X^{1-2\sigma})$。

取 $z=(s-1)\ln X$，主支 $E_1(z)=-\gamma-\log z-\sum_{j\ge1}(-z)^j/(j\,j!)$。因此 $(s-1)Q_X$ 有单值全纯延拓至 $\Re s>1/2$，含实割线和 $s=1$。它在 RH 下局部一致收敛到 $(s-1)\zeta(s)$。乘上 $s-1$ 后在 $s=1$ 取值得
$$
\frac{P_X(1)}{e^\gamma\ln X}=1+O(X^{-1/2}\ln X).
$$
反过来，若全纯的 $(s-1)Q_X$ 在整片 $\Re s>1/2$ 局部一致收敛，其极限由 $\Re s>1$ 的值和恒等定理确定为 $(s-1)\zeta(s)$。各项无零点，极限在 $s=1$ 为 $1$，Hurwitz 定理与 ζ 函数方程给出 RH。等价的整半平面归一化是 $P_X\exp(-\int_2^Xu^{-s}/\ln u\,du)$，它的极限在 $\Omega$ 上等于 $\zeta(s)\exp[-E_1((s-1)\ln 2)]$。这个极限同样通过去掉极点获得单值延拓。

当 $1/2<\sigma<1$ 时，分部积分给出主项 $X^{1-s}/((1-s)\ln X)$，其余项为 $O_s(1+X^{1-\sigma}/\ln^2X)$。在 RH 下 $\ell_X$ 有同一渐近主项。$t=0$ 时 $P_X\to+\infty$。$t\ne0$ 时可令 $-t\ln X$ 沿两条子序列分别对准该主项实部的正、负极值，得到 $\limsup|P_X|=\infty$、$\liminf|P_X|=0$。当 $\sigma=1,t\ne0$，经典具误差项的 PNT 给出原始乘积收敛。RH 下，$E_1(it\ln X)=X^{-it}/(it\ln X)+O_t(1/\ln^2X)$，且
$$
P_X(1+it)-\zeta(1+it)=-\zeta(1+it)X^{-it}/(it\ln X)+O_t(1/\ln^2X).
$$
归一化后的误差为 $O_t(X^{-1/2}\ln X)$。$\sigma>1$ 的通常绝对收敛适用。

Conrad §7 的无极点乘积讨论适用于所述整 $L$ 函数。其临界线的 Theorem 6.3 另有第二矩及更强的素数和误差条件。Gonek 2012 的 Theorem 3.1 使用平滑素数幂截断与零点因子。上述无权 ζ 乘积极点恒等式由分部求和和解析延拓直接给出。$s=\tfrac12+i\gamma_1$ 的五个归一化有限乘积均严格正模，从 $0.102537$ 降至 $0.0313961$。这些区间只认证各个截止值，临界线点位于上面误差定理的定义域边界。 [Conrad, *Canad. J. Math.* 57(2), 267–297](https://api.crossref.org/works/10.4153/CJM-2005-012-6) · [Conrad 全文](https://kconrad.math.uconn.edu/articles/eulerprod.pdf) · [Gonek, *Trans. Amer. Math. Soc.* 364(4), 2157–2191](https://api.crossref.org/works/10.1090/S0002-9947-2011-05546-7) · [arXiv:0704.3448](https://arxiv.org/abs/0704.3448)

对模 4 非主特征 $\chi_4$，固定模数的 Dirichlet GRH 误差界经素数幂剔除及分部求和给 $\sum_{p\le X}\chi_4(p)=O(\sqrt X\ln X)$。因此第一幂尾项绝对估计可由分部求和获得 $O_s(X^{1/2-\Re s}\ln X)$，而更高次幂的级数绝对收敛。原始乘积在 $\Re s>1/2$ 局部一致收敛，在绝对收敛域与 $L(s,\chi_4)$ 一致，因而由解析延拓取同一极限。$s=1$ 的收敛也可从无条件的算术级数素数定理推出。RH 与 Dirichlet GRH 在此分别作为书库所引的外部输入。 [外部声明与证明入口](https://github.com/the-omega-institute/riemann-hypothesis/blob/b14f2bd19e5e12a4ba6b1d207e3c5fbb06e49ed6/src/Main.lean)

## 冻结声明

`trureturing.lock.json` 跟随 `dev`。本次查询固定到 `daa97a2b46bddab654b8b1068dd32b93f6731ee5`。七个候选均在该提交的 `Golden/Frozen/state/` 下以 `kind: theorem` 核验，欧拉乘积声明用于绝对收敛域，三间隙声明给间隙尺寸种类数上界。

- `irrational_log_natCast`。 [冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Constants/Irrationality/LogNaturalIrrationality.lean.json)
- `prime_log_indep` 与 `prime_log_rational_independence`。 [整数冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Factorization/PrimeLogIndependence.lean.json) · [有理数冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Weil/PrimeAddress/PrimeLogIndependence.lean.json)
- `three_gap_card_le_three`。 [冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S1/Phase/ThreeGap/Main.lean.json)
- `TorusOrbitClosure.result` 与 `dense_circle_sequence`。 [轨道闭包冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Fourier/TorusOrbitClosure.lean.json) · [稠密性冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Fourier/BiquadraticKroneckerTimes.lean.json)
- `riemann_zeta_dirichlet_sum_eq_euler_product`。 [冻结记录](https://raw.githubusercontent.com/the-omega-institute/trureturing/daa97a2b46bddab654b8b1068dd32b93f6731ee5/Golden/Frozen/state/D5/S3/Zeros/ZetaUpgrade.lean.json)
