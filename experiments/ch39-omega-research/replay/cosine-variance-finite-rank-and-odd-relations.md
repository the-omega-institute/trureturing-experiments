# 有噪余弦读数估计方差：正有限秩的显式估计、奇数和关系与读数时刻

本文接在 trureturing-experiments 仓库 `experiments/ch39-omega-research/replay/` 的两份说明之后：`cosine-variance-leading-constant.md`（定理 1–8）与 `cosine-variance-explicit-estimator.md`（定理 9–12）。编号从定理 13 开始。记号沿用后者。本文做五件事。

1. 定理 13：关系块可公度时的显式估计。$F_0$ 中的纵标都是同一个 $\omega$ 的整数倍，例如 $\gamma_2=3\gamma_1$ 或 $\gamma_2/\gamma_1=p/q$。最坏误差的界与定理 9 完全相同，为 $\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。读数时刻的界与定理 9 同形：$n$ 换成 $F\setminus F_0$ 的大小，$\varepsilon_F$ 换成到 $\omega\mathbb Z$ 的距离 $\varepsilon'$。步长固定为 $2\pi/(Q\omega)$，不随 $\eta$ 变小。
2. 定理 14：一般的正有限秩。把余数分组换成 $F_0$ 所生成的群的一组基频上的 Fejér 核。误差的界仍与定理 9 相同。读数时刻多一个因子 $a(K'+1)^d+2(1-a)$，$K'$ 只依赖 $F_0$ 与 $K$。推论 14′：关系秩有限时，显式估计取到首项常数 $\frac12\sqrt L$。这是定理 6 (i) 的显式版本，也回答了问题框中“关系秩为正而有限时能否写出显式估计”。
3. 定理 15：奇数和关系抬高上极限。若有无穷多组纵标满足 $\gamma_c=a_1+\cdots+a_p$（$p$ 为奇数，部分可以重复），且 $\rho=\frac1p\sum_i(a_i/\gamma_c)^2\le\bar\rho$，则 $c_+\ge\frac12(1-\bar\rho)\sqrt{2/S_p}\,\sqrt L$。$\bar\rho<1-\sqrt{S_p/2}$ 时它大于 $\frac12\sqrt L$。定理 11 的 $p:1$ 对是 $\rho=p^{-2}$ 的情形。$p=3$ 时，$\gamma_c=2a+b$ 只要 $a/\gamma_c\in(0.25748,0.40918)$ 就够。
4. 命题 16：部分个数的奇偶性。设一块纵标上只有关系 $\gamma_c=\sum_in_i\gamma_{a_i}$（$n_i\ge1$）及其倍数。$\sum_in_i$ 为偶数时（例如 $\gamma_c=\gamma_a+\gamma_b$、$\gamma'=2\gamma$），只在这一块纵标上做“一切时刻读数都接近”的两律比较，方差之差的一半至多 $(\frac12+o(1))\sqrt{L\eta}$。一般的判据是关系格模 $2$ 的像。
5. 定理 17：读数时刻的下界推广到 $p$ 项近关系 $\gamma_c\approx a_1+\cdots+a_p$。在实际纵标上，$\eta=10^{-10}$、误差 $0.501\sqrt{L\eta}$ 时，纵标对（定理 10）只给 $T\ge0.2253$；三项近关系 $\gamma_{3486}\approx\gamma_{775}+\gamma_{852}+\gamma_{1168}$ 给 $T\ge18534$。

还有一个问题：能否用一个读数时刻增长率固定的估计恰好取到锐常数。这一问没有做成。能证的只有推论 17′ 的必要条件与定理 14 的充分条件，见最后的说明。

## 与已归档定理的关系

- 定理 13、14 推广定理 9。定理 9 是 $F_0=\varnothing$ 的情形。定理 9 的乘积核在有关系时失效：核平均只能落在关系环面上（已归档说明的对照 E2；本文对照 T5 中偏差为 $0.170$）。本文的出路是负权与“自校正”的组权：$F_0$ 上的偏差不靠另加的点质量估计修正，而直接写进组权里，所以权的绝对值之和仍是 $1$，$X$ 也不变。已归档说明“没有做成的”第 1 条列出的三个缺口都不再需要：$F_0$ 上用精确的余数分组（定理 13）或底环面的 Fejér 核（定理 14）；Weyl 和只在 $F\setminus F_0$ 与基频上估计；没有点质量泄漏。
- 推论 14′ 是定理 6 (i) 的显式版本。定理 6 (i) 的中点估计没有公式，也没有 $N$ 的界。
- 定理 15 推广定理 11：后者是 $a_1=\cdots=a_p$ 的情形。
- 命题 16 的证明与定理 6 (i) 的证明同法。它与定理 15 合起来回答了已归档说明“没有做成的”第 4 条的一部分：三项关系 $\gamma_c=\gamma_a+\gamma_b$ 不能用单块两律比较抬高常数；$\gamma_c=2\gamma_a+\gamma_b$ 与 $\gamma_c=\gamma_a+\gamma_b+\gamma_d$ 在各部分接近 $\gamma_c/3$ 时能。
- 定理 17 推广定理 10：$p=3$、三个部分相同时就是定理 10。程序在实际纵标上用定理 17 重算了定理 10 的两个数（$T\ge0.2253$ 与 $T\ge0.02356$，纵标对相同）。

## 记号

- 沿用定理 9 的 $K$、核 $\kappa$、$k_m$、$a=k_1$、$s=\sum_m\lvert k_m\rvert$、$\theta$、$\lambda$、$M$、$\alpha$、$\beta$、$X$、$F=\Gamma\cap(0,X]$ 与 $\varphi_\gamma$。$f(\gamma)=\min(\gamma^2,M)=\alpha+\beta\cos\varphi_\gamma$。
- 关系块 $F_0\subset F$，$F'=F\setminus F_0$，$n'=\lvert F'\rvert$，$S_{F'}=\sum_{\gamma\in F'}\gamma$。
- $B_\gamma=\gamma^2-g^2\ge0$，$B_{\rm tot}=\sum_{\gamma\in F_0}B_\gamma$。
- $S_p=\max_{-1\le x\le1}\lvert T_p(x)-x\rvert=\max_{0\le u\le\pi}\lvert\cos pu-\cos u\rvert$，$C_p=\frac12(1-p^{-2})\sqrt{2/S_p}$，同定理 11。
- 对一组纵标 $\gamma_c$ 与 $a_1,\ldots,a_p$（可以重复）：$m_1=\frac1p\sum_ia_i$，$m_2=\frac1p\sum_ia_i^2$，$\rho=m_2/\gamma_c^2$，$\delta=\lvert\gamma_c-\sum_ia_i\rvert$。

## 定理

13. **可公度的关系块。** 取定理 9 中的 $K$、核、$\theta$，设 $0<\eta\le a/(2(1+\theta))$。设 $F_0\subset F$ 中的每个纵标都是同一个 $\omega>0$ 的正整数倍，$\gamma=n_\gamma\omega$。令

    $$
    \varepsilon'=\min\Bigl\{\Bigl\lvert\sum_{\gamma\in F'}m_\gamma\gamma-k\omega\Bigr\rvert:\ m\in\mathbb Z^{F'},\ 0<\max_\gamma\lvert m_\gamma\rvert\le K+1,\ k\in\mathbb Z\Bigr\},
    $$

    设 $\varepsilon'>0$（条件 $(\mathrm H'_\eta)$），并设 $\beta(1-a)\ge2aB_{\rm tot}$。取整数 $Q>2\max_{\gamma\in F_0}n_\gamma$，且 $Q\ge2\pi/(H\omega)$。令 $h=2\pi/(Q\omega)$，$N=QN_0$，$N_0\ge3s^{n'}\omega/(2\theta\eta\varepsilon')$。记 $I_r=\{1\le j\le N:\ j\equiv r\pmod Q\}$，$Q_j=\prod_{\gamma\in F'}\kappa(jh\gamma-\varphi_\gamma-\pi)$，

    $$
    \nu_r=a\,[r=0]+\frac{1-a}Q-\frac{2a}{Q\beta}\sum_{\gamma\in F_0}B_\gamma\cos\frac{2\pi rn_\gamma}Q,\qquad w_j=-\nu_r\frac{Q_j}{\sum_{i\in I_r}Q_i}\ (j\in I_r),\qquad \widehat S=\alpha+\frac\beta a\sum_{j=1}^Nw_jy_j+\frac{\lambda L}2 .
    $$

    - (a) $\nu_r\ge0$，$\sum_r\nu_r=1$。对每个合规律与每份合规报告，$\lvert\widehat S-\mathbb EG^2\rvert\le\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。Fejér 核取 $\theta=1/K$ 时右边是 $\frac12(1+\frac1K)\sqrt{L\eta}$。最大读数时刻 $T=Nh=2\pi N_0/\omega$；取最小的 $N_0$ 时 $T<3\pi s^{n'}/(\theta\eta\varepsilon')+2\pi/\omega$。
    - (b) 方差。读数取在更细的格点 $h_m=h/q$ 上，$q=\lceil h/(c_0\eta^{1/4})\rceil$，$c_0$ 同定理 9 (b)。二阶矩只用时刻 $jh=(jq)h_m$ 的读数，均值用步长 $h_m$ 的折叠均值，$N_m=\lceil k/(7h_m)\rceil$。则 $\lvert\widehat V-\operatorname{Var}G\rvert\le\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}+2\sqrt{M_2}\,\epsilon'_m(\eta)$，其中 $\epsilon'_m$ 是定理 9 (b) 的 $\epsilon_m$ 把第二项乘以 $1+c_0\eta^{1/4}/h$。$h$ 固定，所以多出的只是 $O(\eta)$。
    - (c) 例。$n=2$、$\gamma_2=3\gamma_1$：$F_0=\{g,3g\}$，$\omega=g$，$n_\gamma=(1,3)$，$Q\ge7$，$B_{\rm tot}=8g^2=1598.32\ldots$。$\gamma_2/\gamma_1=p/q$（既约）：$\omega=g/q$，$n_\gamma=(q,p)$，$Q\ge2p+1$，$B_{\rm tot}=(p^2/q^2-1)g^2$。条件 $\beta(1-a)\ge2aB_{\rm tot}$ 等价于 $(1-2\lambda g^2)^2(1-a)\ge16a\lambda B_{\rm tot}$，$\eta$ 足够小即成立；Fejér 核时大致是 $\sqrt\eta\le\sqrt L/(8(K+1)B_{\rm tot})$。例如 $3:1$、$K=10$ 时约为 $\eta\le1.7\times10^{-6}$。

14. **一般的正有限秩。** 设 $F_0\subset F$，$F_0$ 生成的加法群 $\mathbb ZF_0\subset\mathbb R$ 的秩为 $d\ge1$，$\Omega=(\omega_1,\ldots,\omega_d)$ 是它的一组 $\mathbb Z$ 基。对 $\gamma\in F_0$ 写 $\gamma=\langle n_\gamma,\Omega\rangle$，$n_\gamma\in\mathbb Z^d\setminus\{0\}$，$\nu_{\max}=\max_{\gamma,i}\lvert n_{\gamma,i}\rvert$。取整数 $K'\ge1$，$k'_m=(1-\lvert m\rvert/(K'+1))_+$，$\kappa'$ 是 $K'$ 阶 Fejér 核。令

    $$
    \varepsilon''=\min\Bigl\{\Bigl\lvert\langle l,\Omega\rangle+\sum_{\gamma\in F'}m_\gamma\gamma\Bigr\rvert:\ (l,m)\ne0,\ \max_i\lvert l_i\rvert\le K'+2\nu_{\max},\ \max_\gamma\lvert m_\gamma\rvert\le K+1\Bigr\},
    $$

    设 $\varepsilon''>0$（条件 $(\mathrm H''_\eta)$），并设

    $$
    2a\sum_{\gamma\in F_0}\Bigl(1-\prod_{i=1}^dk'_{n_{\gamma,i}}+\frac{B_\gamma}\beta\Bigr)\le1-a .
    $$

    令 $t_\gamma=a(1-B_\gamma/\beta)-a\prod_ik'_{n_{\gamma,i}}$，在底环面 $\mathbb T^d$ 上令 $\nu(\psi)=a\prod_i\kappa'(\psi_i)+(1-a)+\sum_{\gamma\in F_0}2t_\gamma\cos\langle n_\gamma,\psi\rangle$。取 $h\le\min(H,\pi/\Phi)$，$\Phi=(K'+2\nu_{\max})\sum_i\lvert\omega_i\rvert+(K+1)S_{F'}$；$Q_j$ 同定理 13；$w_j=-\nu(jh\Omega)Q_j/\sum_i\nu(ih\Omega)Q_i$；$\widehat S$ 同定理 13。再设 $T=Nh\ge3\pi\sigma s^{n'}/(\theta\eta\varepsilon'')$，$\sigma=a(K'+1)^d+2(1-a)$。则 $\nu\ge0$，$\int\nu=1$，并且 $\lvert\widehat S-\mathbb EG^2\rvert\le\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。方差的版本与定理 9 (b) 相同，只把 $(K+1)S_F$ 换成 $\Phi$。$d=1$ 时定理 13 是更精确的版本：它不用 $K'$，$F_0$ 上的偏差恰为零。

    **推论 14′（秩有限）。** 设全体正纵标之间的整数关系都支撑在一个有限集 $F_0$ 上（即定理 6 中 $\Lambda$ 的秩有限）。取 Fejér 核、$\theta=1/K$，$K=K(\eta)\to\infty$ 足够慢，$K'$ 取满足上面条件的最小整数（$K'+1\ge4K\sum_{\gamma\in F_0}\lVert n_\gamma\rVert_1$ 且 $\eta$ 足够小即可）。则对一切小的 $\eta$，$(\mathrm H''_\eta)$ 成立，最坏误差至多 $\frac12\sqrt{L\eta}\,\bigl(1+\frac1K+(5.8830+o(1))\eta^{1/4}\bigr)$。附录 D.9 的下界是 $(\frac12-o(1))\sqrt{L\eta}$，所以显式估计取到首项常数 $\frac12\sqrt L$。所用读数满足 $\log T=n'\log(K+1)+d\log(K'+1)+\log(1/\varepsilon'')+O(\log(K/\eta))$。$\varepsilon''$ 对每个 $K$ 可以算出，但没有已知的先验下界，与定理 9 (c) 的 $\varepsilon_F$ 一样。

15. **奇数和关系。** 设 $p\ge3$ 为奇数，$\bar\rho<1$。若有无穷多组纵标 $(\gamma_c;a_1,\ldots,a_p)$（$a_i$ 可以重复）满足 $\gamma_c=a_1+\cdots+a_p$ 且 $\rho\le\bar\rho$，则

    $$
    c_+\ \ge\ \frac12(1-\bar\rho)\sqrt{2/S_p}\,\sqrt L .
    $$

    总有 $\rho\ge p^{-2}$，等号当且仅当各部分相等（$p:1$ 对，常数为 $C_p$，就是定理 11）。常数大于 $\frac12\sqrt L$ 当且仅当 $\bar\rho<1-\sqrt{S_p/2}$。$p=3$ 时门槛是 $1-\sqrt{S_3/2}=0.1226173\ldots$。对 $\gamma_c=2a+b$，$\rho=(2x^2+(1-2x)^2)/3$，$x=a/\gamma_c$，条件是 $x\in(0.257484,0.409183)$。对 $\gamma_c=a+b+d$，$\rho=\frac19+\frac13\sum_i(a_i/\gamma_c-\frac13)^2$。证明用两条引理。

    **引理 15a。** $p$ 为奇数时，$\sup_{\phi\in\mathbb R^p}\bigl\lvert\cos(\phi_1+\cdots+\phi_p)-\frac1p\sum_i\cos\phi_i\bigr\rvert=S_p$，在对角线 $\phi_1=\cdots=\phi_p$ 上取到。$p$ 为偶数时上确界为 $2$。

    **引理 15b。** 设 $p\ge3$，$s\in\mathbb R$。在 $\phi_1+\cdots+\phi_p\equiv s\pmod{2\pi}$ 上，$\sum_i\cos\phi_i$ 的最大值是 $p\max_k\cos((s+2\pi k)/p)$。

16. **命题（部分个数的奇偶性）。** 设 $F_1\subset\Gamma$ 有限，$\Lambda_1\subset\mathbb Z^{F_1}$ 是 $F_1$ 上的全部整数关系，$C_1=\{\phi:\ k\cdot\phi\equiv0\ \forall k\in\Lambda_1\}$。称 $F_1$ 符号完备，如果对每个 $\epsilon\in\{\pm1\}^{F_1}$，有 $\phi\in C_1$ 使 $\cos\phi_\gamma=\epsilon_\gamma$ 对一切 $\gamma$ 成立，或使 $\cos\phi_\gamma=-\epsilon_\gamma$ 对一切 $\gamma$ 成立。
    - (i) 判据。$F_1$ 符号完备，当且仅当 $\Lambda_1$ 在 $\mathbb F_2^{F_1}$ 中的像维数至多为 $1$，且维数为 $1$ 时其非零元的坐标和为奇数。$\Lambda_1$ 由单个本原关系 $k$ 生成时，条件是 $\sum_ik_i$ 为奇数。所以若 $F_1$ 上的关系只有 $\gamma_c=\sum_in_i\gamma_{a_i}$（$n_i\ge1$，$a_i$ 互异）的整数倍，条件是 $\sum_in_i$ 为偶数。
    - (ii) 设 $F_1$ 符号完备，$\mu,\nu$ 是合规律，$\mu-\nu$ 支撑在 $F_1$ 上，并且在一切时刻 $t\ge0$（或某个可数集之外的 $h$ 的全部 $jh$，$j\ge1$）两律读数相差至多 $2\eta$。则 $\lvert V(\mu)-V(\nu)\rvert\le\sqrt{\eta L}+2\sqrt{M_2}\,\eta^{3/4}L^{1/4}$。所以定理 11、15 那种“对一切时刻成立”的两律比较，放在单个符号完备的块上，最多给出 $(\frac12+o(1))\sqrt{L\eta}$。

    (ii) 只说单个块。符号完备在并集下不保持：两对互不相交的 $2:1$ 纵标就不符号完备（模 $2$ 的像维数为 $2$）。所以它推不出关于 $c_+$ 的全局结论。左边系数大于 $1$ 的关系（例如 $2\gamma_c=\gamma_a+\gamma_b$，$k=(2,-1,-1)$，坐标和为 $0$）由 (i) 判定不符号完备，所以 (ii) 不适用；它也不是定理 15 的形式。浮点探索（结构常数的数值优化，见“没有做成的”第 3 条）在这类关系上没有找到超过 $\frac12$ 的值。这一点没有证明。

17. **读数时刻的下界（$p$ 项近关系）。** 某个估计只用时刻不超过 $T$ 的读数，在实际模型中的最坏误差至多为 $E$。取奇数 $p\ge3$、纵标 $\gamma_c\ge23$ 与纵标 $a_1,\ldots,a_p$（可以重复），每个 $a_i\le\gamma_c$。令

    $$
    D_2=(\gamma_c-m_1)(\gamma_c+m_1-2g),\qquad D_1=\gamma_c^2-m_2-2g(\gamma_c-m_1)=D_2-(m_2-m_1^2),\qquad c_a=\frac L{\gamma_c^4-g^4}.
    $$

    设 $D_1>0$、$D_1^2>8ED_2$，令 $c_E=\bigl(D_1-\sqrt{D_1^2-8ED_2}\bigr)/(2D_2)$，即 $\frac12(cD_1-c^2D_2)=E$ 的较小根。若 $c_E<c_a\le D_1/(2D_2)$，则

    $$
    T\,\delta\ \ge\ \frac{2\eta}{c_E}-S_p .
    $$

    $a_1=a_2=a_3=b$ 时 $D_1=D_2=P$，这就是定理 10。

    **推论 17′。** 固定奇数 $p$、$\bar\rho\in[p^{-2},1-\sqrt{S_p/2})$，记 $\bar C=\frac12(1-\bar\rho)\sqrt{2/S_p}>\frac12$。固定 $0<\varepsilon<\bar C-\frac12$、$\xi\in(0,1)$，令 $\kappa=(\bar C/(\frac12+\varepsilon))^2-1>0$，$a_*^2=\sqrt L(1-\bar\rho)/(2(\frac12+\varepsilon)\sqrt\eta)$，$W_\eta=[(1+\kappa)^{-\xi/2}a_*,\,(1-\varrho_\eta)a_*]$，$\varrho_\eta\to0$ 且 $\varrho_\eta a_*\to\infty$，$D_0>0$ 固定。若对一列 $\eta\to0$，估计的最坏误差至多 $(\frac12+\varepsilon)\sqrt{L\eta}$，则

    $$
    T\ \ge\ \frac{S_p\bigl((1+\kappa)^{1-\xi}-1\bigr)-o(1)}{\delta_{p,\bar\rho}(\eta)},\qquad \delta_{p,\bar\rho}(\eta)=\min\Bigl\{\delta:\ \gamma_c\in W_\eta,\ a_i\le\gamma_c,\ \rho\le\bar\rho,\ \delta\le D_0\Bigr\}.
    $$

    $o(1)$ 对这些组一致。所以一族最坏误差为 $(\frac12+o(1))\sqrt{L\eta}$ 的估计，对每个奇数 $p$、每个 $\bar\rho<1-\sqrt{S_p/2}$ 与每个 $\varepsilon,\xi$，都满足 $T(\eta)\,\delta_{p,\bar\rho}(\eta)\ge S_p((1+\kappa)^{1-\xi}-1)-o(1)$。候选组合的个数随 $p$ 迅速增加，所以 $\delta_{p,\bar\rho}$ 可以比 $\min\lvert a-3b\rvert$ 小得多。

    **实际纵标上的数值（定理 17，不用渐近式）。** 按编号取实际纵标，在三种形状中求 $(2\eta/c_E-S_3)/\delta$ 的最大值。

    | $\eta$ | 误差 $E/\sqrt{L\eta}$ | 纵标对 $(b,b,b)$ | $(a,a,b)$ | $(a,b,d)$ |
    | --- | --- | --- | --- | --- |
    | $10^{-10}$ | $0.501$ | $T\ge0.2253$（$\gamma_{3499}\approx3\gamma_{933}$，$\delta=0.0703$） | $T\ge137.9$（$\gamma_{3490}\approx2\gamma_{890}+\gamma_{1012}$，$\delta=6.21\times10^{-5}$） | $T\ge18534$（$\gamma_{3486}\approx\gamma_{775}+\gamma_{852}+\gamma_{1168}$，$\delta=1.06\times10^{-7}$） |
    | $10^{-10}$ | $0.503$ | $T\ge0.02356$（$\gamma_{3492}\approx3\gamma_{931}$） | $T\ge38.73$（同上一行） | $T\ge143.3$（$\gamma_{3488}\approx\gamma_{896}+\gamma_{900}+\gamma_{994}$，$\delta=6.91\times10^{-6}$） |
    | $10^{-12}$ | $0.501$ | $T\ge2.609$（$\gamma_{13373}\approx3\gamma_{3718}$，$\delta=0.00666$） | $T\ge2941$（$\gamma_{13406}\approx2\gamma_{3269}+\gamma_{4665}$，$\delta=6.72\times10^{-6}$） | $T\ge3.054\times10^6$（$\gamma_{13399}\approx\gamma_{3122}+\gamma_{3979}+\gamma_{4085}$，$\delta=6.81\times10^{-9}$） |
    | $10^{-12}$ | $0.503$ | $T\ge1.680$（同上一行） | $T\ge185.2$（$\gamma_{13321}\approx2\gamma_{3682}+\gamma_{3745}$，$\delta=4.16\times10^{-6}$） | $T\ge8.298\times10^5$（$\gamma_{13375}\approx\gamma_{2827}+\gamma_{3828}+\gamma_{4527}$，$\delta=8.03\times10^{-9}$） |

    纵标对一列与已归档说明的定理 10 数值相同，纵标编号也相同。搜索范围：$\eta=10^{-10}$ 时 $\gamma_c$ 取 $\gamma_{3440}$–$\gamma_{3599}$，部分取 $\gamma_1$–$\gamma_{2100}$；$\eta=10^{-12}$ 时 $\gamma_c$ 取 $\gamma_{13250}$–$\gamma_{13449}$，部分取 $\gamma_{2000}$–$\gamma_{7399}$。表中是这些范围里找到的最大值；每个数对所列那一组纵标严格成立。两个三项获胜组（误差 $0.501$）另用 mpmath 的 `zetazero` 独立取纵标重算，结果一致。

**说明（能否恰好取到锐常数）。** 这一问没有做成。下面分开写能证的与不能证的。

- 充分方向（〔推导〕）。推论 14′ 与定理 9 (c) 中 $K(\eta)\to\infty$ 可以任意慢。所以若对某个增长率 $\tau(\eta)$ 有 $n'\log(K+1)+d\log(K'+1)+\log(1/\varepsilon''_K)\le\tau(\eta)$ 对某个 $K=K(\eta)\to\infty$ 成立，读数时刻 $\log T\le\tau(\eta)+O(\log(K/\eta))$ 的显式估计就恰好取到 $\frac12\sqrt L$。条件里的 $\varepsilon''_K$ 没有已知下界，所以这不是无条件结论。
- 必要方向（〔推导〕）。推论 17′ 给出 $T\gtrsim1/\delta_{p,\bar\rho}(\eta)$ 对一切奇数 $p$ 同时成立。无条件地只知道 $\delta\to0$：取 $a_1,\ldots,a_{p-1}$ 后令 $a_p$ 为离 $\gamma_c-\sum_{i<p}a_i$ 最近的纵标，$\delta$ 不超过半个纵标间隙，而间隙趋于零（已归档说明已有结果 4）。所以只能推出 $T\to\infty$，没有多项式或指数的定量下界。
- 启发（〔未核〕，不是证明）。若把纵标当作随机点，$\gamma_c$ 窗口中有 $\asymp a_*\log a_*$ 个纵标，前 $p-1$ 个部分各有 $\asymp a_*\log a_*$ 种取法，最后一个部分由最近纵标决定，$\delta$ 近似均匀分布在半个间隙内。于是 $\delta_{p,\bar\rho}\approx\eta^{p/4}$（差对数因子），$T\gtrsim\eta^{-p/4}$。$C_p-\frac12=(\pi^2/8-1)/(2p^2)\,(1+O(p^{-2}))$（〔浮点〕，A8），常数恰为 $\frac12$ 时 $p$ 可以随 $\eta$ 增大，于是这个启发给出超多项式的 $T$。表中三列的量级与计数一致：对 $\asymp a_*$ 个、$\asymp a_*^2$ 个、$\asymp a_*^3$ 个候选，$\delta$ 分别约为 $10^{-1}$、$10^{-4}$、$10^{-7}$。

**各条的依据。** 定理 13–17、两条引理、命题 16、推论 14′ 与 17′ 都是本文写出的书面证明，没有形式化。第二读者的核对见文末。程序检查证明里的恒等式与常数，在玩具纵标集上把定理 13、14 的估计从头到尾算一遍，并在实际纵标上算出定理 17 的下界（见“运行”）。说明中的启发没有证明。

## 用到的已有结果

1. 已归档说明 `cosine-variance-explicit-estimator.md` 的定理 9 及其证明的第一、二、四步，定理 9 (b) 的折叠均值，定理 10 的两律比较与推论的渐近展开，定理 11 的 $S_p<2(1-p^{-2})^2$。
2. 已归档说明 `cosine-variance-leading-constant.md` 的定理 6 (i) 的两律刻画、轨道闭包论证与 Cauchy–Schwarz 估计。
3. 附录 D.9 的下界 $R\ge(\frac12\sqrt L-o(1))\sqrt\eta$，同已归档说明。
4. 定理 17 后关于 $\delta\to0$ 的一句，用已归档说明已有结果 4（经典黎曼猜想的冻结定理与 Littlewood 的辐角项估计给出纵标间隙趋于零）。Littlewood 的估计按通行表述引用，没有对照原文核对。
5. 程序用 python-flint 按编号隔离纵标。计数与编号的正确性依赖该库的零点隔离算法，本文没有独立核对。

## 证明

**定理 13 (a)。** 分四步。

第一步，组权。$Q>2\max n_\gamma$，所以对 $F_0$ 中的 $\gamma,\gamma'$，$n_\gamma\pm n_{\gamma'}$ 只在 $\gamma=\gamma'$ 且取减号时被 $Q$ 整除。由 $\sum_{r=0}^{Q-1}\cos(2\pi rk/Q)=Q\,[Q\mid k]$，

$$
\sum_r\cos\frac{2\pi rn_\gamma}Q=0,\qquad \sum_r\cos\frac{2\pi rn_\gamma}Q\cos\frac{2\pi rn_{\gamma'}}Q=\frac Q2[\gamma=\gamma'] .
$$

所以 $\sum_r\nu_r=1$，且 $\sum_r\nu_r\cos(2\pi rn_\gamma/Q)=a-aB_\gamma/\beta$。又 $\nu_r\ge\frac{1-a}Q-\frac{2a}{Q\beta}B_{\rm tot}\ge0$。

第二步，组内的几何级数。对 $j\in I_r$ 写 $j=\tilde r+Ql$，$0\le l<N_0$，$\tilde r\in\{1,\ldots,Q\}$。$Qh=2\pi/\omega$。对实数 $\vartheta$，

$$
\Bigl\lvert\sum_{j\in I_r}e^{ijh\vartheta}\Bigr\rvert=\Bigl\lvert\sum_{l=0}^{N_0-1}e^{2\pi il\vartheta/\omega}\Bigr\rvert\le\frac1{\lvert\sin(\pi\vartheta/\omega)\rvert}\le\frac{\omega}{2\operatorname{dist}(\vartheta,\omega\mathbb Z)},
$$

这里用了 $\lvert\sin u\rvert\ge\frac2\pi\operatorname{dist}(u,\pi\mathbb Z)$。不需要 $h$ 小。展开 $Q_j=\sum_mq_me^{ijh\,m\cdot\gamma}$（$m\in\mathbb Z^{F'}$，$\max\lvert m_\gamma\rvert\le K$），$q_0=1$，$\sum_m\lvert q_m\rvert=s^{n'}$。对 $\gamma\in F'$，$Q_j\cos(jh\gamma)$ 的展开中 $\max\lvert m\rvert\le K+1$，零频系数为 $a\cos(\varphi_\gamma+\pi)=-a\cos\varphi_\gamma$。非零的 $m$ 由 $(\mathrm H'_\eta)$ 满足 $\operatorname{dist}(m\cdot\gamma,\omega\mathbb Z)\ge\varepsilon'$。记 $\epsilon_*=s^{n'}\omega/(2N_0\varepsilon')\le\theta\eta/3$，则 $\lvert\frac1{N_0}\sum_{I_r}Q_j-1\rvert\le\epsilon_*$，$\lvert\frac1{N_0}\sum_{I_r}Q_j\cos(jh\gamma)+a\cos\varphi_\gamma\rvert\le\epsilon_*$。与定理 9 第三步相同，组内比值与 $-a\cos\varphi_\gamma$ 相差至多 $3\epsilon_*\le\theta\eta$，分母为正。

第三步，三类纵标。记 $W(x)=\sum_jw_j\cos(jhx)$，$P(x)=\alpha+(\beta/a)W(x)$。
- $\gamma\in F_0$：$jh\gamma=2\pi jn_\gamma/Q$，在 $I_r$ 上恒等于 $2\pi rn_\gamma/Q$（模 $2\pi$）。所以 $W(\gamma)=-\sum_r\nu_r\cos(2\pi rn_\gamma/Q)=-a(1-B_\gamma/\beta)$，没有误差。$P(\gamma)=\alpha-\beta+B_\gamma=\gamma^2$。
- $\gamma\in F'$：$W(\gamma)=-\sum_r\nu_r\cdot(\text{组内比值})$，$\nu\ge0$、$\sum\nu_r=1$，所以 $\lvert W(\gamma)-a\cos\varphi_\gamma\rvert\le\theta\eta$，$\lvert f(\gamma)-P(\gamma)\rvert\le(\beta/a)\theta\eta$。
- $\gamma>X$：$w_j\le0$，$\sum_j\lvert w_j\rvert=\sum_r\nu_r=1$，所以 $\lvert W\rvert\le1$，用定理 9 第二步（$X$ 不变）。

第四步与定理 9 第四步相同：对每个 $\gamma\in\Gamma$，$-\frac\beta a\theta\eta\le\gamma^2-P(\gamma)\le\lambda(\gamma^4-g^4)+\frac\beta a\theta\eta$；噪声项至多 $\frac\beta a\eta\sum_j\lvert w_j\rvert=\frac\beta a\eta$。合计至多 $\frac{\lambda L}2+\frac{(1+\theta)\eta}{8a\lambda}=\frac12\sqrt{(1+\theta)/a}\,\sqrt{L\eta}$。$T=QN_0h=2\pi N_0/\omega$。$\eta\le a/(2(1+\theta))$ 只用于定理 9 第一步的 $\lambda g^2<\frac12$。

**定理 13 (b)。** $h_m=h/q\le c_0\eta^{1/4}$，所以 $\pi/h_m>14$，$M_4/(\pi/h_m-14)^3$ 不超过定理 9 (b) 中的对应项。$q<h/(c_0\eta^{1/4})+1$ 给出 $1/h_m<(1+c_0\eta^{1/4}/h)/(c_0\eta^{1/4})$，所以 $\pi\eta/(2h_m)$ 至多乘以 $1+c_0\eta^{1/4}/h$。其余与定理 9 (b) 相同。

**定理 13 (c)。** 只是代入。条件的等价形式来自 $\beta=(1-2\lambda g^2)^2/(8\lambda)$（定理 9 第一步）。Fejér 核时 $a/(1-a)=K$，$\lambda\approx(1+\frac1K)\sqrt\eta/(2\sqrt L)$，$\beta\approx1/(8\lambda)$，代入得近似形式。

**定理 14。** 记 $\psi_j=jh\Omega\in\mathbb T^d$。

$\nu$ 的性质。$\kappa'\ge0$，$\lvert t_\gamma\rvert\le a(1-\prod_ik'_{n_{\gamma,i}})+aB_\gamma/\beta$，由所设条件 $2\sum_\gamma\lvert t_\gamma\rvert\le1-a$，所以 $\nu\ge(1-a)-2\sum\lvert t_\gamma\rvert\ge0$。$\int\nu=a+(1-a)=1$，因为 $n_\gamma\ne0$。$\nu$ 是实的偶三角多项式。它在 $n_\gamma$ 处的 Fourier 系数是 $\hat\nu(n_\gamma)=a\prod_ik'_{n_{\gamma,i}}+t_\gamma=a(1-B_\gamma/\beta)$：交叉项消失，因为不同的 $\gamma$ 有不同的 $n_\gamma$，且 $n_\gamma\ne-n_{\gamma'}$（否则 $\gamma+\gamma'=0$）。

展开。$\nu(\psi)Q(\phi')=\sum_{l,m}c_{l,m}e^{i(\langle l,\psi\rangle+m\cdot\phi')}$，$\max\lvert l_i\rvert\le\max(K',\nu_{\max})$，$\max\lvert m_\gamma\rvert\le K$，$\sum\lvert c_{l,m}\rvert\le\bigl(a(K'+1)^d+(1-a)+2\sum\lvert t_\gamma\rvert\bigr)s^{n'}\le\sigma s^{n'}$。探针 $x$ 使频率变为 $\langle l,\Omega\rangle+m\cdot\gamma\pm x$。$x=\gamma_0\in F_0$ 时这是 $\langle l\pm n_{\gamma_0},\Omega\rangle+m\cdot\gamma$，系数界 $K'+2\nu_{\max}$ 与 $K$；$x\in F'$ 时是 $\langle l,\Omega\rangle+(m\pm e_x)\cdot\gamma$。由 $(\mathrm H''_\eta)$，零频恰好出现在：分母 $(l,m)=0$，系数 $\hat\nu(0)q_0=1$；$x=\gamma_0$ 时 $m=0$、$l=\mp n_{\gamma_0}$，系数和的一半为 $\hat\nu(n_{\gamma_0})=a(1-B_{\gamma_0}/\beta)$；$x\in F'$ 时 $l=0$、$m=\mp e_x$，系数和的一半为 $a\cos(\varphi_x+\pi)=-a\cos\varphi_x$。非零频率 $\vartheta=h(\cdots)$ 满足 $h\varepsilon''\le\lvert\vartheta\rvert\le h\Phi\le\pi$，所以 $\lvert\frac1N\sum_je^{ij\vartheta}\rvert\le\pi/(N\lvert\vartheta\rvert)\le\pi/(T\varepsilon'')$。记 $\epsilon_*=\pi\sigma s^{n'}/(T\varepsilon'')\le\theta\eta/3$。与定理 9 第三步相同，$W(\gamma_0)$ 与 $-a(1-B_{\gamma_0}/\beta)$、$W(x)$ 与 $a\cos\varphi_x$ 都相差至多 $3\epsilon_*\le\theta\eta$。所以 $F_0$ 上 $\lvert\gamma_0^2-P(\gamma_0)\rvert\le(\beta/a)\theta\eta$，$F'$ 上 $\lvert f-P\rvert\le(\beta/a)\theta\eta$。$w_j\le0$、$\sum\lvert w_j\rvert=1$，所以 $X$ 以上用定理 9 第二步，最后用第四步。方差的版本中，$h=h_m/q$ 与定理 9 (b) 相同，$q$ 用 $\Phi/\pi$ 代替 $(K+1)S_F/\pi$。

**推论 14′。** 关系都支撑在 $F_0$ 上。$\Omega$ 的每个元都是 $F_0$ 的整数组合。若 $\langle l,\Omega\rangle+m\cdot\gamma_{F'}=0$ 且 $m\ne0$，它就是一个涉及 $F'$ 的关系，矛盾；若 $m=0$，则 $l=0$，因为 $\Omega$ 是基。所以对一切 $K,K'$ 有 $\varepsilon''>0$。$\eta$ 小时 $F_0\subset F$。条件的前一半：$1-\prod_ik'_{n_i}\le\sum_i\lvert n_i\rvert/(K'+1)$，所以 $K'+1\ge4a\sum_\gamma\lVert n_\gamma\rVert_1/(1-a)$ 时它至多 $(1-a)/2$；Fejér 核时 $a/(1-a)=K$。后一半：$\beta\to\infty$，所以 $\eta$ 小时 $2aB_{\rm tot}/\beta\le(1-a)/2$。Fejér 核取 $\theta=1/K$ 时 $(1+\theta)/a=(1+\frac1K)^2$，误差项与定理 9 (b)、(c) 相同。$K(\eta)$ 增长足够慢，使 $\eta\le a/(2(1+\theta))$ 与关于 $\beta$ 的条件对每个 $\eta$ 成立。$\log T$ 的式子来自 $T$ 的选取与 $1/h\le\Phi/\pi+1/H+1/h_m$。

**引理 15b。** 约束集是紧的 $(p-1)$ 维环面，最大值存在。设 $\phi$ 是最大点。Lagrange 条件给出 $\sin\phi_i=\mu$ 对一切 $i$ 相同，所以每个 $\phi_i$ 模 $2\pi$ 等于 $u$ 或 $\pi-u$，$u=\arcsin\mu\in[-\frac\pi2,\frac\pi2]$，$\cos u\ge0$。约束是线性的，二阶必要条件是 $\sum_i\cos\phi_i\,x_i^2\ge0$ 对一切 $\sum_ix_i=0$ 成立。取 $x=e_i-e_j$ 得 $\cos\phi_i+\cos\phi_j\ge0$。所以若 $\cos u>0$，至多一个指标取 $\pi-u$。三种情形：
- 全部取 $u$：$pu\equiv s$，值为 $p\cos u$，$u$ 是某个 $(s+2\pi k)/p$，所以值不超过 $p\max_k\cos((s+2\pi k)/p)$。
- 恰一个取 $\pi-u$，$\cos u>0$：值为 $(p-2)\cos u\le p-2$。
- $\cos u=0$：值为 $0$。

$p$ 个点 $(s+2\pi k)/p$ 模 $2\pi$ 间隔 $2\pi/p$，其中一个离 $0$ 不超过 $\pi/p$，所以 $p\max_k\cos((s+2\pi k)/p)\ge p\cos(\pi/p)$。又 $p(1-\cos(\pi/p))\le\pi^2/(2p)\le\pi^2/6<2$，所以 $p\cos(\pi/p)>p-2\ge0$。后两种情形都不是最大点。最大值等于第一种情形中的最大者，也就是 $p\max_k\cos((s+2\pi k)/p)$，并在对角线上取到。

**引理 15a。** 设 $p$ 为奇数，$s=\sum\phi_i$。由引理 15b，$\frac1p\sum\cos\phi_i\le\cos u_+$，$u_+$ 是某个满足 $pu_+\equiv s$ 的数。把每个 $\phi_i$ 加 $\pi$：和变为 $s+p\pi\equiv s+\pi$（$p$ 奇），余弦变号。再用引理 15b，$\frac1p\sum\cos\phi_i\ge-\cos v$，$pv\equiv s+\pi$。令 $u_-=v+\pi$，则 $pu_-\equiv s+\pi+p\pi\equiv s$，$\cos u_-=-\cos v$。所以 $\cos u_-\le\frac1p\sum\cos\phi_i\le\cos u_+$，而 $\cos(pu_\pm)=\cos s$。于是 $\lvert\cos s-\frac1p\sum\cos\phi_i\rvert\le\max_\pm\lvert\cos(pu_\pm)-\cos u_\pm\rvert\le S_p$。对角线 $\phi_i=u$ 上差为 $\cos pu-\cos u$，最大绝对值为 $S_p$。$p$ 为偶数时取 $\phi_i=\pi$，差为 $1-(-1)=2$，而差的绝对值总不超过 $2$。

**定理 15。** 对每组取 $c=c_a=L/(\gamma_c^4-g^4)$，比较 $\mu=(1-c)\delta_g+c\delta_{\gamma_c}$ 与 $\nu=(1-c)\delta_g+\frac cp\sum_i\delta_{a_i}$（重复的部分按重数计）。$\mu$ 的四阶矩恰为 $M_4$；$a_i<\gamma_c$，所以 $\nu$ 的两阶矩都不超过 $\mu$ 的；$\gamma_c\ge23$ 时 $\mu$ 的二阶矩至多 $g^2+L/(\gamma_c^2+g^2)<247$，同定理 10。在任一时刻 $t$，读数之差是 $c\bigl(\cos(t\gamma_c)-\frac1p\sum_i\cos(ta_i)\bigr)$。$t\gamma_c=\sum_ita_i$，由引理 15a，它的绝对值至多 $cS_p$。取 $\eta_c=cS_p/2$，两律能给出同一份报告（取读数的中点），所以任何估计在 $\eta_c$ 下的最坏误差至少是方差之差的一半。直接计算（A3）：

$$
V(\mu)-V(\nu)=cD_1-c^2D_2,\qquad D_1=\gamma_c^2(1-\rho)-2g(\gamma_c-m_1),\qquad D_2=(\gamma_c-m_1)(\gamma_c+m_1-2g).
$$

于是

$$
\frac{V(\mu)-V(\nu)}{2\sqrt{\eta_c}}=\frac12\bigl((1-\rho)\gamma_c^2-2g(\gamma_c-m_1)-cD_2\bigr)\sqrt c\,\sqrt{2/S_p}.
$$

$\gamma_c^2\sqrt c\to\sqrt L$，$2g(\gamma_c-m_1)/\gamma_c^2\to0$，$cD_2=O(\gamma_c^{-2})$。沿这列组，下极限至少 $\frac12(1-\bar\rho)\sqrt{2/S_p}\,\sqrt L$。$\eta_c\to0$，所以 $c_+$ 至少是它。由 Cauchy–Schwarz，$m_2\ge m_1^2=\gamma_c^2/p^2$，即 $\rho\ge p^{-2}$，等号当且仅当各部分相等。常数大于 $\frac12$ 当且仅当 $1-\bar\rho>\sqrt{S_p/2}$。$p=3$ 的区间来自解 $(2x^2+(1-2x)^2)/3=1-\sqrt{S_3/2}$（A5）。

**命题 16 (i)。** $\phi\in\{0,\pi\}^{F_1}$ 写成 $\phi=\pi x$，$x\in\mathbb F_2^{F_1}$。$\phi\in C_1$ 当且仅当 $k\cdot x\equiv0\pmod2$ 对一切 $k\in\Lambda_1$，即 $x\in V$，$V$ 是 $\Lambda_1$ 的模 $2$ 像 $\bar\Lambda$ 的零化子。$\cos\phi=(-1)^x$。符号完备当且仅当 $V\cup(V+\mathbf 1)=\mathbb F_2^{F_1}$。左边至多 $2\lvert V\rvert$ 个元，所以 $\dim\bar\Lambda\le1$。$\dim\bar\Lambda=0$ 时 $V$ 是全空间。$\dim\bar\Lambda=1$、非零元为 $\bar k$ 时，$V=\ker\bar k$ 的余维数为 $1$，$V\cup(V+\mathbf1)$ 是全空间当且仅当 $\mathbf1\notin V$，即 $\bar k\cdot\mathbf1=1$，坐标和为奇数。单个本原关系 $k$ 生成 $\Lambda_1$（实际纵标的关系格是饱和的），某个 $k_i$ 为奇数，所以 $\bar k\ne0$。$\gamma_c=\sum n_i\gamma_{a_i}$ 对应 $k=(1,-n_1,\ldots)$（重复的 $a_i$ 合并），坐标和为 $1-\sum n_i$。程序 A7 对 $2$–$4$ 个纵标、系数绝对值不超过 $3$ 的 $1492$ 个本原关系穷举核对了单个关系的判据。

**命题 16 (ii)。** $\Lambda_1$ 饱和，所以 $\mathbb Z^{F_1}/\Lambda_1$ 无挠，$C_1$ 是连通的环面。由 Kronecker 定理，$\{(t\gamma)_{\gamma\in F_1}:t\in\mathbb R\}$ 的闭包是 $C_1$；在可数集之外的 $h$，$\{(jh\gamma):j\ge1\}$ 的闭包也是 $C_1$（同定理 6 (i) 的证明）。记 $\sigma=\mu-\nu$。读数之差 $\sum_{\gamma\in F_1}\sigma_\gamma\cos\phi_\gamma$ 关于 $\phi$ 连续，所以对一切 $\phi\in C_1$，绝对值至多 $2\eta$。取 $\epsilon=\operatorname{sgn}\sigma$，由符号完备得 $\lVert\sigma\rVert_1\le2\eta$。$\sigma(F_1)=0$，所以 $\sigma^\pm(F_1)\le\eta$。以下与定理 6 (i) 的证明相同：$\sigma^+\le\mu$，$\sigma^-\le\nu$，$(\gamma^2-g^2)^2\le\gamma^4-g^4$，Cauchy–Schwarz 给出 $0\le\int(\gamma^2-g^2)\,d\sigma^\pm\le\sqrt{\eta L}$，Hölder 给出 $0\le\int(\gamma-g)\,d\sigma^\pm\le\eta^{3/4}L^{1/4}$，代入 $V(\mu)-V(\nu)=\int(\gamma^2-g^2)\,d\sigma-(\int\gamma\,d\mu+\int\gamma\,d\nu)\int(\gamma-g)\,d\sigma$。两对互不相交的 $2:1$ 纵标的例子：$\bar\Lambda$ 由 $(0,1,0,0)$ 与 $(0,0,0,1)$ 张成，维数为 $2$（A7）。

**定理 17。** 设 $T\delta<2\eta/c_E-S_p$。取 $c\in(c_E,c_a)$ 足够接近 $c_E$，使 $c(S_p+T\delta)<2\eta$。比较定理 15 中的 $\mu,\nu$。$c<c_a$ 使 $\mu$ 的四阶矩小于 $M_4$；$a_i\le\gamma_c$ 使 $\nu$ 的两阶矩都不超过 $\mu$ 的，这里不能像定理 15 那样由精确关系推出，所以写进假设；二阶矩的界同定理 15。时刻 $t\le T$ 处，

$$
\Bigl\lvert\cos t\gamma_c-\frac1p\sum_i\cos ta_i\Bigr\rvert\le\Bigl\lvert\cos t\gamma_c-\cos\bigl(t\textstyle\sum_ia_i\bigr)\Bigr\rvert+\Bigl\lvert\cos\bigl(t\textstyle\sum_ia_i\bigr)-\frac1p\sum_i\cos ta_i\Bigr\rvert\le t\delta+S_p,
$$

第二项用引理 15a。所以两律读数相差至多 $c(S_p+T\delta)<2\eta$，能给出同一份报告。$V(\mu)-V(\nu)=cD_1-c^2D_2$ 在 $(0,D_1/(2D_2)]$ 上递增，$c_a\le D_1/(2D_2)$，所以半个方差差大于 $\frac12(c_ED_1-c_E^2D_2)=E$，与最坏误差至多 $E$ 矛盾。三个部分都是 $b$ 时，$m_1=b$，$m_2=b^2$，$D_1=D_2=(\gamma_c-b)(\gamma_c+b-2g)=P$，$c_E$ 与定理 10 相同。

**推论 17′。** 这些组满足 $m_1=(\gamma_c\pm\delta)/p$，$\delta\le D_0$。所以 $D_2=\gamma_c^2(1-p^{-2})(1+O(1/\gamma_c))$，$D_1=\gamma_c^2(1-\rho)(1+O(1/\gamma_c))$；$1-\rho\ge\sqrt{S_p/2}$ 有正下界，$O$ 一致。$E=(\frac12+\varepsilon)\sqrt{L\eta}$，$8ED_2/D_1^2=O(\eta)$，所以 $c_E=(2E/D_1)(1+O(\eta))$。$c_a=(L/\gamma_c^4)(1+O(\gamma_c^{-4}))$。条件 $c_E<c_a$ 等价于 $\gamma_c^2<\frac{L(1-\rho)}{2E}(1+O(1/\gamma_c))$。$\rho\le\bar\rho$ 时右边至少 $a_*^2(1+O(1/\gamma_c))$，而 $\gamma_c\le(1-\varrho_\eta)a_*$，$\varrho_\eta a_*\to\infty$，所以 $\eta$ 小时条件成立。$c_a\to0$，$D_1/(2D_2)\to(1-\rho)/(2(1-p^{-2}))>0$，所以 $c_a\le D_1/(2D_2)$。$\gamma_c\ge23$。于是定理 17 适用，且

$$
\frac{2\eta}{c_E}=\frac{\eta D_1}E(1+O(\eta))\ge\frac{\eta(1-\bar\rho)\gamma_c^2}{E}(1-o(1))\ge(1+\kappa)^{-\xi}\frac{\eta(1-\bar\rho)a_*^2}E(1-o(1))=S_p(1+\kappa)^{1-\xi}(1-o(1)),
$$

最后一步用 $\eta(1-\bar\rho)a_*^2/E=(1-\bar\rho)^2/(2(\frac12+\varepsilon)^2)=S_p\bar C^2/(\frac12+\varepsilon)^2$。代入定理 17 即得。关于一族估计的那句话：最坏误差为 $(\frac12+o(1))\sqrt{L\eta}$ 时，对固定的 $\varepsilon$，$\eta$ 小后误差至多 $(\frac12+\varepsilon)\sqrt{L\eta}$，推论适用。

## 复核

作者用两种方式核对了关键常数：$S_p$ 用 mpmath 求根与 sympy 求 $T_p(x)-x$ 导数的根两种算法，$p=3,5,7,9,11$ 相差小于 $10^{-30}$（S2）；定理 15 的极限常数用解析式与 40 位直接计算两种方式（A4、S6）；定理 13 中 $W$ 在 $F_0$ 上的值用浮点闭式、逐项求和与 30 位 mpmath 三种方式（T4）；定理 17 的下界用浮点搜索与 40 位重算两种方式（U）。

## 没有做成的与剩下的问题

1. **恰好取到锐常数的读数时刻。** 见“说明”。上界方面，推论 14′ 与定理 9 (c) 依赖 $\varepsilon''$、$\varepsilon_F$，它们没有已知下界。下界方面，推论 17′ 只给出 $T\gtrsim1/\delta_{p,\bar\rho}(\eta)$，无条件只能推出 $T\to\infty$。随机模型的启发给出超多项式的必要增长，没有证明。“常数恰为锐常数”与“$T$ 多项式或指数增长”之间的定量不相容，没有证出。一个可能的入口（〔未核〕）：二阶矩是律的线性泛函，而合规律组成凸集。最优恢复理论里有这样的经典结论：凸集上线性泛函在有界噪声下的最优最坏误差，等于两律比较所得差值上确界的一半，并且可由仿射估计取到。本文没有查对原文，也没有核对它在这里的条件。若它适用，二阶矩部分的读数时刻必要条件就完全由两律比较决定，定理 17 只是其中一族。
2. **全局的“没有增益”。** 命题 16 (ii) 只说单个符号完备的块。多个块并在一起时符号完备不保持，所以没有得到“只有偶数和关系时 $c_+=\frac12\sqrt L$”这样的结论。也没有证明奇数和关系是唯一能抬高 $c_+$ 的关系。
3. **结构常数。** 对单个关系块，可以定义两律比较所能达到的最大常数 $K_{\rm struct}=\sup\frac G2\sqrt{2/\Phi}$（$G=\sum\tau_iy_i^2$，$\Phi=\sup_{\phi\in C}\lvert\sum\tau_i\cos\phi_i\rvert+\lvert\sum\tau_i\rvert$，在两条四阶矩约束下取上确界）。浮点优化（网格加 Nelder–Mead，每种结构 12 个起点）得到：单个纵标 $0.5$，$3:1$ 为 $0.506568\approx J^*$，$5:1$ 为 $0.503831\approx C_5$，$2:1$、$3:2$、$5:3$、$\gamma_c=\gamma_a+\gamma_b$、$2\gamma_c=\gamma_a+\gamma_b$、$3\gamma_a=\gamma_b+\gamma_c$ 都约为 $0.5$，$\gamma_c=2\gamma_a+\gamma_b$ 的最优点退化到 $\gamma_a\approx\gamma_b\approx\gamma_c/3$，值 $0.506556$。这些只是〔浮点〕观察，最优化可能没有找到全局最大。没有证明 $J^*$ 是一切关系块的上确界（已归档定理 6 (iii) 给出的 $c_+\le J^*\sqrt L$ 是关于 $c_+$ 的，与单块结构常数是两回事）。
4. **步长。** 定理 13 的二阶矩部分用固定步长 $2\pi/(Q\omega)$，不必 $h\to0$；但方差还需要均值，均值的折叠估计仍用 $h_m\asymp\eta^{1/4}$。问题框里“实际纵标是否也迫使 $h=O(\eta^{1/4})$”仍然开放。一条线索（〔未核〕，没有写成证明）：把折叠均值换成对 $\min(G,M_1)$（$M_1\asymp\eta^{-1/4}$）的同类核估计，截断偏差由四阶矩控制在 $O(M_4/M_1^3)$，噪声项是 $O(M_1\eta)$，合计也是 $O(\eta^{3/4})$；它可以与二阶矩用同一个固定步长。若这条线索成立，关系秩有限时步长不必趋于零。$d\ge2$ 时还要把定理 14 证明里“$h\Phi\le\pi$”的 Weyl 估计换成定理 13 第二步那种到 $(2\pi/h)\mathbb Z$ 的距离。

## 运行

程序在目录 `cosine-variance-finite-rank-and-odd-relations-check/`：`run_check.py`（主程序）调用 `check_part_s.py`、`check_part_t.py`、`check_part_u.py`。在该目录运行 `python3 -B run_check.py`，约 4 分钟，每项一行，最后一行是 `RESULT: as stated` 或 `RESULT: FAILED`，失败时退出码为 $1$。只用 Python 标准库、sympy、mpmath、numpy、scipy 与 python-flint。

- A：证明中的恒等式。定理 13 组权的 Fourier 值（50 位）；非负条件与一个违反条件的变异；定理 17 的方差恒等式（sympy 精确，$p=3,5$）；定理 15 的极限（40 位）；$p=3$ 的门槛与区间（sympy 精确根式）；引理 15b 中的不等式；命题 16 (i) 的穷举；$C_p-\frac12$ 的渐近式。
- S：引理 15b（BFGS，多起点）与 15a（局部最大与 Monte Carlo）；$S_p$ 与 $C_p$ 两种算法；偶数 $p$ 的对照；符号型样；定理 15 在一个假想的精确三项关系上的数值。
- T：定理 13 在三个玩具集上（$F_0=\{g,3g\}$、$\{g,\frac53g\}$、$\{g,2g\}$，$F'=\{\gamma_{30},\gamma_{90}\}$，$X$ 以上取实际纵标到 $\gamma_{1500}$）从头到尾计算：组权、$F_0$ 上的精确值、$F'$ 上的误差、全部点上的带状不等式、线性规划求最坏误差。对照：去掉 Fourier 修正、全部权放在余数 $0$、定理 9 的非负乘积核。定理 14 在 $d=2$ 的玩具集（$F_0=\{g,\gamma_2,g+\gamma_2\}$）上计算，$X$ 以上的纵标取最坏的 $W=\pm1$。
- U：$\eta=10^{-10}$ 时在实际纵标上求定理 17 的最大下界（三种形状），浮点搜索、40 位重算。`python3 -B check_part_u.py --deep` 另算 $\eta=10^{-12}$。

## 第二读者的核对

第二读者读了全文，做了下面几件事。

**逐步重算的部分。**

- 定理 13：组权的两条求和公式，$\sum_r\nu_r=1$ 与 $\nu_r\ge0$ 的条件；$F_0$ 上 $W(\gamma)=-a(1-B_\gamma/\beta)$ 与 $P(\gamma)=\alpha-\beta+B_\gamma=\gamma^2$；组内几何级数的界与 $\epsilon_*\le\theta\eta/3$；$F'$ 上移相 $\pi$ 的核与负权合起来给出 $W(\gamma)\approx a\cos\varphi_\gamma$；权非正、绝对值之和为 $1$；误差合计与定理 9 第四步一致；$T$ 的界。
- 定理 14：$\nu\ge0$、$\int\nu=1$、$\hat\nu(n_\gamma)=a(1-B_\gamma/\beta)$；频率系数的范围 $K'+2\nu_{\max}$ 与 $K+1$；系数绝对值之和不超过 $\sigma s^{n'}$；零频项的三种情形。
- 引理 15b 的二阶条件、三种情形与 $p\cos(\pi/p)>p-2$；引理 15a 中把每个相位加 $\pi$ 的论证。
- 定理 15：$\mu$ 的四阶矩恰为 $M_4$，$V(\mu)-V(\nu)=cD_1-c^2D_2$，极限常数，$p=3$ 的门槛与区间。
- 命题 16 (i) 的计数论证与 (ii) 的 $\lVert\sigma\rVert_1\le2\eta$。
- 定理 17 的反证法与推论 17′ 的首项。

**补上的一条假设。** 定理 17 原来的陈述没有写 $a_i\le\gamma_c$。精确关系 $\gamma_c=\sum_ia_i$ 下它自动成立，近关系下不然：某个 $a_i$ 大于 $\gamma_c$ 时，$\nu$ 的四阶矩可以超过 $M_4$，两律比较就不合规。现在定理 17 的陈述、推论 17′ 中的最小值与证明都写明了这条假设。表中各组都满足它，数值不变。

**没有重做的部分。** 定理 6 (i)、定理 9、定理 10、定理 11 沿用已归档说明。定理 13 (b) 与定理 14 的方差版本只核对了它们与定理 9 (b) 的差别。推论 14′ 中 $\log T$ 的式子与推论 17′ 中 $o(1)$ 的一致性只读过，没有逐项重推。$\eta=10^{-12}$ 的两行与误差 $0.503\sqrt{L\eta}$ 的两行没有重算。“说明”中的启发与“没有做成的”各条不是证明，也没有核对。

**另写的程序。** 检查目录里的 `second_reader.py` 只从陈述出发，不引用上面的程序；运行 `python3 -I second_reader.py`，用到 mpmath 与 numpy。

1. 定理 13 的组权在四组参数上（30 位）：和为 $1$、非负，$F_0$ 上 $P(\gamma)=\gamma^2$。
2. 一个从头到尾的小例子：$F_0=\{g,3g\}$，一个自由纵标 $\gamma_2$，$K=1$，$\eta=10^{-5}$，$Q=7$，$N=1400000$。测点数比定理要求的少，所以只与按实际 $N_0$ 算出的 $3\epsilon_*$ 比较：$F_0$ 上精确；自由纵标处偏差 $5.24\times10^{-6}$，在 $3\epsilon_*=5.89\times10^{-4}$ 之内；权非正，绝对值之和为 $1$。
3. 引理 15a：$p=3,5,7$ 时随机取点再做坐标上升，没有超过 $S_p$，并逼近它；$S_3=8/(3\sqrt3)$。
4. 方差恒等式在 200 组随机参数上成立；门槛 $0.1226173$ 与区间 $(0.257484,0.409183)$。
5. 单个本原关系的奇偶判据在 1492 个系数向量上成立。
6. 用 mpmath 的 `zetazero` 取纵标，按定理 17 的式子重算 $\eta=10^{-10}$、误差 $0.501\sqrt{L\eta}$ 的两格：三项近关系给出 $T\ge18533.8$（$\delta=1.063\times10^{-7}$），纵标对给出 $T\ge0.22531$（$\delta=0.07031$）。

**重跑。** 主程序 `run_check.py` 在检查目录里重跑：30 行全部 `[ok]`，末行 `RESULT: as stated`，退出码 0，用时约 100 秒。`second_reader.py` 的六项全部通过，末行 `RESULT: all as stated`。
