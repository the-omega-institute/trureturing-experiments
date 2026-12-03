# 任取有限枚实际黎曼零点，正固有时混合的两项逆矩仍有统一差距

设 $F(s)=\int e^{-st}\,d\nu(t)$，其中 $\nu$ 是概率测度。选取任意有限批实际临界线零点 $1/2+i\gamma_i$，$\gamma_i>0$，测量 $F(0)=1$ 和 $F(\gamma_i^2)$。无量纲约定取 $q=1$。对每批采样点，存在同一对支撑在 $[1,\infty)$ 的正概率混合，在所有测量上完全一致，同时满足

$$
F_+(1)-F_-(1)>0.1976,\qquad
M_2(\nu_+)-M_2(\nu_-)>0.4074,\qquad
M_3(\nu_+)-M_3(\nu_-)>0.4045,\qquad
M_j(\nu)=\int t^{-j}\,d\nu(t).
$$

这些是同一数据纤维内可实现的保守下界。量词是每批采样点存在一组共同数据及其见证。见证也可取成有限原子混合。证据为手工证明加精确有理数证书，覆盖任意有限采样数。

## 实际零点的总预算

令 $\xi(z)=\tfrac12z(z-1)\pi^{-z/2}\Gamma(z/2)\zeta(z)$。用一阶 Hadamard 乘积 $\xi(z)=\tfrac12e^{Bz}\prod_\rho(1-z/\rho)e^{z/\rho}$，$B=\xi'(0)/\xi(0)$，零点按实际重数计。把对数导数在 $z=1$ 求值，利用 $\xi(1-z)=\xi(z)$ 及零点集在 $\rho\mapsto1-\rho$ 下的不变性，得到

$$
-B=B+\sum_{\rho}\left(\frac{1}{1-\rho}+\frac{1}{\rho}\right),
\qquad
\sum_\rho\operatorname{Re}(1/\rho)=-B
=1+\frac{\gamma_{\rm E}}2-\log(2\sqrt{\pi}).
$$

组合后的对数导数级数绝对收敛。逐项拆开实部也成立，因为 $0<\operatorname{Re}\rho<1$ 且 $\sum_\rho|\rho|^{-2}<\infty$。最后一式在 $z=1$ 展开 $(z-1)\zeta(z)=1+\gamma_{\rm E}(z-1)+O((z-1)^2)$ 并用 $\psi(1/2)=-\gamma_{\rm E}-2\log2$ 得出。每对临界线共轭根贡献 $1/(\gamma^2+1/4)$，其余根的实部贡献为正。因此所有正临界线零点的这项总和至多为 $-B$。这一步对实际临界线零点无条件成立。[Titchmarsh, *The Theory of the Riemann Zeta-Function*, 2nd ed., 1986, §2.12](https://dlmf.nist.gov/bib/T#bib2255) · [DLMF ξ 函数与反射](https://dlmf.nist.gov/25.4#E4) · [ζ 的 Laurent 展开](https://dlmf.nist.gov/25.2#E4) · [半整数 ψ 值](https://dlmf.nist.gov/5.4#E15)

记 $C=29/1250$。复算证明 $-B<C$，从而每枚采样平方 $a=\gamma^2$ 都满足 $a>1/C-1/4>42$。所用欧拉常数上界为 $H_n-\log n-1/[2(n+1)]$。事实上，$H_n-\log n-\gamma_{\rm E}$ 是从 $k=n$ 起的 $\log(1+1/k)-1/(k+1)$ 之和。每项等于 $\int_k^{k+1}(1/x-1/(k+1))\,dx$，至少为 $1/[2(k+1)^2]$。再以积分下界求和即可。程序取 $n=64$，用正项反双曲正切级数给对数取下界，并用 Machin 公式和交错级数给 $\pi$ 取下界。

## 保持全部采样的概率混合

初始坐标为 $u\ge0$。在 $L^2(e^{-u}\,du)$ 中用 $v_a(u)=e^{-au}$，取 $V=\operatorname{span}\{v_0,v_{a_1},\ldots,v_{a_N}\}$，令 $r=v_1-\operatorname{proj}_V v_1$。Gram 矩阵为 $G_{ab}=1/(1+a+b)$。令 $H(s)=\int_0^\infty e^{-su}r(u)e^{-u}\,du$。正交性给出 $H(0)=H(a_i)=0$。$H$ 的分母为 $(s+2)(s+1)\prod_i(s+a_i+1)$，在 $s=-2$ 的留数是 $1$，且分子次数小于分母次数。这些条件确定

$$
p(s)=\frac{s}{2(s+1)(s+2)},\qquad
A_N=\prod_i\frac{a_i-1}{a_i+2},\qquad
H(s)=p(s)A_N\prod_i\frac{a_i-s}{a_i+s+1}.
$$

所以精确的 Cauchy Gram 距离是 $D_N=\|r\|=\sqrt{H(1)}=A_N/(2\sqrt3)$。空采样时两项乘积均为 $1$。同一高度重复读值时只保留一次。若还给定重数 $m_a$ 所对应的导数 $F^{(j)}(a)$，$0\le j<m_a$，则在 $V$ 加入 $u^j e^{-au}$。$H$ 在 $a$ 至少有 $m_a$ 阶零点，在 $-a-1$ 至多有 $m_a$ 阶极点，故上述公式将该因子按 $m_a$ 次相乘。只要 $m_a$ 不超过实际零点重数，零点预算仍成立。此论证不要求零点是单根。

令 $d\eta(u)=r(u)e^{-u}\,du$，取其正、负部分。$H(0)=0$ 说明两部分同质量 $m>0$，由 Cauchy–Schwarz 得 $2m=\int|r|e^{-u}\,du\le D_N$。分别除以 $m$ 并以 $t=1+u$ 推送为 $\nu_+$ 和 $\nu_-$。差函数为 $e^{-s}H(s)/m$。乘上 $e^{-s}$ 保留函数值和导数约束所需的零点阶数。由于 $\prod_i(1-x_i)\ge 1-\sum_i x_i$ 对 $0\le x_i\le1$ 成立，$A_N\ge1-3C$。从而

$$
F_+(1)-F_-(1)
=\frac{e^{-1}D_N^2}{m}
\ge\frac{A_N}{e\sqrt3}
\ge\frac{1-3C}{e\sqrt3}>0.1976.
$$

若需要严格有限项，分别把两测度的 $N$ 个采样读数（或含重数的导数读数）及 $F(1),M_2,M_3$ 看成一个 $\mathbb R^{N+3}$ 中的期望向量。它属于读数向量的凸包。理由是它先属于闭凸包，若在相对边界上，支持超平面给出的非负间隙期望为零，故可把测度限制在该超平面内并降维。最后相对内点落在凸包中。由 Carathéodory 定理，每个见证可压成至多 $N+4$ 个有限位置的原子，保持全部读数和差距。

## 同一对见证的逆矩差

平移一单位保证两种逆矩都有限。用 Gamma 积分并交换有限积分，得到

$$
M_j(\nu_+)-M_j(\nu_-)=
\frac{A_N}{m}\int_0^\infty
\frac{s^{j-1}e^{-s}}{(j-1)!}\,p(s)\prod_i\frac{a_i-s}{a_i+s+1}\,ds .
$$

在 $0\le s\le42$，乘积非负。在 $0\le s\le8$，乘积还有下界 $1-(2s+1)C$，因为每因子为 $1-(2s+1)/(a_i+s+1)$。对全部 $s\ge0$，各因子绝对值至多为 $1$，且 $p(s)\le1/2$。令 $T_j(s)=e^{-s}\sum_{k=0}^{j-1}s^k/k!$。在 $[0,8]$ 的每个半单位区间 $[l,h]$，$p$ 的最小值在端点之一，因为 $p'$ 的符号由 $2-s^2$ 决定。于是积分有下界

$$
\sum_{[l,h]} \min(p(l),p(h))\,[1-(2h+1)C]\,[T_j(l)-T_j(h)]
-\frac12 T_j(42).
$$

末项扣除了 $42$ 以后的全部可能负贡献。复算用 $e^{1/2}$ 的 Taylor 级数及正项余量夹定两端指数值。下界为正，故可用 $A_N/m\ge4\sqrt3$，分别得到 $j=2$ 时的 $0.4074$ 和 $j=3$ 时的 $0.4045$。两项对应四维热核展开中曲率与体积固有时积分的形状因子，物理系数还取决于场谱、符号、尺度及重整化处方。

## 复算与第四问的范围

从公开实验仓根目录运行以下命令。脚本只需 Python 3 标准库，数值判定全用有理数。解析边界使用真实 $\xi$ 零点总和，无需下载零点表。

```sh
python3 experiments/ch39-omega-research/replay/ch39-rh-uniform-proper-time-gap.py
```

假设裸素数钟能给出 $F(\gamma_i^2)$，即使给出任意有限批无误差读数，仅有正性与单位归一化仍不足以在全体混合中辨识曲率、体积固有时因子。上述差距也给出相应重建最坏误差至少为差距的一半。要将此结论用于原第四问，仍需由同一微观作用推导钟读数到 $F$ 的映射，以及进一步约束混合的动力学。四维 Lorentz 自旋 2 极限、绝对牛顿常数与辐射稳定真空能各有独立的待验证义务。[原书第四问及其固定版本](https://github.com/the-omega-institute/trureturing-books/blob/3bc1824d0da05e5b5126eaf2f5cf78dc85a43765/books/omega-unification/en/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)
