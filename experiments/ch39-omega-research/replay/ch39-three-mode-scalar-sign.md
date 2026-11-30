# 三模曲面上欧氏宇宙学常数的符号

设 $X=\Sigma_3\times T^2$，其中 $\Sigma_3$ 是闭、连通、可定向的亏格三曲面。取圆球标量曲率为正的约定。若任意光滑 Riemannian 度量 $g$ 满足

$$
\operatorname{Ric}_g-\tfrac12 s_g g+\Lambda g=\kappa T,
\qquad \operatorname{tr}_g T=0,\qquad \Lambda\ \text{为常数},
$$

则 $\Lambda<0$。四维取迹给出 $s_g-2s_g+4\Lambda=0$，即 $s_g=4\Lambda$。以下先在固定乘积复结构上证明，再在光滑拓扑上证明。所用三模模型取 $T^2$ 为对偶椭圆曲线的底层实流形。[原三模连续模型](https://github.com/the-omega-institute/trureturing-experiments/blob/2d81a7a7fd2af6d697a893843e3f8232fa0c3749/experiments/ch39-omega-research/replay/ch39-shell-three-unpaired-zero-modes.md)

## 1. 固定复结构上的 Kähler 证明

取两因子定向的二次整上同调正生成元，拉回后分别记为 $\alpha,\beta$。用乘积复取向，有 $\alpha^2=\beta^2=0$ 且 $\langle\alpha\beta,[X]\rangle=1$。全纯切丛按两因子直和分裂，故

$$
c_1(T^{1,0}X)=\chi(\Sigma_3)\alpha+\chi(T^2)\beta=-4\alpha .
$$

对任意与此固定复结构相容的 Kähler 度量，记 Kähler 形式为 $\omega$，Ricci 形式为 $\rho(U,V)=\operatorname{Ric}(JU,V)$。在酉标架下，若两个复方向上的 Ricci 特征值为 $r_1,r_2$，则 $s=2(r_1+r_2)$，而 $\rho\wedge\omega=(r_1+r_2)dV$，其中 $dV=\omega^2/2$。由 $[\rho]=2\pi c_1(T^{1,0}X)$ 得

$$
\int_X s\,dV=2\int_X\rho\wedge\omega
=4\pi\,\langle c_1(T^{1,0}X)\smile[\omega],[X]\rangle
=-16\pi\int_{\{p\}\times T^2}\omega<0 .
$$

最后一步使用 $\alpha$ 的 Poincaré 对偶是环面切片，且 $\omega$ 限制到该全纯曲线是其正面积形式。度量可含混合项，也可有非恒标量。若满足上述 Einstein 方程，$\Lambda=-4\pi\int_{\{p\}\times T^2}\omega/\operatorname{Vol}(X,g)$。

## 2. 任意光滑度量上的正标量障碍

### 有限覆盖和扭曲线丛

任取正整数 $k,n$。用满射 $\pi_1(\Sigma_3)\to H_1(\Sigma_3;\mathbb Z)\to\mathbb Z\to\mathbb Z/k$ 的核构造连通 $k$ 次循环覆盖 $p_k:\Sigma_{1+2k}\to\Sigma_3$。亏格由欧拉数 $-4k$ 得到。环面取乘 $n$ 覆盖 $q_n$，次数为 $n^2$。记乘积覆盖为 $P:X_{k,n}\to X$。

固定一个参考乘积度量 $h=h_\Sigma\oplus h_T$。基底面积为 $A_\Sigma,A_T$，面积形式归一为 $\eta_\Sigma=dA_\Sigma/A_\Sigma$、$\eta_T=dA_T/A_T$。在覆盖上用各投影拉回下列二形式：

$$
a_k=\frac{p_k^*\eta_\Sigma}{k},\qquad
b_n=\frac{q_n^*\eta_T}{n^2}.
$$

它们在各自覆盖因子上的积分均为 $1$，所以代表二次整上同调类 $\alpha_k,\beta_n$。有
$\alpha_k^2=\beta_n^2=0$、
$\langle\alpha_k\beta_n,[X_{k,n}]\rangle=1$；
$P^*\alpha=k\alpha_k$、$P^*\beta=n^2\beta_n$，故拉回两原生成元的交数为 $kn^2$。
取一条辅助线丛 $M_{k,n}$，由两个覆盖因子上的度一酉线丛拉回张量得到，故 $c_1(M_{k,n})=\alpha_k+\beta_n$。选酉联络满足 $\nabla_M^2=-iF$，其中 $F=2\pi(a_k+b_n)$；按 $c_1=[i\nabla_M^2/(2\pi)]$ 的约定，此联络可由任一初始酉联络加全局虚值一形式得到，因为目标曲率与初始曲率之差是恰当形式。此线丛只用于指标障碍。

### 指标和曲率上界

两个定向曲面均为 spin，因为 $w_2$ 是偶数 Euler 类的模二约化，乘积也为 spin。各因子切丛的 $p_1=e^2=0$，故 $p_1(TX_{k,n})=0$，从而 $\widehat A$ 的四次项 $-p_1/24=0$。对乘积取向，Atiyah–Singer 公式给出

$$
\operatorname{ind}D^+_{M_{k,n}}
=\Big\langle \tfrac12(\alpha_k+\beta_n)^2-\tfrac1{24}p_1(TX_{k,n}),[X_{k,n}]\Big\rangle
=1 .
$$

反向取向的指标为 $-1$。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970717)

若原度量 $g$ 满足 $s_g>0$ 处处，紧致性给出 $s_0=\min_X s_g>0$ 以及 $g\ge m h$ 的常数 $m>0$。写 $g'=P^*g,\ h'=P^*h$。由于 $P$ 是局部微分同胚，$g'\ge m h'$，且 $s_{g'}=P^*s_g\ge s_0$。二形式的诱导范数满足 $|\theta|_{g'}\le m^{-1}|\theta|_{h'}$，因为两条协向量方向各贡献一个 $m^{-1/2}$ 的上界。参考度量下 $|a_k|_{h'}=1/(k A_\Sigma)$、$|b_n|_{h'}=1/(n^2 A_T)$。

在 $g'$ 的正交标架中，扭曲 Lichnerowicz 公式为

$$
D_M^2=\nabla^*\nabla+\tfrac14s_{g'}+\mathcal R^M,\qquad
\mathcal R^M=\sum_{i<j} c(e^i)c(e^j)\nabla_M^2(e_i,e_j)=-i\,c(F).
$$

和式已取 $i<j$。对实简单二形式 $\theta$，以 $g'$ 的正交余标架写成 $\theta=\lambda e^1\wedge e^2$，则 $\|c(\theta)\|_{\mathrm{op}}=|\lambda|=|\theta|_{g'}$。两因子面积形式在任意度量下都仍是简单二形式，故

$$
\|\mathcal R^M\|_{\mathrm{op}}
\le \frac{2\pi}{m}\left(\frac1{k A_\Sigma}+\frac1{n^2 A_T}\right).
$$

选择 $k>16\pi/(mA_\Sigma s_0)$ 和 $n^2>16\pi/(mA_T s_0)$，使右侧严格小于 $s_0/4$。对扭曲旋量积分上式得 $D_M$ 无核，于是两个手征核都为零，与指标 $1$ 矛盾。这里 $s_0,m$ 只依赖原度量与固定参考度量，即使 $g$ 混合两个切空间，也适用同一估计。[Gromov–Lawson 的小曲率扭曲 Dirac 方法](https://www.numdam.org/item/PMIHES_1983__58__83_0/)

例如，取参考曲面曲率 $-1$，由 Gauss–Bonnet 得 $A_\Sigma=8\pi$，取单位面积平坦环面。若待排除度量满足 $s_0\ge1,\ g\ge h/2$，取 $k=8,n=12$，总次数为 $1152$。曲率项的上界为 $1/16+\pi/36<151/1008$，故 $s_{g'}/4+\mathcal R^M$ 的最小特征值大于 $101/1008$。有理上界使用 $\pi<22/7$，后者可由正积分 $\int_0^1 x^4(1-x)^4/(1+x^2)\,dx=22/7-\pi$ 得到。

### 零标量曲率及一般度量的范围

若 $s_g\equiv0$，在闭流形上运行短时间非归一化 Ricci 流 $\partial_t g=-2\operatorname{Ric}$。标量满足

$$
(\partial_t-\Delta_{g(t)})s=2|\operatorname{Ric}|^2 .
$$

弱最大原理保持 $s\ge0$。若初始 $\operatorname{Ric}$ 在某点非零，则该点 $\partial_t s|_{t=0}>0$，因为初始 $s$ 恒为零。连通性与强最大原理使 $s$ 在稍后正时间处处为正，与覆盖障碍矛盾。[Hamilton 的 Ricci 流短时存在及标量演化](https://doi.org/10.4310/jdg/1214436922)

若 $\operatorname{Ric}\equiv0$，Bochner 恒等式对调和一形式积分给出 $\int_X|\nabla\xi|^2=0$，所以 $\xi$ 平行。平行一形式由一点的值决定，Hodge 定理给出 $b_1(X)\le\dim X=4$。Künneth 公式却给出 $b_1(X)=2\cdot3+2=8$。因此 $s\equiv0$ 也不可能。

同一个强最大原理还排除 $s\ge0$ 且某点 $s>0$，所以每个光滑度量都至少有一点 $s<0$。当 $s=4\Lambda$ 时，这就强制 $\Lambda<0$。非恒标量可以变号。例如取上述曲率 $-1$ 的曲面与平坦单位方环面的乘积 $h$，令 $u=1+\tfrac12\cos(2\pi x)$，其中 $x$ 是环面的一条周期 $1$ 坐标。四维共形变换给 $s_{u^2h}=u^{-3}(-6\Delta_h u-2u)$，这里 $\Delta_h=\operatorname{div}_h\operatorname{grad}_h$。分子在 $x=0$ 为 $12\pi^2-3>0$，在 $x=1/2$ 为 $-12\pi^2-1<0$。

## 3. 已知欧氏解和第四问

已知负 $\Lambda$ 的乘积解借助独立的环面 Maxwell 通量。对曲率为 $B=b\,dA_T$ 的第二条线，$b=2\pi N/A_T$，其中 $N\in\mathbb Z\setminus\{0\}$。原三模的混合场在该乘积度量上应力为零，独立场的应力为 $\tfrac12 b^2\operatorname{diag}(-1,-1,1,1)$。令 $K_T=0,\ K_\Sigma=2\Lambda=-\kappa b^2$ 就满足 Einstein 方程的两个块。取 $\kappa=1,\ A_T/(2\pi)=2,\ N=3,\ A_\Sigma/(2\pi)=16/9$，得到 $b=3/2,\ K_\Sigma=-9/4,\ s=-9/2,\ \Lambda=-9/8$。这些是同一拓扑上的具体解和外加通量条件。同一几何线加一个横向通量量子时也有负 $\Lambda$ 的剪切度量解，两个手征核维数为 $(3,0)$。[单场剪切解](ch39-three-mode-kaehler-gravity-obstruction.md)[已知 Einstein–Maxwell 解及零应力障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/2d81a7a7fd2af6d697a893843e3f8232fa0c3749/experiments/ch39-omega-research/replay/ch39-three-mode-einstein-maxwell.md)

第四问要求的是四维洛伦兹无鬼自旋二连续极限、绝对牛顿标度及辐射稳定的微正暗能量，三项仍开放。这里的标量障碍适用于该闭四维拓扑上的正定度量，并通过无迹物质和常数 $\Lambda$ 的方程取迹约束欧氏解。[第四问原文](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105)

## 4. 复算

~~~sh
python3 ch39-three-mode-scalar-sign.py
~~~

脚本用 Python 标准库精确复算三个覆盖样例的交数、Chern 平方和 Dirac 指标，核对具体覆盖的有理曲率界、已知负 $\Lambda$ 解的系数及 $b_1=8$。覆盖族和任意度量的结论由上面的书面证明给出。[复算脚本](ch39-three-mode-scalar-sign.py)
