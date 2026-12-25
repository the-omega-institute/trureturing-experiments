# 一对阶梯表的极限带宽：零点矩下界

结论先说：对每个整数 $\mathcal L\ge2$，每张长为 $\mathcal L$ 的表到极限的距离不小于 $\frac5{41\sqrt{\mathcal L}}$，每一对表的极限带宽 $\mathcal W\ge\frac{10}{41\sqrt{\mathcal L}}$。证明只用 $\zeta$ 的一个零点，它的虚部在 $14.1347$ 与 $14.1348$ 之间。关键是一个与表无关的恒等式：对 $\zeta$ 的每个满足 $0<\operatorname{Re}\rho<1$ 的零点 $\rho$，$\int_1^\infty\mathcal G_\sigma(y)\,y^{-\rho-1}dy=\frac1{\rho-1}$。常数由球算术认证，复算程序检查零点的位置和一个 Hurwitz $\zeta$ 比值的下确界。

这个界比附录 C.13.4“下界”一步的 $\frac1{45\sqrt{\mathcal L}}$ 大十倍以上，并且对 $\mathcal L\ge2$ 都成立；它不涉及系数和 $\mathcal C$。它和那里的界一样只是 $\mathcal L^{-1/2}$ 阶。第 6 节说明：只用固定的有限个零点，这类论证给不出更高的阶。

## 1. 记号

照附录 C.13.4 的“构造”“损失”与“包络”三步。

- 一张长为 $\mathcal L$ 的表是有理数 $\varrho_1,\dots,\varrho_{\mathcal L}$，满足归一化 $\sum_mm\,\varrho_m=\mathcal L$。它对应的分布 $\sigma$ 在 $n=\mathcal L/m$ 处放质量 $\varrho_m$，归一化就是 $\int\frac{d\sigma}n=1$。
- $\mathcal G_\sigma(y)=\int\{y/n\}\,d\sigma(n)=\sum_m\varrho_m\{my/\mathcal L\}$，$\{\cdot\}$ 是小数部分。$\mathcal G_\sigma$ 以 $\mathcal L$ 为周期；$0\le y<1$ 时 $\mathcal G_\sigma(y)=y$。
- 下侧表在 $1\le y<\mathcal L$ 上 $\mathcal G_\sigma\ge0$，上侧表在那里 $\mathcal G_\sigma\le0$。
- 下侧表到极限的距离是 $d^-=\log_2e\int_1^\infty\mathcal G_\sigma\,y^{-2}dy$，上侧表的是 $d^+=\frac2{\mathcal L}-\log_2e\int_1^\infty\mathcal G_\sigma\,y^{-2}dy$。一对表的极限带宽 $\mathcal W=d^-+d^+$。
- Hurwitz $\zeta$ 函数 $\zeta(s,x)=\sum_{k\ge0}(k+x)^{-s}$，$x>0$，$\operatorname{Re}s>1$。

## 2. 零点矩恒等式

**引理 1。** 对实数 $n\ge1$ 与 $\operatorname{Re}s>0$、$s\ne1$，

$$
\int_1^\infty\{y/n\}\,y^{-s-1}dy=\frac1{(s-1)\,n}-\frac{\zeta(s)}{s\,n^s}.
$$

证明。先看 $\operatorname{Re}s>1$。对 $\sum_kk^{-s}$ 分部求和，

$$
\zeta(s)=s\int_1^\infty\lfloor u\rfloor u^{-s-1}du=\frac s{s-1}-s\int_1^\infty\{u\}\,u^{-s-1}du .
$$

右端的积分在 $\operatorname{Re}s>0$ 内绝对收敛，是全纯函数。由解析延拓，等式在 $\operatorname{Re}s>0$、$s\ne1$ 上成立。换元 $y=nu$：

$$
\int_1^\infty\{y/n\}\,y^{-s-1}dy=n^{-s}\Bigl(\int_{1/n}^1u^{-s}du+\int_1^\infty\{u\}u^{-s-1}du\Bigr)
=n^{-s}\Bigl(\frac{1-n^{s-1}}{1-s}+\frac1{s-1}-\frac{\zeta(s)}s\Bigr).
$$

这里用了 $n\ge1$：$u<1$ 时 $\{u\}=u$。整理即得。$s\to1$ 时它给出“损失”一步的 $\frac{\log n+1-\gamma}n$。∎

对一张归一的表按 $\sigma$ 积分，记 $P(s)=\sum_m\varrho_m(m/\mathcal L)^s=\int n^{-s}d\sigma(n)$：

$$
\int_1^\infty\mathcal G_\sigma(y)\,y^{-s-1}dy=\frac1{s-1}-\frac{\zeta(s)\,P(s)}s\qquad(\operatorname{Re}s>0,\ s\ne1).
$$

**推论 2（零点矩）。** 设 $\zeta(\rho)=0$，$0<\operatorname{Re}\rho<1$。对每张归一的表，

$$
\int_1^\infty\mathcal G_\sigma(y)\,y^{-\rho-1}dy=\frac1{\rho-1}.
$$

右端与表无关。

## 3. 折叠到一个周期

**引理 3。** 记 $x_u=u/\mathcal L$（$1\le u<\mathcal L$），$x_u=1+u/\mathcal L$（$0\le u<1$）。对 $\operatorname{Re}s>0$，

$$
\int_1^\infty\mathcal G_\sigma(y)\,y^{-s-1}dy=\mathcal L^{-s-1}\int_0^{\mathcal L}\mathcal G_\sigma(u)\,\zeta(s+1,x_u)\,du .
$$

证明。把 $[1,\infty)$ 分成 $[1,\mathcal L)$ 与 $[k\mathcal L,(k+1)\mathcal L)$，$k\ge1$。写 $y=u+k\mathcal L$，用周期性。$1\le u<\mathcal L$ 的 $u$ 收集 $k\ge0$ 的项，$\sum_{k\ge0}(u+k\mathcal L)^{-s-1}=\mathcal L^{-s-1}\zeta(s+1,u/\mathcal L)$；$0\le u<1$ 的 $u$ 只收集 $k\ge1$ 的项，和是 $\mathcal L^{-s-1}\zeta(s+1,1+u/\mathcal L)$。$\mathcal G_\sigma$ 有界，交换求和与积分的条件满足。∎

同样，$\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy=\mathcal L^{-2}\int_0^{\mathcal L}\lvert\mathcal G_\sigma(u)\rvert\,\zeta(2,x_u)\,du$。$\mathcal L\ge2$ 时 $0<x_u<1+\frac1{\mathcal L}\le\frac32$。

**命题 4。** 设 $\zeta(\rho)=0$，$\beta=\operatorname{Re}\rho\in(0,1)$，

$$
\kappa_\rho=\inf_{0<x\le3/2}\frac{\zeta(2,x)}{\lvert\zeta(\rho+1,x)\rvert}.
$$

则 $\kappa_\rho>0$，并且对每个 $\mathcal L\ge2$ 与每张归一的表，

$$
\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy\ \ge\ \frac{\kappa_\rho\,\mathcal L^{\beta-1}}{\lvert\rho-1\rvert}.
$$

证明。$\lvert\zeta(\rho+1,x)\rvert\le\zeta(1+\beta,x)$。$x\to0$ 时 $\zeta(2,x)/\zeta(1+\beta,x)$ 趋于无穷；在 $[\delta,\frac32]$ 上两者连续且为正。所以 $\kappa_\rho>0$。由推论 2 与引理 3，

$$
\frac1{\lvert\rho-1\rvert}=\mathcal L^{-\beta-1}\Bigl\lvert\int_0^{\mathcal L}\mathcal G_\sigma(u)\,\zeta(\rho+1,x_u)\,du\Bigr\rvert
\le\frac{\mathcal L^{-\beta-1}}{\kappa_\rho}\int_0^{\mathcal L}\lvert\mathcal G_\sigma(u)\rvert\,\zeta(2,x_u)\,du
=\frac{\mathcal L^{1-\beta}}{\kappa_\rho}\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy .\qquad∎
$$

## 4. 两张表的距离

**引理 5。** $\mathcal L\ge2$ 时，下侧表与上侧表到极限的距离都不小于 $\log_2e\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy$。

证明。下侧表：$\mathcal G_\sigma$ 在 $[1,\mathcal L)$ 上不小于零，在 $[k\mathcal L,k\mathcal L+1)$ 上等于 $y-k\mathcal L\ge0$，由周期性在 $[1,\infty)$ 上处处不小于零。所以 $d^-$ 正好是右端。上侧表：记 $Q=\sum_{k\ge1}\int_0^1y\,(y+k\mathcal L)^{-2}dy$，它在 $0$ 与 $\frac{\zeta(2)}{2\mathcal L^2}$ 之间。$\mathcal G_\sigma$ 在 $[1,\infty)$ 上只在各段 $[k\mathcal L,k\mathcal L+1)$ 内为正，那部分的贡献是 $Q$，所以 $\int_1^\infty\mathcal G_\sigma\,y^{-2}dy=-\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy+2Q$，

$$
d^+=\log_2e\int_1^\infty\lvert\mathcal G_\sigma\rvert\,y^{-2}dy+\frac2{\mathcal L}-2\log_2e\,Q .
$$

$2\log_2e\,Q\le\log_2e\,\frac{\zeta(2)}{\mathcal L^2}<\frac{2.38}{\mathcal L^2}\le\frac2{\mathcal L}$。∎

## 5. 一个具体零点的常数

**定理 6。** 对每个整数 $\mathcal L\ge2$，每张长为 $\mathcal L$ 的下侧表或上侧表到极限的距离大于 $\frac5{41\sqrt{\mathcal L}}$，每一对表满足 $\mathcal W>\frac{10}{41\sqrt{\mathcal L}}$。

证明。由命题 4 与引理 5，只需找一个零点 $\rho_0$，使 $\operatorname{Re}\rho_0=\frac12$ 且 $\log_2e\,\kappa_{\rho_0}/\lvert\rho_0-1\rvert>\frac5{41}$。复算程序认证三件事。

1. Hardy 函数 $Z(t)=e^{i\vartheta(t)}\zeta(\frac12+it)$，$\vartheta(t)=\operatorname{Im}\log\Gamma(\frac14+\frac{it}2)-\frac t2\log\pi$，对实数 $t$ 取实值且连续。它的球包围在 $t=14.1347$ 处为负，在 $t=14.1348$ 处为正。所以有零点 $\rho_0=\frac12+i\gamma_0$，$14.1347<\gamma_0<14.1348$。于是 $\lvert\rho_0-1\rvert\le14.14364067$。
2. $(0,\frac1{10}]$ 上：$\zeta(2,x)\ge x^{-2}$，$\lvert\zeta(\rho_0+1,x)\rvert\le x^{-3/2}+\zeta(\frac32)$。比值不小于 $1/(x^{1/2}+\zeta(\frac32)x^2)$，它随 $x$ 递减，在 $x=\frac1{10}$ 处大于 $2.9$。
3. $[\frac1{10},\frac32]$ 上：取步长 $h=10^{-4}$ 的网格。在 $[a,a+h]$ 上，$\zeta(2,x)\ge\zeta(2,a+h)$；由 $\partial_x\zeta(s,x)=-s\,\zeta(s+1,x)$，$\lvert\zeta(s,x)\rvert\le\lvert\zeta(s,a)\rvert+h\,\lvert s\rvert\,\zeta(\frac52,a)$，其中 $s=\frac32+i\gamma_0$。$\gamma_0$ 取整个区间 $[14.1347,14.1348]$，每个量都是 Arb 球。结果 $\kappa_{\rho_0}\ge1.1982149$，最小值在 $x\approx0.7074$ 附近。

合起来，$\log_2e\,\kappa_{\rho_0}/\lvert\rho_0-1\rvert\ge0.1222216>\frac5{41}=0.1219512\ldots$。∎

数值对照（双精度线性规划，没有证书）：$2\le\mathcal L\le40$ 时 $\mathcal W_{\min}(\mathcal L)\sqrt{\mathcal L}$ 在 $2.81$ 与 $4.04$ 之间，是 $\frac{10}{41}$ 的 $11.5$ 到 $16.6$ 倍。附录 C.13.4 的区间证书在 $\mathcal L=360,720,1024,1440,2003,3000$ 给出的值，是这个下界的约 $15$ 到 $21$ 倍。

## 6. 推论与界限

**推论 7。** 若 $\zeta$ 有零点 $\rho$ 满足 $\frac12<\operatorname{Re}\rho<1$，则对每个 $\mathcal L\ge2$，每一对长为 $\mathcal L$ 的表满足 $\mathcal W\ge2\log_2e\,\kappa_\rho\,\mathcal L^{\operatorname{Re}\rho-1}/\lvert\rho-1\rvert$。所以，如果对每个 $\varepsilon>0$ 都有无穷多个长度 $\mathcal L$ 带一对表、$\mathcal W\le\mathcal L^{-1/2+\varepsilon}$，那么 $\zeta$ 在 $\frac12<\operatorname{Re}s<1$ 内没有零点。这里不需要系数和的界，也不需要每个长度区间都有表。

证明。由命题 4 与引理 5。取 $\varepsilon<\operatorname{Re}\rho-\frac12$，沿那些长度 $\mathcal L\to\infty$，上下界矛盾。∎

**命题 8（固定有限个零点的界限）。** 设 $Z$ 是 $\zeta$ 在临界线上、虚部为正的有限个零点。存在常数 $C_Z$ 与 $\mathcal L_Z$，使每个 $\mathcal L\ge\mathcal L_Z$ 都有一个有界可测函数 $G$：以 $\mathcal L$ 为周期，$0\le u<1$ 时 $G(u)=u$，$1\le u<\mathcal L$ 时 $G(u)\ge0$，对每个 $\rho\in Z$ 满足 $\int_1^\infty G\,y^{-\rho-1}dy=\frac1{\rho-1}$，并且 $\int_1^\infty\lvert G\rvert\,y^{-2}dy\le C_Z\,\mathcal L^{-1/2}$。$G\le0$ 的情形相同。

所以，只用 $Z$ 中零点的矩恒等式、符号条件与周期性，推不出比 $C_Z\mathcal L^{-1/2}$ 更好的下界；要得到 $\mathcal L^{-1/2}$ 以外的因子，必须用到随 $\mathcal L$ 增多的零点或表的算术结构。

证明概要。取 $G$ 为 $[1,\mathcal L)$ 上若干个非负小台阶 $A_i\,\mathbf 1_{[\mathcal Lx_i,\mathcal L(x_i+\delta))}$ 之和，$x_i$ 取自固定的区间 $[a,b]\subset(0,1)$。由引理 3，矩条件变成 $\sum_iA_i\,\mu_i=t(\mathcal L)$，其中 $\mu_i=\bigl(\int_{x_i}^{x_i+\delta}\zeta(\rho+1,x)dx\bigr)_{\rho\in Z}\in\mathbb C^Z\cong\mathbb R^{2\lvert Z\rvert}$，目标 $t(\mathcal L)$ 的模是 $O_Z(\mathcal L^{1/2})$。若这些 $\mu_i$ 正张成 $\mathbb R^{2\lvert Z\rvert}$，则每个目标都能写成非负组合，且 $\sum_iA_i\le K\,\lvert t\rvert$，$K$ 只依赖于 $\mu_i$；这时 $\int_1^\infty\lvert G\rvert y^{-2}dy=O_Z(\mathcal L^{-2}\cdot\mathcal L\cdot\mathcal L^{1/2})=O_Z(\mathcal L^{-1/2})$。正张成等价于：对每个非零 $d\in\mathbb C^Z$，$x\mapsto\operatorname{Re}\sum_\rho\bar d_\rho\,\zeta(\rho+1,x)$ 在 $[a,b]$ 上某处为正（$\delta$ 小时用积分代替点值）。$\zeta(\rho+1,x)=x^{-\rho-1}+\zeta(\rho+1,x+1)$，后一项有界，所以 $x$ 小时这个函数是 $x^{-3/2}\tau(-\log x)$ 加有界项，$\tau(v)=\operatorname{Re}\sum_\rho\bar d_\rho e^{i\gamma_\rho v}$ 是频率互异的实三角多项式。它的平均值为零、平方平均为 $\frac12\sum\lvert d_\rho\rvert^2$，所以存在只依赖于 $Z$ 的长度 $\ell$ 与 $c>0$，使 $\tau$ 在每个长为 $\ell$ 的区间上的最大值不小于 $c\lvert d\rvert$。取 $b$ 足够小、$a=b\,e^{-\ell}$ 即可。∎

## 7. 复算

复算程序：`optimal-table-width-zero-moment-certificate.py`。

```
python3 optimal-table-width-zero-moment-certificate.py
```

需要 Python 3 与 python-flint 0.9.0，约两秒。程序分三部分。

- 第 1 部分：$Z(14.1347)$ 与 $Z(14.1348)$ 的球包围异号；再二分到宽度小于 $10^{-26}$ 的区间，供第 2 部分使用。
- 第 2 部分：对两张样本表（$\mathcal L=5$ 与 $7$），按引理 3 用闭式求折叠积分（$\zeta(s+1,x)$ 与 $x\,\zeta(s+1,x)$ 的原函数是 $-\zeta(s,x)/s$ 与 $-x\,\zeta(s,x)/s-\zeta(s-1,x)/(s(s-1))$），在带内两点与 $\frac1{s-1}-\frac{\zeta(s)P(s)}s$ 比较，差小于 $10^{-25}$；在零点处与 $\frac1{\rho_0-1}$ 比较，差小于 $10^{-23}$。这一部分是对引理 1 与引理 3 的数值核对，定理 6 不依赖它。
- 第 3 部分：$\lvert\rho_0-1\rvert$ 与 $\kappa_{\rho_0}$ 的球算术界，最后检查 $\log_2e\,\kappa_{\rho_0}/\lvert\rho_0-1\rvert>\frac5{41}$。

输出末行是 `all checks passed`；任何一项不成立，程序以断言错误停止。第 3 部分的输出：

```
Part 3  |rho0 - 1| <= [14.14364066 +/- 2.81e-9]
        kappa >= [1.1982149 +/- 4.77e-8] (smallest near x = 0.7074), 14002 grid cells
        distance * sqrt(L) >= [0.1222216263 +/- 2.37e-12],  W * sqrt(L) >= [0.2444432526 +/- 4.73e-12]
```
