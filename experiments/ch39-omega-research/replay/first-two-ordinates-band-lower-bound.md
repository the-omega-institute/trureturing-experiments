# 第二个框的第二定位窗：由零点间隔得到的半带宽下界 $1121/1000$

《OMEGA 统一》附录 C.14 用三个偶窗标定黎曼 $\zeta$ 函数的首两枚正纵标。本文证明：对第二个框 $(L_2,U_2)=(21.022039636,\,21.022039642)$，半带宽不超过 $1121/1000$ 的第二定位窗不存在。证明用零点纵标的位置与间隔，不用显式公式的素数一侧。

同目录的 `first-two-ordinates-log5-obstruction.md` 用素数一侧把同一结论推到一切 $B<\log5$，覆盖了这里的范围。这里的论证与它无关，留作一条独立的路线。

复算程序是同目录的 `first-two-ordinates-band-lower-bound-certificate.py`。

## 定理

记 $S(H)=\sum_{\gamma>0}H(\gamma)$，求和取遍 $\zeta$ 的正纵标，按重数计。设 $B\le1121/1000$，$H$ 是偶的整函数，在实轴上取实值，满足 Guinand–Weil 公式 (GW) 的检验函数条件（Carneiro–Chandee–Milinovich 的引理 5，arXiv:1309.1526v1；写法见 `first-two-ordinates-log5-obstruction.md`），傅里叶支撑在 $[-B,B]$ 内，在正半轴于开框 $(L_2,U_2)$ 外非正，在框端点为零。则 $S(H)\le0$。

因为 $1121/1000>\log3$，这个框的第二定位窗的傅里叶支撑必须越过 $\log3$。

## 用到的已有结果

1. 黎曼猜想，由冻结定理 `D5/S3/Zeros/GRH.riemannHypothesis` 提供；纵标 $\gamma_1,\gamma_2$ 分别在两个框内、$(0,21.1]$ 内按重数恰有两枚零点，由附录 C.14.2 的证书提供。
2. Akhiezer 分解定理、Bernstein 不等式与 Wirtinger 不等式。
3. Rosser 1941 的零点计数界，只在高度 $159990$ 以上使用。

第 2、3 条按通行表述引用，本文没有重新证明，也没有对照原文核对。

## 证明

记 $q(u)=(u^2-L_2^2)(U_2^2-u^2)$、$w=U_2-L_2$。$K=H/q$ 是指数型至多为 $B$ 的偶整函数，在两个框 $\pm(L_2,U_2)$ 之外非负。去掉 $\pm\gamma_2$ 后，零点纵标在 $-\gamma_1$ 与 $\gamma_1$ 之间、$\gamma_1$ 与 $\gamma_3$ 之间各留下一段空隙。为了补上它们，取 $a_1=6517/2000$、$a_2=43483/5000$、$b=12233/625$、$\varepsilon=7/2500$，令

$$
\Theta(u)=u^2(u^2-a_1^2)^2(u^2-a_2^2)^2(u^2-b^2)^2\operatorname{sinc}(\varepsilon u)^{10} .
$$

$\Theta$ 在实轴非负，指数型为 $10\varepsilon$，在 $0,\pm a_1,\pm a_2,\pm b$ 处为零，当 $|u|\ge b$ 时不超过 $\varepsilon^{-10}u^4$。令 $K_\Theta=K\Theta$、$B_\Theta=B+10\varepsilon$。由 (GW) 的衰减条件，$K_\Theta$ 在实轴上有界可积；它的指数型至多为 $B_\Theta$，在两个框之外非负。令 $\eta=\sup_{\mathbb R}|K_\Theta|$。由 Bernstein 不等式 $|K_\Theta'|\le B_\Theta\eta$，而 $K_\Theta$ 在框端点非负，框内每一点到较近的端点不超过 $w/2$，所以框内 $K_\Theta\ge-\tfrac{w}{2}B_\Theta\eta$。取框中点 $m_2$ 与 $c_0=1.000001$，令 $\varphi(u)=c_0[\operatorname{sinc}(B_\Theta(u-m_2)/4)^4+\operatorname{sinc}(B_\Theta(u+m_2)/4)^4]$。它非负，指数型为 $B_\Theta$，在两个框上不小于 $1$，所以 $\widetilde K=K_\Theta+\tfrac{w}{2}B_\Theta\eta\varphi$ 在整个实轴非负。由 Akhiezer 的分解定理，$\widetilde K=|F|^2$，其中 $F$ 是平方可积、指数型至多为 $B_\Theta/2$ 的整函数。

令 $\Lambda$ 为除 $\pm\gamma_2$ 外的全体零点纵标再添上 $0,\pm a_1,\pm a_2,\pm b$，$\delta$ 为其相邻点间隔的一个上界，$w_\lambda\le\delta$ 为各点的 Voronoi 胞长。在每个胞的两半上用 Wirtinger 不等式，再用 $\|F'\|_2\le(B_\Theta/2)\|F\|_2$，得 $(1-\delta B_\Theta/2\pi)^2\|F\|_2^2\le\sum_{\lambda\in\Lambda}w_\lambda|F(\lambda)|^2$。又有 $|F(x)|^2\le(B_\Theta/2\pi)\|F\|_2^2$。记 $A'=(B_\Theta/2\pi)(1-\delta B_\Theta/2\pi)^{-2}$ 与 $\Phi=\sum_{\lambda\in\Lambda}w_\lambda\varphi(\lambda)$。因为 $K_\Theta\ge-\tfrac{w}{2}B_\Theta\eta$ 且 $\tfrac{w}{2}B_\Theta<1$，有 $\eta=\sup K_\Theta\le\sup\widetilde K\le A'\sum_{\lambda\in\Lambda}w_\lambda\widetilde K(\lambda)$。添上的七个点处 $K_\Theta=0$，其余的点都在框外，那里 $K_\Theta\ge0$。再用 $w_\lambda\le\delta$ 与偶性，得

$$
\eta\,\bigl(1-A'\tfrac{w}{2}B_\Theta\Phi\bigr)\le2A'\delta\sum_{k\ne2}K(\gamma_k)\Theta(\gamma_k).
$$

另一方面，$\gamma_2$ 在框内，其余正纵标都在框外，那里 $q<0$ 而 $K\ge0$。记 $q_{\max}$ 为 $q$ 在框上的最大值，$\Theta_{\min}$ 为 $\Theta$ 在框上的最小值，$\rho$ 为 $\Theta/|q|$ 在其余正纵标上的一个上界。则 $K(\gamma_2)\le\eta/\Theta_{\min}$，而 $k\ne2$ 时 $|q(\gamma_k)|K(\gamma_k)\ge K(\gamma_k)\Theta(\gamma_k)/\rho$，于是 $S(H)\le q_{\max}\eta/\Theta_{\min}-\rho^{-1}\sum_{k\ne2}K(\gamma_k)\Theta(\gamma_k)$。所以只要

$$
q_{\max}\cdot2A'\delta\rho\le\Theta_{\min}\,\bigl(1-A'\tfrac{w}{2}B_\Theta\Phi\bigr),
$$

就有 $S(H)\le0$。

数值输入如下。由《OMEGA 统一》附录 C.14.2 的证书，$(0,21.1]$ 内只有 $\gamma_1,\gamma_2$，所以其余正纵标都在第一个框与 $[21.1,\infty)$ 的并集内，$\rho$ 取 $\Theta/|q|$ 在这个并集上的上界：$[21.1,4000]$ 按宽 $1/20$ 的小段用球算术取界，$4000$ 以外用 $\Theta\le u^{14}(\varepsilon u)^{-10}$ 与 $|q|\ge u^4(1-U_2^2/u^2)^2$，得 $\rho<3.3802\times10^{25}$。另有 $\Theta_{\min}>3.7957\times10^{16}$ 与 $q_{\max}<1.6\times10^{-14}$。$\Lambda$ 在正半轴上最低的四个间隔依次不超过 $3.2585$、$5.4381$、$5.43813$、$5.43808$。Hardy 的 $Z$ 函数在 $[21.1,160000]$ 上步长 $1/4$ 的格点处有 $228060$ 次由球算术判定的变号，最后一次在高度 $159990$ 以上。每次变号给出一个含零点纵标的小段；相邻纵标的间隔不超过后一小段的右端减前一小段的左端，这个差超过 $\delta$ 的地方把小段二分加细。加细后，$b$ 到 $\gamma_3$ 的间隔小于 $5.43806$，再往上的间隔都小于 $5.43293$。更高处的间隔用零点计数界 $|N(T)-F(T)|<0.137\log T+0.443\log\log T+1.588$（$F(T)=\tfrac{T}{2\pi}\log\tfrac{T}{2\pi}-\tfrac{T}{2\pi}+\tfrac78$；Rosser 1941；这里只用到 $T\ge159990$）控制：左端点不低于 $159990$、长为 $27191/5000$ 的区间必含零点纵标。于是可取 $\delta=27191/5000$。胞 $C_\lambda$ 里的点与 $\lambda$ 相距不超过 $\delta/2$，所以 $w_\lambda\varphi(\lambda)\le\int_{C_\lambda}\varphi^\ast$，其中 $\varphi^\ast(x)=\sup_{|y-x|\le\delta/2}\varphi(y)$。$\varphi$ 不超过两个单峰函数 $c_0\min\{1,(4/(B_\Theta|u\mp m_2|))^4\}$ 之和，每个单峰函数这样取上确界后积分增加 $c_0\delta$，所以 $\Phi\le2c_0(\delta+32/(3B_\Theta))<29.45$。$B=1121/1000$ 时 $\delta B_\Theta/2\pi<0.99448$，$A'<5998$，不等式左边小于 $3.5082\times10^{16}$，右边大于 $3.7934\times10^{16}$。程序检查的就是这个不等式。

这个论证要求 $\delta B_\Theta<2\pi$。$\delta$ 受两处限制。低处的空隙可以靠给 $\Theta$ 添零点补上，但每添一对零点，$\Theta$ 的次数加四，$\rho/\Theta_{\min}$ 随之变大，而不等式的余量只有 $q_{\max}^{-1}$ 那么多。这里在 $\gamma_1$ 与 $\gamma_3$ 之间只添一个点，$\delta$ 就不小于 $(\gamma_3-\gamma_1)/2>5.438$，$B_\Theta$ 因而小于 $1.156$。高处的间隔由零点计数界控制，上面的计数界在高度 $10^5$ 处还给不出这个 $\delta$。

## 运行

```sh
python3 -B experiments/ch39-omega-research/replay/first-two-ordinates-band-lower-bound-certificate.py
```

需要 Python 与 python-flint 0.9.0，不读任何文件。程序在约六十四万个点上计算 Hardy 的 $Z$ 函数，单核约十分钟。
