# 首两枚纵标的定位窗：傅里叶支撑推过 $\log5$ 之后仍然不行

《OMEGA 统一》附录 C.14 用三个偶窗标定黎曼 $\zeta$ 函数的首两枚正纵标，素数和里出现哪些素数幂由窗的半带宽决定。已有的结果（同目录的 `first-two-ordinates-log5-obstruction.md` 与它的程序）是：对两个框，半带宽严格小于 $\log5$ 的定位窗都不存在。本文把这条障碍往前推。第二个框 $(L_2,U_2)=(21.022039636,\,21.022039642)$ 上，半带宽不超过 $3727/2000=1.8635$ 的定位窗不存在；第一个框 $(L_1,U_1)=(14.134725139,\,14.134725145)$ 上，半带宽不超过 $3527/2000=1.7635$ 的定位窗不存在。这时素数和里多出 $n=5$ 一项。同一个程序取 $B_0=\log5$ 时重做已有的结果，并且把端点 $B=\log5$ 也包括进来。证明只用显式公式的素数一侧，不用任何零点的位置，也不用零点计数界。

复算程序是同目录的 `first-two-ordinates-band-obstruction-certificate.py`。

**后续。** 换一组数值参数后，同一证明把两个上限推到 $3731/2000$ 与 $8831/5000$，见同目录的 `first-two-ordinates-band-obstruction-supplement.md`；另一侧，半带宽 $747/400$ 与 $17683/10000$ 的定位窗存在，见 `first-two-ordinates-fourier-locator.md`。本文其余部分记录的是原参数下的结果。

## 证据怎么标

每一步后面用括号注明它靠什么成立。

- **推导**：本文写出了完整论证。
- **程序判定**：一个写明的不等式由程序在球算术里判定。球算术用 python-flint 0.9.0，本文信任它给出的包络确实包含真值。
- **凭记忆，未查原文**：引用的已有结果。本文按通行表述写出，没有对照原文核对。
- **浮点参考**：只用浮点数算出的值，帮助读者定位，不进入证明。

## 定理

记 $(L,U)$ 为两个框之一，$w=U-L=6\times10^{-9}$，$x_m=(L+U)/2$，$q(u)=(u^2-L^2)(U^2-u^2)$。$B_0$ 取下面三种之一：第二个框取 $3727/2000$，第一个框取 $3527/2000$，或者任一个框取 $\log5$。令 $\tau=B_0/2$。对偶窗 $H$，记 $S(H)=\sum_{\gamma>0}H(\gamma)$，求和取遍 $\zeta$ 的正纵标。

**定理。** 设 $H$ 是偶的整函数，在实轴上取实值，满足下面公式 (GW) 的检验函数条件，$\widehat H$ 的支撑含于 $[-B,B]$，$B\le B_0$。再设 $H$ 在正半轴上于开框 $(L,U)$ 外非正，且 $H(L)=H(U)=0$。则 $S(H)\le0$。

附录 C.14 的认证要求定位窗满足 $S(H)>0$，所以这样的窗做不了定位窗。三种 $B_0$ 用同一个证明，只有数值参数、第 2、3 小节的常数和 $\psi_0$ 跟着变。

**和已有结果的关系。** 已有结果要求 $B<\log5$。这里 $B\le B_0$，端点包括在内。$B_0=3727/2000$ 与 $3527/2000$ 都大于 $\log5$，所以已有结果是本定理的特例；`--B0 log5` 的运行用原来的 $\psi_0$ 单独重做一遍，并多覆盖 $B=\log5$ 这一个端点。

**出现哪些素数幂。** $\log5\approx1.6094$，$\log7\approx1.9459$，$3727/2000$ 与 $3527/2000$ 都在两者之间。$\Lambda(6)=0$，所以 (GW) 的素数和里可能非零的项是 $n=2,3,4,5$。$B_0=\log5$ 时是 $n=2,3,4$，$n=5$ 那一项为零（第 1 小节的引理 1）。

## 用到的已有结果

1. **Guinand–Weil 公式 (GW)。** 设 $H$ 在带 $\lvert\operatorname{Im}z\rvert\le\tfrac12+\varepsilon$ 内解析，在带内 $H(z)\ll(1+\lvert z\rvert)^{-1-\delta}$，并且是偶函数。则

   $$S(H)=H(i/2)+\frac1{4\pi}\int_{\mathbb R}H(r)\,\Omega(r)\,dr-\frac1{2\pi}\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}\,\widehat H(\log n),$$

   其中 $\Omega(r)=\operatorname{Re}\psi(\tfrac14+\tfrac{ir}2)-\log\pi$，$\psi$ 是双伽马函数，$\widehat H(x)=\int H(u)e^{-ixu}\,du$。这一写法以黎曼猜想为前提：非平凡零点都是 $\tfrac12+i\gamma$，$\gamma$ 为实数。附录 C.14 用同一写法，前提由 trureturing 的冻结定理 `D5/S3/Zeros/GRH.riemannHypothesis` 提供。这里只核对了它在提交 `48408f54` 的冻结状态中登记为 theorem、陈述为 `RiemannHypothesis`、公理为 Lean 的三个标准公理；没有核对这一命题在 Mathlib 中的定义。公式本身凭记忆，未查原文；常见出处记为 Carneiro–Chandee–Milinovich 的引理 5（arXiv:1309.1526v1），同样未查原文。
2. **Paley–Wiener 定理。** 指数型至多为 $\tau$、在实轴上平方可积的整函数，恰好是 $L^2(-\tau,\tau)$ 中函数的傅里叶变换。型恰为 $\tau$ 的函数也在其中。（凭记忆，未查原文）
3. **Akhiezer 分解定理。** 指数型为 $\sigma$、在实轴上非负且可积的整函数，在实轴上可写成 $\lvert F\rvert^2$，$F$ 是指数型 $\sigma/2$ 的整函数。（凭记忆，未查原文）
4. **半平面上的 Phragmén–Lindelöf 原理。** 设 $f$ 在闭上半平面解析且有指数型，在实轴上 $\lvert f\rvert\le M$，记 $h=\limsup_{y\to+\infty}y^{-1}\log\lvert f(iy)\rvert$。则在上半平面 $\lvert f(z)\rvert\le Me^{h\operatorname{Im}z}$。（凭记忆，未查原文）
5. **Bernstein 椭圆上的切比雪夫系数界。** $f$ 在焦点为 $\pm1$、半轴之和为 $\rho$ 的开椭圆内解析且 $\lvert f\rvert\le M$ 时，$f=\sum_k a_kT_k$ 的系数满足 $\lvert a_k\rvert\le2M\rho^{-k}$。（凭记忆，未查原文）
6. **球贝塞尔函数与勒让德多项式的标准恒等式**：$j_n(z)=\tfrac{(-i)^n}2\int_{-1}^1P_n(t)e^{izt}\,dt$，泊松积分 $j_n(z)=\frac{z^n}{2^{n+1}n!}\int_{-1}^1\cos(zt)(1-t^2)^n\,dt$，递推 $j_{n-1}+j_{n+1}=\frac{2n+1}xj_n$ 与 $j_n'=\frac{nj_{n-1}-(n+1)j_{n+1}}{2n+1}$，以及 $j_n(ix)=i^n\,i_n(x)$（$i_n$ 是修正球贝塞尔函数，幂级数各项为正）。（凭记忆，未查原文）

## 证明

### 1 化归到一个二次型

**记号。** $PW_\sigma$ 是指数型至多为 $\sigma$、在实轴上平方可积的整函数。令

$$V(r)=\Omega(r)-2\sum_{\log n<B_0}\frac{\Lambda(n)}{\sqrt n}\cos(r\log n),\qquad W=-qV,\qquad p=-q(i/2)=(L^2+\tfrac14)(U^2+\tfrac14),$$

$c_2=2\sum_{\log n<B_0}\Lambda(n)n^{-1/2}$。$B_0=3727/2000$ 或 $3527/2000$ 时求和取 $n=2,3,4,5$，$c_2\approx4.3815$；$B_0=\log5$ 时取 $n=2,3,4$，$c_2\approx2.9420$（浮点参考）。

**引理 1（推导）。** 设 $F$ 在实轴上取实值，是偶函数或奇函数，$qF^2$ 满足 (GW) 的条件，$\widehat{qF^2}$ 的支撑含于 $[-B_0,B_0]$。则

$$\mathcal Q(F):=-S(qF^2)=p\,F(i/2)^2+\frac1{4\pi}\int_{\mathbb R}W(r)F(r)^2\,dr .$$

*证明。* $qF^2$ 在实轴上可积，所以 $\widehat{qF^2}$ 连续。它在 $[-B_0,B_0]$ 之外为零，由连续性在 $\pm B_0$ 处也为零。所以 (GW) 的素数和里只剩 $\log n<B_0$ 的项。$B_0$ 是有理数时 $\log n\ne B_0$；$B_0=\log5$ 时 $n=5$ 那一项是 $\widehat{qF^2}(\log5)=0$。$qF^2$ 是偶函数，$\widehat{qF^2}(x)=\int qF^2\cos(xr)\,dr$。代入 (GW)，有限和与积分交换：

$$-S(qF^2)=-q(i/2)F(i/2)^2+\frac1{4\pi}\int(-q)F^2\Bigl(\Omega-2\sum_{\log n<B_0}\frac{\Lambda(n)}{\sqrt n}\cos(r\log n)\Bigr)dr,$$

这就是右边。$\square$

已有结果的证明要求 $\psi_0$ 的型严格小于 $\tau$，理由是型恰为 $\log5$ 时素数和会多出 $n=5$ 的边界项。上面的连续性说明这一项为零，所以 $2\tau_0\le B_0$ 已经够用，端点 $B=B_0$ 也包括在内。

**第 1 步：商。** $H$ 是偶函数，在 $\pm L,\pm U$ 处为零，所以 $K=H/q$ 是偶的整函数，在实轴上取实值，指数型至多为 $B$，在实轴上 $K(u)\ll(1+\lvert u\rvert)^{-5-\delta}$。在正半轴上开框之外 $H\le0$ 而 $q<0$，所以 $K\ge0$；由连续性 $K(L),K(U)\ge0$；由偶性，$K$ 在 $\pm(L,U)$ 之外非负。令 $c=\max\bigl(0,-\min_{[L,U]}K\bigr)$。（推导）

**第 2 步：补成非负。** 取第 3 小节的显式函数 $\psi_0$：实偶，属于 $PW_{\tau_0}$，$2\tau_0\le B_0$，在框上 $\psi_0\ge1$，在实轴上 $\psi_0(u)=O(\lvert u\rvert^{-6})$。三种 $B_0$ 分别用 $\tau_0=9/10$（第二个框，$2\tau_0=1.8$）、$\tau_0=17/20$（第一个框，$2\tau_0=1.7$）与 $\tau_0=4/5$（$B_0=\log5$，$2\tau_0=1.6$）。令 $\varphi=\psi_0^2$，$\widetilde K=K+c\varphi$。框内 $K\ge-c$ 且 $\varphi\ge1$，框外 $K\ge0$，所以 $\widetilde K$ 在整个实轴非负。它的指数型至多为 $\sigma:=\max(B,2\tau_0)\le B_0$，在实轴上可积。（推导；$\psi_0\ge1$ 由程序判定）

**第 3 步：分解。** 由 Akhiezer 定理，$\widetilde K=\lvert F\rvert^2$，$F$ 的指数型为 $\sigma/2\le\tau$，$\int\lvert F\rvert^2=\int\widetilde K<\infty$，所以 $F\in PW_{\sigma/2}\subset PW_\tau$。由 Paley–Wiener 定理，$PW_\tau$ 包含型恰为 $\tau$ 的函数，所以 $\sigma=B_0$ 的情形不需要另外处理。令 $F^*(z)=\overline{F(\bar z)}$，$G=(F+F^*)/2$，$J=(F-F^*)/(2i)$。二者在实轴上取实值，属于 $PW_\tau$，实轴上 $\widetilde K=G^2+J^2$。再分偶奇部分 $G=G_e+G_o$、$J=J_e+J_o$。$\widetilde K$ 是偶函数，交叉项 $2(G_eG_o+J_eJ_o)$ 是奇函数，所以它为零，

$$\widetilde K=G_e^2+G_o^2+J_e^2+J_o^2 .$$

（推导，用到 Akhiezer 与 Paley–Wiener 两条已有结果）

**第 4 步：衰减。** 实轴上四个部分的平方都不超过 $\widetilde K$（对偶部分用 $G_e(u)^2\le\tfrac12(G(u)^2+G(-u)^2)$ 与 $\widetilde K$ 的偶性），所以每个部分 $\ll(1+\lvert u\rvert)^{-(5+\delta)/2}$。设 $g$ 是指数型 $s$ 的整函数，在实轴上 $\lvert g(x)\rvert\le M(1+\lvert x\rvert)^{-a}$。函数 $f(z)=g(z)(z+i)^ae^{isz}$ 在闭上半平面解析（$z+i$ 在那里不为零），有指数型。在实轴上 $\lvert f\rvert\le M$，因为 $\lvert x+i\rvert\le1+\lvert x\rvert$。沿正虚轴，$g$ 的增长率不超过 $s$，$e^{isz}$ 贡献 $-s$，$(z+i)^a$ 只有多项式增长，所以“用到的已有结果”第 4 条里的 $h$ 满足 $h\le0$。由那条原理，上半平面里 $\lvert f\rvert\le M$。下半平面用 $g(z)(z-i)^ae^{-isz}$ 同样处理。又 $\lvert z\pm i\rvert\ge(1+\lvert x\rvert)/\sqrt2$，所以在每个水平带 $\lvert y\rvert\le c$ 内 $\lvert g(x+iy)\rvert\le2^{a/2}Me^{sc}(1+\lvert x\rvert)^{-a}$。注意 $f$ 在正虚轴上有界是这条原理的结论，不能事先当作前提。取 $a=(5+\delta)/2$：四个 $qG_\bullet^2$ 都满足 (GW) 的条件，$\int r^4G_\bullet^2<\infty$。$G_\bullet^2$ 的傅里叶变换是 $\widehat{G_\bullet}$ 的自卷积（差一个常数因子），支撑含于 $[-\sigma,\sigma]$；乘以多项式 $q$ 在傅里叶一侧是求导，不扩大支撑。所以 $\widehat{qG_\bullet^2}$ 的支撑含于 $[-\sigma,\sigma]\subset[-B_0,B_0]$，引理 1 适用。（推导，用到 Phragmén–Lindelöf 原理）

**第 5 步：线性。** $H=q\widetilde K-cq\varphi$，各项都满足 (GW) 的条件，于是

$$S(H)=-\mathcal Q_\Sigma+c\,\mathcal Q(\psi_0),\qquad\mathcal Q_\Sigma=\mathcal Q(G_e)+\mathcal Q(G_o)+\mathcal Q(J_e)+\mathcal Q(J_o).$$

（推导）

**第 6 步：点值与导数。** 第 2 小节给出常数 $\mu_0,\mu_1$，使 $\mathcal Q_\Sigma\ge0$，并且对框内一切 $x$，向量 $v=(G,J)$ 满足

$$\lvert v(x)\rvert^2\le\mu_0\,\mathcal Q_\Sigma,\qquad\lvert v'(x)\rvert^2\le\mu_1\,\mathcal Q_\Sigma .$$

于是框内 $\lvert\widetilde K'\rvert=2\lvert GG'+JJ'\rvert\le2\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma$。若 $c>0$，$K$ 在框内某点取值 $-c$，该点到较近端点的距离不超过 $w/2$，端点处 $K\ge0$。由中值定理，记 $\Phi_1$ 为 $\sup_{[L,U]}\lvert\varphi'\rvert$ 的一个上界，

$$c\le\frac w2\sup_{[L,U]}\lvert K'\rvert\le\frac w2\bigl(2\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma+c\,\Phi_1\bigr).$$

若 $\tfrac w2\Phi_1<1$，则 $c\le w\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma/(1-\tfrac w2\Phi_1)$，于是

$$S(H)\le-\mathcal Q_\Sigma\left[1-\frac{w\sqrt{\mu_0\mu_1}\,\mathcal Q(\psi_0)^+}{1-\frac w2\Phi_1}\right],$$

其中 $x^+=\max(x,0)$。方括号为正时 $S(H)\le0$。$c=0$ 时直接有 $S(H)=-\mathcal Q_\Sigma\le0$。所以定理归结为不等式

$$w\sqrt{\mu_0\mu_1}\,\mathcal Q(\psi_0)^+<1-\tfrac w2\Phi_1 .\tag{C}$$

（推导；(C) 由程序判定）

### 2 下方形式与有限截面

**引理 2（$\Omega$ 递增，以及它的增长，推导）。** 对 $r>0$，

$$0<\frac{d\Omega}{dr}\le\frac1r+\frac{3\sqrt3/4}{r^2}<\frac1r+\frac{1.3}{r^2}.$$

*证明。* 记 $y=r/2$，$x_k=k+\tfrac14$。$\psi'(a)=\sum_{k\ge0}(a+k)^{-2}$，$\operatorname{Im}(x+iy)^{-2}=-2xy/(x^2+y^2)^2$，所以

$$\frac{d\Omega}{dr}=-\tfrac12\operatorname{Im}\psi'(\tfrac14+iy)=\sum_{k\ge0}f(x_k),\qquad f(x)=\frac{xy}{(x^2+y^2)^2}>0 .$$

$f'(x)=y(y^2-3x^2)/(x^2+y^2)^3$，所以 $f$ 在 $[0,y/\sqrt3]$ 上递增、此后递减，最大值 $f(y/\sqrt3)=\frac{9}{16\sqrt3\,y^2}=\frac{3\sqrt3/4}{r^2}$。对这样的单峰非负函数，步长为 $1$ 的取样和满足 $\sum_kf(x_k)\le\int_{x_0}^\infty f+\max f$：峰左侧的点 $x_k$（$x_{k+1}$ 仍在峰左）用 $[x_k,x_{k+1}]$ 上的积分控制，峰右侧的点用 $[x_{k-1},x_k]$ 上的积分控制，夹住峰的两个点之和不超过 $\max f$ 加上它们之间那一段上的积分。又 $\int_0^\infty f=\frac1{2y}=\frac1r$。$\square$

$3\sqrt3/4=1.29904\ldots<1.3$。这一引理用在两处：递增性用于尾部下界（下一段）；增长界只用于第 3 小节 $\mathcal Q(\psi_0)$ 的尾项，即 $u\ge R_2$ 的范围（$R_2=800$；$B_0=\log5$ 时 $R_2=400$）。

**尾部下界。** 带宽模式取 $R=496$，$R_1=704$；$B_0=\log5$ 时取 $R=R_1=256$。

- 加入 $n=5$ 后，单点条件 $\Omega(R)-c_2>0$ 要求 $R>502.39$（浮点参考：$\Omega(r)=c_2$ 在 $r\approx502.3895$），而 $V$ 本身在 $[308.14,\,308.76]$ 上取负值（浮点参考：$[300,496]$ 上 $V$ 的最小值约 $-0.317$，在 $r\approx308.45$；$V$ 在 $[300,496]$ 上别处为正）。所以带宽模式在 $[R,R_1]$ 上直接检查 $V$。
- 程序把 $[R,R_1]$ 切成长 $1/64$ 的小段，端点是精确的二进有理数；在包含每一小段的球上求 $V$ 的包络。下端点不为正、或者包络太宽而又可能拉低最小值的小段二等分再算，最短到 $2^{-30}$。$v^*$ 取所有末级小段的下端点的最小值，于是 $V\ge v^*$ 在 $[R,R_1]$ 上成立。（程序判定）
- $r\ge R_1$ 时，$V(r)\ge\Omega(r)-c_2\ge\Omega(R_1)-c_2$，后一步用 $\Omega$ 递增。（推导）
- 令 $v_R=\min\bigl(v^*,\ \Omega(R_1)-c_2\bigr)$，程序检查 $v_R>0$。$B_0=\log5$ 时 $R_1=R$，$v_R=\Omega(R)-c_2$。（程序判定）

$\lvert q(r)\rvert/r^4=(1-L^2/r^2)(1-U^2/r^2)$ 在 $r>U$ 上递增，于是

$$\frac{W(r)}{4\pi}\ge c_Rr^4\quad(\lvert r\rvert\ge R),\qquad c_R=\Bigl(1-\frac{L^2}{R^2}\Bigr)\Bigl(1-\frac{U^2}{R^2}\Bigr)\frac{v_R}{4\pi}.$$

所以对第 1 小节的每个部分 $F=G_\bullet$，

$$\mathcal Q(F)\ge b(F):=p\,F(i/2)^2+\frac1{4\pi}\int_{\lvert r\rvert<R}WF^2+c_R\int_{\lvert r\rvert>R}r^4F^2 .$$

（推导）

**坐标。** 傅里叶约定取 $F(u)=\frac1{2\pi}\int_{-\tau}^{\tau}f(t)e^{iut}\,dt$，于是 $\lVert F\rVert_2^2=\frac1{2\pi}\lVert f\rVert_2^2$，$f$ 称为 $F$ 的傅里叶侧。令 $\Gamma=-u^2F$。$F\in PW_\tau$ 且 $\int u^4F^2<\infty$ 等价于傅里叶侧 $f\in H^2_0(-\tau,\tau)$；这时 $\Gamma\in PW_\tau$，$\Gamma(0)=\Gamma'(0)=0$，$\lVert\Gamma\rVert_2^2=\int u^4F^2$。函数 $e_n(u)=\sqrt{(2n+1)\tau/\pi}\,j_n(\tau u)$（$n\ge0$）的傅里叶侧是 $\varphi_n(t)=(-i)^n\sqrt{\pi(2n+1)/\tau}\,P_n(t/\tau)$，$\lVert\varphi_n\rVert_2=\sqrt{2\pi}$；勒让德多项式在 $L^2(-1,1)$ 中完备，所以 $\{e_n\}$ 是 $PW_\tau$ 的标准正交基。$\Gamma(0)=0$ 与 $\Gamma'(0)=0$ 分别是傅里叶侧与 $P_0$、$P_1$ 正交，所以 $\{e_n\}_{n\ge2}$ 张成 $\{\Gamma:\Gamma(0)=\Gamma'(0)=0\}$。由 $F(i/2)=4\Gamma(i/2)$，

$$b=c_R\lVert\Gamma\rVert^2+\int_{-R}^R\Bigl(\frac{W}{4\pi u^4}-c_R\Bigr)\Gamma^2+16p\,\Gamma(i/2)^2 .$$

这是 $\Gamma$ 的有界二次型，偶奇两个扇区不耦合。奇扇区里 $\Gamma(i/2)$ 是纯虚数，$16p\,\Gamma(i/2)^2\le0$；矩阵元 $16p\,(-1)^{(m+n)/2}c_mc_n\,i_m(\tau/2)\,i_n(\tau/2)$ 自动带上这个符号。（推导）

**有限截面。** 带宽模式每个扇区取前 $360$ 个基函数（$2\le n\le721$ 中同奇偶的）；$B_0=\log5$ 时取前 $185$ 个（$n\le371$）。写 $\Gamma=a+\beta$，$a$ 在截面内，$\beta$ 是其余部分。记 $h=\frac{W}{4\pi u^4}-c_R$，在 $[-R,R]$ 上 $\lvert h\rvert\le H_{\max}/u^4$，

$$H_{\max}=\max_{[0,R]}\lvert q\rvert\cdot\frac{\max\bigl(-\Omega(0),\Omega(R)\bigr)+c_2}{4\pi}+c_RR^4,\qquad\max_{[0,R]}\lvert q\rvert=\max\Bigl(L^2U^2,\ \lvert q(R)\rvert,\ \bigl(\tfrac{U^2-L^2}2\bigr)^2\Bigr),$$

这里用到 $\Omega$ 递增与 $\lvert q\rvert$ 作为 $u^2$ 的二次函数的形状。由泊松积分得 $\lvert j_n(z)\rvert\le\lvert z\rvert^ne^{\lvert\operatorname{Im}z\rvert}/(2n+1)!!$。用它和柯西—施瓦茨不等式得到三组界：

- $\int_{-R}^R\lvert h\rvert\beta^2\le\varepsilon_t\lVert\beta\rVert^2$，$\varepsilon_t=2H_{\max}\sum_{n\ge n_{\max}}\frac{(2n+1)\tau}{\pi}\,\frac{\tau^{2n}R^{2n-3}}{(2n-3)\,((2n+1)!!)^2}$；
- $\int\lvert h\rvert a^2\le C_A\lVert a\rVert^2$，$C_A=H_{\max}(2\tau/\pi)^4$，来自两次庞加莱不等式：$f\in H^2_0(-\tau,\tau)$ 时 $\lVert f\rVert\le(2\tau/\pi)^2\lVert f''\rVert$；
- $\lvert\beta(i/2)\rvert^2\le\varepsilon_P\lVert\beta\rVert^2$，$\varepsilon_P=\sum_{n\ge n_{\max}}\frac{(2n+1)\tau}{\pi}\,\frac{(\tau/2)^{2n}e^\tau}{((2n+1)!!)^2}$；$\lvert a(i/2)\rvert^2\le S_a\lVert a\rVert^2$，$S_a=\sum_{n<n_{\max}}\lvert e_n(i/2)\rvert^2$。

于是 $b(\Gamma)\ge a^{\mathsf T}(T-\delta_1)a+(c_R-\delta_1-\delta_2)\lVert\beta\rVert^2$，其中 $T$ 是截面矩阵（含 $c_RI$ 与 $p$ 项），$\delta_1=\sqrt{C_A\varepsilon_t}+16p\sqrt{S_a\varepsilon_P}$，$\delta_2=\varepsilon_t+16p\,\varepsilon_P$。各级数的相邻项之比是 $n$ 的递减有理函数，程序取六项再加几何尾项，并检查比值小于 $1$。（推导；数值由程序判定）

**矩阵元的求积。** $\int_{-R}^Rh\,e_me_n=2\int_0^R$。带宽模式在 $[0,16)$ 上用单位长段、每段 $64$ 点高斯—勒让德求积，在 $[16,496)$ 上用长 $8$ 的段、每段 $48$ 点；$B_0=\log5$ 时 $[0,256)$ 全用单位长段、每段 $64$ 点。节点处的 $j_n$ 在高精度球算术（带宽模式 $900$ 位，$B_0=\log5$ 时 $600$ 位）中由最高两阶的幂级数与向下递推算出。

**求积误差界（推导）。** $N$ 点求积在 $[-1,1]$ 上的误差这样控制。把被积函数展开成切比雪夫级数，系数 $\lvert a_k\rvert\le2M\rho^{-k}$；求积对次数不超过 $2N-1$ 的多项式精确；节点对称，奇次 $T_k$ 的积分与求积值都是零；偶数 $k\ge4$ 时 $\int_{-1}^1T_k=2/(1-k^2)$，求积值的绝对值不超过权之和 $2$，所以单项误差不超过 $2/15+2=32/15$。对偶数 $k\ge2N$ 求和（$N\ge2$），

$$\lvert I-I_N\rvert\le\frac{64}{15}\,M\,\frac{\rho^{2-2N}}{\rho^2-1}.$$

长 $\ell$ 的段 $[s,s+\ell]$ 经 $r=s+\tfrac\ell2(x+1)$ 换到 $[-1,1]$。取 $r$ 坐标下的短半轴 $b$，$x$ 坐标下的短半轴是 $t=2b/\ell$。由 $\rho-\rho^{-1}=2t$ 得 $\rho=t+\sqrt{t^2+1}$，$r$ 坐标下的长半轴是 $a=\ell(\rho+\rho^{-1})/4$。积分里的 $\tfrac\ell2$ 与对称的 $2$ 相乘，每段对矩阵元的误差不超过 $\ell\cdot\frac{64}{15}\frac{\rho^{2-2N}}{\rho^2-1}\cdot M$。

- 单位长段取 $b=0.4$：$\rho=0.8+\sqrt{1.64}\approx2.0806$，长半轴约 $0.6403$。
- 长 $8$ 的段取 $b=10$：$t=2.5$，$\rho=2.5+\sqrt{7.25}\approx5.1926$，长半轴约 $10.77$。

$M$ 取被积函数 $\widetilde W(z)\,\frac{e_m(z)}{z^2}\,\frac{e_n(z)}{z^2}$ 在包含椭圆的矩形 $[c-a,c+a]\times[-b,b]$ 上的上界（$c$ 为段的中点），其中 $\widetilde W=W/(4\pi)-c_Rz^4$。

- $e_n(z)/z^2$（$n\ge2$）是 $\Phi_n$ 的傅里叶变换，$\Phi_n''=-\varphi_n$，$\varphi_n$ 是 $e_n$ 的傅里叶侧，$\Phi_n,\Phi_n'$ 在 $\pm\tau$ 处为零（$\varphi_n$ 与 $1,t$ 正交）。由 $\lVert\varphi_n\rVert_1\le\sqrt{2\tau}\,\lVert\varphi_n\rVert_2=\sqrt{4\pi\tau}$ 得 $\lvert\Phi_n\rvert\le2\tau\lVert\varphi_n\rVert_1\le2\tau\sqrt{4\pi\tau}$，$\lVert\Phi_n\rVert_1\le4\tau^2\sqrt{4\pi\tau}$。又 $\lvert e_n(z)/z^2\rvert\le\frac1{2\pi}e^{\tau\lvert\operatorname{Im}z\rvert}\lVert\Phi_n\rVert_1$，所以在 $\lvert\operatorname{Im}z\rvert\le b$ 上
  $$\Bigl\lvert\frac{e_n(z)}{z^2}\Bigr\rvert\le E_2(b):=\frac{e^{\tau b}}{2\pi}\,4\tau^2\sqrt{4\pi\tau}.$$
  （推导；用庞加莱不等式可再小 $\pi^2$ 倍，程序用的是上面较宽的常数）
- **解析性与最大模原理（推导）。** $\Omega(z):=\tfrac12\bigl(\psi(\tfrac14+\tfrac{iz}2)+\psi(\tfrac14-\tfrac{iz}2)\bigr)-\log\pi$ 的极点是 $z=\pm i(2k+\tfrac12)$，$k\ge0$，都在虚轴上。单位长段的矩形满足 $\lvert\operatorname{Im}z\rvert\le0.4<\tfrac12$；长 $8$ 的段的矩形满足 $\operatorname{Re}z\ge c-a\ge20-10.77>0$，程序对每个矩形检查 $c-a>0$。所以 $\widetilde W$ 在每个矩形的一个邻域内解析，由最大模原理，$\lvert\widetilde W\rvert$ 在矩形上的上确界在边界上取到。
- **边界上的上界（程序判定）。** 程序把矩形的四条边切成短段（单位长段每段不超过 $1/100$，长 $8$ 的段不超过 $1/50$），每一小段取以两端点为界的复球，在球上直接求解析函数 $\widetilde W$ 本身的包络，取精确上端点的最大值。双伽马函数在实部小或为负的球上，库函数给不出有限的包络，程序先用 $\psi(a)=\psi(a+K)-\sum_{k<K}\frac1{a+k}$ 把实部移到 $2$ 以上再算。

最大模原理用在 $\lvert\widetilde W\rvert$ 本身上，因为 $\widetilde W$ 解析。像 $\lvert q\rvert\bigl(\lvert\Omega\rvert+c_2\cosh(b\log5)\bigr)/(4\pi)+c_R\lvert z\rvert^4$ 这样的上界函数不是解析函数的模，最大模原理对它不成立；它只能在覆盖边界的每个小球上逐点使用（这样仍然正确，只是更宽）。上界函数里 $\cosh(b\log n)$ 的 $n$ 必须取到 $5$：取 $4$ 时界偏小，不再是上界。

**正定性与点值。** 用中点算术求近似的 $LDL^{\mathsf T}$ 分解（带宽模式按二分块递归，这只影响近似矩阵 $Z$ 怎么求），取浮点矩阵 $Z$，再在球算术里算 $S=ZAZ^{\mathsf T}$，$A=T-(\delta_1+\lambda_0)I$（带宽模式 $\lambda_0=10^{-26}$，$B_0=\log5$ 时 $10^{-20}$），并检查 $\eta=\lVert S-I\rVert_\infty<1$。$A$ 的真值是对称矩阵，所以 $S$ 的真值也是对称矩阵，$\lVert S-I\rVert_2\le\eta$。由惯性律 $A\succ0$，并且对任何向量 $k$，$k^{\mathsf T}A^{-1}k=(Zk)^{\mathsf T}S^{-1}(Zk)\le\lVert Zk\rVert^2/(1-\eta)$。程序要求矩阵的每个元素、$S$ 的每一行和都是有限的球，否则报错。取框中点 $x_m$，点值泛函的坐标是 $k_n=-e_n(x_m)/x_m^2$，导数泛函的坐标是 $d_n=\frac{d}{du}\bigl(-e_n/u^2\bigr)(x_m)$；截面之外的部分用同一个 $j_n$ 界与 $j_n'=(nj_{n-1}-(n+1)j_{n+1})/(2n+1)$ 控制，贡献记为 $\varepsilon_k,\varepsilon_d$。于是每个扇区有

$$\lvert F(x_m)\rvert^2\le m_0\,b(F),\qquad\lvert F'(x_m)\rvert^2\le m_1\,b(F),\qquad b(F)\ge\lambda_0\lVert\Gamma\rVert^2,$$

$m_0=\lVert Zk\rVert^2/(1-\eta)+\varepsilon_k/(c_R-\delta_1-\delta_2)$，$m_1$ 同理。特别地 $b\ge0$，所以 $\mathcal Q_\Sigma\ge0$。（推导；$\eta<1$ 与各常数由程序判定）

**从中点到整个框。** $\lvert F''(y)\rvert\le\frac1{2\pi}\int t^2\lvert f\rvert\le C_2\lVert\Gamma\rVert$，$C_2=\frac1{2\pi}\sqrt{2\tau^5/5}\,(2\tau/\pi)^2\sqrt{2\pi}$。于是 $\lvert v''\rvert^2\le C_2^2\,\mathcal Q_\Sigma/\lambda_0$。偶奇两部分用柯西—施瓦茨不等式合并，记上标 $e,o$ 为两个扇区，得到对框内一切 $x$ 成立的常数

$$\sqrt{\mu_1}=\sqrt{m_1^{e}+m_1^{o}}+\tfrac w2\,C_2\lambda_0^{-1/2},\qquad\sqrt{\mu_0}=\sqrt{m_0^{e}+m_0^{o}}+\tfrac w2\sqrt{\mu_1}.$$

（推导）

### 3 显式的 $\psi_0$

$$\psi_0(u)=\frac{\tau_0}{\pi}\int_0^1G_p(s)\cos(\tau_0us)\,ds,\qquad G_p(s)=(1-s^2)^5\sum_{k}a_kP_{2k}(s).$$

带宽模式：第二个框 $\tau_0=9/10$，第一个框 $\tau_0=17/20$，各 $36$ 个系数（$k=0,\dots,35$），$G_p$ 是 $80$ 次偶多项式。$B_0=\log5$：$\tau_0=4/5$，$14$ 个系数，$G_p$ 是 $36$ 次；系数是已有证书的 $14$ 个有理数乘以它运行时用的有理缩放因子（第二个框 $1028880932887/10^{12}$，第一个框 $200061522977/(2\times10^{11})$），这样程序里不再需要缩放。$a_k$ 是写在程序里的精确有理数，来自浮点设计，证明只把它们当作系数。$G_p$ 在 $s=1$ 处有五重零点，所以：

- $\psi_0$ 是实的偶函数，指数型为 $\tau_0$，$2\tau_0\le B_0$（带宽模式用有理数精确比较）。（推导）
- **闭式与尾部衰减（推导）。** $G_p$ 是偶多项式，奇阶导数在 $0$ 处为零。反复分部积分得到有限和
  $$\int_0^1G_p(s)\cos(xs)\,ds=\sum_{i\ge5}(-1)^{\lfloor i/2\rfloor}G_p^{(i)}(1)\,\frac{\sin x\ (i\ \text{偶})\ \text{或}\ \cos x\ (i\ \text{奇})}{x^{i+1}},$$
  所以 $u\ge R_2$ 时 $\lvert\psi_0(u)\rvert\le A_6u^{-6}$，$A_6=\frac{\tau_0}{\pi}\tau_0^{-6}\sum_{i\ge5}\lvert G_p^{(i)}(1)\rvert(\tau_0R_2)^{5-i}$（用 $x=\tau_0u\ge\tau_0R_2$ 时 $x^{-(i+1)}\le x^{-6}(\tau_0R_2)^{5-i}$）。
- **小自变量。** $\lvert\tau_0u\rvert<24$（$B_0=\log5$ 时 $<8$）用余弦的幂级数，矩 $\int_0^1G_ps^{2m}$ 是精确有理数，余项用 $\lvert\int G_ps^{2m}\rvert\le\int_0^1\lvert G_p\rvert$ 与相邻项之比小于 $1/2$ 控制；更大的自变量用上面的闭式。（推导）
- **带内的界（推导）。** $\lvert\operatorname{Im}z\rvert\le b$ 时 $\lvert\psi_0(z)\rvert\le\frac{\tau_0}{\pi}e^{\tau_0b}\int_0^1\lvert G_p\rvert$。
- **导数的界（推导）。** $\sup_{\mathbb R}\lvert\psi_0'\rvert\le\frac{\tau_0^2}{\pi}\int_0^1s\lvert G_p\rvert$。
- **两个积分的上界（推导）。** $\int_0^1\lvert G_p\rvert\le\min\bigl(\sum_i\lvert g_i\rvert/(i+1),\ \lVert G_p\rVert_2\bigr)$，$\int_0^1s\lvert G_p\rvert\le\min\bigl(\sum_i\lvert g_i\rvert/(i+2),\ \lVert G_p\rVert_2/\sqrt3\bigr)$，$g_i$ 是 $G_p$ 的单项式系数；后一半来自柯西—施瓦茨不等式，$\lVert G_p\rVert_2^2=\int_0^1G_p^2$ 是精确有理数。
- **框上 $\psi_0\ge1$（程序判定）。** 程序在球 $[L,U]$ 上直接求值得到一个包络，再用中值定理得到另一个包络：中点处的值加减 $(\tfrac w2+\text{中点球的半径})\sup\lvert\psi_0'\rvert$。两者都包含 $\psi_0([L,U])$，程序取交集并检查下端点 $\ge1$。$\Phi_1=2\sup_{[L,U]}\lvert\psi_0\rvert\cdot\sup\lvert\psi_0'\rvert$ 是 $\sup_{[L,U]}\lvert\varphi'\rvert$ 的上界。

**$\mathcal Q(\psi_0)$ 的上界。** $\mathcal Q(\psi_0)=p\,\psi_0(i/2)^2+\frac1{2\pi}\int_0^\infty W\psi_0^2$。

- $[0,R_2]$ 上每单位长用高斯—勒让德求积（带宽模式 $R_2=800$、每段 $64$ 点；$B_0=\log5$ 时 $R_2=400$、每段 $96$ 点）。误差界同第 2 小节：每段 $[s,s+1]$ 对 $\frac1{2\pi}\int W\psi_0^2$ 的误差不超过 $\frac{64}{15}\frac{\rho^{2-2N}}{\rho^2-1}\cdot\sup\lvert W/(4\pi)\rvert\cdot\sup\lvert\psi_0\rvert^2$（$\rho\approx2.0806$，两个上确界都取在短半轴 $0.4$ 的矩形上）。前者在矩形边界上取（$c_R$ 取 $0$，同样是解析函数的最大模），后者用带内的界。（推导；数值由程序判定）
- $[R_2,\infty)$ 上：$\lvert q(u)\rvert\le u^4$；程序检查 $\Omega(R_2)>0$，由引理 2，$\lvert V(u)\rvert\le\Omega(u)+c_2\le C+\log(u/R_2)$，$C=\Omega(R_2)+1.3/R_2+c_2$；$\lvert\psi_0(u)\rvert\le A_6u^{-(m+1)}$，$m=5$ 是 $G_p$ 在 $s=1$ 处零点的阶，$\lvert q(u)\rvert\psi_0^2\le A_6^2u^{2-2m}$。于是
  $$\frac1{2\pi}\int_{R_2}^\infty\lvert W\rvert\psi_0^2\le\frac{A_6^2}{2\pi}\int_{R_2}^\infty u^{2-2m}\bigl(C+\log(u/R_2)\bigr)du=\frac{A_6^2}{2\pi}\Bigl(\frac{C}{kR_2^{k}}+\frac1{k^2R_2^{k}}\Bigr),\qquad k=2m-3=7 .$$
  （推导）
- $\mathcal Q(\psi_0)$ 落在“$p\psi_0(i/2)^2$ 加求积值，再加减求积误差与尾项”这个球里。$p\psi_0(i/2)^2$ 与积分两部分各自很大、几乎相消（第二个框各约 $294$，第一个框各约 $6.9\times10^5$），差约为 $5\times10^{-9}$；球的宽度主要来自尾项。（程序判定）

## 证书的输出

全部常数在程序里由精确有理数或球算术常数算出：$L,U$ 由十进制字符串转成有理数，$B_0$ 是有理数（或球 $\log5$），$\pi$ 与对数是球，$\psi$ 用复球的双伽马函数，$\psi_0$ 的系数是有理数。程序里所有的上确界都取有限球的精确上端点的最大值，下确界取精确下端点的最小值；任何地方出现不有限的包络，程序立即以断言失败退出，不会把它当作零或跳过。

带宽模式的参数：$R=496$，$R_1=704$，每扇区 $360$ 个基函数，$[0,16)$ 单位长段 $64$ 点，$[16,496)$ 长 $8$ 的段 $48$ 点（短半轴 $10$），$900$ 位精度，$\lambda_0=10^{-26}$，$\mathcal Q(\psi_0)$ 积分到 $800$、每单位长 $64$ 点。$B_0=\log5$ 的参数与已有证书相同：$R=256$，每扇区 $185$ 个基函数，$64$ 点，$600$ 位，$\lambda_0=10^{-20}$，积分到 $400$、每单位长 $96$ 点。

| 量 | 第二个框，$B_0=3727/2000$ | 第一个框，$B_0=3527/2000$ | 第二个框，$B_0=\log5$ | 第一个框，$B_0=\log5$ |
| :--- | :--- | :--- | :--- | :--- |
| 素数幂；$c_2$ | $2,3,4,5$；$4.3814986$ | 同左 | $2,3,4$；$2.9419735$ | 同左 |
| $[R,R_1]$ 上 $V$ 的下界 $v^*$ | $\ge0.27384944$（$[496,704]$，$35660$ 次球求值） | 同左 | 不需要（$R_1=R=256$） | 同左 |
| $\Omega(R_1)-c_2$ | $\ge0.33740264$ | 同左 | $\ge0.76532621$ | 同左 |
| $c_R$ | $0.0217140242$ | $0.0217568653$ | $0.0600841290$ | $0.0605319600$ |
| 远段对每个矩阵元的求积误差 | $\le1.57\times10^{-41}$ | $\le4.39\times10^{-42}$ | 无远段 | 无远段 |
| 每个矩阵元的求积误差（合计） | $\le4.70\times10^{-34}$ | $\le6.04\times10^{-35}$ | $\le2.04\times10^{-29}$ | $\le2.06\times10^{-29}$ |
| $H_{\max}$ | $4.812\times10^{10}$ | $4.822\times10^{10}$ | $3.062\times10^{9}$ | $3.084\times10^{9}$ |
| $\delta_1$，$\delta_2$ | $1.2904\times10^{-41}$，$2.7949\times10^{-92}$ | $5.6805\times10^{-59}$，$6.7401\times10^{-127}$ | $1.7396\times10^{-44}$，$1.4350\times10^{-96}$ | $1.7525\times10^{-44}$，$1.4457\times10^{-96}$ |
| $\eta$（偶扇区，奇扇区） | $3.86\times10^{-8}$，$1.61\times10^{-12}$ | $7.76\times10^{-12}$，$2.58\times10^{-15}$ | $1.24\times10^{-12}$，$8.28\times10^{-15}$ | $1.26\times10^{-11}$，$9.51\times10^{-14}$ |
| $\mu_0$，$\mu_1$ | $\le4.3344\times10^{15}$，$\le1.7842\times10^{15}$ | $\le1.7536\times10^{15}$，$\le4.6197\times10^{14}$ | $\le6.5159\times10^{6}$，$\le2.3078\times10^{6}$ | $\le1.0649\times10^{10}$，$\le2.5896\times10^{9}$ |
| $\psi_0$：$\tau_0$，系数个数 | $9/10$，$36$ | $17/20$，$36$ | $4/5$，$14$ | $4/5$，$14$ |
| $\int_0^1\lvert G_p\rvert$，$\int_0^1s\lvert G_p\rvert$ | $\le155.63$，$\le89.849$ | $\le22.586$，$\le13.040$ | $\le116.83$，$\le67.447$ | $\le19.813$，$\le11.439$ |
| 框上 $\psi_0$ 的下界 | $1.0000009$ | $1.00000099$ | $1.0288819$ | $1.0003085$ |
| $\Phi_1$ | $\le46.333$ | $\le5.9977$ | $\le28.275$ | $\le4.6621$ |
| $p\,\psi_0(i/2)^2$；积分部分 | $294.4381927$；$-294.4381927$ | $692118.94728$；$-692118.94728$ | $1.004\times10^{-16}$；$0.00090077829$ | $1.804\times10^{-18}$；$2.9060553\times10^{-6}$ |
| $\mathcal Q(\psi_0)$ 的求积误差；尾项 | $\le1.32\times10^{-23}$；$\le1.08\times10^{-8}$ | $\le2.38\times10^{-25}$；$\le1.05\times10^{-8}$ | $\le5.73\times10^{-46}$；$\le9.63\times10^{-7}$ | $\le1.66\times10^{-47}$；$\le3.21\times10^{-9}$ |
| $\mathcal Q(\psi_0)$ | $\le1.60\times10^{-8}$（区间含 $0$） | $\le1.61\times10^{-8}$（区间含 $0$） | 在 $[0.0008998,\,0.0009018]$ 内 | 在 $[2.902,\,2.910]\times10^{-6}$ 内 |
| (C) 的左边 | $\le0.26648$ | $\le0.086548$ | $\le2.0981\times10^{-5}$ | $\le9.1665\times10^{-5}$ |
| (C) 的右边 | $\ge0.99999986$ | $\ge0.99999998$ | $\ge0.99999991$ | $\ge0.99999998$ |

表怎么读：每列一次运行，最后两行就是不等式 (C)。四次运行左边都比右边小，程序都以退出码 $0$ 和末行 `CERTIFIED` 结束。带宽模式的余量比 $B_0=\log5$ 小得多：左边约为右边的四分之一（第二个框）与十二分之一（第一个框）。来源也不同。第二个框的 $\sqrt{\mu_0\mu_1}$ 大了约九个数量级（$2.8\times10^{15}$ 对 $3.9\times10^{6}$），$\mathcal Q(\psi_0)$ 的上界小了约五个数量级；第一个框分别是约五个和两个数量级。带宽模式里 $\mathcal Q(\psi_0)$ 的区间含 $0$，它的宽度全部来自尾项；真值约为上界的三分之一（见下一节）。

$B_0=\log5$ 两列与已有证书一致。已有程序重跑一次，下列各量与这里两列在打印的位数内完全相同：$c_R$、$H_{\max}$、$\delta_1$、$\delta_2$、四个 $m_0,m_1$、$\mu_0$、$\mu_1$、$p\,\psi_0(i/2)^2$、积分部分、尾项、(C) 的左边。两个程序有三处不同，都不改变结论。

- **矩阵元的求积误差界更小。** 已有证书为 $7.47\times10^{-29}$ 与 $5.36\times10^{-29}$，所以它的 $\eta$ 也更大。原因是这里在矩形边界上直接求解析函数 $\widetilde W$ 本身的包络。
- **$\int_0^1\lvert G_p\rvert$ 与 $\int_0^1s\lvert G_p\rvert$ 的上界小得多。** 已有程序只用单项式系数界，第二个框为 $1.16\times10^{7}$ 与 $1.11\times10^{7}$，第一个框为 $5.33\times10^{5}$ 与 $5.05\times10^{5}$。这里再与 $\lVert G_p\rVert_2$ 界取较小者。所以 $\Phi_1$ 小得多（已有证书为 $4.77\times10^{6}$ 与 $2.06\times10^{5}$），右边更接近 $1$。$\mathcal Q(\psi_0)$ 的求积误差也小九到十个数量级（已有程序为 $9.56\times10^{-36}$ 与 $1.92\times10^{-38}$，这里为 $5.72\times10^{-46}$ 与 $1.65\times10^{-47}$）。
- **框上 $\psi_0$ 的包络更窄。** 已有程序在第二个框上直接求值，得到 $[1,\,1.0578]$；在第一个框上用中值定理，得到 $[1,\,1.00062]$。它的缩放因子正是让这一包络的下端点不小于 $1$。这里取两种包络的交集，下界为 $1.0288819$ 与 $1.0003085$。

已有证书的表把上界向上取到所示位数：第一个框的 $\delta_1$ 在那里写作 $\le1.76\times10^{-44}$，已有程序重跑打印 $1.7525\times10^{-44}$，这里也是同一个值。$\delta_1$ 比 $\lambda_0=10^{-20}$ 小二十多个数量级。

## 独立复算

另写的程序用不同的算法复算了关键中间量，不调用本程序的函数。

| 量 | 证书程序（第二个框 / 第一个框） | 另写的程序 | 另写程序的算法 |
| :--- | :--- | :--- | :--- |
| $\inf_{[496,704]}V$ | $\ge0.27384944$ | $\ge0.27399258$；真最小值约 $0.2741479$，在 $r\approx589.332$（浮点参考） | 步长 $1/64$ 的格点上求 $V$ 的球值，加上证明过的 $\lvert V''\rvert\le7.0630$ 给出的插值损失 $\le2.16\times10^{-4}$ |
| $\Omega(704)-c_2$ | $\ge0.33740264$ | $0.337402649347$ | 直接求球值 |
| 每个矩阵元的求积误差 | $\le4.70\times10^{-34}$ / $\le6.04\times10^{-35}$ | $4.67\times10^{-34}$ / $6.00\times10^{-35}$ | 每个矩形的边界用步长 $0.005$–$0.02$ 的球覆盖，求 $\lvert\widetilde W\rvert$ 的最大值，再按同一公式求和 |
| 偶扇区 $m_0$，$m_1$ | $\le4.33320600079\times10^{15}$，$\le1.78359372800\times10^{15}$ / $\le1.75230811720\times10^{15}$，$\le4.61640771650\times10^{14}$ | $4.33320583211\times10^{15}$，$1.78359360331\times10^{15}$ / $1.75230808280\times10^{15}$，$4.61640768353\times10^{14}$（浮点参考） | 不同的求积（$[0,16]$ 每单位长 $72$ 点，$[16,496]$ 每 $12$ 长 $64$ 点）自己组装全部截面矩阵，贝塞尔值用精确中点的向上递推，$400$ 位近似求解。证书的界应在独立值的 $1$ 到 $(1+\eta)/(1-\eta)$ 倍之间 |
| 奇扇区 $m_0$，$m_1$ | $\le1.13073012130\times10^{12}$，$\le3.96124380362\times10^{11}$ / $\le1.28824200723\times10^{12}$，$\le2.50246912520\times10^{11}$ | $1.13073012122\times10^{12}$，$3.96124380361\times10^{11}$ / $1.28824200723\times10^{12}$，$2.50246912514\times10^{11}$（浮点参考） | 同上 |
| $\Phi_1$ | $\le46.333$ / $\le5.9977$ | $46.331640$ / $5.9976433$ | 柯西—施瓦茨界；$\psi_0(x_m)$ 用球上的数值积分 |
| $\mathcal Q(\psi_0)$ | $\le1.60\times10^{-8}$ / $\le1.61\times10^{-8}$ | $5.2606824627\times10^{-9}$ / $5.6063155302\times10^{-9}$，球半径小于 $10^{-33}$ | 在傅里叶一侧计算：$\widehat{q\psi_0^2}$ 在 $[0,2\tau_0]$ 上是有理系数多项式，素数部分是四项有限和，阿基米德部分化成 $[0,2\tau_0]$ 上的球积分加闭式常数 |
| (C) 的左边 | $\le0.26648$ / $\le0.086548$ | $0.087776$ / $0.030276$ | 用上一行的 $\mathcal Q(\psi_0)$ 与独立的 $\mu_0,\mu_1$（浮点参考） |
| $B_0=\log5$ 的 $\mathcal Q(\psi_0)$ | 在 $[0.0008998,\,0.0009018]$ / $[2.902,\,2.910]\times10^{-6}$ 内 | $0.000900889062$ / $2.906423359\times10^{-6}$ | 同上 |

另写的程序不随本文发布。它们与证书程序一样依赖 python-flint 0.9.0，所以只是旁证：它们能发现算法、公式与实现的错误，不能发现库本身的错误。$\mathcal Q(\psi_0)$ 的两种算法差别很大：证书程序在 $[0,R_2]$ 上求积再加尾项界，另写的程序在傅里叶一侧精确计算，两者相容。

## 对照运行

改坏输入后程序应当拒绝。在第二个框、$B_0=3727/2000$ 上试了下面这些改法。`--mutate` 改的是数学本身；这样的运行即使通过每一项检查，也只打印 `CONTROL` 行并以退出码 $3$ 结束。

| 改法 | 命令行参数 | 结果 | 用时（墙钟 / CPU） |
| :--- | :--- | :--- | :--- |
| 去掉 $p\,F(i/2)^2$ 项 | `--mutate noP` | 拒绝：偶扇区截面不正定 | 5m03s / 1m59s |
| 去掉 $n=5$ 项（$V$ 与 $c_2$ 一起） | `--mutate drop5` | 拒绝：偶扇区截面不正定 | 4m39s / 1m54s |
| $n=5$ 项的权减半 | `--mutate half5` | 拒绝：偶扇区截面不正定 | 4m24s / 1m55s |
| $\log\pi$ 反号 | `--mutate logpi` | 拒绝：(C) 不成立，左边 $\le38.07$ | 5m54s / 2m46s |
| 把框放宽到 $(21.01,21.03)$ | `--box 21.01 21.03` | 拒绝：偶扇区截面不正定 | 2m35s / 1m33s |
| 半带宽取 $15/8$ | `--B0 15/8` | 拒绝：偶扇区截面不正定 | 2m29s / 1m36s |
| $R_1=500$（$\Omega=c_2$ 在 $502.39$） | `--R1 500` | 拒绝：$\Omega(R_1)-c_2>0$ 不成立 | 0.2s / 0.2s |
| $R_1<R$ | `--R1 400` | 拒绝：参数检查 $R_1\ge R$ | 0.1s / 0.1s |
| $R=304$（$V$ 在 $[308.14,308.76]$ 上为负） | `--R 304` | 拒绝：$V$ 在 $r\approx308.756$ 附近证不出为正 | 1.0s / 0.6s |
| 去掉远段的求积误差 | `--mutate nofarerr` | 通过全部检查，以 `CONTROL` 行与退出码 $3$ 结束 | 4m18s / 2m41s |
| 去掉 $\mathcal Q(\psi_0)$ 的尾项 | `--mutate notail` | 通过全部检查，以 `CONTROL` 行与退出码 $3$ 结束 | 4m13s / 2m36s |

怎么读这张表。

- **$p$ 项、框宽与 $n=5$ 项。** 去掉 $p$ 项或放宽框，偶扇区的截面就不再正定，这与已有证书相同。$n=5$ 项去掉或权减半，截面也不再正定，所以漏掉或写错 $n=5$ 的程序给不出证书。
- **$B_0=15/8$。** 被拒绝只说明这组参数与这个 $\psi_0$ 不够，不说明这时定位窗存在。
- **$\log\pi$ 反号。** 这使 $V$ 整体增大 $2\log\pi$。$\psi_0$ 是按真的 $V$ 设计的，$\mathcal Q(\psi_0)$ 于是变成约 $1.86\times10^{8}$，(C) 不成立。改后的命题是否为真不知道，所以这一行只说明 (C) 通过 $\mathcal Q(\psi_0)$ 依赖 $V$。已有证书在 $B_0=\log5$ 上做同一改法时通过。
- **$R_1$ 与 $R$ 的三行。** 这是尾部前提的检查：$\Omega(R_1)>c_2$ 要求 $R_1>502.39$，$V$ 在 $[308.14,308.76]$ 上为负；程序停在这一段的右端零点附近。
- **最后两行。** 两次运行都通过了全部检查。远段误差只有 $1.6\times10^{-41}$，远小于合计的 $4.7\times10^{-34}$。去掉尾项后，$\mathcal Q(\psi_0)$ 的区间仍然包含真值 $5.26\times10^{-9}$，余量足够。所以这两项写错时运行发现不了，它们的正确性靠第 2、3 小节的推导。这样的运行不打印 `CERTIFIED`。

## 运行

```sh
python3 -B first-two-ordinates-band-obstruction-certificate.py
python3 -B first-two-ordinates-band-obstruction-certificate.py --preset first
python3 -B first-two-ordinates-band-obstruction-certificate.py --B0 log5
python3 -B first-two-ordinates-band-obstruction-certificate.py --B0 log5 --preset first
```

第一行是第二个框 $B_0=3727/2000$，第二行是第一个框 $B_0=3527/2000$，后两行重做 $B_0=\log5$。需要 Python 与 python-flint 0.9.0，不读任何文件。

四条默认命令的用时，`nice` 运行，四核机器上同时有别的计算在运行：

| 命令 | 墙钟 | CPU |
| :--- | :--- | :--- |
| 第二个框，$B_0=3727/2000$ | 388 秒 | 167 秒 |
| 第一个框，$B_0=3527/2000$ | 340 秒 | 176 秒 |
| 第二个框，$B_0=\log5$ | 200 秒 | 105 秒 |
| 第一个框，$B_0=\log5$ | 251 秒 | 111 秒 |

单核独占时用时接近 CPU 一列。各次运行的输出没有随本文发布。

## 没有覆盖的部分

- **文献结果没有对照原文。** (GW) 的写法与它所需的黎曼猜想前提、Paley–Wiener 定理、Akhiezer 分解、Phragmén–Lindelöf 原理、Bernstein 椭圆上的切比雪夫系数界，都是凭记忆按通行表述引用的。
- **球算术库被信任。** 本程序与独立复算都用 python-flint 0.9.0；库里的错误会同时影响两者。浮点抽样（mpmath）只核对了 $V$ 的若干点值。
- **半带宽更大的情形没有结论。** 第二个框在 $3727/2000$ 与 $15/8$ 之间、第一个框在 $3527/2000$ 与 $15/8$ 之间，本证明不适用；$B_0=15/8$ 的对照运行被拒绝，只说明这个 $\psi_0$ 与这组参数不够，不说明定位窗存在。
- **计数窗不在本文范围内**：它只要求在实轴上非负。
- **定理只排除满足所列符号条件的窗**，即附录 C.14 的正和判据所用的那一类。
- **常数没有收紧。** $\mathcal Q(\psi_0)$ 的上界约为真值的三倍，宽度来自尾项；$\mu_0,\mu_1$ 来自很小的 $\lambda_0$ 与接近奇异的截面矩阵；$\psi_0$ 来自浮点设计，没有取到最优。
- **对照运行不灵敏的地方**：远段误差、尾项这类误差项写小了，只要仍在余量之内，运行发现不了；它们的正确性靠第 2、3 小节的推导。$\tau=B_0/2$ 是定义，程序不检查。
