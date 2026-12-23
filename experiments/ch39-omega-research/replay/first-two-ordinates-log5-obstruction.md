# 首两枚纵标的定位窗：傅里叶支撑不能留在 $(-\log5,\log5)$ 内

《OMEGA 统一》附录 C.14 用三个偶窗标定黎曼 $\zeta$ 函数的首两枚正纵标，素数和里出现哪些素数幂由窗的半带宽决定。本文证明：对第一个框 $(L_1,U_1)=(14.134725139,\,14.134725145)$ 与第二个框 $(L_2,U_2)=(21.022039636,\,21.022039642)$，半带宽严格小于 $\log5$ 的定位窗都不存在。所以只用素数幂 $2,3,4$ 认证不了其中任何一个框。证明只用显式公式的素数一侧，不用任何零点的位置，也不用零点计数界。

复算程序是同目录的 `first-two-ordinates-log5-obstruction-certificate.py`。

## 定理

记 $(L,U)$ 为 $(L_1,U_1)$ 或 $(L_2,U_2)$，$w=U-L=6\times10^{-9}$，$q(u)=(u^2-L^2)(U^2-u^2)$，$\tau=\tfrac12\log5$。对偶窗 $H$，记 $S(H)=\sum_{\gamma>0}H(\gamma)$，求和取遍 $\zeta$ 的正纵标。

**定理。** 设 $H$ 是偶的整函数，在实轴上取实值，满足下面公式 (GW) 的检验函数条件，$\widehat H$ 的支撑含于 $[-B,B]$，$B<\log5$。再设 $H$ 在正半轴上于开框 $(L,U)$ 外非正，且 $H(L)=H(U)=0$。则 $S(H)\le0$。

附录 C.14 的认证要求两个定位窗都满足 $S(H)>0$，所以这样的窗做不了定位窗。证明对两个框是同一个，只有第 2、3 小节的数值常数和 $\psi_0$ 的系数随框而变。

## 用到的已有结果

1. **Guinand–Weil 公式 (GW)。** 设 $H$ 在带 $\lvert\operatorname{Im}z\rvert\le\tfrac12+\varepsilon$ 内解析，在带内 $H(z)\ll(1+\lvert z\rvert)^{-1-\delta}$，并且是偶函数。则

   $$S(H)=H(i/2)+\frac1{4\pi}\int_{\mathbb R}H(r)\,\Omega(r)\,dr-\frac1{2\pi}\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}\,\widehat H(\log n),$$

   其中 $\Omega(r)=\operatorname{Re}\psi(\tfrac14+\tfrac{ir}2)-\log\pi$，$\psi$ 是双伽马函数，$\widehat H(x)=\int H(u)e^{-ixu}\,du$。这是 Carneiro–Chandee–Milinovich 的引理 5（arXiv:1309.1526v1）对偶函数除以 $2$ 的写法，以黎曼猜想为前提；附录 C.14 用同一写法，前提由冻结定理 `D5/S3/Zeros/GRH.riemannHypothesis` 提供。
2. **Akhiezer 分解定理。** 指数型为 $\sigma$、在实轴上非负且可积的整函数可写成 $\lvert F\rvert^2$（在实轴上），$F$ 是指数型 $\sigma/2$ 的整函数。
3. **半平面上的 Phragmén–Lindelöf 原理。** 设 $f$ 在闭上半平面解析且有指数型，在实轴上 $\lvert f\rvert\le M$，记 $h=\limsup_{y\to+\infty}y^{-1}\log\lvert f(iy)\rvert$。则在上半平面 $\lvert f(z)\rvert\le Me^{h\operatorname{Im}z}$。
4. **Bernstein 椭圆上的切比雪夫系数界。** $f$ 在焦点为 $\pm1$、半轴之和为 $\rho$ 的椭圆内解析且 $\lvert f\rvert\le M$ 时，$f=\sum_k a_kT_k$ 的系数满足 $\lvert a_k\rvert\le2M\rho^{-k}$。
5. **球贝塞尔函数与勒让德多项式的标准恒等式**，用到的每一条在证明里写出。

第 2 至第 4 条按通行表述引用，本文没有重新证明，也没有对照原文核对。

## 证明

### 1 化归到一个二次型

**记号。** $PW_\sigma$ 是指数型至多为 $\sigma$、在实轴上平方可积的整函数。令

$$V(r)=\Omega(r)-2\sum_{n=2,3,4}\frac{\Lambda(n)}{\sqrt n}\cos(r\log n),\qquad W=-qV,\qquad p=-q(i/2)=(L^2+\tfrac14)(U^2+\tfrac14).$$

设 $F$ 在实轴上取实值，是偶函数或奇函数，$qF^2$ 满足 (GW) 的条件，且 $\widehat{qF^2}$ 的支撑含于 $(-\log5,\log5)$。这时素数和里只有 $n=2,3,4$，由 (GW)

$$\mathcal Q(F):=-S(qF^2)=p\,F(i/2)^2+\frac1{4\pi}\int_{\mathbb R}W(r)F(r)^2\,dr .$$

**第 1 步：商。** $H$ 是偶函数，在 $\pm L,\pm U$ 处为零，所以 $K=H/q$ 是偶的整函数，在实轴上取实值，指数型至多为 $B$，在实轴上 $K(u)\ll(1+\lvert u\rvert)^{-5-\delta}$。在正半轴上开框之外 $H\le0$ 而 $q<0$，所以 $K\ge0$；由连续性 $K(L),K(U)\ge0$；由偶性，$K$ 在 $\pm(L,U)$ 之外非负。令 $c=\max\bigl(0,-\min_{[L,U]}K\bigr)$。

**第 2 步：补成非负。** 取第 3 小节的显式函数 $\psi_0$：实偶，属于 $PW_{\tau_0}$，$\tau_0=4/5<\tau$，在框上 $\psi_0\ge1$，在实轴上 $\psi_0(u)=O(\lvert u\rvert^{-6})$。令 $\varphi=\psi_0^2$，$\widetilde K=K+c\varphi$。框内 $K\ge-c$ 且 $\varphi\ge1$，框外 $K\ge0$，所以 $\widetilde K$ 在整个实轴非负。它的指数型至多为 $\sigma:=\max(B,2\tau_0)<\log5$，在实轴上可积。

这里必须取 $\tau_0<\tau$。若 $\psi_0$ 的型恰为 $\tau$，$\widetilde K$ 的型可以恰为 $\log5$，素数和会多出 $n=5$ 的边界项。

**第 3 步：分解。** 由 Akhiezer 定理，$\widetilde K=\lvert F\rvert^2$，$F$ 的指数型为 $\sigma/2$，$\int\lvert F\rvert^2=\int\widetilde K<\infty$，所以 $F\in PW_{\sigma/2}$。令 $F^*(z)=\overline{F(\bar z)}$，$G=(F+F^*)/2$，$J=(F-F^*)/(2i)$。二者在实轴上取实值，属于 $PW_{\sigma/2}$，实轴上 $\widetilde K=G^2+J^2$。再分偶奇部分 $G=G_e+G_o$、$J=J_e+J_o$。$\widetilde K$ 是偶函数，交叉项 $2(G_eG_o+J_eJ_o)$ 是奇函数，所以它为零，

$$\widetilde K=G_e^2+G_o^2+J_e^2+J_o^2 .$$

**第 4 步：衰减。** 实轴上四个部分的平方都不超过 $\widetilde K$（对偶部分用 $G_e(u)^2\le\tfrac12(G(u)^2+G(-u)^2)$ 与 $\widetilde K$ 的偶性），所以每个部分 $\ll(1+\lvert u\rvert)^{-(5+\delta)/2}$。设 $g$ 是指数型 $s$ 的整函数，在实轴上 $\lvert g(x)\rvert\le M(1+\lvert x\rvert)^{-a}$。函数 $f(z)=g(z)(z+i)^ae^{isz}$ 在闭上半平面解析（$z+i$ 在那里不为零），有指数型。在实轴上 $\lvert f\rvert\le M$，因为 $\lvert x+i\rvert\le1+\lvert x\rvert$。沿正虚轴，$g$ 的增长率不超过 $s$，$e^{isz}$ 贡献 $-s$，$(z+i)^a$ 只有多项式增长，所以上面第 3 条里的 $h$ 满足 $h\le0$，上半平面里 $\lvert f\rvert\le M$。下半平面用 $g(z)(z-i)^ae^{-isz}$ 同样处理。又 $\lvert z\pm i\rvert\ge(1+\lvert x\rvert)/\sqrt2$，所以在每个水平带 $\lvert y\rvert\le c$ 内 $\lvert g(x+iy)\rvert\le2^{a/2}Me^{sc}(1+\lvert x\rvert)^{-a}$。取 $a=(5+\delta)/2$：四个 $qG_\bullet^2$ 都满足 (GW) 的条件，$\int r^4G_\bullet^2<\infty$，并且 $\widehat{qG_\bullet^2}$ 的支撑含于 $[-\sigma,\sigma]\subset(-\log5,\log5)$。

**第 5 步：线性。** $H=q\widetilde K-cq\varphi$，各项都满足 (GW) 的条件，于是

$$S(H)=-\mathcal Q_\Sigma+c\,\mathcal Q(\psi_0),\qquad\mathcal Q_\Sigma=\mathcal Q(G_e)+\mathcal Q(G_o)+\mathcal Q(J_e)+\mathcal Q(J_o).$$

**第 6 步：点值与导数。** 第 2 小节给出常数 $\mu_0,\mu_1$，使 $\mathcal Q_\Sigma\ge0$，并且对框内一切 $x$，向量 $v=(G,J)$ 满足

$$\lvert v(x)\rvert^2\le\mu_0\,\mathcal Q_\Sigma,\qquad\lvert v'(x)\rvert^2\le\mu_1\,\mathcal Q_\Sigma .$$

于是框内 $\lvert\widetilde K'\rvert=2\lvert GG'+JJ'\rvert\le2\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma$。若 $c>0$，$K$ 在框内某点取值 $-c$，该点到较近端点的距离不超过 $w/2$，端点处 $K\ge0$。由中值定理，记 $\Phi_1=\sup_{[L,U]}\lvert\varphi'\rvert$，

$$c\le\frac w2\sup_{[L,U]}\lvert K'\rvert\le\frac w2\bigl(2\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma+c\,\Phi_1\bigr).$$

若 $\tfrac w2\Phi_1<1$，则 $c\le w\sqrt{\mu_0\mu_1}\,\mathcal Q_\Sigma/(1-\tfrac w2\Phi_1)$，于是

$$S(H)\le-\mathcal Q_\Sigma\left[1-\frac{w\sqrt{\mu_0\mu_1}\,\mathcal Q(\psi_0)^+}{1-\frac w2\Phi_1}\right],$$

其中 $x^+=\max(x,0)$。方括号为正时 $S(H)\le0$。$c=0$ 时直接有 $S(H)=-\mathcal Q_\Sigma\le0$。所以定理归结为不等式

$$w\sqrt{\mu_0\mu_1}\,\mathcal Q(\psi_0)^+<1-\tfrac w2\Phi_1 .\tag{C}$$

### 2 下方形式与有限截面

**下方形式。** 取 $R=256$，令 $c_2=2\sum_{n=2,3,4}\Lambda(n)n^{-1/2}$。$\Omega$ 在 $[0,\infty)$ 上递增，因为 $\frac{d}{dy}\operatorname{Re}\psi(a+iy)=\sum_{n\ge0}\frac{2y(n+a)}{((n+a)^2+y^2)^2}>0$。所以 $\lvert r\rvert\ge R$ 时 $V(r)\ge\Omega(R)-c_2$，程序检查这个数为正。又 $\lvert q(r)\rvert/r^4=(1-L^2/r^2)(1-U^2/r^2)$ 在 $r>U$ 上递增，于是

$$\frac{W(r)}{4\pi}\ge c_Rr^4\quad(\lvert r\rvert\ge R),\qquad c_R=\Bigl(1-\frac{L^2}{R^2}\Bigr)\Bigl(1-\frac{U^2}{R^2}\Bigr)\frac{\Omega(R)-c_2}{4\pi}.$$

所以对第 1 小节的每个部分 $F=G_\bullet$，

$$\mathcal Q(F)\ge b(F):=p\,F(i/2)^2+\frac1{4\pi}\int_{\lvert r\rvert<R}WF^2+c_R\int_{\lvert r\rvert>R}r^4F^2 .$$

**坐标。** 令 $\Gamma=-u^2F$。$F\in PW_\tau$ 且 $\int u^4F^2<\infty$ 等价于傅里叶侧 $f\in H^2_0(-\tau,\tau)$；这时 $\Gamma\in PW_\tau$，$\Gamma(0)=\Gamma'(0)=0$，$\lVert\Gamma\rVert_2^2=\int u^4F^2$。函数 $e_n(u)=\sqrt{(2n+1)\tau/\pi}\,j_n(\tau u)$（$n\ge0$，$j_n$ 是球贝塞尔函数）是 $PW_\tau$ 的标准正交基，傅里叶侧是勒让德多项式；$\{e_n\}_{n\ge2}$ 张成 $\{\Gamma:\Gamma(0)=\Gamma'(0)=0\}$。由 $F(i/2)=4\Gamma(i/2)$，

$$b=c_R\lVert\Gamma\rVert^2+\int_{-R}^R\Bigl(\frac{W}{4\pi u^4}-c_R\Bigr)\Gamma^2+16p\,\Gamma(i/2)^2 .$$

这是 $\Gamma$ 的有界二次型，偶奇两个扇区不耦合。

**有限截面。** 每个扇区取前 $185$ 个基函数（$2\le n\le371$ 中同奇偶的）。写 $\Gamma=a+\beta$，$a$ 在截面内，$\beta$ 是其余部分。记 $h=\frac{W}{4\pi u^4}-c_R$，$\lvert h\rvert\le H_{\max}/u^4$。由泊松积分 $j_n(z)=\frac{z^n}{2^{n+1}n!}\int_{-1}^1\cos(zt)(1-t^2)^n\,dt$ 得 $\lvert j_n(z)\rvert\le\lvert z\rvert^ne^{\lvert\operatorname{Im}z\rvert}/(2n+1)!!$。用它和柯西—施瓦茨不等式得到三组界：

- $\int_{-R}^R\lvert h\rvert\beta^2\le\varepsilon_t\lVert\beta\rVert^2$；
- $\int\lvert h\rvert a^2\le C_A\lVert a\rVert^2$，$C_A=H_{\max}(2\tau/\pi)^4$，来自两次庞加莱不等式：$f\in H^2_0(-\tau,\tau)$ 时 $\lVert f\rVert\le(2\tau/\pi)^2\lVert f''\rVert$；
- $\lvert\beta(i/2)\rvert^2\le\varepsilon_P\lVert\beta\rVert^2$，$\lvert a(i/2)\rvert^2\le S_a\lVert a\rVert^2$。

于是 $b(\Gamma)\ge a^{\mathsf T}(T-\delta_1)a+(c_R-\delta_1-\delta_2)\lVert\beta\rVert^2$，其中 $T$ 是截面矩阵（含 $c_RI$ 与 $p$ 项），$\delta_1=\sqrt{C_A\varepsilon_t}+16p\sqrt{S_a\varepsilon_P}$，$\delta_2=\varepsilon_t+16p\,\varepsilon_P$。

**矩阵元与求积误差。** $\int_{-R}^Rh\,e_me_n$ 按单位长分段，每段用 $64$ 点高斯—勒让德求积，节点处的 $j_n$ 在 $600$ 位球算术中由幂级数与向下递推算出。$N$ 点求积的误差这样控制：把被积函数换到 $[-1,1]$ 上并展开成切比雪夫级数，系数 $\lvert a_k\rvert\le2M\rho^{-k}$；求积对次数不超过 $2N-1$ 的多项式精确；节点对称，奇次 $T_k$ 的积分与求积值都是零；偶数 $k\ge4$ 时 $\int_{-1}^1T_k=2/(1-k^2)$，求积值的绝对值不超过权之和 $2$，所以单项误差不超过 $2/15+2=32/15$。对偶数 $k\ge2N$ 求和（$N\ge2$），

$$\lvert I-I_N\rvert\le\frac{64}{15}\,M\,\frac{\rho^{2-2N}}{\rho^2-1}.$$

程序取椭圆的短半轴为 $0.4$（按单位长段计），这时 $\rho=0.8+\sqrt{1.64}$，长半轴约为 $0.6403$。$M$ 取被积函数在包含椭圆的矩形上的上界：$e_n(z)/z^2$ 是某个 $f\in H^2_0$ 的傅里叶变换，在 $\lvert\operatorname{Im}z\rvert\le0.4$ 上 $\lvert e_n(z)/z^2\rvert\le\frac{e^{0.4\tau}}{2\pi}4\tau^2\sqrt{4\pi\tau}<1.81$；$\lvert W(z)/4\pi-c_Rz^4\rvert$ 在矩形上用复球封装取上界，矩形内 $\operatorname{Re}(\tfrac14\pm\tfrac{iz}2)\ge0.05$，离开 $\psi$ 的极点。封装的做法：第 $0$、$1$、$2$ 段把矩形切成 $16\times8$ 个盒，其余各段先取整个矩形为一个盒；盒上的封装若不是有限的（双伽马函数的球算术在宽盒上会这样，第 $3$ 到 $35$ 段的整盒都是），就把盒四等分再算，直到每一块都得到有限的封装，上界取各块上端点的最大值。程序里所有的上确界都这样取：只比较精确的上端点，遇到非有限的封装就细分或报错，不会把它当作零。

**正定性与点值。** 用中点算术求近似的 $LDL^{\mathsf T}$ 分解，取浮点矩阵 $Z\approx D^{-1/2}L^{-1}$，再在球算术里算 $S=ZAZ^{\mathsf T}$，$A=T-(\delta_1+\lambda_0)I$，$\lambda_0=10^{-20}$，并检查 $\eta=\lVert S-I\rVert_\infty<1$。由惯性律 $A\succ0$，并且对任何向量 $k$，$k^{\mathsf T}A^{-1}k\le\lVert Zk\rVert^2/(1-\eta)$。取框中点 $x_m$，点值泛函的坐标是 $k_n=-e_n(x_m)/x_m^2$，导数泛函的坐标是 $d_n=\frac{d}{du}\bigl(-e_n/u^2\bigr)(x_m)$；截面之外的部分用同一个 $j_n$ 界与 $j_n'=(nj_{n-1}-(n+1)j_{n+1})/(2n+1)$ 控制，贡献记为 $\varepsilon_k$。于是每个扇区有

$$\lvert F(x_m)\rvert^2\le m_0\,b(F),\qquad\lvert F'(x_m)\rvert^2\le m_1\,b(F),\qquad b(F)\ge\lambda_0\lVert\Gamma\rVert^2,$$

$m_0=\lVert Zk\rVert^2/(1-\eta)+\varepsilon_k/(c_R-\delta_1-\delta_2)$，$m_1$ 同理。特别地 $b\ge0$，所以 $\mathcal Q_\Sigma\ge0$。

**从中点到整个框。** $\lvert F''(y)\rvert\le\frac1{2\pi}\int t^2\lvert f\rvert\le C_2\lVert\Gamma\rVert$，$C_2=\frac1{2\pi}\sqrt{2\tau^5/5}\,(2\tau/\pi)^2\sqrt{2\pi}$。于是 $\lvert v''\rvert^2\le C_2^2\,\mathcal Q_\Sigma/\lambda_0$。偶奇两部分用柯西—施瓦茨不等式合并，记上标 $e,o$ 为两个扇区，得到对框内一切 $x$ 成立的常数

$$\sqrt{\mu_1}=\sqrt{m_1^{e}+m_1^{o}}+\tfrac w2\,C_2\lambda_0^{-1/2},\qquad\sqrt{\mu_0}=\sqrt{m_0^{e}+m_0^{o}}+\tfrac w2\sqrt{\mu_1}.$$

### 3 显式的 $\psi_0$

$$\psi_0(u)=\frac{\tau_0}{\pi}\int_0^1G_p(s)\cos(\tau_0us)\,ds,\qquad G_p(s)=(1-s^2)^5\sum_{k=0}^{13}a_kP_{2k}(s),\qquad\tau_0=\tfrac45 .$$

$a_k$ 是写在程序里的 $14$ 个精确有理数，两个框各一组。它们来自浮点设计，证明只把它们当作系数。$G_p$ 是 $36$ 次偶多项式，在 $s=1$ 处有五重零点，所以：

- $\psi_0$ 是实的偶函数，指数型为 $\tau_0$；分部积分给出闭式，由此在 $u\ge R_2$ 上 $\lvert\psi_0(u)\rvert\le A_6u^{-6}$；
- 在带内 $\lvert\psi_0(z)\rvert\le\frac{\tau_0}{\pi}e^{\tau_0\lvert\operatorname{Im}z\rvert}\int_0^1\lvert G_p\rvert$；
- $\sup\lvert\psi_0'\rvert\le\frac{\tau_0^2}{\pi}\int_0^1s\lvert G_p\rvert$，由此得到 $\Phi_1$ 的上界。

框上 $\psi_0\ge1$ 由程序判定。第二个框上直接在球 $[L,U]$ 上求值。第一个框上闭式里各项相消太重，球上求值得到的区间过宽，程序改用中值定理：中点处的值加减 $\tfrac w2\sup\lvert\psi_0'\rvert$。两种办法得到的都是 $\psi_0$ 在框上取值的严格包络。$\mathcal Q(\psi_0)=p\,\psi_0(i/2)^2+\frac1{2\pi}\int_0^\infty W\psi_0^2$ 的上界分两段：$[0,400]$ 上每单位长用 $96$ 点高斯—勒让德求积，误差界同上；$[400,\infty)$ 上用 $\lvert q\rvert\le r^4$、$\lvert\psi_0\rvert\le A_6r^{-6}$ 与 $\Omega(r)\le\Omega(400)+\log(r/400)+1.3/400$。最后一式来自 $\frac{d\Omega}{dr}\le\frac1r+\frac{1.3}{r^2}$，它由上面的导数级数与单峰函数的求和估计 $\sum_nf(n+a)\le\int f+\max f$ 推出。

## 证书的输出

全部常数在程序里由精确有理数或球算术常数算出：$L,U$ 由十进制字符串转成有理数，$\pi$ 与对数是球，$\psi$ 用复球的双伽马函数，$\psi_0$ 的系数是有理数。默认参数是 $R=256$、每扇区 $185$ 个基函数、每单位长 $64$ 点、$600$ 位精度，$\mathcal Q(\psi_0)$ 积分到 $400$、每单位长 $96$ 点。

| 量 | 第二个框 | 第一个框 |
| :--- | :--- | :--- |
| $\Omega(R)-c_2$ | $0.76532622\ldots>0$ | 同左 |
| $c_R$ | $0.0600841\ldots$ | $0.0605319\ldots$ |
| 每个矩阵元的求积误差 | $\le7.47\times10^{-29}$ | $\le5.36\times10^{-29}$ |
| $\delta_1$，$\delta_2$ | $\le1.74\times10^{-44}$，$\le1.44\times10^{-96}$ | $\le1.76\times10^{-44}$，$\le1.45\times10^{-96}$ |
| $\eta$（偶扇区，奇扇区） | $4.54\times10^{-12}$，$3.04\times10^{-14}$ | $3.27\times10^{-11}$，$2.48\times10^{-13}$ |
| $\mu_0$，$\mu_1$ | $\le6.52\times10^{6}$，$\le2.31\times10^{6}$ | $\le1.07\times10^{10}$，$\le2.59\times10^{9}$ |
| $\Phi_1$ | $\le4.77\times10^{6}$ | $\le2.06\times10^{5}$ |
| $\mathcal Q(\psi_0)$ | 在 $[0.000899,\,0.000903]$ 内 | 在 $[2.90\times10^{-6},\,2.92\times10^{-6}]$ 内 |
| (C) 的左边 | $\le2.10\times10^{-5}$ | $\le9.17\times10^{-5}$ |
| (C) 的右边 | $\ge0.9856$ | $\ge0.9993$ |

表怎么读：每列一个框，最后两行就是不等式 (C)，两列里左边都比右边小四个数量级。程序以退出码 $0$ 和末行 `CERTIFIED` 结束。

## 对照运行

改坏输入后程序应当拒绝。在第二个框上试了四种改法，结果如下。

| 改法 | 命令行参数 | 结果 |
| :--- | :--- | :--- |
| 把框放宽到 $(21.01,21.03)$ | `--box 21.01 21.03` | 失败：偶扇区正定性不成立 |
| 去掉 $p\,F(i/2)^2$ 项 | `--mutate noP` | 失败：偶扇区正定性不成立 |
| 素数项加倍 | `--mutate prime2x` | 失败：$\Omega(R)-c_2>0$ 不成立 |
| $\log\pi$ 反号 | `--mutate logpi` | 通过 |

前两行说明证书确实依赖框宽与 $p$ 项。第三行在更早的一步被拒：素数项加倍后，$R=256$ 处的尾部下界 $\Omega(R)-c_2$ 已经不是正数，所以它只说明这个前置条件在起作用。第四种改法使 $V$ 整体增大 $2\log\pi$，改后的命题本身可以为真，所以它通过并不说明程序有错，只说明这一种改法不灵敏。

## 运行

```sh
python3 -B experiments/ch39-omega-research/replay/first-two-ordinates-log5-obstruction-certificate.py
python3 -B experiments/ch39-omega-research/replay/first-two-ordinates-log5-obstruction-certificate.py --preset first
```

第一行是第二个框，第二行是第一个框。

需要 Python 与 python-flint 0.9.0，不读任何文件，每个框单核约三分钟（四核机器在其他任务占用下，第二个框实测 138 秒，第一个框 157 秒）。

## 没有覆盖的范围

- 计数窗不在本文范围内：它只要求在实轴上非负，附录 C.14 里已有半带宽小于 $\log2$ 的上计数窗。
- 半带宽在 $\log5$ 与 $15/8$ 之间的情形没有结论：这时素数和多出 $n=5$，上面的二次型要换。
- 定理只排除满足所列符号条件的窗，即附录 C.14 的正和判据所用的那一类。
- 证书的常数没有收紧：$\mu_0$ 比有限维数值估计大约三个数量级，$\psi_0$ 也没有取到最优。
