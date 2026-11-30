# 三个无镜像零模与 Kähler Einstein–Maxwell 单场解

设 $h:\Sigma_3\to E$ 是两钟商上的全纯三盖，$X=\Sigma_3\times\widehat E$ 固定其乘积复结构，$p,q$ 是两个投影。原几何线 $P_h=(h,\mathrm{id})^*\mathcal P$ 在每个 Kähler 度量上都有三个同手征零模。若其曲率也是唯一的无源 Maxwell 场，则任意 Kähler 度量、任意宇宙常数 $\Lambda$ 都不能解欧氏 Einstein–Maxwell 方程。给这同一场的线丛张量一条横向次数一的线后，剪切 Kähler 度量给出显式的负 $\Lambda$ 解。此时实际提供引力源的 Chern 联络也给出恰好三个零模，镜像核为零。[商环面的复结构选择](ch39-shell-quotient-clock-complex-modulus.md) · [三盖上的几何线与 Dirac 核](ch39-shell-three-unpaired-zero-modes.md)

## 单场方程在 Kähler 曲面上的两个系数

取复定向，实曲率符号为 $\nabla^2=-iF$，$[F/(2\pi)]=f$。设 $\kappa=8\pi G/e^2>0$，球面的标量曲率取正。欧氏单场方程为
$$
dF=d{*}F=0,\qquad
\operatorname{Ric}=\Lambda g+\kappa T,\qquad
T_{ij}=F_{ik}F_j{}^k-\tfrac14 g_{ij}F_{kl}F^{kl}.
$$
应力的迹为零，故标量曲率 $R=4\Lambda$。采用 $\omega(U,V)=g(JU,V)$ 和 $\rho(U,V)=\operatorname{Ric}(JU,V)$，有 $[\rho/(2\pi)]=c_1(X)$。本篇的各个实通量类均为 $(1,1)$ 类。紧 Kähler 流形上的 Hodge 拉普拉斯保持类型，故 Maxwell 调和代表 $F$ 为 $(1,1)$ 形式。复维二时，这种形式的自对偶部分为 $F^+=a\omega$，原始部分反自对偶。Maxwell 方程给 $dF^+=0$，于是 $da\wedge\omega=0$。楔乘非退化的 $\omega$ 在一形式上单射，故 $a$ 为常数。

在一点用酉正交标架将实 $(1,1)$ 形式对角化，写
$$
\omega=e^{12}+e^{34},\quad F=s\,e^{12}+t\,e^{34},\quad a=(s+t)/2 .
$$
两复平面上的应力系数依次为 $(s^2-t^2)/2$ 和 $(t^2-s^2)/2$，即 $2a(s-a)$ 和 $2a(t-a)$。因此 $\rho$ 满足逐点恒等式
$$
\rho=A_0\omega+B_0F,\qquad A_0=\Lambda-2\kappa a^2,\quad B_0=2\kappa a .
$$
它也涵盖 $a=0$ 的反自对偶情形。以 $W=[\omega/(2\pi)]$ 记 Kähler 类。由 $F\wedge\omega=a\omega^2$ 和 $\rho\wedge\omega=(R/4)\omega^2$ 得
$$
c_1(X)=A_0W+B_0 f,\qquad
a=\frac{f\cdot W}{W^2},\qquad \Lambda=\frac{c_1(X)\cdot W}{W^2}.
$$

## 纯混合通量与纵向扭曲的障碍

令 $\alpha,\beta$ 分别为两个因子的面积一上同调生成元在 $X$ 上的拉回，$c=c_1(P_h)$。采用与椭圆加法相容的主极化符号，在 $E\times\widehat E$ 的周期一坐标 $(x,y;u,v)$ 中，归一化庞加莱类为 $dx\wedge dv-dy\wedge du$。它的平方是 $-2\,dx\wedge dy\wedge du\wedge dv$。沿 $h$ 拉回乘盖度三，给出复定向的杯积与切丛陈类
$$
(\alpha,\beta,c)\colon\quad
\begin{pmatrix}0&1&0\\1&0&0\\0&0&-6\end{pmatrix},\qquad
c_1(X)=-4\alpha .
$$
写单场的通量类为 $f=c+m\alpha+n\beta$，$m,n$ 是外张量两因子线丛的次数。原几何线取 $m=n=0$。以一条垂直椭圆纤维检验方程，有 $\alpha\cdot W>0$、$\alpha\cdot f=n$ 和 $\alpha\cdot c_1(X)=0$。因此
$$
\Lambda=-4\frac{\alpha\cdot W}{W^2}<0,\quad A_0<0,\quad
A_0(\alpha\cdot W)+B_0 n=0 .
$$
若 $n=0$，最后一式即与 $A_0<0$ 矛盾。也可只用纤维方程得 $A_0=0$，再从 $-4\alpha=B_0(c+m\alpha)$ 的混合分量得 $B_0=0$，与非零 $c_1(X)$ 矛盾。任何纵向整数扭曲 $m$ 均在这个障碍内。所用的 $(1,1)$ 调和性与 Ricci 形式依赖于固定复结构上的 Kähler 条件。一般 Riemann 度量的单场问题仍待判断。[乘积上的作用、曲率约定与纯混合应力](ch39-three-mode-einstein-maxwell.md)

引力障碍并不改变这类线的 Dirac 核。任一自旋结构对应 $K_X$ 的全纯平方根，由两个因子的自旋线外积给出，因为 $\operatorname{Pic}^0(X)=\operatorname{Pic}^0(\Sigma_3)\times\operatorname{Pic}^0(\widehat E)$ 且 $K_X=p^*K_{\Sigma_3}$。把纵向自旋和度数 $m$ 的纵向扭曲合为 $D$，横向自旋和固定平线合为 $\eta$。沿 $p$ 的全纯导出推前为
$$
Rp_*(P_h\otimes p^*D\otimes q^*\eta)
\simeq (\iota_Z)_*(D|_Z)[-1],\qquad Z=h^{-1}(x_\eta).
$$
这里略去一维常数纤维，$Z$ 的概形长度恒为三。故各次 Dolbeault 维数为 $(0,3,0)$。固定复结构和这些全纯线时，对每个 Kähler 度量及相应的自旋联络、Hermitian Chern 联络，$D_{\mathrm{spin}}=\sqrt2(\bar\partial+\bar\partial^*)$ 给出同样的核维数。调和代表可通过改变线丛 Hermitian 度量实现，因为同类的实 $(1,1)$ 曲率之差是 $i\partial\bar\partial$ 势。改变平坦部分只会产生上述两个因子的平线扭曲。原物理取向反于复定向，故物理正负核为 $(3,0)$。[长度三推前的证明](ch39-shell-three-unpaired-zero-modes.md)

## 加一份横向通量后的单场解

通过主极化识别 $E$ 与 $\widehat E$，取椭圆上次数一的 theta 线 $N$。庞加莱线在两条零截面上规一化。取 $+$ 的加法约定，使它为加法拉回 $N$ 再消去两个因子所带的 $N$，略去刚性化的一维常数。令全纯自同构 $T(s,y)=(s,y+h(s))$。平方定理或归一化庞加莱线的普适性给出全纯同构
$$
L_1=P_h\otimes q^*N
\simeq T^*\bigl(p^*(h^*N)^{-1}\otimes q^*N\bigr).
$$
若使用反号的对偶识别，以 $-h$ 实现同一构造，可取对称的 $N=\mathcal O(0)$。额外平坦因子均可并入两侧的平线。剪切前括号内的两个次数为 $(-3,1)$。因为 $h$ 经原三阶旋转商下降，$T$ 与原 $C_3$ 作用对易。

在剪切前的乘积上给 $\Sigma_3$ 选面积 $A$ 的常曲率度量，给 $\widehat E$ 选面积 $B$ 的平坦度量，面积形式记 $\sigma_\Sigma,\sigma_E$。在上述两个全纯线因子上选常曲率 Chern 联络。曲线上可用 Poisson 方程调整各因子的 Hermitian 度量来实现指定的面积密度，这也适用于在分歧点处的 $(h^*N)^{-1}$。乘积上的单条外积线有实曲率
$$
F'=s\,\sigma_\Sigma+t\,\sigma_E,\qquad
s=-\frac{6\pi}{A},\qquad t=\frac{2\pi}{B}.
$$
这是同一场的两个曲率分量。$s,t$ 常值，故 $F'$ 闭且余闭。曲面 Gauss–Bonnet 给 $K_\Sigma=-8\pi/A$，环面的 $K_E=0$。方程的两个分量正是
$$
K_\Sigma=\Lambda+\frac{\kappa}{2}(s^2-t^2),\qquad
0=\Lambda-\frac{\kappa}{2}(s^2-t^2).
$$
因此任选 $A>0$ 和 $\kappa>0$，确定
$$
\boxed{\ \Lambda=-\frac{4\pi}{A},\qquad
\frac1{B^2}=\frac9{A^2}+\frac{2}{\pi\kappa A}\ } .
$$
也可先指定任何 $\Lambda<0$ 再定 $A$。同时沿 $T$ 拉回度量和这条线的联络，得到原复曲面 $X$ 上总通量 $c+\beta$ 的 Kähler Einstein–Maxwell 解。$A,B$ 是剪切坐标中的两个面积，$B$ 也是原垂直纤维面积。

耦合零模时直接使用这个提供应力的 Chern 联络。将任意自旋结构经 $T^{-1}$ 搬回乘积，自旋平方根仍有形式 $p^*S\otimes q^*\eta$，其中 $S^2=K_{\Sigma_3}$、$\eta^2=\mathcal O_{\widehat E}$。纵向线 $S\otimes(h^*N)^{-1}$ 次数 $2-3=-1$，故 $h^0=0$，Riemann–Roch 给 $h^1=3$。横向线 $\eta\otimes N$ 次数一，给 $(h^0,h^1)=(1,0)$。Künneth 公式使三条截面全处于 $X$ 的一次上同调，故原物理取向上
$$
(\dim\ker D_{\rm phys}^+,\dim\ker D_{\rm phys}^-)=(3,0).
$$
这一核维数其实只用固定的全纯数据，因此同样适用于该线在 $X$ 上的任意 Kähler 度量和 Chern 联络。剪切解还使这些数据满足单场引力方程。

## 一般非零横向通量允许哪些 Kähler 类

同一个归一化可处理所有 $m\in\mathbb Z,n\in\mathbb Z\setminus\{0\}$。设 $g_n(s,y)=h(s)+[n]y$。映射 $\Psi_n=(p,g_n)$ 是度 $n^2$ 的全纯非分歧覆盖，垂直导数是非零的 $n$。令 $\beta_E$ 为椭圆的面积一类，定义有理类
$$
\delta=g_n^*\beta_E/n^2=\beta+\frac{c}{n}+\frac{3\alpha}{n^2},\qquad
M=m-\frac3n .
$$
第一式来自椭圆加法拉回，在坐标上即 $(h^*dx+n\,du)\wedge(h^*dy+n\,dv)$ 除以 $n^2$。于是 $\delta^2=0,\ \alpha\cdot\delta=1,\ f=M\alpha+n\delta$。从 $A_0<0$ 与 Ricci 类方程可见 $W$ 必在 $\alpha,\delta$ 的张成内，写作 $W=u\alpha+v\delta$。垂直纤维与 $\delta$ 的半正代表给 $v=W\cdot\alpha>0,u=W\cdot\delta>0$。令 $s=M/u,t=n/v$，有
$$
W^2=2uv,\quad a=\tfrac12(s+t),\quad
\Lambda=-2/u,\quad \kappa(s^2-t^2)=2\Lambda .
$$
最后一式由 $\delta$ 系数 $A_0+B_0t=0$ 得到。故对指定的 $\kappa>0,\Lambda<0$，允许的类系数为
$$
u=-2/\Lambda,\qquad v=\frac{|n|}{\sqrt{(M/u)^2-2\Lambda/\kappa}} .
$$

这组必要条件对存在解亦充分。把 $\alpha$ 取作纵向常曲率的面积一形式 $\alpha_0$，令 $\delta_0=g_n^*(\text{平坦面积一形式})/n^2$。在 $X$ 上取
$$
\omega=2\pi(u\alpha_0+v\delta_0),\qquad F=2\pi(M\alpha_0+n\delta_0).
$$
沿 $\Psi_n$ 的局部乘积坐标，$\omega$ 为正定 Kähler 形式，$F$ 具有上面两个常本征密度 $s,t$。两个因子的高斯曲率为 $-4/u$ 和零，直接代入两个 Ricci 分量即得解。即使 $M,\delta$ 分别有分母，$[F/(2\pi)]=f$ 是整类。对任一给定的该类全纯线，$\partial\bar\partial$ 引理保证可选 Hermitian 度量使其 Chern 曲率恰为此 $F$。由此确定的是可容许的 Kähler 类与其中一个解，类内的度量唯一性另需论证。

对一般 $m,n$，$f^2=-6+2mn$，而 $X$ 的第一庞特里亚金类为零，因两个因子都是曲线。故物理取向的自旋净指标为 $3-mn$。完整核数仍取决于全纯线丛的上同调。$m=0,n=-1$ 也可逐项求核，此时 $\Psi_{-1}$ 是全纯自同构。在其乘积坐标中，线丛按两个次数 $(3,-1)$ 外分解，相同陈类所差的平线可按因子分解。加入任意自旋后次数为 $(5,-1)$，两因子上同调维数分别为 $(3,0)$ 与 $(0,1)$，于是仍得 $X$ 上的 $(0,3,0)$。两种单位横向通量都保留物理三零模，并且都可作同一单场的负 $\Lambda$ 鞍点。

这里的 $X$ 是紧欧氏时空。纵向与横向面积及耦合 $\kappa$ 给出的解族并未从原壳确定绝对牛顿尺度，所得宇宙常数为负。洛伦兹引力极限和辐射稳定的微正暗能量仍需独立论证。[精确杯积、应力和面积复算](ch39-three-mode-kaehler-gravity-obstruction.py)

在本目录运行标准库复算入口。

~~~sh
python3 -B ch39-three-mode-kaehler-gravity-obstruction.py
~~~
