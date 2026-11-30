# 三模曲面的欧氏 Einstein–Maxwell 检验

设 $f:\Sigma_3\to E$ 是给定的三次全纯映射，$\Sigma_3$ 是闭亏格三曲面，$E$ 是椭圆曲线，$\widehat E=\operatorname{Pic}^0(E)$。取 $X=\Sigma_3\times\widehat E$，$L=(f\times1)^*\mathcal P$，其中 $\mathcal P$ 是归一化 Poincaré 线丛。用 $F$ 表示拉回的实曲率。本实验把 $L$ 及其连接作为三模算子的给定数据，检验这条线提供的欧氏引力源。三模核的完整计算见同目录的证明。第四问要求的四维洛伦兹自旋二极限、绝对牛顿标度和辐射稳定微正暗能量仍开放。[三模曲面的 Dirac 核](ch39-shell-three-unpaired-zero-modes.md) · [第四问原文](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L105)

## 1. 曲率、取向与作用量

取 $\nabla^2=-iF$，因此 $[F/(2\pi)]=c_1(L)$。通过主极化将 $\widehat E$ 与 $E$ 识别，选取周期为 $1$ 的坐标一形式 $dx,dy,du,dv$，令 $z=x+\tau y$、$w=u+\tau v$，其中 $\operatorname{Im}\tau>0$。这时 Poincaré 线丛由加法映射拉回的极化线丛除去两个因子各自的极化线丛给出。其归一化平移不变代表是

$$
\eta=\frac{F_{\mathcal P}}{2\pi}
= dx\wedge dv-dy\wedge du
=\frac{dz\wedge d\bar w-d\bar z\wedge dw}{\bar\tau-\tau}.
$$

采用反号的对偶识别时 $\eta$ 变号。这个代表在两个因子切片上均为零，由上式直接看出它为实 $(1,1)$ 形式。全纯拉回保持类型、实性和混合性。曲面因子取任意光滑正定的 Hermitian 度量，和环面因子的 Hermitian 度量组成未扭曲 Kähler 乘积。即使 $df$ 在分歧点为零，所选曲面度量仍正定。Riemann–Hurwitz 公式给出总分歧度 $4$。拉回曲率在分歧点为零，在 $df\ne0$ 处非零，因为 $\eta$ 在两因子的切空间之间给出非退化配对。

记两个因子的面积形式为 $\sigma_\Sigma,\sigma_\tau$。Kähler 形式 $\omega=\sigma_\Sigma+\sigma_\tau$ 满足 $\omega\wedge F=0$，因为在每一项中都有同一二维因子的三个一形式。因此 $F$ 为原始形式。取符合复取向的正交标架，记 $e^{ij}=e^i\wedge e^j$。任意实混合 $(1,1)$ 形式在一点写成

$$
F=p(e^{13}+e^{24})+q(e^{14}-e^{23}).
$$

按复取向有 $*e^{13}=-e^{24}$、$*e^{14}=e^{23}$，故 $*F=-F$。若采用反向的物理取向，Hodge 星整体变号，故 $*_{\mathrm{rev}}F=F$。两种取向下 $dF=d{*}F=0$，因为曲率闭合且对偶符号固定。

用 $R>0$ 表示圆球的标量曲率。对闭流形和固定通量扇区取欧氏作用量

$$
S_E=-\frac{1}{16\pi G}\int_X(R-2\Lambda)\,dV
    +\frac{1}{2e^2}\sum_i\int_X F_i\wedge *F_i,
\qquad
T_{\mu\nu}(F)=F_{\mu\rho}F_\nu{}^\rho
    -\frac14 g_{\mu\nu}F_{\rho\sigma}F^{\rho\sigma}.
$$

令 $\kappa=8\pi G/e^2>0$。度量方程的迹给出 $R=4\Lambda$，余下方程为 $\operatorname{Ric}=\Lambda g+\kappa\sum_i T(F_i)$。每个独立线丛的曲率 $F_i$ 分别满足 $dF_i=d{*}F_i=0$。在正交标架中，$F_{\mu\rho}F_{\nu}{}^\rho$ 的矩阵就是 $FF^{\mathsf T}$。上面的纯混合 $F$ 满足 $FF^{\mathsf T}=(p^2+q^2)I_4$，所以 $T(F)=0$ 逐点成立。这个矩阵运算只使用度量，因而与取向无关。

复取向下

$$
\eta\wedge\eta=-2\,dx\wedge dy\wedge du\wedge dv,\qquad
\int_{X_{\mathbb C}}\left(\frac{F}{2\pi}\right)^2=3(-2)=-6.
$$

这里乘以三是对最高次上同调使用映射的拓扑度，全纯映射的分歧不改变该公式。反向取向的有向积分为 $+6$。两种取向给出相同的绝对值 $6$ 和相同的动能积分 $\int_XF\wedge *F=24\pi^2$，所以原场在乘积度量下的 Maxwell 作用为 $12\pi^2/e^2$。

## 2. 零应力的拓扑障碍

乘积欧拉数为 $\chi(X)=\chi(\Sigma_3)\chi(\widehat E)=(-4)\cdot0=0$。任意闭四维 Riemannian Einstein 度量满足 Chern–Gauss–Bonnet 公式

$$
0=8\pi^2\chi(X)=\int_X\left(|W|^2+\frac{R^2}{24}\right)dV,
$$

其中 $W$ 采用作用于二形式的曲率算子范数。两项非负，故 $W=0$ 且 $R=0$。再用 Einstein 条件消去无迹 Ricci 部分，得到全曲率为零。紧平坦流形的基本群依 Bieberbach 定理含有限指数的阿贝尔平移子群。可是 $\pi_1(X)=\pi_1(\Sigma_3)\times\mathbb Z^2$，其中曲面群的每个有限指数 $d$ 子群对应亏格 $1+2d$ 的闭曲面群，仍非阿贝尔。虚阿贝尔群的子群也虚阿贝尔，所以 $X$ 上没有 Riemannian Einstein 度量。

因此，原纯混合场在未扭曲乘积度量下对任何 $\Lambda$ 都无法给出欧氏 Einstein–Maxwell 鞍点。只要某度量使 $T(F)=0$，同一障碍便适用。任意改变度量时，Hodge 星会改变。例如在一个 $F=e^{14}-e^{23}$ 的点改用正交余标架 $(2e^1,e^2,e^3,e^4)$，曲率的两项系数变为 $1/2$ 和 $-1$，应力的新对角项为 $(-3,3,3,-3)/8$。任意度量下同一 $F$ 的 Einstein–Maxwell 存在问题由此计算保持未定。

## 3. 在同一线丛曲率内加两面通量

考察总场 $F'=F+a\sigma_\Sigma+b\sigma_\tau$。固定原线丛的同构类时，两因子上的原通量均为零，所以只有 $a=b=0$ 的常量改动。为了允许量子化面通量，放宽到以两个因子的线丛张量扭曲 $L$，仍将总曲率作为单个 Maxwell 场。此时

$$
m=\frac{a A_\Sigma}{2\pi}\in\mathbb Z,\qquad
n=\frac{b A_\tau}{2\pi}\in\mathbb Z,
\qquad
\int_{X_{\mathbb C}}\left(\frac{F'}{2\pi}\right)^2=-6+2mn,
$$

其中 $A_\Sigma,A_\tau$ 是两个因子的面积。若先允许 $a,b$ 为函数，则 $dF'=0$ 分别迫使 $a$ 沿环面恒定、$b$ 沿曲面恒定。由 $*\sigma_\Sigma=\sigma_\tau$、$*\sigma_\tau=\sigma_\Sigma$，$d{*}F'=0$ 又迫使其沿各自因子恒定。

在上述正交标架中令

$$
J_0=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
\qquad M=\begin{pmatrix}p&q\\-q&p\end{pmatrix},
\qquad F'=\begin{pmatrix}aJ_0&M\\-M^{\mathsf T}&bJ_0\end{pmatrix}.
$$

因为 $J_0 M=M J_0$，应力的曲面到环面块为 $-(a+b)J_0M$，两个对角块为 $(a^2-b^2)I_2/2$ 和 $(b^2-a^2)I_2/2$。乘积的 Ricci 张量和度量都没有混合分量。在任一 $F\ne0$ 的点，$\det M=p^2+q^2>0$，故方程强制 $a+b=0$。这使复取向下的自对偶纯分量 $(a+b)(\sigma_\Sigma+\sigma_\tau)/2$ 消失，也使所有应力分量为零。于是同样落入第 2 节的拓扑障碍。

## 4. 独立垂直场的面积关系

增加一条独立线丛 $V\to\widehat E$ 并拉回到 $X$。原三模算子仍耦合到 $L$ 的原连接，新增线只耦合到引力。令 $B=b\sigma_\tau$ 为新场，$b=2\pi n/A_\tau$，$n=\deg V\in\mathbb Z$。垂直场的闭合和余闭合迫使 $b$ 为常量。度量源是 $T(F)+T(B)$，故

$$
T(F)+T(B)=\frac{b^2}{2}\operatorname{diag}(-1,-1,1,1).
$$

乘积度量的两个 Ricci 系数须分别为常量 $K_\Sigma=\Lambda-\kappa b^2/2$ 与 $K_\tau=\Lambda+\kappa b^2/2$。环面 Gauss–Bonnet 给 $K_\tau=0$。因此

$$
\Lambda=-\frac{\kappa b^2}{2},\qquad
K_\Sigma=2\Lambda=-\kappa b^2,\qquad
\operatorname{Ric}=\operatorname{diag}(2\Lambda,2\Lambda,0,0).
$$

曲面亏格 $g=3>1$ 强制 $n\ne0$ 以及 $\Lambda<0$。对固定的 $\Lambda$、$\kappa>0$ 与整通量 $n$，常曲率乘积解的必要面积由曲面 Gauss–Bonnet 和垂直通量给出

$$
A_\Sigma=\frac{4\pi(g-1)}{-2\Lambda},\qquad
A_\tau=2\pi |n|\sqrt{\frac{\kappa}{-2\Lambda}}.
$$

若 $\Lambda$ 可选，等价条件是

$$
A_\tau^2=\frac{\pi\kappa n^2}{g-1}A_\Sigma,\qquad
\Lambda=-\frac{2\pi(g-1)}{A_\Sigma}.
$$

这些条件对**存在**相应面积的乘积解也充分。将给定复结构下的双曲度量缩放到 $K_\Sigma=2\Lambda$，将 $\widehat E$ 的平坦度量缩放到 $A_\tau$，并选取度数 $n$ 的线丛上实曲率为 $2\pi n\,\sigma_\tau/A_\tau$ 的酉连接。这样的连接存在，因为该曲率与任一初始连接的曲率代表同一实上同调类，差为恰当二形式。代入作用量的方程即可逐项验真。若原算子依赖预先固定的度量，要保持该算子就须在原度量上核对曲率与面积条件。外加垂直场只保持原连接的规范耦合本身，重标度的影响另取决于算子的度量依赖。所得解的普遍覆盖为曲率 $2\Lambda$ 的 $\mathbb H^2$ 与 $\mathbb R^2$ 的乘积。独立场满足 $B\wedge B=F\wedge B=0$，原线的 Chern 平方仍由第 1 节给出。这里的 $G,e$ 和整数 $n$ 都是外加数据，平衡给出的是负 $\Lambda$ 的紧欧氏解。

## 5. 精确矩阵复算

~~~sh
python3 ch39-three-mode-einstein-maxwell.py
~~~

复算使用 Python 标准库，输入为亏格、盖度与有理见证，输出是 JSON，断言失败时非零退出。脚本在一组混合基上核对复结构、原始性和两种取向的 Hodge 星，再以 $(a,b,p,q)$ 的四个坐标基向量和六个两两和确定整个二次应力矩阵的系数。每个对角系数由一次基向量求值给出，混合系数由求和后的值扣去对应的两次基向量值给出。楔积另算基底 Chern 平方 $-2$，再按三次映射的度数与取向得到 $(-6,+6)$。[复算脚本](ch39-three-mode-einstein-maxwell.py)

取 $\kappa=1$、$A_\tau/(2\pi)=2$、$n=\pm3$。脚本复算出 $b=\pm3/2$、$A_\Sigma/(2\pi)=16/9$、$K_\Sigma=-9/4$、$\Lambda=-9/8$，并逐条核对 Ricci 方程的四个对角项与混合块。全局拓扑障碍和所有允许面积的存在性由上面的书面推导给出。
