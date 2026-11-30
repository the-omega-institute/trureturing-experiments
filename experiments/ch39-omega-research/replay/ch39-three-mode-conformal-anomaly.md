# 自由共形物质迹反常与欧氏 Λ 的曲率门槛

在第四问的紧致欧氏背景 $X=\Sigma_3\times T^2$ 上，固定两个因子的复结构，取复定向。设 $s$ 为实标量曲率，约定球面曲率为正，$\Delta=\nabla^i\nabla_i$，$\kappa=8\pi G>0$。采用以下欧氏应力符号与半经典迹方程模型。

$$
-s+4\Lambda=\kappa\tau,\qquad
\tau=\frac{cW_{abcd}W^{abcd}-aE_4+b\Delta s}{(4\pi)^2},\qquad
E_4=R_{abcd}R^{abcd}-4\operatorname{Ric}_{ab}\operatorname{Ric}^{ab}+s^2.
$$

这里 $\Lambda$ 为常数。把所列局域量子迹作为物质对方程的贡献是模型输入。$b$ 随有限 $R^2$ 反项的处方改变。质量项、独立真空项及外部 $U(1)$ 的 $\beta F_{ab}F^{ab}$ 均在此模型之外。自由场的 $a,c$ 对应通用几何迹。这些系数只确定应力张量的迹，完整的有效作用可有非局域贡献，完整的欧氏半经典方程还需要无迹应力及其选态。此检验仅给第四问的必要条件，洛伦兹动力学、牛顿常数的绝对标定和辐射稳定的微正宇宙学常数仍待解决。[Duff, §4, 式 (14)–(17) 与表 1](https://arxiv.org/abs/2003.02688v2) · [前一单场欧氏鞍点的假设](ch39-three-mode-kaehler-gravity-obstruction.md)

## 曲率范数和拓扑积分

$\chi(X)=(2-2\cdot3)\chi(T^2)=0$。反转环面的取向给乘积一个反取向微分同胚，故签名 $\sigma(X)=0$。四维 Chern–Gauss–Bonnet 给 $\int_X E_4\,dV=32\pi^2\chi(X)=0$。无边界性给 $\int_X\Delta s\,dV=0$。Hirzebruch 签名公式采用 $\Lambda^2_\pm$ 上算子的 Hilbert–Schmidt 范数。

$$
12\pi^2\sigma(X)=\int_X\bigl(\|W^+\|_{\rm HS}^2-\|W^-\|_{\rm HS}^2\bigr)\,dV.
$$

取正交余标架，以 $e^i\wedge e^j$（$i<j$）作二形式的标准正交基。Weyl 算子在这组基的矩阵元为 $W_{ijkl}$（$i<j,\ k<l$）。全张量平方对两个有序指标对各求和一次，每个受限矩阵元的平方贡献四次。故

$$
W_{abcd}W^{abcd}=4\bigl(\|W^+\|_{\rm HS}^2+\|W^-\|_{\rm HS}^2\bigr).
$$

Kähler 曲面上 $\Lambda^2_+=\mathbb{R}\omega\oplus(\Lambda^{2,0}\oplus\Lambda^{0,2})_{\mathbb R}$。曲率算子的自对偶对角块为 $W^++(s/12)I$，Kähler 类型使它在后面这个实二维空间上为零。由 $W^+$ 无迹，沿 $\omega$ 的特征值为 $s/6$，另外两个各为 $-s/12$，故 $\|W^+\|_{\rm HS}^2=s^2/24$。结合零签名，得到

$$
\boxed{\displaystyle\int_X W_{abcd}W^{abcd}\,dV=\frac13\int_X s^2\,dV.}
$$

这一步用到的是两块 Weyl 算子平方范数的积分相等。下文的曲面乘积度量另有逐点相等，因为每一对互补二平面的 Weyl 对角元相同。[Derdziński, Proposition 2](https://www.numdam.org/item/CM_1983__49_3_405_0/) · [LeBrun, §1 第 4 页, Gauss–Bonnet 与签名公式](https://arxiv.org/pdf/math/0404359)

令 $\alpha$ 为 $\Sigma_3$ 上积分为一的正生成元拉回 $X$ 的类。因环面切丛平凡，$c_1(X)=-4\alpha$。Kähler Ricci 形式满足 $[\rho]=2\pi c_1(X)$、$\rho\wedge\omega=(s/4)\omega^2$，且 $dV=\omega^2/2$。因此

$$
\int_X s\,dV=4\pi\,c_1(X)\cdot[\omega]=-16\pi\,\alpha\cdot[\omega]<0.
$$

$\alpha\cdot[\omega]$ 是椭圆纤维的正面积。此式容许任意 Kähler 类内的度量，也容许改变 Kähler 类。固定 Kähler 类时体积与平均标量曲率都固定。

## 常标量阈值

在全指标收缩的归一化下，每个实共形标量、二分量 Weyl 费米子和自由 Maxwell 矢量的 $c$ 分别为 $1/120,1/40,1/10$。取四个实标量、四十五个 Weyl 费米子和十二个规范矢量，得到

$$
c=\frac4{120}+\frac{45}{40}+\frac{12}{10}=\frac{283}{120},\qquad
a=\frac4{360}+\frac{45\cdot11}{720}+\frac{12\cdot31}{180}=\frac{1991}{720}.
$$

把一个 Weyl 费米子按一个 Dirac 费米子计会把费米子贡献加倍。表中矢量按自由四维规范场计数。[Duff, 式 (17) 与表 1](https://arxiv.org/abs/2003.02688v2)

定义曲率尺度 $S_*={3(4\pi)^2}/{(\kappa c)}$。记 $\langle f\rangle=V^{-1}\int_X f\,dV$、$V=\operatorname{Vol}(X,g)$。迹方程积分后给

$$
4\Lambda=\langle s\rangle+\frac{\langle s^2\rangle}{S_*}.
$$

对 cscK，$s$ 为严格负常数。写 $r=|s|$，则 $4\Lambda=r(r/S_*-1)$。非负要求

$$
\boxed{\quad \kappa |s|\ge\frac{3(4\pi)^2}{c}=\frac{5760\pi^2}{283},\qquad \kappa=8\pi G .\quad}
$$

等号给 $\Lambda=0$，正值要求严格超过门槛。特别地，$\kappa|s|\ll1$ 时 $\Lambda<0$。这条门槛在迹方程层面对常负曲率曲面与平坦环面的乘积是精确的。设两曲面的高斯曲率为 $k_1,k_2$，直接收缩其曲率得 $E_4=8k_1k_2$、$W_{abcd}W^{abcd}=\tfrac43(k_1+k_2)^2=s^2/3$。取 $k_2=0$、$k_1<0$ 常值，并调整第一因子面积，即可逐点满足给出上述 $\Lambda$ 的迹方程。任意 cscK 度量本身仍须逐点检验其反常密度。

## 变标量的精确积分条件

对给定度量记积分方程确定的数值为 $\Lambda_{\rm av}$。设 $m=-\langle s\rangle>0$，则

$$
\Lambda_{\rm av}\ge0
\quad\Longleftrightarrow\quad
\int_X s^2\,dV\ge S_*\left(-\int_X s\,dV\right)
\quad\Longleftrightarrow\quad
\operatorname{Var}(s)\ge m(S_*-m).
$$

对满足逐点迹方程的度量，$\Lambda=\Lambda_{\rm av}$。若 $s\le0$ 处处成立，令 $M=\sup_X|s|$，则 $s^2\le M(-s)$，仍须在某处达到 $|s|\ge S_*$。当 $M=S_*$ 且 $\Lambda_{\rm av}\ge0$，连续性、连通性与负总积分迫使 $s\equiv-S_*$。符号变化时，$\int s$ 可以因正负抵消而很小。同一积分条件对 $\sup |s|$ 没有正下界。

在标准库复算的两点例子中，令 $u=s/S_*$，取 $u_\pm=\pm n^{-1}-n^{-3}$，两点各权 $n^3/2$，$n\ge2$。此时带权负总量 $-\sum w u=1$，$\sum w u^2=n+n^{-3}$，所以 $4\Lambda_{\rm av}/S_*=(n+n^{-3}-1)/n^3>0$，而 $\max|u|=n^{-1}+n^{-3}\to0$。以相同权重取常值 $u=-n^{-3}$ 则给负读数。这个有限例子复算的是矩条件。[全指标收缩与有理数复算](ch39-three-mode-conformal-anomaly.py)

同样的积分现象确实发生在固定复结构的光滑 Kähler 度量上。取该复结构下曲率 $-1$ 的曲面度量 $h_0$、面积为 $B$ 的固定平坦环面度量，并在 $\Sigma_3$ 的一个等温坐标矩形内取光滑紧支撑函数 $\psi$，使其在较小矩形恒为一。对固定 $\epsilon>0$ 和正整数 $N$，令 $f_N=\epsilon\psi\cos(Nx)$，在坐标矩形外延拓为零。取曲面度量 $h_N=N^3e^{2f_N}h_0$ 同平坦环面作乘积。曲面上这项共形改变保持复结构，乘积仍是 Kähler。等温坐标下的高斯曲率公式给

$$
s_N=2N^{-3}e^{-2f_N}(-1-\Delta_{h_0} f_N),\qquad
\int_X s_N\,dV_N=-16\pi B,
$$

$$
\int_X s_N^2\,dV_N=4 B N^{-3}\int_{\Sigma_3}e^{-2f_N}(1+\Delta_{h_0} f_N)^2\,dA_{h_0}.
$$

在 $\psi=1$ 的矩形上，$\Delta_{h_0} f_N=-\epsilon N^2h_0^{xx}\cos(Nx)$。$h_0^{xx}$ 有正下界，$\cos^2(Nx)$ 在固定区间的积分趋于区间长度的一半，故 $\int(\Delta_{h_0}f_N)^2\,dA_{h_0}$ 至少为正的常数倍 $N^4$。在全曲面上它至多为常数倍 $N^4$。因 $\int\Delta_{h_0}f_N\,dA_{h_0}=0$，去掉有正上下界的 $e^{-2f_N}$ 后，上式中平方的积分为 $\operatorname{Area}(h_0)+\int(\Delta_{h_0}f_N)^2\,dA_{h_0}$。所以 $\int_X s_N^2\,dV_N$ 随 $N$ 线性量级增长。体积为 $N^3$ 量级，$\langle s_N\rangle$ 从负侧趋零，$\sup_X|s_N|=O(N^{-1})$。乘积的唯一非零截面曲率分量来自 $h_N$，因而全曲率张量也一致趋零。积分给出的 $\Lambda_{\rm av}$ 对充分大的 $N$ 为正，量级为 $N^{-2}$。

这族度量还有一个直接的逐点检验。在 $\psi$ 支撑外有 $s_N=-2N^{-3}$、$\Delta s_N=0$，且乘积恒有 $E_4=0$ 和 $W_{abcd}W^{abcd}=s_N^2/3$。这些点要求 $4\Lambda=s_N+s_N^2/S_*<0$（$N$ 充分大），与积分所需的正值矛盾。这给出实际 Kähler 度量的反例，排除了从积分符号推出逐点方程成立，也排除了用积分条件为任意变标量情形推回 cscK 点态门槛。

对于任意曲面度量与平坦环面的乘积，若选定 $b\le0$，负的标量曲率最小值 $s_{\min}$ 处有 $\Delta s\ge0$。逐点方程在那里给 $4\Lambda\le s_{\min}+s_{\min}^2/S_*$，所以这个乘积子类中的实际迹解仍有 $\Lambda\ge0\Rightarrow |s_{\min}|\ge S_*$，即使 $s$ 变号。若 $b=0$，逐点方程给 $s+s^2/S_*=4\Lambda$，连通性迫使 $s$ 常值。一般 Kähler 度量与任意 $b$ 的逐点问题需要检查 $s+\kappa(cW_{abcd}W^{abcd}-aE_4+b\Delta s)/(4\pi)^2$ 是否处处等于同一个常数。这里的积分论证没有判定这一范围内的低曲率迹解是否存在。即使逐点迹方程成立，也只满足完整半经典方程的迹。

在本目录用标准库运行有限复算。

~~~sh
python3 -B ch39-three-mode-conformal-anomaly.py
~~~
