# 三模曲面的 Yamabe 不变量与单场鞍点作用

闭四维流形 $X=\Sigma_3\times T^2$ 的拓扑 Yamabe 不变量为零，每个共形类的 Yamabe 常数都严格为负。对固定乘积复结构、三盖混合通量和既定欧氏作用的全部单场 Kähler 鞍点，有 $Y([g])^2(S/P)=256\pi^2 n^2$，其中 $n$ 是垂直环面上的整通量，$P=4\pi^2/e^2$。在固定 $\Lambda<0,G,e^2>0$ 时，允许拓扑通量变化可以使 $Y$ 趋于零，同时作用发散、体积趋于零。固定物理净手征时，$|Y|$ 有可达到的正下界。

## 1. 每个共形类的符号与不取到的上确界

取圆球标量曲率为正，$\Delta_g=\operatorname{div}_g\nabla$。四维的归一化总标量曲率之下确界是

$$
Y([g])=\inf_{\varphi>0}
\frac{\int_X(6|\nabla\varphi|_g^2+R_g\varphi^2)\,dV_g}
     {\bigl(\int_X\varphi^4\,dV_g\bigr)^{1/2}},
\qquad \sigma(X)=\sup_{[g]}Y([g]).
$$

下确界取遍光滑正函数，对应共形度量 $\varphi^2g$。已知 $X$ 上每个光滑度量都有一点标量曲率为负。以此为拓扑输入，取任意 $g$，设共形 Laplace 算子 $-6\Delta_g+R_g$ 的最低特征值为 $\lambda_1$。Rayleigh 原理、椭圆正则性与强最大原理给出光滑正的最低特征函数 $\varphi$。共形变换公式给

$$
R_{\varphi^2g}=\varphi^{-3}(-6\Delta_g+R_g)\varphi
               =\lambda_1\varphi^{-2}.
$$

若 $\lambda_1\ge0$，这个度量将处处有非负标量曲率，违反拓扑输入。故 $\lambda_1<0$，将 $\varphi$ 代入商式即得 $Y([g])<0$。[任意光滑度量的标量曲率障碍](ch39-three-mode-scalar-sign.md)

若某个代表 $g$ 的标量曲率为常数 $R\le0$，记其体积为 $V$。Hölder 不等式给 $\int_X\varphi^2\,dV_g\le V^{1/2}(\int_X\varphi^4\,dV_g)^{1/2}$。乘以 $R\le0$ 后，这给出商式的下界 $R\sqrt V$，常函数达到该界。因此

$$
Y([g])=R\sqrt V .
$$

体积一代表 $V^{-1/2}g$ 的标量曲率就是 $Y([g])$。取 $\Sigma_3$ 上曲率 $-1$ 的双曲度量和面积 $A>0$ 的平坦环面度量。Gauss–Bonnet 给曲面面积 $8\pi$。乘积的 $R=-2$，故 $Y=-2\sqrt{8\pi A}$。让 $A$ 遍历正实数即得到所有负实值，让 $A\downarrow0$ 则给出 $\sigma(X)=0$。上述严格负性排除了达到该上确界的共形类。

## 2. 全部所述单场 Kähler 鞍点的作用恒等式

取复定向的交配对，令 $\alpha,\beta$ 为两个因子的面积一类，$c$ 为三盖拉回的混合类。已知 $c^2=-6$，$\alpha\cdot\beta=1$，其余自交及与 $c$ 的交配对为零。通量类为 $f=[F/(2\pi)]=c+m\alpha+n\beta$，$m,n\in\mathbb Z$。物理手征采用反向取向，净指标为 $I=-f^2/2=3-mn$。固定复结构的 Kähler 鞍点恰允许 $\Lambda<0$ 和 $n\ne0$。每个这样的通量类都有显式解，同一通量类内的所有这类鞍点具有同一 Kähler 类。[通量类、手征与鞍点存在性](ch39-three-mode-kaehler-gravity-obstruction.md)

写 $\kappa=8\pi G/e^2$，$M=m-3/n$，$\delta=\beta+c/n+3\alpha/n^2$。已知的类方程为

$$
\begin{gathered}
f=M\alpha+n\delta,\qquad
W=[\omega/(2\pi)]=u\alpha+v\delta,\qquad
\alpha\cdot\delta=1,\qquad \alpha^2=\delta^2=0,\\
u=-2/\Lambda,\qquad v>0,\qquad
s=M/u,\qquad t=n/v,\qquad \kappa(s^2-t^2)=2\Lambda .
\end{gathered}
$$

闭流形上的作用取 $S=-(16\pi G)^{-1}\int_X(R-2\Lambda)\,dV+(2e^2)^{-1}\int_X F\wedge *F$。方程取迹给 $R=4\Lambda$。体积为 $V=(2\pi)^2uv$，第 1 节的负恒标量公式给

$$
Y([g])=-16\pi\sqrt{v/u}.
$$

在复定向下，调和 $(1,1)$ 曲率满足 $F^+=a\omega$，其中 $a=f\cdot W/W^2$ 为常数。于是 $*F=2a\omega-F$，且

$$
\frac{1}{(2\pi)^2}\int_X F\wedge *F
=\frac{2(f\cdot W)^2}{W^2}-f^2
=uv(s^2+t^2).
$$

因此作用的引力项与 Maxwell 项之和为

$$
\frac{S}{P}
=uv\left(-\frac{\Lambda}{\kappa}+\frac{s^2+t^2}{2}\right)
=uvt^2=\frac{un^2}{v}.
$$

这一步只用调和性、杯积与类方程。显式剪切解中 $s,t$ 还是点态常本征密度，一般解只需把它们作为类系数的比值。由此得到

$$
\boxed{\,Y([g])^2\frac{S}{P}=256\pi^2 n^2\,}.
$$

令 $b=4u/\kappa>0$，记 $D=S/P$。由 $t^2=s^2+4/(\kappa u)$ 及 $Mn=-I$，得到闭式

$$
D=\sqrt{I^2+bn^2},\qquad
Y([g])=-\frac{16\pi|n|}{(I^2+bn^2)^{1/4}},\qquad
V=\frac{4\pi^2u^2n^2}{D}=\frac{Y([g])^2}{16\Lambda^2}.
$$

这些量在同一通量扇区内固定，容许同扇区有不同度量或平坦联络。[既有经典作用闭式及其归一化](ch39-three-mode-flux-saddle-action.md)

## 3. 固定耦合时的作用与体积代价

固定复结构、混合类 $c$ 及 $\Lambda<0,G,e^2>0$，所以 $u,b,P$ 固定。记 $y=|Y([g])|$，$k=|n|\ge1$。在任意鞍点序列上，

$$
y\longrightarrow0
\quad\Longleftrightarrow\quad
\frac{|I|}{k^2}\longrightarrow\infty
\quad\Longleftrightarrow\quad
\frac{|m|}{k}\longrightarrow\infty.
$$

第一步来自 $(256\pi^2/y^2)^2=I^2/k^4+b/k^2$，第二步来自 $I/k^2=3/k^2-mn/k^2$。例如取 $n=1,\ m=3-I$ 并让 $|I|\to\infty$。此时

$$
\frac{S}{P|I|}\longrightarrow1,\qquad
|I|V\longrightarrow4\pi^2u^2,\qquad
\sqrt{|I|}\,y\longrightarrow16\pi.
$$

两种指标符号都允许这样的序列。对每个鞍点都有

$$
S=\frac{256\pi^2P k^2}{y^2},\qquad
V=\frac{y^2}{16\Lambda^2},\qquad
SV=4\pi^2P u^2 k^2 .
$$

所以 $y\le\varepsilon$ 必须付出 $S\ge256\pi^2P/\varepsilon^2$，且 $V\le\varepsilon^2/(16\Lambda^2)$。趋零过程中，标量曲率仍为固定负数 $4\Lambda$，原垂直纤维的面积 $2\pi v=2\pi u y^2/(256\pi^2)$ 随体积一起趋零。

还可精确求出给定 $\varepsilon>0$ 时的最小作用。对任一 $k>1$ 的候选，取同一 $I$ 且 $n=\pm1$，总能以整数 $m=(3-I)/n$ 实现。此替换使 $D$ 严格减小，并由

$$
\frac{I^2+bk^2}{k^4}< I^2+b
$$

使 $y$ 严格减小。因此最小作用只能在单位横向通量上达到。令 $L=256\pi^2/\varepsilon^2$，则单位通量上的条件恰为 $I^2+b\ge L^2$，故

$$
J=\left\lceil\sqrt{\max\{0,L^2-b\}}\right\rceil,\qquad
S_{\min}(\varepsilon)=P\sqrt{J^2+b}.
$$

取 $I=\pm J,\ n=\pm1,\ m=(3-I)/n$ 达到该值。若 $L>\sqrt b$，取整误差和欧氏范数的三角不等式给 $PL\le S_{\min}(\varepsilon)<P(L+1)$，所以代价的前导系数 $256\pi^2P$ 是锐的。

若固定任一物理净指标 $I$，可用的 $k$ 为 $|3-I|$ 的正因数。$I=3$ 时 $m=0$，所有正整数 $k$ 都可用。函数 $k^2/\sqrt{I^2+bk^2}$ 在 $k>0$ 严格递增，其导数为 $k(2I^2+bk^2)/(I^2+bk^2)^{3/2}$。于是

$$
y\ge \frac{16\pi}{(I^2+b)^{1/4}},\qquad
V\ge \frac{4\pi^2u^2}{\sqrt{I^2+b}},\qquad
S\ge P\sqrt{I^2+b},
$$

三项等号均恰在 $k=1$ 达到。固定 $I=+3$ 的下界由 $(m,n)=(0,\pm1)$ 达到。这两扇区的完整物理手征核都是 $(3,0)$，因此即使要求固定完整核 $(3,0)$，上述下界仍然可达。仅固定 $I$ 的正负号则仍可取 $|I|\to\infty$。[单位通量的完整核维数](ch39-three-mode-kaehler-gravity-obstruction.md)

## 4. 一般负恒标量 Einstein–Maxwell 关系

设 $(Z,g)$ 是闭、连通、定向的 Riemannian 四维流形，$(g,F)$ 是上述作用、正耦合及常数 $\Lambda<0$ 下的单场 Einstein–Maxwell 鞍点。定义 $F^\pm=(F\pm *F)/2$，$E_\pm=\int_Z|F^\pm|_g^2\,dV_g$，采用二形式范数。令 $V=\operatorname{Vol}(Z,g)$ 与 $Y=Y([g])$。取迹与第 1 节的 Hölder 证明直接给

$$
Y=4\Lambda\sqrt V,\qquad
S=\frac{Y^2}{128\pi G|\Lambda|}
  +\frac{E_++E_-}{2e^2}.
$$

因此在固定 $\Lambda,G,e^2$ 的解序列上，$Y\to0$、$V\to0$ 与作用中的引力项趋零等价。若 $f=[F/(2\pi)]$，则 $E_+-E_-=(2\pi)^2\langle f\smile f,[Z]\rangle$，另有

$$
\frac{S}{P}=
\frac{Y^2}{64\pi^2\kappa|\Lambda|}
  +\frac{|\langle f\smile f,[Z]\rangle|}{2}
  +\frac{\min(E_+,E_-)}{4\pi^2}.
$$

去掉最后一项给出下界，等号恰在 $F$ 为自对偶或反自对偶时成立，包括零场。该分解适用于非 Kähler 的负宇宙学常数鞍点。第 2 节含 $n$ 的恒等式另用了单场 Kähler 类方程。作为作用归一化的对照，原混合场和独立垂直场组成的乘积双场解中，混合场的 Maxwell 作用是 $3P$，故给出 $Y^2(S/P-3)=256\pi^2 n^2$，此处 $n$ 是独立垂直场的通量。[原混合场的动能与独立垂直场的乘积解](ch39-three-mode-einstein-maxwell.md)

在 $X$ 上，任意常数 $\Lambda$ 与无迹物质的四维 Riemannian Einstein 方程都给 $R=4\Lambda$。任意度量的标量曲率障碍遂严格强制 $\Lambda<0$，包括所有上述趋零序列中的每个成员。第 39 章的四问仍开放，第四问所需的洛伦兹自旋二极限、绝对牛顿标度与辐射稳定的微正暗能量各需独立论证。[标量曲率障碍与第四问](ch39-three-mode-scalar-sign.md)

## 5. 复算

在本目录运行以下标准库入口。

~~~sh
python3 -B ch39-three-mode-yamabe-action.py
~~~

脚本用有理数和整数平方根复算曲率与作用系数、通量恒等式、固定手征下界、指定 $Y$ 阈值的最小作用以及趋零序列的代价。无理量以平方或约去 $\pi^2$ 后的系数表示。脚本在有限样例上核对代数。书面证明给出任意共形类的严格负性、上确界的不取到、全部所述 Kähler 鞍点的恒等式及无穷通量格上的量化。[精确代数复算](ch39-three-mode-yamabe-action.py)
