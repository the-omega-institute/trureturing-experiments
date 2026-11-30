# 单场鞍点在原纵向曲面上的 Wilson 和乐

固定亏格三的纵向曲面 $C$、全纯三盖 $h:C\to E$，以及 $X=C\times\widehat E$ 的乘积复结构。要求物质规范线在每个原纵向切片 $C_y=C\times\{y\}$ 上**代表一个度零的酉 Wilson 字符**，等价于纵向通量 $m=0$。在这个约束下最小化经典单场作用，恰选出横向通量 $n=\pm1$，两个最低扇区均有三个同手征零模。若进一步要求**实际提供引力源的同一 Chern 联络**在每个 $C_y$ 上平坦，则这族紧 Kähler Einstein–Maxwell 鞍点对任何整数通量均无解。下文的曲率和乐只指规范线因子，旋量所带的 Levi-Civita 自旋联络另计。[单场通量与允许的 Kähler 类](ch39-three-mode-kaehler-gravity-obstruction.md) · [整通量的经典作用排序](ch39-three-mode-flux-saddle-action.md)

## 度零线上的两钟字符

令 $p,q$ 为两因子投影，$\alpha,\beta$ 为面积一类的拉回，$c=c_1(P_h)$ 为归一化庞加莱混合类。总规范线的陈类为 $f=c+m\alpha+n\beta$。因为 $c,\beta$ 在 $C_y$ 上的积分为零，每个切片的度数都是 $m$。紧黎曼面上，度零全纯线有与其全纯结构相容的平坦酉代表，代表的酉规范等价类唯一。故存在此代表恰要求 $m=0$。

具体地，$m=0$ 时切片的全纯类为 $\xi\otimes h^*\mathcal P_y$，其中 $\xi\in\operatorname{Pic}^0(C)$ 为固定平线，$y$ 是对偶椭圆的参数，$\mathcal P_y$ 是 $E$ 上对应平线。对纵向一周 $\ell$，其平坦和乐为 $\xi(\ell)\, y(h_*\ell)$。两只钟的整数周期通过 $h_*\ell$ 进入字符。整个椭圆参数在这个族里可辨。若 $h^*D$ 平凡，则范数关系 $\operatorname{Nm}_h h^*D=D^3$ 表明 $D$ 是三挠。若 $D$ 非平凡，对应的三阶酉字符定义一个连通非分歧三重椭圆覆盖，$h^*D$ 的酉字符平凡使 $h$ 提升到该覆盖。提升为全纯映射，度数只能为一，将迫使 $C$ 的亏格为一。故 $h^*$ 在 $\operatorname{Pic}^0(E)$ 上单射。[三盖的原双钟周期与分歧数据](ch39-shell-three-unpaired-zero-modes.md)

取 $\nabla^2=-iF$、$\kappa=8\pi G/e^2>0$。固定 $\Lambda<0$，写 $u=-2/\Lambda$，$b=4u/\kappa$。已证单场鞍点恰允许 $n\ne0$ 和任意 $m$，作用为 $(4\pi^2/e^2)\sqrt{(3-mn)^2+bn^2}$。所以在度零条件下，物理净指标 $I=3$，作用恰在 $|n|=1$ 最小。取固定的全纯线与 Kähler 自旋、Chern 联络，其完整物理核为 $(3,0)$。若去掉度零条件，自由作用最低点为 $mn=3,|n|=1$，其净指标为零。[三模与横向扭曲](ch39-three-cover-spin-fourier-support.md) · [零指标最低点的配对核](ch39-minimal-saddle-spin-pairs.md)

## 原纵切片上的实际曲率

经主极化识别 $\widehat E$ 与 $E$。令 $\sigma$ 是 $C$ 上面积一、常负曲率度量的面积形式，$\tau$ 是椭圆上的平移不变面积一形式。设 $g_n(x,y)=h(x)+ny$，
$$
\delta_0=n^{-2}g_n^*\tau,\qquad M=m-3/n.
$$
已构造的剪切解为 $\omega=2\pi(u\,p^*\sigma+v\delta_0)$，$F=2\pi(Mp^*\sigma+n\delta_0)$，其中 $v=|n|/\sqrt{(M/u)^2-2\Lambda/\kappa}>0$。原切片沿 $x$ 改变，$y$ 保持常数，所以 $g_n|_{C_y}$ 是 $h$ 后接椭圆平移。定义 $J_h$ 使 $h^*\tau=J_h\sigma$，便得与 $y$ 无关的精确限制
$$
F_y=2\pi\left(m+\frac{J_h-3}{n}\right)\sigma,\qquad
\omega_y=2\pi\left(u+\frac{vJ_h}{n^2}\right)\sigma .
$$
$J_h\ge0$ 而 $\int_C J_h\sigma=3$。在分歧点 $J_h=0$，因而 $J_h$ 非常数且在某个开集严格大于三。全分歧局部坐标 $h(z)=z^3$ 的面积乘子为 $9|z|^4$，乘上两套光滑正面积密度之比后，$J_h$ 仍在该点为零。

若 $m\ne0$，$\int_{C_y}F_y=2\pi m$ 已排除平坦性。若 $m=0$，$F_y/\sigma$ 在分歧点等于 $-6\pi/n$，并在 $J_h>3$ 的开集取相反符号。每个 $C_y$ 上都同时存在正、负局部通量。张量任意平坦规范线可以改变非收缩环的和乐，但保持 $F_y$。

以原切片的诱导面积 $\omega_y$ 计量，记 $A_C=\int_{C_y}\omega_y=2\pi(u+3v/n^2)$。对 $m=0$ 有
$$
\|F_y\|_{L^\infty(\omega_y)}
=\sup_C\frac{|J_h-3|}{|n|(u+vJ_h/n^2)}
\ \ge\ \frac{3}{|n|u}
\ >\ \frac{6\pi}{|n|A_C}.
$$
第一条下界在分歧点读取。总绝对通量则是
$$
\|F_y\|_{L^1(\omega_y)}
=\frac{2\pi}{|n|}\int_C |J_h-3|\,\sigma>0 .
$$
固定 $(C,h,E)$ 后，右侧积分只依赖归一化几何，面积整体缩放不会消去它。若允许 $|n|$ 无界，该族的总绝对通量可趋于零。对选定的两个单位通量扇区，固定几何给出同一个严格正的总绝对通量。

位于任一非零符号区内的充分小的正定向光滑圆盘 $D$，有 $0<|\int_D F_y|<2\pi$。因 $\operatorname{Hol}(\partial D)=\exp(i\int_D F_y)$，其边界环是可收缩的，和乐仍非平凡。在 $m=0$ 时两符号区给出相反方向的微小相位。反过来，若所有充分小可收缩环的和乐均为一，则缩小到任一点的通量必须为零，光滑性推出 $F_y=0$。这正是同一联络在片上平坦的强条件。

## 为何结论覆盖所有 Kähler 鞍点

固定 $X$ 的复结构、$\kappa,\Lambda,m,n$。单场方程的迹给标量曲率 $R=4\Lambda$，杯积方程已经将归一化 Kähler 类唯一限定为 $u\alpha+v[\delta_0]$。Berman–Berndtsson 的常标量曲率 Kähler 度量唯一性定理（定理 1.3）适用于紧复流形上的任意固定 Kähler 类。它保证同类两个常标量曲率度量之间存在 $\operatorname{Aut}_0(X)$ 内的全纯自同构，将一者拉回到另一者。[唯一性定理原文](https://arxiv.org/pdf/1405.0401) · [期刊版本](https://doi.org/10.1090/jams/880)

在这个乘积上，$T_X=p^*T_C\oplus q^*T_E$。两因子都是紧连通曲线，$g(C)=3$ 使 $H^0(C,T_C)=0$，$H^0(E,T_E)$ 由常平移向量场张成。因此 $\operatorname{Aut}_0(X)$ 的复 Lie 代数为一维，而且横向椭圆平移已经给出同维的紧连通子群，故它等于整个恒等分支。横向平移保持 $p^*\sigma$，也保持 $g_n^*\tau$，因为它在 $g_n$ 上只增加一次常平移。所有这类自同构都是显式度量的等距变换。故在固定的几何参数与通量类内，任何 Kähler 场方程解的度量都等于显式剪切度量。Maxwell 方程进一步要求 $F$ 为指定实上同调类的调和代表，在这个固定度量上它唯一。平坦规范自由度仍存在，切片曲率与上述界对全部这些解成立。论证范围是这个固定复结构上的紧欧氏单场方程。

## 有限壳回路与连续切片

十九站壳指定的是图上的有限条边、固定 Berry 相位和闭路 Wilson 乘积。纵向光滑曲面的选取、其分歧三盖以及用同一物质线的应力驱动引力均是连续模型的输入。有限回路值本身不能读取整张纵切片的度数，也不能测试其上所有连续小环。[原壳有向回路与纵向曲面构造](ch39-shell-oriented-symmetric-square.md) · [两只钟的整绕数](ch39-shell-hodge-clock-plane.md)

例如，将被测图实现为曲面上的有限光滑弧时，可在其外选一点 $x_0$，张量 $\mathcal O_C(kx_0)$ 使度数改变 $k$。在图的邻域上，这条线的典范亚纯截面处处全纯且非零，可将其 Hermitian 范数取为一，再把度量光滑延拓到全曲面。该线的 Chern 联络沿图平凡，故全部被测回路的和乐保持不变。即使固定度数，也可在图外用支撑在小圆盘中的 Hermitian 度量势改变局部曲率。这个延拓例子只说明有限 Wilson 数据提供的约束。把度零全纯条件作为连续动力学的补充输入才给出上述条件性的三模选择，要求实际片上平坦则排除了所有这些鞍点。

在本目录运行标准库脚本，可核对切片拉回、整数通量、分歧面积乘子和曲率下界中的归一化。[有限算术复算](ch39-saddle-longitudinal-holonomy.py)

~~~sh
python3 -ISB ch39-saddle-longitudinal-holonomy.py
~~~
