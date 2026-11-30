# 单场 Kähler 鞍点的作用偏好与三模扇区

在固定 $\Lambda<0$、$G,e^2>0$ 时，原壳三盖给出的紧欧氏 Einstein–Maxwell 鞍点族有一个严格的作用排序。若要求物理净指标为 $+3$，最低作用恰在一份正或负的横向通量。允许全部整通量后，最低作用仍在单位横向通量，却落在净指标零。两个最低值之间的差可以精确求出。[全部允许通量、Kähler 类与单位通量的完整核](ch39-three-mode-kaehler-gravity-obstruction.md)

## 鞍点作用只依赖两个整通量

设 $X=\Sigma_3\times\widehat E$，其中纵向曲面有一张到 $E$ 的全纯三盖 $h$。设 $\alpha,\beta$ 是两个因子的归一化面积类，$c=c_1(P_h)$ 是拉回的庞加莱混合类。复定向的交配对满足 $\alpha\cdot\beta=1,\ c^2=-6,\ \alpha\cdot c=\beta\cdot c=\alpha^2=\beta^2=0$。同一 $U(1)$ 场的总通量为
$$
f=[F/(2\pi)]=c+m\alpha+n\beta,\qquad m,n\in\mathbb Z .
$$
沿用与复定向相反的物理手征标签，$\widehat A[X]=0$ 给出净指标 $I=-f^2/2=3-mn$。紧欧氏时空的作用取
$$
S=-\frac{1}{16\pi G}\int_X(R-2\Lambda)\,dV+
  \frac{1}{2e^2}\int_X F\wedge *F,\qquad \kappa=8\pi G/e^2 .
$$
$X$ 闭合，作用只含上述两项。固定复结构的 Kähler 解要求 $\Lambda<0,n\ne0$。每个这样的 $(m,n)$ 都存在解，且同一对 $(m,n)$ 的所有解具有同一个 Kähler 类。记 $W=[\omega/(2\pi)]$，则
$$
\delta=\beta+c/n+3\alpha/n^2,\quad \delta^2=\alpha^2=0,\quad \alpha\cdot\delta=1,\qquad
f=M\alpha+n\delta,\quad W=u\alpha+v\delta,\quad M=m-3/n .
$$
其中 $u=-2/\Lambda>0$。设 $s=M/u,\ t=n/v$，则 $v>0$ 且 $\kappa(s^2-t^2)=2\Lambda$。对于显式剪切解，$s,t$ 是曲率的两个常本征密度。在一般 Kähler 鞍点，以下计算只用它们作为类系数的比值。[场方程的归一化](ch39-three-mode-einstein-maxwell.md) · [Kähler 类的必要性与解的构造](ch39-three-mode-kaehler-gravity-obstruction.md)

Maxwell 场是 $(1,1)$ 类 $2\pi f$ 的调和代表。其自对偶部分是 $a\omega$，其中 $a=f\cdot W/W^2$ 为常数。于是 $*F=2a\omega-F$，且 $W^2=2uv$。两项积分分别可由迹方程 $R=4\Lambda$ 和杯积直接求得
$$
\operatorname{Vol}(X)=(2\pi)^2uv,\quad
\frac{1}{(2\pi)^2}\int_X F\wedge *F
=\frac{2(f\cdot W)^2}{W^2}-f^2
=uv(s^2+t^2).
$$
令 $P=4\pi^2/e^2$。引力项除以 $P$ 是 $-\Lambda uv/\kappa$，Maxwell 项除以 $P$ 是 $uv(s^2+t^2)/2$。利用场方程消去 $\Lambda$，得到
$$
\frac{S}{P}=uvt^2=\frac{un^2}{v}>0,\qquad
\boxed{\quad S(m,n)=\frac{4\pi^2}{e^2}
\sqrt{(mn-3)^2+\frac{4u}{\kappa}n^2}\quad } .
$$
最后一步用了 $t^2=s^2+4/(\kappa u)$。因此同一通量内的不同鞍点度量或平坦联络给出相同的经典作用。

## 固定手征与自由选择通量

写 $b=4u/\kappa>0$。固定任一整数净指标 $I$ 时，有 $mn=3-I$。取 $n=\pm1$ 总有整数解 $m$，而任何 $|n|>1$ 都会严格增大 $I^2+bn^2$。特别地，$I=+3$ 强制 $m=0$。满足这个指标的扇区按 $|n|=1,2,\ldots$ 逐级上升，最低值与下一级的严格差为
$$
S_{+3,\min}=P\sqrt{9+b},\qquad
S_{+3,|n|=2}-S_{+3,\min}=P\bigl(\sqrt{9+4b}-\sqrt{9+b}\bigr)>0 .
$$
在两个最低扇区 $(0,\pm1)$，任一自旋结构的完整物理核都恰是 $(3,0)$。这一点来自全纯剪切后的线丛上同调，单看净指标不能决定配对零模数。[单位横向通量的完整核维数](ch39-three-mode-kaehler-gravity-obstruction.md)

在全体允许的 $(m,n)$ 上，$I^2+bn^2\ge b$。取等号恰要求 $I=0$ 与 $|n|=1$，即 $(m,n)=(3,1),(-3,-1)$。故三模扇区的最低作用高出
$$
S_{+3,\min}-S_{\rm all,\min}
=P\bigl(\sqrt{9+b}-\sqrt b\bigr)>0.
$$
这里比较同一几何输入、同一耦合下的 Kähler 鞍点。该族内部的经典作用偏好单位横向通量，并将零净指标排在两种三净指标之前。

全体鞍点的下一个不同作用值也可以逐项定位。$|n|=1$ 时，次低归一化作用平方为 $b+1$，由 $I=\pm1$ 实现。$|n|=2$ 时，$3-mn$ 为奇数，归一化作用平方至少为 $1+4b>b+1$。$|n|\ge3$ 时，最小值 $9b$ 在 $|n|=3,mn=3$ 处实现。因此从全局最低值到下一个不同作用值的严格差为
$$
\Delta_{\rm all}=P\bigl(\min\{\sqrt{b+1},3\sqrt b\}-\sqrt b\bigr)>0 .
$$
$b=1/8$ 时这两种次低扇区同值。这个差比较的是经典作用值，量子激发能量须另行求谱。

## 按有符号通量等次数计数时的手征权重

再明确加一项离散系综的假设。每个有符号整数对 $(m,n)$ 只计一个代表，权重设为 $\exp[-S(m,n)]$。令 $Z_I$ 为固定物理净指标的权重和。$I=+3$ 允许任意 $n\ne0$ 且 $m=0$。$I=-3$ 要求 $mn=6$，故 $|n|$ 只能为 $1,2,3,6$。同一 $|n|$ 的两种指标作用相等，由此精确得到
$$
Z_{+3}-Z_{-3}
=2\sum_{\substack{k\ge1\\ k\notin\{1,2,3,6\}}}
   \exp\!\left(-P\sqrt{9+bk^2}\right)>0 .
$$
第一项来自 $k=4$，级数由指数衰减收敛。即便对全部通量归一化，配分和也有限，因为
$\sqrt{I^2+bn^2}\ge (|I|+\sqrt b|n|)/\sqrt2$，且给定 $n\ne0$ 时 $m\mapsto I$ 单射。权重差来自所指定的逐对计数。引力路径积分中的度量模空间、规范体积与涨落行列式均需另给测度，因而这个离散系综只陈述其自身的权重。

本计算的数字三来自全纯三盖与混合类 $c^2=-6$。作用中未输入黎曼 $\zeta$ 零点的高度或间距，也没有由这些鞍点给出真实零点的频率预测。[整数通量与有理作用复算](ch39-three-mode-flux-saddle-action.py)

在本目录运行标准库脚本。

~~~sh
python3 -B ch39-three-mode-flux-saddle-action.py
~~~
