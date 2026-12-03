# 平移平均 Wilson 读数与正三手征指标

固定有向标记四环面 $T^4=\mathbb R^4/\mathbb Z^4$、五步度量 $g=I-J/5$ 与单位 Haar 测度 $dx$。取光滑酉联络，保持五条已标记的平行线，行列式联络平凡。逐线曲率 $F_j$ 以周计，取 $E=\int\sum_j |F_j|_g^2\,dx$。步 $d_i=e_i$（$1\le i\le4$），$d_5=-\sum_{i=1}^4e_i$。沿长度为半步的原六个坐标小方格及 $1,2,3,4,5$ 顺序的五边形取七条回路形状，基点可平移至 $T^4$ 的任意点。参考曲率为 $(u,v,-u-v,u,-u)$，其中 $u=dx_1\wedge dx_2$，$v$ 的六个坐标为 $(0,1,-1,1,-1,3)$，顺序为 $12,13,14,23,24,34$。[参考通量与五步回路](ch39-five-step-orientation-loop.md) · [原七回路判据](ch39-near-maxwell-chiral-index.md)

对每条线、每种形状，在基点 $x$ 测 $U(x)$ 的同相分量 $\operatorname{Re}(e^{-2\pi it}U(x))$，其中 $t$ 是相应参考相位的周数。若 **$E<82$**，且 35 个读数的 Haar 平均亏损逐项满足

$$
\int_{T^4}\bigl(1-\operatorname{Re}(e^{-2\pi it}U(x))\bigr)\,dx\le \frac{1}{44000},
$$

则每条线的调和曲率等于参考曲率，在可缩半格闭路上的调和角色也相同。连续自旋 Dirac 净指标为 **$+3$**。条件只涉及读数及能量。不可缩周期上的平坦和乐可独立变化。[精确阈值与参考读数](ch39-translated-wilson-chiral-index.json)

## 从平移平均读回调和通量

给一条回路的覆盖空间多边形任选定向填面 $S$，定义实周期函数 $f(x)=\int_{x+S}F_j$。可缩性与 Stokes 给出 $U(x)=e^{2\pi i f(x)}$。Haar 平均与曲面积分可交换，故 $\bar f=\int_S H_j$，其中 $H_j=\int F_j\,dx$ 是固定平坦度量下的常调和部分。$dF_j=0$，由 Cartan 公式和 Stokes，

$$
\partial_i f(x)=\int_{x+\partial S}\iota_{e_i}F_j,\qquad
\|\partial_i f\|_2\le |e_i|_g\,\operatorname{len}_g(\partial S)\,\|F_j\|_2.
$$

右侧由沿边的积分三角不等式及 $L^2(dx)$ 的平移不变性得到。每步 $g$-长度为 $\sqrt{4/5}/2$，最多五步，故 $\operatorname{len}_g(\partial S)\le\sqrt5$。每个 $|e_i|_g=\sqrt{4/5}$，于是 $\tfrac14\sum_i\|\partial_i f\|_2\le2\sqrt E$。

令 $s=f-t$，$z=e^{2\pi i s}-1$，$D=\int|z|^2\,dx$。平均同相亏损为 $D/2$。取 $R(s)=s-\sin(2\pi s)/(2\pi)$，则 $|R(s)-s|\le|z|/(2\pi)$，$R'(s)=|z|^2/2\le |z|$。将 $s$ 写成距最近整数 $n$ 至多半周的 $n+q$。$\sin(2\pi q)$ 与 $q$ 同号且 $|\sin(2\pi q)|\le 2\pi|q|$，故 $\operatorname{dist}(R(s),\mathbb Z)\le |q|$。由 $\sin(\pi|q|)\ge 2|q|$ 得 $|q|\le |z|/4$。

对任一光滑周期函数 $h$，先对位移 $r\in[-1/2,1/2]^4$ 积分 $h(x)-h(x+r)$，再沿坐标逐段估计。每个坐标的平均最短位移是 $1/4$，故

$$
\|h-\bar h\|_1\le\tfrac14\sum_{i=1}^4\|\partial_i h\|_1 .
$$

令 $h=R(s)$。到整数的距离是 1-Lipschitz，故 $\operatorname{dist}(\bar h,\mathbb Z)\le\|h-\bar h\|_1+\int\operatorname{dist}(h,\mathbb Z)\,dx$。再用 $\|\partial_i h\|_1\le\sqrt D\,\|\partial_i f\|_2$ 及 $|\bar h-\bar s|\le\sqrt D/(2\pi)$，得到

$$
\operatorname{dist}(\bar f-t,\mathbb Z)
\le\left(\frac1{2\pi}+\frac14+\frac14\sum_i\|\partial_i f\|_2\right)\sqrt D
\le\left(\frac1{2\pi}+\frac14+2\sqrt E\right)\sqrt D.
$$

在 $E<82$ 下，括号严格小于 $463/25=18.52$。调和曲率的六个周期均为整数。六个方格的通量是相应周期除以四，固定五边形的通量是六个周期之和除以八。若有任意一个调和相位与参考不同，其距离至少为 $1/8$，从而这一项的 $D>d_0$，其中

$$
d_0=\left(\frac{1/8}{463/25}\right)^2=\frac{625}{13719616}.
$$

因此充分条件也可取 35 项平均亏损均至多 $d_0/2\approx 2.27776\times10^{-5}$。小方格相位匹配给出各线的调和提升 $H_j=F^{\rm ref}_j+4G_j$，其中 $G_j$ 为整数二形式。五边形相位匹配等价于每个 $G_j$ 的六个坐标和为偶数。行列式条件给出 $\sum_j G_j=0$。这正是已发布能隙枚举的约束。Hodge 正交给出 $\sum_j |H_j|_g^2\le E$，能隙在 82 以下排除所有非零提升。平坦环面上指标为 $\tfrac12\sum_j\int F_j\wedge F_j=\sum_j\operatorname{Pf}(H_j)$，参考线的贡献依次为 $(0,0,3,0,0)$。能量 82 时已有指标 $-9$ 的常曲率提升，其 35 项亏损在所有基点均为零。[整数提升的能隙及取等见证](ch39-yang-mills-flux-lift-gap.md)

### 残量可以任意大

在参考前两线上加相反的全局一形式 $a_k=\sin(2\pi kx_1)\,dx_2/(2\pi k)$ 和 $-a_k$，$k$ 为正整数。新增曲率为 $\pm\cos(2\pi kx_1)u$，总能量为 $42+|u|_g^2=45$。沿回路的附加相位周数绝对值至多 $\sqrt{10}/(2\pi k)$，故每个基点的同相亏损至多 $5/k^2$。在 $k\ge500$ 时，每项均低于 $1/44000$。这对闭二形式的 Hodge Laplace 本征值为 $8\pi^2 k^2$，所以合并残量为 $\bigl(\sum_j\|d_g^*F_j\|_2^2\bigr)^{1/2}=2\pi\sqrt6\,k$。在 $k=500$ 时已大于 7000。

## 有限随机抽验

固定待测场后，从整个环面独立按 Haar 取 $n$ 个基点。每个基点读取全部 35 项。若任一同相亏损 $Y=1-\operatorname{Re}(e^{-2\pi it}U)$ 超过 $\tau=d_0/4=625/54878464$，即拒绝。若场的净指标有误且能量低于 82，至少有一项固定的坏读数满足 $\mathbb E Y>d_0/2$。由 $0\le Y\le2$，该项在一次抽验中有

$$
\Pr(Y>\tau)\ \ge\ \frac{\mathbb E Y-\tau}{2-\tau}\
>\ \frac{d_0}{8-d_0}=\frac{625}{109756303}=:p_0 .
$$

误接受要求这一个坏读数在 $n$ 次都未触发，因此概率小于 $(1-p_0)^n\le e^{-np_0}$。同一基点的 35 项可以相关。该上界沿用同一个坏读数，因而没有 35 倍并合因子。取 810,000 个基点时误接受概率小于 $1\%$，取 2,430,000 个基点时小于 $10^{-6}$。抽验可能拒绝指标正确但点态起伏较大的场。若每次读数的绝对误差至多 $\epsilon$，用读数加 $\epsilon$ 与 $\tau$ 比较可保持上述误接受上界。[精确有理概率证书](ch39-translated-wilson-chiral-index.json)

对预先固定的任意有限基点表，收集所有被读线段，将相交或重合处细分为有限图。在平凡五线丛上，每段内点附近可取只碰到该段的细管。沿该段选参考输运的五个相位提升，令其和为零。以光滑管内一形式实现这些轴上线积分，可以精确复制该图上的完整边输运。管半径 $\rho$ 缩小时，三个横向维度给出 $\rho^3$ 的体积因子，一阶横向导数平方给出 $\rho^{-2}$，故总能量趋零。此场的 $c_1$ 逐线为零，净指标为零。确定性有限网格与事先给定的有限平移都受此反例约束。[有限图细管构造](ch39-smooth-holonomy-small-energy.md)

## 原 Wilson 加权能量

同一联络的原秩五作用用 $B=17I+C^2$。$C$ 是十个 $1/13$ 步长方格的酉和乐几何和过滤器 $D(W)=\sum_{k=0}^{168}W^k/169$ 的 $D^\dagger D$ 之和。因此 $0\le C\le10I$ 且 $17I\le B\le117I$。在 $g$-正交余标架下，以单位 Haar 体积和周归一的厄米曲率定义 $E_B=\int\sum_{a<b}\operatorname{tr}(BF_{ab}^\dagger F_{ab})\,dx$。普通迹配对给出 $17E\le E_B\le117E$。因此 **$E_B<1394$** 足以满足上面的能量条件。参考值为 $1290$，来自五线权重 $(66,26,17,66,66)$ 与能量 $(3,15,18,3,3)$。相对参考超额须严格小于 $52/645$。若使用未除 $2\pi$ 的曲率和实际体积，原味作用换算为 $S_F=(2\pi)^2 E_B/\sqrt5$。[原秩五作用](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [Wilson 过滤器](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#十个方格和有理过滤器)

细管反例也满足加权预算。还可先使 $E_B<1290$，再于图外加一对相反的实一形式，紧支撑在另一开球内且外微分非零。按振幅 $t$ 缩放这对一形式，$E$ 随 $t^2$ 无界增长。$B[A]$ 随 $t$ 连续且有统一上界，故 $E_B[A]$ 连续，并由 $17E$ 的下界取得 1290。全程精确匹配有限图的输运，且指标为零。

## 复算

在复算目录内用 Python 标准库执行下列命令。程序复用原整数能隙枚举，检查七个面积、35 个目标相位、能量取等见证、阈值、样本数和原加权预算。常数由 Machin 公式的交错级数及有理数平方比较夹逼。概率用指数级数前 33 项的严格下界核验。此处的有限复算针对解析界和整数数据。[复算程序](ch39-translated-wilson-chiral-index.py) · [输出](ch39-translated-wilson-chiral-index.json)

~~~sh
python3 -B ch39-translated-wilson-chiral-index.py
~~~
