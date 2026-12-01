# 三代共同味线作为同一四环面的 Einstein–Maxwell 源

在固定公开三带模型的同一个光滑定向 $T^4$ 上，七个逐权净指标都是 $+3$ 时，共同味线 $B$ 的类 $z=c_1(B)$ 满足 $\langle z^2,[T^4]\rangle=6$。把 $B$ 的实曲率作为唯一物质场，耦合到经典无源欧氏 Einstein–Maxwell 方程。任意光滑正定度量都排除 $\Lambda>0$。$\Lambda=0$ 时，解恰是使 $z$ 的调和代表自对偶的平坦度量，配以该代表给出的曲率。若固定公开三带模型的原 Berry 联络，零宇宙常数分支也被排除。这里的三代是净指标，对应原第二问与第四问之间的一个指定模型检验。 [固定三带味线](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md) · [七权指标](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md) · [第二问](https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice) · [第四问](https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

此前的三模欧氏曲率检验及其标量曲率障碍使用 $\Sigma_3\times T^2$。已发表的四环面工作用同一个陈类约束剩余 $\mathbb Z_3$ 和重双态质量。另一个平坦环面结果处理有闭空间截面的标准平稳洛伦兹纯真空及其时间单值。本实验在味线所在的四环面上解非负 $\Lambda$ 的单场欧氏方程，并核对原 Berry 联络是否落在解集中。 [曲面乘积上的 Einstein–Maxwell 检验](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-three-mode-einstein-maxwell.md) · [曲面乘积的标量曲率符号](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-three-mode-scalar-sign.md) · [四环面味通量与剩余群](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md) · [平稳真空的时间单值](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-stationary-vacuum-monodromy-chirality.md)

## 1. 场方程与四环面的标量曲率

取 $\nabla^2=-iF$，所以 $[F/(2\pi)]=z$。固定取向为 $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$，每个 $x_i$ 模 $1$。令 $G,e>0$，$\kappa=8\pi G/e^2$，圆球的标量曲率取正。常数 $\Lambda$ 和实二形式 $F$ 满足

$$
\begin{aligned}
dF&=0,\qquad d\star_g F=0,\\
\operatorname{Ric}_g-\tfrac12 R_g g+\Lambda g&=\kappa T(F),\\
T_{\mu\nu}(F)&=F_{\mu\rho}F_\nu{}^\rho-\tfrac14 g_{\mu\nu}F_{\rho\sigma}F^{\rho\sigma}.
\end{aligned}
$$

$\operatorname{tr}_g T=F_{\rho\sigma}F^{\rho\sigma}-\frac44 F_{\rho\sigma}F^{\rho\sigma}=0$，因此 $R_g=4\Lambda$，且 $\operatorname{Ric}_g=\Lambda g+\kappa T(F)$。其它规范背景仅用于给出七权指标，此处的应力只取 $B$ 的曲率。经典方程中没有带电流或其它物质项。

**正标量曲率障碍。** 假设某个 $g$ 有 $R_g\ge r_0>0$。取 $\mathbb R^4/(N\mathbb Z)^4$ 到原四环面的有限覆盖，赋予拉回度量。这些拉回在覆盖坐标中同参考平直度量一致可比，且都有同一个标量曲率下界 $r_0$。在每个覆盖上取酉线丛，其实曲率为 $2\pi N^{-2}(dx_1\wedge dx_2+dx_3\wedge dx_4)$。归一化曲率在 $12$、$34$ 坐标二环面上的周期均为一，其余为零。覆盖的切丛平凡，扭曲 Dirac 指标由 $\frac12\int c_1^2$ 给出，等于一。但扭曲 Weitzenböck 公式为 $\nabla^*\nabla+R_g/4$ 加一个曲率 Clifford 端同态，该项的算子范数在拉回度量下一致为 $O(N^{-2})$。取足够大的 $N$ 后，平方算子严格正，两个手征核都为零，矛盾。这个证明采用 Gromov–Lawson 的小曲率扭曲方法。于是原四环面上的方程排除 $\Lambda>0$，与通量选取无关。 [Gromov–Lawson，《Positive scalar curvature and the Dirac operator on complete Riemannian manifolds》，Publ. Math. IHÉS 58 (1983), 83–196](https://www.numdam.org/item/PMIHES_1983__58__83_0/) · [Atiyah–Singer，《The Index of Elliptic Operators: III》，Ann. of Math. 87 (1968), 546–604](https://doi.org/10.2307/1970717)

**零标量曲率刚性。** 设 $R_g\equiv0$。若 $\operatorname{Ric}_g$ 非零，令 $m$ 是 $|\operatorname{Ric}_g|^2$ 的体积平均，故 $m>0$。对 $\Delta=\operatorname{div}\operatorname{grad}$ 解

$$
\Delta f=\tfrac13(|\operatorname{Ric}_g|^2-m).
$$

右边积分为零。变分 $h=-\operatorname{Ric}_g+fg$ 下，标量曲率的一阶变分是 $\operatorname{div}\operatorname{div}h-\Delta\operatorname{tr}h-\langle\operatorname{Ric}_g,h\rangle$。由缩并 Bianchi 恒等式和 $R_g\equiv0$，此式等于 $|\operatorname{Ric}_g|^2-3\Delta f=m$。紧致性保证充分小的正 $t$ 使 $g+th$ 处处有正标量曲率，矛盾。因此 $\operatorname{Ric}_g=0$。积分 Bochner 公式使所有调和一形式平行。$b_1(T^4)=4$，任一平行一形式由它在一点的值决定，所以四个独立调和一形式给出平行余标架，曲率全为零。

## 2. 零宇宙常数分支与原 Berry 曲率

在平坦度量上，无源 Maxwell 方程令 $F$ 成为其上同调类的唯一调和代表。平坦的 Bochner 公式使该代表平行。Einstein 方程因 $\kappa>0$ 要求 $T(F)=0$。逐点在正向正交余标架中将实二形式写为 $F=u\,\theta^{12}+v\,\theta^{34}$，其中 $u,v$ 可带符号，得到

$$
T(F)=\tfrac12(u^2-v^2)\operatorname{diag}(1,1,-1,-1).
$$

零应力使 $F$ 自对偶或反自对偶。若 $F\ne0$ 且平行，其对偶符号在连通流形上固定。由于 $\int F\wedge F=(2\pi)^2\,6>0$，只能是自对偶，且处处非零。反过来，平坦度量若使 $2\pi z$ 的调和代表自对偶，该代表就满足全部方程。将任一酉联络的实曲率换成所需调和代表时，两者相差一个恰当实二形式 $d\eta$，联络可相应加上 $-i\eta$。在固定度量、固定线丛上，同曲率连接模酉规范变换还带有 $H^1(T^4;\mathbb R)/2\pi H^1(T^4;\mathbb Z)$ 的平坦和乐自由度。

若要求用原三带最低线的 Berry 联络本身，固定证书中第一因子的向量函数在 $k_1=k_2=\pi/2$ 处满足 $d_1=(1,1,-1)$ 和 $\partial_{k_1}d_1=\partial_{k_2}d_1=(0,0,-1)$。单位化、低带投影、双因子张量和对称压缩依次保留切向核 $\partial_{k_1}-\partial_{k_2}$，因为第二因子只依赖 $k_3,k_4$，而压缩的谱线处处光滑。Berry 曲率是 $\mathbb{CP}^2$ 重言线曲率的拉回，故在该点有同一个核方向，$F_{\rm Berry}\wedge F_{\rm Berry}=0$。零宇宙常数解的非零平行自对偶曲率却满足 $F\wedge F=|F|^2\,dV_g>0$ 处处成立。这排除了原 Berry 联络在任何正定度量下给出 $\Lambda=0$ 解。调和替换保留线丛和净指标，改变具体的联络与局部曲率。 [原三带投影、曲率与整周期](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md)

## 3. 等边环面的八种整周期

记 $e_{ij}=dx_i\wedge dx_j$，以 $(12,13,14,23,24,34)$ 排列六个定向坐标二环面。取 $g=\ell^2\sum_i dx_i^2$，$\ell>0$。四维二形式的 Hodge 星在整体缩放下不变。自对偶整周期只有形如 $(a,b,c,c,-b,a)$ 的六元组，对应

$$
\frac{F}{2\pi}=a(e_{12}+e_{34})+b(e_{13}-e_{24})+c(e_{14}+e_{23}).
$$

楔积给 $\langle z^2,[T^4]\rangle=2(a^2+b^2+c^2)$。平方为六等价于 $a,b,c$ 分别取 $\pm1$，所以在固定有向坐标基中共有八种，两个总符号均计入。八种在每个 $\ell>0$ 上的应力均为零。若 $|F|^2=\frac12 F_{\mu\nu}F^{\mu\nu}$，则 $|F|^2=6(2\pi)^2/\ell^4$，四体积为 $\ell^4$。Maxwell 作用为 $(2e^2)^{-1}\int F\wedge\star F=12\pi^2/e^2$，与 $\ell$ 无关。局部场强和正的欧氏作用密度随长度改变，度量应力仍为零。

固定公开类 $z_0=e_{12}+3e_{34}$ 在原坐标等边度量下的调和曲率有应力 $(2\pi/\ell^2)^2\operatorname{diag}(-4,-4,4,4)$。在直角平坦度量 $g=\sum_i L_i^2 dx_i^2$ 中，$z_0$ 自对偶当且仅当 $L_3 L_4=3L_1 L_2$。取 $(L_1,L_2,L_3,L_4)=(1,1,1,3)$ 或 $(1,1,3/2,2)$ 都得到四体积三，形状已有连续自由度。还可取有向整剪切。令 $P$ 的列为 $(v_1,v_2,v_3+v_1-v_2,v_4-v_1-v_2)$，其中 $v_i$ 是原坐标切向量。对八种中的全正 $(a,b,c)$ 类 $z_+$，精确计算得 $P^*z_+=z_0$。因此 $\ell^2P^{\mathsf T}P$ 在原坐标中给出一个剪切度量，在 $y=Px$ 整坐标中是等边度量。

## 4. 固定通量还留下哪些度量

平坦四环面可用平行余标架的周期来标记，写成标准 $\mathbb R^4/\mathbb Z^4$ 上的常 Gram 矩阵。具体地，取周期为整基的四个调和一形式，积分成局部坐标。积分映射将基本群同构到目标格，因而是一次覆盖。固定 $z$ 后，用常二形式 $\Omega$ 表示它。由于 $\Omega^2$ 是正的体积形式倍数，$\Omega$ 非退化。令 $A$ 由 $\Omega(u,v)=g(Au,v)$ 定义。$\Omega$ 自对偶当且仅当 $A^2=-s^2I$ 且 $A/s$ 给出与原取向一致的复结构，$s>0$。这是第 2 节二形式标准形中两个系数相等的坐标无关写法。

于是所有满足条件的带标记平坦度量可唯一写成

$$
g=c\,\Omega(\,\cdot\,,J\,\cdot\,),\qquad c>0,
$$

其中 $J$ 是与 $\Omega$ 相容的线性复结构，即 $J^2=-I$、$\Omega(Ju,Jv)=\Omega(u,v)$ 且 $\Omega(\cdot,J\cdot)$ 正定。由上式 $J=A/s$、$c=1/s$。相容 $J$ 的空间是 $\mathrm{Sp}(4,\mathbb R)/\mathrm U(2)$，因为辛群在相容的辛正交标架上传递作用，稳定子是酉群。形状有六个实维，整体正尺度再加一维，体积是 $c^2\int\Omega^2/2=3c^2$。若忘掉整标记并保留该通量类，再按保持 $\Omega$ 的整格自同构取商。固定体积只确定 $c$，形状仍有六个实维。

## 5. 第四问在这个模型中能读出什么

在四维正定签名，实二形式的 Hodge 星满足 $\star^2=+1$。洛伦兹签名下同一次数有 $\star^2=-1$，实场的 $F=\pm\star F$ 只容许零解。非零洛伦兹自对偶使用复二形式与 $\pm i$ 星本征值。对普通实洛伦兹 Maxwell 场，局部正交观测者读到的能量密度为 $(|\mathbf E|^2+|\mathbf B|^2)/(2e^2)$。欧氏四环面的计算只约束把它作为整个四维场方程底空间的模型。若四环面是更高维时空的内部紧化空间，外部方程须由该高维作用与紧化求出。例如无翘曲直积上的纯内向 Maxwell 曲率会通过高维应力的迹项进入外部度量方程，即使内向四维应力为零。外部曲率及有效 Newton 耦合还取决于高维场、内部体积和所取背景。

三族要求固定的是无量纲整数 $\langle z^2\rangle$。在实际存在的零宇宙常数分支，通量没有正真空应力，方程也对每个 $G>0$ 成立，因此三族无法给出测得的正真空能或 Newton 归一化。这里未输入测得的宇宙学标尺。结论限于同一光滑紧 $T^4$ 上的经典无源单场欧氏方程。$\Lambda<0$ 的一般存在性留待证明，原四问仍开放。 [第四问的洛伦兹极限和绝对标度条件](https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 6. 精确复算

在同目录运行。 [复算源码](ch39-three-family-torus-einstein-maxwell-source.py)

~~~sh
python3 -B ch39-three-family-torus-einstein-maxwell-source.py
~~~

脚本用整数和有理数计算楔积、Hodge 星与应力，穷举等边模型的 27 个有界候选，输出八个自对偶零应力六元组。另核对固定类在原等边度量下的应力、三个直角解的曲率范数与体积、整剪切拉回、洛伦兹星平方和原 Berry 投影的退化方向。标量曲率刚性、调和代表的存在唯一性及度量空间的分类由正文证明。两次执行均退出 $0$，标准错误为空，标准输出逐字节一致。

| 内容 | SHA-256 |
| --- | --- |
| 固定三带味线 Markdown | b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a |
| 固定三带味线 Python | b0c221cf34b1b72c99e5836599946c4c6039a6b5726a9c7cd5f1111143cac6ba |
| 固定三带味线 Python 的标准输出 | 461451f4d96e16f7fd97d8f276be02078296d2cb9653bbb7e235e7b3e015138f |
| 固定七权证书 Markdown | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| 本次 Python 源码 | b6d82e3d0a19272d6d699cc2a149fac171e50ce99bc40b4b7631709776e33c45 |
| 本次标准输出，含末尾换行 | 9cb8fcab860e9119b22a780b16eb539c69157fd0008e9ed30e3619ff95d2b093 |
