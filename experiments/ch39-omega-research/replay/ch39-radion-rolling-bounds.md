# 固定通量四环面的滚动半径、加速时长与八维提升

在经典八维 Einstein–Yang–Mills 作用中，固定带标记平坦四环面的形状、联络、Wilson 和乐与微观耦合，只放开均匀半径。正八维宇宙常数可以使四维 Einstein 标架晚时加速，吸引支为 \(a_E\sim Ct^{3/2}\)、\(w\to-5/9\)。纯通量吸引支为 \(a_E\propto t^{3/8}\)、\(w=7/9\)。在仅含呼吸模的空间平直膨胀解中，连续处于 \(-1\le w\le-0.9\) 的时长上确界，按正与非正八维宇宙常数分别为约 **0.350088802** 与 **0.163996139** 个 e-fold。两个界都允许初始逆势运动，而且与未知幅度无关。下文给出书面推导和有理区间复算。原第二问要求动态选择三代与非微扰相互作用的手征测度。原第四问要求从同一微观作用推出四维洛伦兹引力、绝对 Newton 归一与辐射稳定的微正暗能量。这里的作用从经典连续统起步，四问的第一性原理解答仍为 **0/4**。 [第二问][q2] · [第四问][q4]

## 1. 作用、动能与读数

取 \(y^i\bmod 1\)、参考周期度量 \(h\)、\(b=e^\sigma>0\)，号规 \((-+\cdots+)\)。以 \(R_8-2\Lambda_8\) 定义八维宇宙常数，规范曲率用正内积 \(\langle\ ,\ \rangle\)，例如反厄米曲率用 \(-\operatorname{tr}_{\mathbf5}\)。写

$$
\begin{aligned}
G&=g_J+b^2 h=b^{-4}g_E+b^2h,\
S_8&=\int\sqrt{-G}\left[
\frac{M_8^6}{2}(R_8-2\Lambda_8)
-\frac{1}{4g_8^2}\langle F_{MN},F^{MN}\rangle\right],\
M_P^2&=M_8^6\operatorname{Vol}(h),\
c_L&=M_P^2\Lambda_8,\
c_F&=\frac{1}{4g_8^2}\int_{T^4}d\operatorname{vol}_h\,\langle F_{ij},F_h^{ij}\rangle\,.
\end{aligned}
$$

这里 \(M_P\) 是约化 Planck 质量，\(F\) 是固定内部联络的纯内部曲率，外部物质背景为零。非零 \(F\) 给 \(c_F>0\)。Jordan 标架的曲率为 \(R_J-8\Box_J\sigma-20(\partial\sigma)^2_J\)。在 \(b^4\sqrt{-g_J}\) 下分部积分后，导数项留 \(+12(\partial\sigma)^2_J\)。变换 \(g_E=b^4g_J\) 后，\(b^4R_J\) 项的 Weyl 导数在等效 Einstein 测度中贡献 \(-24(\partial\sigma)^2_E\)。总共得到 \(-12(\partial\sigma)^2_E\) 乘 \(M_P^2/2\)，故

$$
\phi=\sqrt{12}M_P\log b,\qquad
V=c_L b^{-4}+c_F b^{-8}
=c_L e^{-(2/\sqrt3)\phi/M_P}+c_F e^{-(4/\sqrt3)\phi/M_P}.
$$

八维体积势的 Jordan 因子是 \(b^4\)，曲率平方的 Jordan 因子是 \(b^4b^{-4}=1\)，二者再乘 \(b^{-8}\)。Wilson 和乐包括原 \(B\) 的固定读数，用同一标记回路计算。若 \(B\) 表示有曲率的原味联络，这条截断也保持联络、转移函数和曲率数据。若 \(B\) 是平坦扭转，它只进入带荷谱或未破缺规范群。固定形状、标记和无量纲背景时，内部动量、固定扭转移位以及无八维体质量的磁塔都在 Jordan 长度标尺上按 \(b^{-1}\) 缩放。再乘 Weyl 质量换算 \(b^{-2}\)，得到瞬时几何 KK 质量 \(m_{{\rm KK},E}\propto b^{-3}\)。八维固有质量项另按 \(b^{-2}\) 换算。对仍存在的协变常数规范零模，按固定生成元归一有 \(g_4^{-2}=b^4\operatorname{Vol}(h)/g_8^2\)，因为四维 Maxwell 密度 Weyl 不变。这个耦合按树级定义，实际匹配还需量子阈值。 [既有 Einstein 标架与标量势][static] · [原味线与度量][berry]

## 2. FRW 动力学及晚时分类

令 \(t\) 为 Einstein 固有时，\(H=\dot a_E/a_E>0\)，\(N=\log a_E\)，\(x=\dot\phi/(\sqrt6 M_P H)\)，\(\lambda=-M_P V_{,\phi}/V\)。标量与 Friedmann 方程为

$$
3M_P^2H^2=\tfrac12\dot\phi^2+V,\qquad
\dot H=-\frac{\dot\phi^2}{2M_P^2},\qquad
\ddot\phi+3H\dot\phi+V_{,\phi}=0 .
$$

利用 \(V/(3M_P^2H^2)=1-x^2\)，直接求导得到

$$
\frac{dx}{dN}=(1-x^2)\left(\sqrt{\tfrac32}\lambda-3x\right),
\qquad \frac{d\log H}{dN}=-3x^2,\qquad
w=2x^2-1,\qquad \frac{\ddot a_E}{a_E}=H^2(1-3x^2).
$$

最后两个式子也适用于 \(V\le0\) 上的 \(H>0\) 段。记 \(L=c_Lb^{-4}\)、\(F_0=c_Fb^{-8}\)。在 \(V>0\) 区域 \(\lvert x\rvert<1\)，且 \(\sqrt{3/2}\lambda=\sqrt2(1+F_0/V)\)。因此 \(c_L>0\) 时 \(\lambda\ge2/\sqrt3\)，有通量时严格大于。\(c_L\le0\) 且 \(c_F>0\) 时 \(\lambda\ge4/\sqrt3\)，等号对应纯通量。对于单个正指数 \(V=V_0 e^{-\lambda\phi/M_P}\) 且 \(0<\lambda^2<6\)，右边在内根 \(x_* = \lambda/\sqrt6\) 两侧指向内根，所以它吸引所有 \(-1<x<1\) 的膨胀初值。线性衰减率为 \(3(x_*^2-1)\) 每 e-fold。设 \(T=t-t_0>0\)，精确解为

$$
a_E=a_0T^{2/\lambda^2},\qquad
\phi=\frac{2M_P}{\lambda}\log(T/T_1)+\phi_1,qquad
V=\frac{2(6-\lambda^2)M_P^2}{\lambda^4 T^2},\qquad
w=-1+\lambda^2/3.
$$

常量 \(T_1,\phi_1\) 需满足势幅度条件。下表的半径幂以同一个 \(T\) 为准。两个不同的非零指数项同时存在时，精确 \(a_E\propto T^p\)、\(p>0\) 会由 \(\dot H\) 强制 \(\phi\) 随 \(\log T\) 线性变化，再由 Friedmann 方程要求 \(V\propto T^{-2}\)。两个不同次幂的非零和无法满足该等式。 [标量指数势相图，Copeland、Liddle 与 Wands，式 (6)–(10)][clw]

| 正的单指数项 | \(a_E\) 的幂 | \(b\) 的幂 | \(w\) | \(V T^2/M_P^2\) |
| --- | ---: | ---: | ---: | ---: |
| 仅正体积项 | \(3/2\) | \(1/2\) | \(-5/9\) | \(21/4\) |
| 仅正通量 | \(3/8\) | \(1/4\) | \(7/9\) | \(3/64\) |

**正体积项与非零通量。** 设 \(r=F_0/L\)。斜率因子介于 \(\sqrt2\) 与 \(2\sqrt2<3\) 之间，\(r'=-2\sqrt2 xr\)。比较标量方程可得，经过有限 \(N\)，\(x\) 落入 \([x_-,x_+]\) 并留在其中，其中任取 \(0<x_-<\sqrt2/3\)、\(2\sqrt2/3<x_+<1\)。在进入前 \(\lvert x\rvert<1\)，有限 \(N\) 内半径有界且 \(H>0\)，解可延拓。于是 \(r\) 指数趋零，斜率趋 \(\sqrt2\)，再比较 \(x'\) 得 \(x\to\sqrt2/3\)。在 \((x,r)=(\sqrt2/3,0)\) 的线性特征率为 \(-7/3,-4/3\)，给出指数收敛与 \(a_E\sim Ct^{3/2}\)。这允许持续的四维 Einstein 标架加速，\(H\to0\)。在固定 \(b\) 的静态真空中，正的常数 \(H\) 需有 \(V_{,\phi}=0,V>0\)。这里正体积项随 \(b\) 衰减，\(c_L>0\) 的势无驻点。正 \(\Lambda_8\) 的值及符号是作用输入。它本身没有给出微小的四维 \(\Lambda\) 或绝对定标。

**零或负体积项。** 纯通量有有限的早期加速窗口，随后趋于减速吸引支。若 \(c_L<0\)，则 \(V>0\) 只在 \(b^4<c_F/|c_L|\)。在这段内，比较纯通量方程可知 \(x\) 必到达并保持任意给定的 \(0<x_-<2\sqrt2/3\)，除非更早离开正势区。因 \((\log b)'=x/\sqrt2\)，它必在有限 \(N\) 向下穿过 \(V=0\)，此时 \(x=1,H>0\)。此后 \(x>1\)，\(\lambda_-=-M_P(\log |V|)_{,\phi}\le2/\sqrt3\)，因为 \(|V|=|c_L|b^{-4}(1-c_F/(|c_L|b^4))\)。于是 \(x'\ge(x^2-1)(3x-\sqrt2)\)。从任意 \(x>1\) 出发，这迫使 \(x\) 在有限 \(N\) 趋于无穷，而 \(\int x\,dN\) 有限，故 \(b\) 趋于正的有限值，且极限 \(V<0\)。由 Friedmann 约束 \(H=\sqrt{|V|/(3M_P^2(x^2-1))}\to0\)，以及 \(dt/dx=1/(Hx')=O(x^{-2})\)，膨胀在有限 \(t\) 终止。此处 \(\dot H<0\)，继续解进入收缩。唯一有限半径驻点为 \(b^4=2c_F/|c_L|\)，\(V=-c_L^2/(4c_F)\)。它可用于兼容背景的静态 AdS 产品。正势区以外的膨胀段有 \(w\ge1\)。若两项均为零，膨胀解为纯动能，\(w=1\)。 [既有八维静态 AdS 条件][static8]

## 3. 允许逆坡起步的锐时长界

设 \(0<s<1\)，考察 \(-1\le w\le-1+2s^2\)，即 \(-s\le x\le s\)。若 \(A\) 是 \(\sqrt{3/2}\lambda\) 的下界且 \(3s<A\)，那么整个区间内 \(x'>0\)。经过任何一段的时长至多是

$$
\begin{aligned}
\Delta N&\le D(A,s)
=\int_{-s}^{s}\frac{dx}{(1-x^2)(A-3x)}\
&=\frac{2}{9-A^2}\left[3\operatorname{atanh}(3s/A)-A\operatorname{atanh}(s)\right].
\end{aligned}
$$

任一边界都只允许向上穿越，因此窗口在膨胀历程至多访问一次。这个积分从逆坡边缘出发，并覆盖 \(x=0\) 的回转点。只准从静止或顺坡出发时，应把积分下限换为 \(0\) 或实际初值。取 \(s=1/\sqrt{20}\) 仅作阈值示例。

| 条件 | \(A\) | 示例时长上确界的有理包围 |
| --- | ---: | --- |
| \(c_L>0\) | \(\sqrt2\) | \((0.350088802112694,\ 0.350088802112695)\) |
| \(c_L\le0\)，\(V>0\) | \(2\sqrt2\) | \((0.163996139052234,\ 0.163996139052235)\) |

常斜率方程由 \(x=-s\) 起步恰取等号。正体积项与非零通量时，每一实际解都严格小于第一锐界。固定 \(c_F,c_L>0\)，令初始 \(b\to\infty\) 可使 \(r\to0\)。负体积项且固定非零系数时也严格小于第二锐界，令初始 \(b\to0\) 可使 \(|L|/F_0\to0\)。两个极限都光滑。以 \(x\) 为独立变量时，上述归一比值的对数导数在窗口有一致有界的系数，因为 \(x'\) 有正下界。故起始比值趋零使其在全窗口一致趋零，积分趋于常斜率值。等号在 \(c_L=0\) 的非零通量截断中确实取得。对于 \(c_L\le0\) 的整个加速区，用 \(s=1/\sqrt3\) 同样得到上确界 \(0.551331391400989\ldots\) e-fold。有限半径、固定通量量子和有效场论的能标条件可收紧可用窗口。以上尖锐性在所列经典方程中成立。 [数值包围与独立时域积分][result]

## 4. KK 尺度与耦合的漂移

沿每条解，\(d\log b/dN=x/\sqrt2\)、\(d\log m_{{\rm KK},E}/dN=-3x/\sqrt2\)、\(d\log g_4/dN=-\sqrt2 x\)。若 \(\alpha_4=g_4^2/(4\pi)\)，则 \(d\log\alpha_4/dN=-2\sqrt2 x\)。在上述窗口内，\(\int |x|\,dN\le sD(A,s)\)，所以每个对数的总变差都有相应无量纲上界，逆坡再顺坡的净漂移允许抵消。正体积吸引支上 \(b\propto t^{1/2}\)，\(m_{{\rm KK},E}\propto a_E^{-1}\) 与 \(g_4\propto a_E^{-2/3}\)。故 \(H/m_{{\rm KK},E}\propto t^{1/2}\) 最终超出四维低能 KK 分离的区间，即使所选八维齐次解本身仍成立。纯通量支上 \(H/m_{{\rm KK},E}\propto t^{-1/4}\)。持续时间与这些漂移由方程给出，计算没有使用 Hubble 半径、观测 \(w\) 或观测真空能进行反推。

## 5. 点态提升条件与荷三见证

对于这一无翘曲 ansatz，内部 Ricci 的无迹部分为零，外部曲率与 \(y\) 无关。固定联络必须满足 \(D_h\star_h F=0\)，点态内部规范应力须为零，参考曲率平方范数须在内部恒定。内部应力的内迹因内部维数为四而恒为零。单纯对形状积分后驻定无法保证局部外方程与被省略的内部非零模方程。固定 \(b\) 之外的 Wilson 或其他规范模也必须满足相应的场方程。对于本作用中纯内部常 Cartan 曲率与相容的平坦 Cartan 扭转，Bianchi 与无源规范方程成立。\(\star_h\) 对内部二形式在 \(b^2h\) 下不变。八维 Hodge 对纯内部二形式再乘外体积形式，外坐标导数与这一外顶次形式楔乘为零。标准迹下的原五步三线见证有非零内部应力，即使冻结原和乐也会激发形状。若 \(B\) 取原三带 Berry 线，U(1) 无源方程在任一平坦环面上要求其曲率是平行的调和代表。原曲率的楔平方在一点为零而积分非零，故固定原曲率阻止该提升。重新选择调和联络可以保存 Chern 类，须另检验原固定和乐与微观来源。若已给出的不可约自对偶场曲率范数非恒定，也需解翘曲或非齐次方程。 [三带原 Berry 曲率][berry] · [原五步三线动能检验][weights] · [实际零点应力读数][zeros] · [自对偶八维方程][static8]

设 \(\tau\) 是八维外固有时，\(d\tau=b^{-2}dt\)，外物理尺度 \(A=b^{-2}a_E\)。记 \(U=d\log A/d\tau\)、\(W=d\log b/d\tau\)、\(\rho_8=b^{-4}c_F/\operatorname{Vol}(h)\)、\(\kappa_8=M_8^{-6}\)。兼容通量有 \(T_{ij}=T_{\mu i}=0\)、\(T_{\mu\nu}=-\rho_8G_{\mu\nu}\)。八维 Hamiltonian 及内部 Ricci 方程成为

$$
3U^2+12UW+6W^2=\Lambda_8+\kappa_8\rho_8,\qquad
\partial_\tau W+(3U+4W)W=(\Lambda_8+2\kappa_8\rho_8)/3.
$$

外空间 Ricci 方程的左边为 \(\partial_\tau U+(3U+4W)U\)，右边为 \((\Lambda_8-\kappa_8\rho_8)/3\)。代入 \(U=b^2(H-2\dot\sigma), W=b^2\dot\sigma\)，Hamiltonian 左边成为 \(b^4(3H^2-6\dot\sigma^2)\)，内部 Ricci 左边成为 \(b^4(\ddot\sigma+3H\dot\sigma)\)，正好给出上述四维约束与呼吸方程。代入 \(\dot H=-6\dot\sigma^2\) 同时核对余下两个外方程。正纯体积等号要求 \(F=0\)，提升为由 \(\Lambda_8>0\) 支持的八维局部 de Sitter 平直切片，四个平直方向作环面商。两块物理尺度都以 \(\sqrt{\Lambda_8/21}\) 的八维固有时膨胀率增长。非零通量的同一固定理论中，正体积等号只是渐近或初值族的极限。纯通量等号可在以下非零通量背景实现。其精确幂解的八维外尺度随 \(\tau^{-1/4}\) 收缩，内部半径随 \(\tau^{1/2}\) 增长，所报四维加速窗口和幂次均以 Einstein 标架定义。

**原五步度量上的标准迹 \(SU(5)\) 例。** 取 \(h=I_4-J_4/5\)、取向 \(dy^{1234}\)、\(u=dy^{12}\)，以及既有证书的整二形式

$$
v=\sqrt5\star_h u=dy^{13}-dy^{14}+dy^{23}-dy^{24}+3dy^{34}.
$$

令 \(F/(2\pi i)=\operatorname{diag}(X_j u+Y_jv)\)，其中

$$
X=(-1,2,1,-2,0),\qquad Y=(-1,0,0,0,1).
$$

两组整数分别和为零，给出五条线的行列式平凡直和。\(u,v\) 分别位于互补正交平面，混合应力项为零。由 \(T(v)=-5T(u)\)、\(\|X\|^2=10\)、\(\|Y\|^2=2\)，普通基本迹的总内应力恒为零。全缩并 \(\langle F_{ij},F_h^{ij}\rangle/(2\pi)^2=120\) 是常数。一个公共正耦合即满足条件。度量无需换成允许整自对偶线的形状。这个联络是明确给定的另一组分裂数据，现有实际零点未选定它。 [原五步 Hodge 形式和整周期][weights]

取周期自旋。以 \(2\pi\sum_{i<j}z_{ij} y^i dy^j\) 与对应整平移乘子构造曲率类 \(z\) 的参考线联络。其在 \(u\) 的核圈 \((0,0,1,0)\) 及 \(v\) 的核圈 \((1,-1,0,0)\) 上各自有平凡和乐。随后对五条线加 \(2\pi(0,1,1,1,-3)\) 倍的平坦一形式 \((dy^1+dy^3)/4\)，行列式仍平凡，后四条线在上述相应核圈的相位都为四分之一周（模整周）。各线的扭曲 Dirac 指标为 \(\tfrac12\int (X_j u+Y_jv)^2=3X_jY_j\)，从而为 \((3,0,0,0,0)\)。对秩二线，核方向的平坦协变拉普拉斯严格为正，磁平面的 Dirac 平方非负，故无零模。对唯一的满秩线，Dirac 平方在两个正交磁平面中是两个带自旋项的振子。协变动量平方在每个平面至少为该平面磁强度的绝对值，这是对两动量作完成平方的结果。零模必须同时选中两个唯一使自旋项抵消此下界的自旋本征值。两个磁场相对取向同号，所得手征为正，指标给恰三个正手征零模。这里得到的是固定背景的内部探针 Dirac 结果。第二问还需要由同一实际零点与十九点壳作用选中此类背景、并构造四维相互作用手征理论。 [此前静态整荷三背景][berry] · [指标公式原始论文][as]

## 6. 与原固定半径结果的关系和复算

既有三幂工作保留 \(M^4,M^8,M^{12}\)，还有指定的非零绕行项。其消元算子是 \((D-4)(D-12)\)，\(D=\partial_{\log M}\)、\(M\propto b^{-1}\) 为 Jordan 几何尺度。正纯磁项对该算子贡献 \(-16c_F b^{-8}\)。本页保留经典的前两幂，直接积分 FRW，给出即使没有径向极小仍可能发生的滚动及其时长。若引入第三幂、绕行、角和形状运动、额外物质或量子反作用，斜率比较须按新的作用重新推导。此前纯内通量的静态产品工作显示内部自对偶应力为零仍留下正外部真空型八维应力，定半径解需要负 \(\Lambda_8\) 及 AdS 外部。这里的纯通量 \(\Lambda_8=0\) 幂律释放了原来固定的半径，明确了此正通量源的时间响应。尚待判定的输入包括原背景点态场方程及所需的形状、Wilson 和能标条件，绝对引力归一、正真空能和量子稳定性。 [三幂静态证书][static] · [纯内通量八维静态方程][static8] · [半径通量幂次][flux]

在公开复算目录运行：

~~~sh
python3 -B ch39-radion-rolling-bounds.py
~~~

Python 标准库脚本用有理级数与平方根包围核对三个锐界，用独立的 Einstein 固有时积分比较六个已知初始能量比，用有理数复算两支幂律的四维及八维张量方程和 \(SU(5)\) 见证的点态应力、Chern 指标及核圈扭转。给出的时域数值用于交叉检查。一般斜率界、收敛、提升及手征结论由上文解析论证给出。 [复算源码][replay] · [标准输出][result]

[q2]: https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
[static]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-periodic-scalars-eh-three-powers.md
[static8]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-radius-flux-tension-exponents.md
[berry]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-native-flavor-positive-spectral-weights.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/5ff168b094e045b1b2cde915884856c1eb7d4af3/experiments/ch39-omega-research/replay/ch39-quartic-clock-stress-on-actual-zeros.md
[clw]: https://arxiv.org/pdf/gr-qc/9711068
[as]: https://doi.org/10.2307/1970717
[replay]: ch39-radion-rolling-bounds.py
[result]: ch39-radion-rolling-bounds.json
