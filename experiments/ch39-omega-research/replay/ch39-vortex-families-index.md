# 共同对偶环面上的七个手征零模丛

在固定味通量的单位平方自旋四环面上，让七条规范权共用一个平直味扭曲参数 $\theta$。在下述谱隙条件下，每权每色的三个正手征零模组成光滑复丛 $E_{q,k}$。写 $\alpha=3h_{12}+h_{34}$、$\beta=h_{24}$、$v=h_{1234}$，其特征类为
$$
\operatorname{ch}(E_{q,k})=3-q\alpha+k\beta+v,\qquad
c_1(E_{q,k})=-q\alpha+k\beta,\qquad c_2(E_{q,k})=2v .
$$
以下是指定连续探针模型中的书面证明。Pfaffian 余子式复算独立核对整数和符号，实际核的认定使用固定来源的解析谱隙。[上游七权谱隙与证明](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

## 基底、荷与规范等价

取 $X=(\mathbb R/\mathbb Z)^4$、$e_i=dx_i$，定向为 $\int_X e_{1234}=1$。对偶环面 $Y=\operatorname{Hom}(\mathbb Z^4,U(1))$ 以 $\theta_i$ 为周期为一的坐标，$h_i=d\theta_i$，下标按顺序表示外积。味线 $B$ 与规范线 $A$ 的陈类分别为 $z=e_{12}+3e_{34}$ 与 $\lambda=e_{13}$。固定自旋结构和正手征约定。第 $(q,k)$ 权在 $X\times Y$ 上用线 $B^q A^k\otimes P^q$，其中 $P$ 是在 $X\times\{0\}$、$\{0\}\times Y$ 上归一化的 Poincaré 线。固定的额外平直线不改变特征类。讨论实际对偶配对时则要求相应平直联络也匹配。[七权、颜色重数和中性 Higgs 约定](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

在 $\theta$ 的覆盖坐标上取 $\nabla_P=d-2\pi i\sum_i\theta_i e_i$。当 $\theta$ 增加 $m\in\mathbb Z^4$，截面乘 $e^{2\pi i m\cdot x}$ 将原联络带到新联络。沿格向量 $n$ 的和乐是 $e^{2\pi i\theta\cdot n}$，荷 $q$ 读到 $q\theta$。用 $c_1=iF/(2\pi)$，得
$$
p=c_1(P)=\sum_i h_i e_i=-\sum_i e_i h_i .
$$
故负荷在**同一基点** $\theta$ 处使用正荷平直线的对偶。取对偶 $P^\vee$ 作全族约定相当于反转全部 $\theta_i$。此处存留的基底次数都是偶数，特征类在这一反转下相同。若把单位荷 Poincaré 线另张量一条基底线、其类为 $m_0$，则 $E_{q,k}$ 同时张量该线的 $q$ 次幂，$c_1$ 变为 $c_1+3q m_0$。本文的整数代表使用归一化的 $P$。

## 实际核及连续涡旋族

先固定满足上游假设的背景味联络，随后对七权同时加入 $P^q$ 的平直探针扭曲。若 $0<C=e^2\tau-24\pi\le 1/10240$，上游对每个 $\theta$ 给出反手征算子的统一下界 $\|D^-\psi\|>(217/80)\|\psi\|$（$\psi\ne0$）。因而 $\ker D^-=0$。固定 $\theta$ 的 $D^+$ 指标是 $\int_X(qz+k\lambda)^2/2=3$，实际正手征核秩为三。椭圆 Fredholm 族在 Sobolev 空间上光滑、余核为零，故正手征核组成光滑复向量丛。

也可在每个 $\theta$ 处求解规范与标量的涡旋方程，并在归一化的单位荷族线上取得光滑联络。写 $X=E_1\times E_2$ 为两个平方椭圆曲线的乘积，取 $B=B_1\boxtimes B_2$ 且 $\deg(B_1,B_2)=(1,3)$。记 $T_t(x)=x+t$。相对于原参考联络，$T_t^*B$ 的平直移位参数为
$$
\Phi(t)=(-t_2,t_1,-3t_4,3t_3)\bmod\mathbb Z^4.
$$
单个 $(x,y)$ 因子可用 $d-2\pi i d_0 x\,dy$ 表示次数为 $d_0$ 的联络，$x$ 加一时截面乘 $e^{2\pi i d_0 y}$。平移 $(a,b)$ 后，联络项使 $y$ 周期的和乐乘 $e^{2\pi i d_0 a}$，过渡函数使 $x$ 周期的和乐乘 $e^{-2\pi i d_0 b}$。因此 $\Phi$ 是满射，核为 $K=\{0\}\times E_2[3]$。

在 $E_1$ 上取 $B_1^3$ 的三个截面，使它们的零点集合两两不交。次数三的线丛没有基点，逐次避开过往零点只需避开有限个真线性子空间。在 $E_2$ 上，选三条次数一的线，使它们沿 $[3]$ 拉回后同构于 $B_2^3$。这样的线有九条，因为在 $\operatorname{Pic}^0(E_2)$ 上拉回为乘三。三条不同次数一线的非零截面各在不同点消失，每条的截面空间均为一维。拉回截面的零集两两不交，范数在 $K$ 下不变。这里可使用常曲率度量，因为两个同构的常曲率线度量相差正常数。把两因子的截面按标号相乘得到三份 $B^3$ 截面。每点至多有两份乘积为零，且总密度 $h$ 在 $K$ 下不变。涡旋标量方程的唯一性使解 $u$ 也在 $K$ 下不变。局部取 $\Phi(t)=\theta$，则 $u_\theta(x)=u(x+t)$ 与提升的选择无关。于是 $A_{B,\theta}=A_{B,\mathrm{ref},\theta}-d_x^c u_\theta/3$ 是全局光滑族，配上局部平移后的三元组解原方程。七个实际核仍受同一谱隙约束，族指标使用同一条拓扑线。[涡旋方程与唯一性](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md)

这个定义域上的全局标记标量有额外限制。若三份荷三标量是 $X\times Y$ 上 $(B^3\otimes P^3)^{\oplus3}$ 的一个处处非零截面，其最高陈类必须消失。沿 $X$ 的推前为
$$
\int_X \bigl(3z+3p\bigr)^3=-162\alpha .
$$
改用带 $m_0$ 的基底归一化后，推前为 $-162\alpha+486m_0$，因为唯一新增的纤维度四项来自 $3(3z)^2(3m_0)$。$\alpha$ 在 $h_{34}$ 坐标的系数是一，故该类始终非零。上面的光滑联络构造允许局部标量带各自过渡，因此能与这一阻碍同时成立。

## 族指标的符号

切丛平凡使 $\widehat A(TX)=1$。自旋 Dirac 族指标定理给出 $\operatorname{ch}(E_{q,k})=\int_X \exp(c+qp)$，其中 $c=qz+k\lambda$。族指标等于实际核类，因为反手征核为空。这里使用自旋族，因此横交项 $e_{13}$ 在原乘积复结构下无需为 $(1,1)$ 型。[Atiyah 与 Singer，The Index of Elliptic Operators IV](https://doi.org/10.2307/1970756)

纤维次数四、基底次数零的项是 $c^2/2$，积分为三。由于
$$
p^2/2=-\sum_{i<j} e_{ij}h_{ij},\qquad e_{13}e_{24}=-e_{1234},
$$
基底次数二的项 $\int_X c(qp)^2/2$ 为 $-3q h_{12}-q h_{34}+k h_{24}$，这里 $q^2=1$。基底次数四来自 $(qp)^4/24$，把四个纤维形式移至左侧需要六次交换，故结果为 $v$。用 $\operatorname{ch}_2=(c_1^2-2c_2)/2$ 和 $c_1^2=6v$ 得 $c_2=2v$。作为符号校对，$L_\nu$ 权按两个椭圆因子相乘，陈特征为 $(1-h_{12})(3-h_{34})$。

| 权 | $q$ | $k$ | $c_1$ |
| --- | ---: | ---: | --- |
| $Q_u$ | $1$ | $2$ | $-\alpha+2\beta$ |
| $Q_d$ | $1$ | $-1$ | $-\alpha-\beta$ |
| $L_\nu$ | $1$ | $0$ | $-\alpha$ |
| $L_e$ | $1$ | $-3$ | $-\alpha-3\beta$ |
| $u^c$ | $-1$ | $-2$ | $\alpha-2\beta$ |
| $d^c$ | $-1$ | $1$ | $\alpha+\beta$ |
| $e^c$ | $-1$ | $3$ | $\alpha+3\beta$ |

## 味基底和射影下降

每个行列式线的原始第一陈类阻碍全局复基底和 $SU(3)$ 约化。射影丛平凡会使原向量丛等于某条线张量平凡三维丛，进而使 $c_1$ 可除以三。这里 $h_{34}$ 坐标为 $\pm1$。对电荷三的平直和乐环面，商映射为 $Y\to Y$ 的 $\theta\mapsto3\theta$。射影酉丛沿 $SU(3)\to PU(3)$ 提升的阻碍是 $c_1\bmod 3$（符号取决于中心识别）。它来自把局部 $U(3)$ 过渡矩阵的行列式开三次方时在三重交集上的不一致。它随拉回自然变化，而乘三拉回在 $H^2(Y;\mathbb Z/3)$ 上为零。因此七个射影丛都无法经该映射下降。

两个处处独立截面会分出两个平凡线，迫使 $c_2=0$，所以不存在这样的截面对。一个处处非零截面可取。记 $L(\eta)$ 为第一陈类为 $\eta$ 的线，则该秩三丛的光滑类型为
$$
E_{q,k}\simeq L(-q h_{12}-q h_{34}+k h_{24})\oplus L(-2q h_{12})\oplus\mathbf1 .
$$
右侧的 $c_1,c_2$ 与族指标一致。四维 CW 复形上的复秩三丛由 $c_1,c_2$ 分类。$BU(3)$ 在截断至四阶时只含第二与第四同伦群，第一可能的 Postnikov 障碍位于五阶，且 $H^5(K(\mathbb Z,2);\mathbb Z)=0$。$c_2$ 在固定 $c_1$ 后以生成元区分第四阶的选择。这个光滑分裂给予抽象的线分解。Berry 联络、Wilson 和乐和由算子选出的分裂需另行计算。射影判别式 $6c_2-2c_1^2$ 在此为零。七份丛的直和秩为 21，计入三色后秩为 45，两者的 $c_1$ 均为 $-\alpha$。

## 双线性质量与弱流映射

设 $M:E_i\otimes E_j\to\mathbf1$ 为光滑的复双线性映射。其行列式线有 $c_1=(q_i+q_j)\alpha-(k_i+k_j)\beta$。非零时行列式必在某处消失。若行列式截面横截零截面，其有向零集代表该类的 Poincaré 对偶。全局可逆的抽象配对存在，当且仅当 $q_i+q_j=k_i+k_j=0$。充分性由 $E_i$ 与 $E_j^\vee$ 的 $c_1,c_2$ 一致给出。在线值 $H$ 的版本中，行列式类再加 $3c_1(H)$。

在七条权内，允许的无扭转满秩配对为 $(Q_u,u^c)$、$(Q_d,d^c)$、$(L_e,e^c)$。取 $R=A^2$ 并匹配固定联络和平直因子，固定同一个自旋结构，配以平行常值中性 Higgs。这时三对内部联络线在每个共同 $\theta$ 处严格互为对偶。四维 Spin 表示的两种 Weyl 旋量各有平行的四元数结构，取两种手征的相对约定使之与实 Clifford 乘法相容。结合内部线的反线性度量对偶，得到从一方正手征核到对偶线正手征核的反酉映射 $J$。取第一变量反线性的 Hermitian 内积，$(\psi,\chi)\mapsto\langle J\psi,\chi\rangle$ 是满秩复双线性配对。在正交归一标架下，乘常数 Yukawa 系数给三个相等的奇异值。对单独 $L_\nu$，标量值 Majorana 形式的行列式类是 $2\alpha$，任意全局光滑的此类形式至少在一个扭曲处降秩。若另施加精确 $\mathbb Z_3$ 规范剩余，并只允许模三中性的背景插入，荷二项本身被禁止。

无扭转复线性映射 $Q_d\to Q_u$ 与 $L_e\to L_\nu$ 的行列式类均为 $+3\beta$，各有降秩点。若源丛张量 $L(\beta)$，其 $c_1$ 增加 $3\beta$，且等式 $\operatorname{ch}_2=c_1^2/6$ 在秩三线扭转下保持成立。故 $E_{Q_u}\simeq E_{Q_d}\otimes L(\beta)$、$E_{L_\nu}\simeq E_{L_e}\otimes L(\beta)$。两个弱双重态内部的射影丛各自同构。由微观流诱导的物理映射还需给定算子及其变换律。整个 $Y$ 上的降秩结论也不定位任何算术选定的扭曲。先前重场模型的 $X$ 空间行列式线 $B^{12}$ 与这里投影质量映射在 $Y$ 上的行列式线有不同定义域。[重场的 $X$ 空间阻碍](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

## 四问与复算

| 原问题 | 此结果的范围 | 仍需同一微观作用给出的推导 |
| --- | --- | --- |
| 一　规范阈值和 Higgs | 连续探针族在给定参数区间成立。 | 格点到连续的匹配阈值、高阶跑动、Planck 单元项和 Higgs 标定。 |
| 二　手征与三代 | 给定通量、平方几何和谱隙时，七权各有三个实际同手征零模，并有全局族阻碍。 | 离散手征算子与测度、避开加倍的连续比较及动力学唯一选择三代通量。 |
| 三　味谱与质子 | 给出质量配对和弱流变换律的必要条件，以及三种等奇异值的实际配对例子。 | 由作用选定的投影质量算子、质量层级、CKM、PMNS、中微子机制及全阶质子选择定则或振幅。 |
| 四　引力 | 计算以光滑单位平方环面作固定背景。 | Regge 到 Lorentz 自旋二极限、$G_N$ 归一化及正的宇宙学常数尺度。 |

在算术模型选出的扭曲能嵌入此 $Y$ 时，统一谱隙逐点适用。把实际黎曼零点、十九点贝伦德球壳和 Omega 数学的离散数据从同一作用连接到此族仍需推导。因此按原书的无后验拟合判据，整体仍为 $0/4$。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

在下载包的解压目录中用 Python 3 标准库复算。程序按固定提交核对五份上游输入的 SHA-256，再在八维有序基上用整数 Pfaffian 余子式计算指数、陈类和行列式。谱隙的有理常数另由第一条命令复算。

~~~sh
python3 -B ch39-vortex-seven-chiral-kernels.py > /tmp/ch39-seven-kernels.json
cmp /tmp/ch39-seven-kernels.json ch39-vortex-seven-chiral-kernels.json
python3 -B ch39-vortex-families-index.py > /tmp/ch39-families-index.json
cmp /tmp/ch39-families-index.json ch39-vortex-families-index.json
~~~

[整数复算程序](ch39-vortex-families-index.py) · [机器结果](ch39-vortex-families-index.json)
