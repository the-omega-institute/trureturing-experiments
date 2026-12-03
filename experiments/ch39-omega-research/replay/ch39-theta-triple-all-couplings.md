# 三份显式 theta 截面在整个涡旋区间维持七权手征谱隙

固定 $c_1(B)=e_{12}+3e_{34}$，在荷三线丛 $L=B^3$ 上取三个标量分量。存在同一组全纯截面，使其临界耦合涡旋在以下两种单位体积度规上各自覆盖整个凝聚区间。方形度规的条件为 $\kappa=e^2\tau/(2\pi)>12$，七种规范权每权每色各有三个正手征零模，反手征奇异值严格大于 $3/5$。在固定通量的作用能量选出的面积比 $1:3$ 上，条件为 $\kappa>6\sqrt3$，相同七权的反手征奇异值严格大于 $1$。全部给定自旋结构和探针平直扭曲都适用。这里明确选择截面组，证明其存在和谱隙；此前方形近阈值估计适用于任意无公共零点的截面组。[共同作用与极小形状](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md) · [七权与参考磁场](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

## 取磁平移的三维特征空间

取两个单位周期平方椭圆曲线，使用固定复坐标。次数 $d$ 的常曲率线丛在 Landau 规范 $2\pi d x\,dy$ 下有归一全纯截面
$$
\phi_j(x,y)=(2d)^{1/4}\sum_{n\equiv j\bmod d}
   e^{-\pi d(x-n/d)^2}e^{2\pi iny},
\qquad j=0,\dots,d-1 .
$$
它们满足 $x\mapsto x+1$ 时乘 $e^{2\pi i d y}$ 的粘接规则，逐项满足 $(D_x+iD_y)\phi_j=0$。按 $y$ 的 Fourier 模正交，沿 $x$ 展开高斯积分即可核对正交归一。取 $d=3,9$ 的张量积形成 27 维空间。两种所用度规的四维体积元相同，复结构与参考联络也相同。[相同规范中的 theta 与涡旋 Fourier 读数](https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md)

将标量乘法 $e^{-2\pi i(k_xx+k_yy)}$ 压缩到一个因子的上述截面空间。矩阵等于 $e^{-\pi(k_x^2+k_y^2)/(2d)}W_d(k_x,k_y)$，其中
$$
W_d(k_x,k_y)e_j=e^{-2\pi i k_x(j-k_y/2)/d}\,e_{j-k_y\bmod d}.
$$
的确，对 $y$ 积分后两个高斯中心相隔 $k_y/d$，其中点位于 $(n-k_y/2)/d$；实轴高斯的 Fourier 积分给出所写衰减与相位。张量积记作 $W(k)$。这些酉矩阵相乘等于对应整数向量之和的矩阵乘一个标量相位。其迹只在四个剩余坐标均为零时可以非零，移位给出前一个限制，对角根单位之和给出另一个限制，两个因子分别成立。

在剩余群 $(\mathbb Z/3)^2\times(\mathbb Z/9)^2$ 选 $g=(1,1,1,2)$。它的阶为九。$W(g)^9$ 是标量，前八次幂的迹都为零。把 $W(g)$ 乘常相位归一成九阶矩阵，按九个字符作离散 Fourier 反演，每个特征空间维数都是三。取任一特征空间的正交投影 $P$，以其正交基作为三个参考全纯截面 $s_j^0$。记 $h=\sum_j|s_j^0|^2$，故 $\bar h=\int h=3$。相应 Fourier 系数为 $\widehat h(k)=a_k\operatorname{tr}(PW(k))$，其中
$$
a_k=\exp[-\tfrac{\pi}{2}((k_1^2+k_2^2)/3+(k_3^2+k_4^2)/9)].
$$
投影是 $W(g)$ 的至多八次多项式。由迹规则，只有 $k\bmod(3,3,9,9)$ 落在 $\langle g\rangle$ 内才有贡献。每个系数的绝对值至多为 $3a_k$。这给出全空间的计算域，无须假定未计算的模消失。

## 不出现公共零点及对数梯度界

以下的和遍历上述允许的非零 $k$。令 $S=\sum a_k$，$b_k$ 是 $k$ 的物理正交协向量坐标，$W=\sum a_k b_k b_k^{\mathsf T}$。方形取 $b_k=k$，面积为 $1/\sqrt3,\sqrt3$ 时用对角矩阵 $\operatorname{diag}(3^{1/4},3^{1/4},3^{-1/4},3^{-1/4})$ 作用到 $k$。有理区间复算给出
$$
S<33/50,\quad \|W\|_{\mathrm{op}}<41/10\ \text{（方形）},\quad
\|W\|_{\mathrm{op}}<27/10\ \text{（极小形状）}.
$$
于是 $h/\bar h\ge1-S>0$，三个截面没有公共零点。对于常单位向量 $w$ 和正数 $K$，$(1\pm\partial_w/K)h/\bar h$ 的常数项都是一。其余 Fourier 系数的绝对值之和由 Cauchy–Schwarz 界为
$$
\sum a_k\sqrt{1+(2\pi w\cdot b_k/K)^2}
 \le\sqrt{S^2+S(2\pi/K)^2\|W\|_{\mathrm{op}}}.
$$
方形取 $K=14$，极小形状取 $K=12$，两个右端均严格小于一。因此 $|\partial_w h|<Kh$，也即 $\|d\log h\|_\infty<K$。这个估计让同一个 Fourier 模对函数和导数的贡献一起进入计算。

复算枚举 $|k_i|\le18$ 的 23,456 个允许非零格点。令 $n=3(k_1^2+k_2^2)+k_3^2+k_4^2$，用有理 Taylor 端点及逐次向外取整计算 $e^{-\pi n/18}$；带符号的矩阵元素分别取上下界，最后以绝对行和控制算子范数。盒子外 $r=|k|^2\ge361$，有 $a_k\le e^{-r/6}$，且 $(1+r)e^{-r/6}\le24e^{-361/12}e^{-r/24}$。利用 $\sum_{j\in\mathbb Z} e^{-|j|/24}\le49$，被略去的标量和及每个矩阵元素的绝对余项均小于 $24\cdot49^4/10^{12}$。度规缩放在补入余项后进行。[有理区间程序](ch39-theta-triple-all-couplings.py) · [结果](ch39-theta-triple-all-couplings.json)

## 从给定三个截面到任意凝聚强度

对于所考察的常平坦度规，记 $\alpha=\Lambda F_0$，$C=e^2\tau-\alpha$。上游涡旋构造在每个 $C>0$ 给出光滑函数 $u$，满足
$$
-\Delta u+e^2he^{2u}=C,\qquad s=e^u s^0,\quad a=a_0-d^c u .
$$
给定常单位方向 $w$，写 $f=e^2he^{2u}>0$。对方程求导即得
$$
(-\Delta+2f)\partial_wu=-f\,\partial_w\log h .
$$
在 $\partial_wu$ 的最大和最小值处应用最大值原理，得到 $\|du\|_\infty\le\tfrac12\|d\log h\|_\infty$。右端与 $C$ 无关。任一参考平直扭曲可从常曲率参考联络的平移取得，因为各因子上由非零次数定义的环面乘法满射；同时平移三个截面，所有密度界相同。在同一平直参考下，七条权线看到的涡旋联络位移的范数至多为 $\|du\|_\infty/3<K/6$。

各权的参考曲率除以 $2\pi$ 为 $q(e_{12}+3e_{34})+m e_{13}$，$q=\pm1$、$|m|\le3$。在两种度规上 Pfaffian 都为三。参考反手征 Dirac 算子的平方下界为较小正磁场块的两倍。在方形下对所有权至少为 $2\pi(5-\sqrt{13})$。在极小形状的正交标架中，$e_{12}$ 和 $3e_{34}$ 的块系数都成为 $\sqrt3$，$e_{13}$ 的系数不变，因此在极小形状下该平方界为 $2\pi(\sqrt{12+m^2}-|m|)\ge2\pi(\sqrt{21}-3)$。由三角不等式，实际反手征奇异值至少为参考下界的平方根减 $K/6$。有理平方比较分别给出严格下界 $3/5$ 和 $1$。单位方形与极小形状的 $\alpha/(2\pi)$ 分别为 $12$ 与 $6\sqrt3$。每权拓扑指标为 $3$，故在各自整个开凝聚区间内正反手征核重数都为 $(3,0)$。

整个证明只需同一组三份标量，并允许它们的模长和磁场密度随位置变化。截面子空间、味通量、辅助常曲率联络、复结构及临界耦合属于模型输入。作用在固定通量下确定了极小形状，仍容许不同的等能凝聚。由作用选择这组截面及通量、得到量子手征测度和物理味谱，均属尚待解决的动力学问题。
