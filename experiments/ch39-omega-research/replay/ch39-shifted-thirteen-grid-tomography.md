# 十三格 Bloch 矩阵的移位重建

在固定周期轨道基中，每个坐标的跃迁程数至多 $7$ 时，任意 Hermitian Bloch 矩阵的精确重建恰需 **16 张完整 $13^4$ 网格**，其中可有一张原点网格。16 张网格沿同一扭转方向排列，采样算子的二范数条件数为 **1**。对固定四带族 $H_t$，一张第三轴非零扭转网格就足以恢复 $t$。若已有原点网格，前者需再取 15 张，后者需再取 1 张。四带模型和定向取自固定公开实验。[四带族及指数证书，094757d102fa9130d1137483e5f1458e29a17e38](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-thirteen-grid-sharp-range-index-alias.md)

## 余类与下界

令 $k\in(\mathbb R/2\pi\mathbb Z)^4$，写 $H(k)=\sum_{\nu\in[-7,7]^4\cap\mathbb Z^4} H_\nu e^{i\nu\cdot k}$，且 $H_{-\nu}=H_\nu^\dagger$。一张网格由边界扭角 $\alpha$ 指定，节点是 $k_m=(2\pi m+\alpha)/13$，其中 $m\in\{0,\ldots,12\}^4$。对每个代表元 $r\in\{-6,\ldots,6\}^4$ 用有限 Fourier 正交性得到

$$
Y_\alpha(r)=13^{-4}\sum_m H(k_m)e^{-ir\cdot k_m}
           =\sum_{q:\,r+13q\in[-7,7]^4} H_{r+13q}e^{iq\cdot\alpha}.
$$

逐坐标看，$r_i=6$ 时 $q_i\in\{0,-1\}$，$r_i=-6$ 时 $q_i\in\{0,1\}$，其余只允许 $q_i=0$。每个余类因此有 $1,2,4,8$ 或 $16$ 个候选频率。

任取 $s<16$ 张网格。令 $r=(6,6,6,6)$。每张网格在该余类提供一个复线性方程，矩阵 $(e^{iq\cdot\alpha_j})_{j,q}$ 有 16 列，故有非零核向量 $c$。令 $g(k)=\sum_q c_q e^{i(r+13q)\cdot k}$。每张给定网格上，$g(k_m)=e^{ir\cdot k_m}\sum_q c_q e^{iq\cdot\alpha_j}=0$。$-r$ 与 $r$ 是两个不同余类，因此 $f=g+\overline g$ 有两组互不重叠的 Fourier 支撑，实值且非零。$fI$ 是任意正矩阵维数下合法的 Hermitian 核元。即使网格可按已见采样自适应选择，也可沿全零数据的路径取这组扭角，再构造同样的核元。

## 同一方向上的 16 张正交网格

取 $v=(1,2,4,8)$，令 $\alpha_j=2\pi jv/16$，$j=0,\ldots,15$。第一坐标保证网格互异。对各余类，允许的 $q$ 可写作 $q_{\min}+b$，其中 $b_i$ 是二进制位，单值坐标固定为零。于是 $v\cdot q=v\cdot q_{\min}+\sum_i2^{i-1}b_i$，在同一余类内模 $16$ 两两不同。令 $\zeta=e^{2\pi i/16}$。该余类的混叠矩阵是 $(\zeta^{j v\cdot q})_{j,q}$，列 Gram 矩阵恰为 $16I$，因为

$$
\sum_{j=0}^{15}\zeta^{j v\cdot(q'-q)}
=16\,\mathbf 1_{\{q=q'\}}.
$$

每个系数可由 $H_{r+13q}=16^{-1}\sum_j\zeta^{-jv\cdot q}Y_{\alpha_j}(r)$ 逐矩阵元恢复。对 Fourier 系数和样本分别取矩阵 Frobenius 平方和。每张网格内的变换给出 $\sum_m\|H(k_m)\|_F^2=13^4\sum_r\|Y_{\alpha_j}(r)\|_F^2$。再沿 $j$ 求和，得到

$$
\sum_{j,m}\|H((2\pi m+\alpha_j)/13)\|_F^2
=16\cdot13^4\sum_\nu\|H_\nu\|_F^2.
$$

故未归一的采样算子所有奇异值都是 $4\cdot13^2=676$，在 Hermitian 实子空间上也成立。所有扭角沿 $v$ 同时加半步 $2\pi v/32$，也可选得 16 张均非原点的网格。该偏移只给各混叠列乘上单位模因子。单独旋转任一坐标轴时，其余坐标中的混叠仍保留。

## 固定四带族的代价

固定实验中，$H_t=h(k_1,k_2)\otimes I_2+I_2\otimes d_t(k_3,k_4)\cdot\sigma$，其中

$$
z=e^{ik_3},\qquad p_t(z)=z^3+t(z^6-z^{-7}),\qquad
d_t=(\operatorname{Im}p_t,\sin k_4,-1+\operatorname{Re}p_t+\cos k_4).
$$

在网格上 $z^{13}=e^{i\alpha_3}$。若 $\alpha_3\equiv0\bmod 2\pi$，所有样本与 $t$ 无关，即使改变其余三个扭角。若 $\alpha_3\not\equiv0\bmod 2\pi$，单点完整矩阵给出 $p_t$ 的实虚部，且 $p_t-z^3=t z^{-7}(e^{i\alpha_3}-1)$ 的斜率非零。矩阵差的算子范数恰为 $|t-t'|\,|e^{i\alpha_3}-1|$，在半扭转 $\alpha_3=\pi$ 达到最大斜率 $2$。例如取 $\alpha=(0,0,\pi,0)$ 以及 $m=(0,0,6,0)$，则 $k=(0,0,\pi,0)$ 且 $p_t=-1+2t$。按标准 Pauli 张量基，$H_{11}(k)=2t$，一次实对角读数即可恢复 $t$。

## 只识别连续指标

对于固定四带族的有隙成员，一张适当扭转网格也恰能识别最低谱线的连续 Dirac 指数。原点网格上 $t=0,1$ 的完整矩阵相同，指标分别为 $3,0$。固定证书给出两者的谱隙，并按定向 $dk_1\wedge dk_2\wedge dk_3\wedge dk_4$ 将指标化为 $\operatorname{wind}(p_t,0)-\operatorname{wind}(p_t,2)$。令 $P_c=z^7(p_t-c)$，这等于两个 $P_c$ 的开单位盘根数之差。当 $t=0$，$P_c=z^7(z^3-c)$ 给出 $(10,7)$。当 $t=1$，用整数 Cayley 变换及 Routh 表给出 $(7,7)$。对 $c=0,2$，$P_c(-1)\ne0$ 且 Routh 首列全非零，故无单位圆根。[谱隙与指标公式](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-thirteen-grid-sharp-range-index-alias.md#2-谱隙和度数的取向)

对范围七的一般四带模型，假定最低带在整个环面上是孤立谱线。只识别该线的连续 Dirac 指标，预先固定的网格数至少为 **4**，至多为 **11**。精确最小值仍待确定。全矩阵下界中的 $fI$ 保留全部谱投影和带隙。下面将采样核放入 Pauli 质量项，使其改变谱线。

任取至多三张网格，将它们投影到 $(k_3,k_4)$ 环面。在二维余类 $r=(6,6)$ 有四个候选频率；用与四维下界相同的线性方程和共轭配对，得到一个在所有给定样本上为零的非零实三角多项式 $f(k_3,k_4)$。取一点 $a=(a_3,a_4)$ 使 $f(a)>0$，必要时先反号。设 $x=k_3-a_3,\ y=k_4-a_4$，选 $\epsilon>0$ 使 $\epsilon\max|f|<2$，并取两个四带矩阵

$$
H_\pm=h(k_1,k_2)\otimes I_2+
I_2\otimes\bigl(\sin x,\sin y,-2+\cos x+\cos y\pm\epsilon f(k_3,k_4)\bigr)\cdot\sigma ,
$$

其中 $h$ 是固定证书中下带陈数为 $+1$ 的第一因子。后一个 Pauli 向量仅能在 $(x,y)\in\{0,\pi\}^2$ 处为零。后三个正弦共同零点的无扰质量为 $-2,-2,-4$，加扰后皆为负。在 $(0,0)$ 处两个质量分别为正、负。故两者均有隙，且样本完全相同。归一化 Pauli 向量的北极在 $+$ 模型中只有一个正向原像，在 $-$ 模型中没有原像。第二因子的下带陈数因此为 $1,0$，与第一因子作张量积后，Dirac 指标也是 $1,0$。

取扭角 $\alpha=\pi u$，其中 $u\in\{0,1\}^4$ 至多有两个 1，共 $1+4+6=11$ 张。对每对轴 $i,j$，令其余两坐标的动量固定为零。选取仅在 $i,j$ 上允许有 1 的四张网格，并在其余两轴取 $m=0$。在这张坐标二环面上，四张网格的切片恰交错组成一张均匀的 $26^2$ 网格。两轴频率都在 $[-7,7]$ 内，模 $26$ 互异，故可重建完整限制矩阵，继而确定最低谱线的陈周期 $n_{ij}$。六张坐标二环面代表 $H_2(T^4;\mathbb Z)$ 的一组基。对扭曲平坦自旋 Dirac 的谱线，指标 $\tfrac12\int c_1^2=n_{12}n_{34}-n_{13}n_{24}+n_{14}n_{23}$ 由这六个周期确定。该上界使用的是谱线的指标公式。

上述结果以共同基和动量标记下的完整矩阵为输入。只给能谱时，即使给出整个连续环面的能谱，也有固定证书中的坐标反射例，其最低带指标为 $+3,-3$。[等谱反例](https://github.com/the-omega-institute/trureturing-experiments/blob/094757d102fa9130d1137483e5f1458e29a17e38/experiments/ch39-omega-research/replay/ch39-thirteen-grid-sharp-range-index-alias.md#5-采样矩阵谱与-wilson-读数)

以上结果限定在给定的有限程 Bloch 采样问题。第 39 章四问仍开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 整数复算

从实验仓库根目录执行

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-shifted-thirteen-grid-tomography.py
~~~

脚本以 $\Phi_{13}(X)=1+X+\cdots+X^{12}$ 和 $\Phi_{16}(X)=X^8+1$ 的整数余式检查有限 Fourier 和及全部 28,561 个余类的列 Gram 矩阵。它还复算前 15 张网格上的核见证、四带族的半扭转读数、两个同读数成员的整数根数以及指标上下界中的离散输入。任意扭角的下界与谱线指标公式由正文论证。[独立复算脚本](ch39-shifted-thirteen-grid-tomography.py)
