# 三次磁平移探针与六维 QQQL

在三通量的纯味线常曲率参考上，若完整的三阶磁平移群作用在 \(Q,L\) 的三族上，且两者都带单位正味荷，则 \(QQQL\) 和厄米共轭各有 **零** 个不变量。七权分裂参考的共同底空间平移构成循环群 \(C_3\)。单独施加该三循环时，两个手征方向各容许 **27** 个有序族标号和 **19** 个独立的标准模型 \(QQQL\) 型算符。这里把每个手征方向按复维数计。厄米作用把两方向的系数配成共轭。

## 纯味线上的完整磁平移

在第二个二环面取 \((X,Y)=(x_3,x_4)\)。三次迹实验在第 \(N\) 扇区给出 \(D_N=e^{-\pi/(2N)}e^{-i\theta/N}Z_N\)，其中 \(Z_Ne_j=e^{2\pi i j/N}e_j\)。令 \(S_Ne_j=e_{j+1}\)，则 \(S_N^{-1} D_NS_N=e^{2\pi i/N}D_N\)。迹在共轭下不变，所以三次迹只有在 \(N\mid3\) 时可以非零。实际零点的相位用于比较通过此筛选的 \(N=1,3\)。[固定三次迹实验](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md)

取 \(N=3\)，设 \(\omega=e^{2\pi i/3}\)。除去高斯系数与共同平直相位，把 \(S,Z\) 取为三阶提升，满足 \(ZS=\omega SZ\)。这两个生成元给出 \(\omega^cS^aZ^b\) 的 \(27\) 个不同矩阵，其中 \(a,b,c\in\mathbb Z/3\)。位移确定 \(a\)，对角元素的相邻比确定 \(b\)，剩余标量确定 \(c\)。中心生成元 \(\omega I\) 在单位正味荷模上作用为 \(\omega\)，在共轭模上作用为 \(\omega^{-1}\)。因而在 \(Q^{\otimes3}\otimes L\) 上中心作用为 \(\omega^4=\omega\)，在共轭张量上为 \(\omega^{-4}=\omega^{-1}\)。色、弱、洛伦兹收缩及 Grassmann 商保持这一中心角色，所以这两个算符空间的平凡表示重数均为零。等价地，在同时移位的三元素轨道中，四个族标号的和遍历全部三个剩余类，只有一个位置可通过时钟相位检验。三次迹读取算符的共轭作用，四个轻场的算符读取场张量的中心作用。

## 七权常曲率分裂参考的共同平移

采用平直环面、周期自旋、\(R=A^2\) 的匹配联络，\(z=c_1(B)=e_{12}+3e_{34}\)，\(\lambda=c_1(A)=e_{13}\)。七权的曲率类为 \(qz+k\lambda\)，有序对为 \((1,2),(1,-1),(1,0),(1,-3),(-1,-2),(-1,1),(-1,3)\)。对任一常曲率线，平移 \(t\) 能保持联络的充要条件是 \(\iota_t(qz+k\lambda)\) 为整共向量。对沿整周期 \(n\) 的和乐，平移造成的相位改变量为 \(2\pi(qz+k\lambda)(t,n)\)。必要性由此得到，充分性由势差可用酉规范吸收得到。平直扭转对这份和乐差相消。[固定七权背景](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md) · [七权常曲率零模与谱隙](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

对于 \(t=(a,b,c,d)\)，内缩坐标为 \((-qb-kc,qa,ka-3qd,3qc)\)。中性轻子线 \(B\) 先强制 \(a,b\in\mathbb Z\) 及 \(3c,3d\in\mathbb Z\)。再由 \((q,k)=(1,-1)\) 强制 \(c\in\mathbb Z\)。模整格后，共同平移为 \(t_y=(0,0,0,1/3)\) 生成的 \(C_3\)。在匹配分裂参考上，同双重态的两条曲率权线互异，保持联络的提升须保持相应的曲率子空间。亦可从色联络 \(V=A^{-1}\otimes\mathbb C^3\) 看出障碍。若 \(c=1/3\)，其沿第一整周期的标量和乐改变一个非平凡三次单位根，规范共轭保留标量和乐。

每条权线单独仍允许 \(s_{q,k}=(0,-k/(3q),1/3,0)\)，且 \((qz+k\lambda)(s_{q,k},t_y)=q/3\)。两提升的交换子由该平行四边形的曲率和乐给出，因而与 \(t_y\) 的提升交换时产生原始三次根。每条权线的核是三维，故 \(s_{q,k}\) 轮换 \(t_y\) 的三个本征值。在覆盖空间把 \(B,A\) 的参考联络势分别取为 \(2\pi(x_1\,dx_2+3x_3\,dY)\) 和 \(2\pi x_1\,dx_3\)，并允许加常平直一形式。所有整周期过渡函数中，只有 \(x_3\) 周期的 \(B\) 过渡函数依赖 \(Y\)，其相位为 \(\pm 2\pi 3Y\)。因此 \(Y\) 平移 \(1/3\) 与所有过渡函数相容。在周期自旋下，纯拉回就给出全部七权共享且立方为恒等的提升。各条权线上 \(1,\omega,\omega^2\) 各出现一次。本文按共同角色给同一多重态的弱分量对齐族标号。对同一三循环的额外角色扭曲会平移允许的标号条件，保持下述重数。

## 色、弱和自旋收缩后的重数

在时钟本征基中选标签 \(i,j,k,l\in\mathbb Z/3\)。有序张量的不变分量满足 \(i+j+k+l=0\bmod3\)，所以恰有 \(3^3=27\) 个。共轭让所有权反号，零角色条件相同。

算符计数用三代 \(Q\sim(\mathbf 3,\mathbf 2,1/6)\) 和 \(L\sim(\mathbf 1,\mathbf 2,-1/2)\) 左手 Weyl 场组成标准模型规范单态。超荷之和为零。弱收缩采用抽象标准模型指标和前述按角色对齐的族空间，实际紧化的模式重叠需要另行匹配。三个色基本表示的唯一不变量是交替张量。交换两个 \(Q\) 槽时，色张量与 Grassmann 重排各给一个负号，故其余标签与收缩张量取 \(S_3\) 不变量。四个弱双重态的不变量空间 \(K\) 是二维。三种有向 \(\varepsilon\varepsilon\) 配对
\[
 (12)(34),\qquad (23)(14),\qquad (31)(24)
\]
之和为零，在三个 \(Q\) 槽上给出 \(S_3\) 特征标 \((2,0,-1)\)，按恒等、对换、三循环排列。四个左 Weyl 指标也给同一二维空间。因此 \(Q\) 族标号和两种收缩在做 \(S_3\) 平均后留下
\[
 \dim\bigl(V_Q^{\otimes3}\otimes K^{\otimes2}\bigr)^{S_3}
 =\frac{27\cdot 4+3\cdot9\cdot0+2\cdot3\cdot1}{6}=19 .
\]
再张量三维 \(V_L\) 得 \(57\)。\(V_L\) 是 \(C_3\) 的正则表示，两个非恒等元的迹都为零，故整个 \(57\) 维空间的三个角色各有 \(19\) 份。对厄米共轭取对偶，三份重数相同。计数保留标准模型弱指标的协变收缩。

一个直接见证是四个族标号全为零，取弱与 Lorentz 两套收缩均为 \((12)(34)\)。采用 \(\varepsilon_{012}=\varepsilon_{01}=1\)，按颜色 \(0,1,2\) 排列三个 \(Q\)，随后排 \(L\)。分量 \(Q_0^{0,0,0}Q_0^{1,1,1}Q_0^{2,0,0}L_0^{1,1}\) 的 Grassmann 系数为 \(+4\)。其中三重上标依次为颜色、弱、自旋，两重上标依次为弱、自旋。此处零标签指磁平移角色，质量本征标签还取决于 Yukawa 矩阵。[固定前驱的同族 Grassmann 收缩](https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-periodic-scalar-qqql-exchange.md)

## 第三问的证据范围

以上为常曲率参考和明确有限表示上的书面推导及精确复算。分裂参考对应已给出的高端弱相构型。非平行弱相的光子窗口只给必要能量条件。对于任一实际涡旋、弱 Higgs 或重态背景，采用时钟或完整磁平移作为量子选择律之前，需验证相应的共同提升、真空及全作用和测度。三次读数中的实际零点和十九点球壳阶数给出通量探针输入，生成该读数的微观顶角与规范反作用仍待推导。[弱相分界](https://github.com/the-omega-institute/trureturing-experiments/blob/d0dc80b1d64ae4c5e37af134d6b5d62f9cc92574/experiments/ch39-omega-research/replay/ch39-weak-phase-diagram.md) · [非平行相的光子窗口](https://github.com/the-omega-institute/trureturing-experiments/blob/fdbd16753e1e9105a4f1e15dc75e100dd030c725/experiments/ch39-omega-research/replay/ch39-photon-flux-window.md)

一种独立的禁戒机制是把共同 \(U(1)_X\) 的常数 \(\mu_3\) 变换实现为无反常的精确规范剩余，并让实际背景插入均中性。即使一个非恒定涡旋剖面破坏所有底空间平移，该条件下单次 \(QQQL\) 及其共轭仍分别带 \(+1,-1\bmod3\) 的荷。已有固定轻谱、标准模型单态配对并要求费米子自行消反常的重弱双重态构造有处处满秩障碍，其行列式线类为 \(12z\)。原第三问仍需从同一微观作用推出实际真空上的精确量子选择律并验证其反常条件，或逐通道匹配 \(c_6\)。选择律和寿命还需与同一作用推出的 Yukawa 及质量本征态相容。时钟筛选允许的张量给出匹配空间，无实际交换系数及寿命数值。结论约束第三问中的质子算符分支，属于连续零模参考，对第二问所需的格点重数截断无直接判定。[剩余规范荷与重质量障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

## 复算

在本目录运行下列命令。脚本使用 Python 标准库，直接枚举平移、四味标号与 Grassmann 单项式，并用精确有理消元计算每个时钟角色的秩。预期输出见 [ch39-prime-cubic-qqql-selection.json](ch39-prime-cubic-qqql-selection.json)。

~~~sh
python3 -B ch39-prime-cubic-qqql-selection.py
~~~
