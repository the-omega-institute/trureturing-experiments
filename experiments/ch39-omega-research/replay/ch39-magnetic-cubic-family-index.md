# 实际零点上的磁性三次差与三份自由轻模

在接地十九点贝伦德球壳的完整六维 \(\omega\) 字符上，原 \(q=1\) 磁性拉普拉斯 \(H\) 与其镜像复共轭的幂之差有一个次数下界。一次和二次各至多选出一条和两条正谱方向。九枚实际黎曼零点的区间证书给出三次差恰有三个正特征值和三个负特征值。将正谱投影指定为自由 Wilson 核的正质量载体，四维自由 overlap 算子便有三份轻 Dirac 模。证据为有限模型内的书面证明和外向区间复算。[原壳与输运][graph] · [弧钟相位][arc] · [区间证书](ch39-magnetic-cubic-family-index.json)

## 原输运和反幺正比较

取 \(x,y,z\ge 0\) 且 \(x^2+y^2+z^2=867\) 的整数点。平方弦长 \(d\le804\) 时连边。删去极点 \(o=(17,17,17)\) 的行列，保留原图度数。用固定源的地址顺序，对 \(x<y\) 的边取
\[
 H_{xy}=-\nu_d\,\frac{u+i\sqrt3\,v}{\sqrt{u^2+3v^2}}\,
          z_{724}^{[d=724]}z_{804}^{[d=804]},\qquad
 H_{yx}=\overline{H_{xy}},
\]
其中 \(u=867(867+o\cdot x+x\cdot y+y\cdot o)\)，\(v=-17\det(o,x,y)\)，仅 \(d=200\) 时 \(\nu_d=-1\)，其余为 \(+1\)。两钟用弧长差 \(z_d=\exp(i h(\theta_d-\theta_{244}))\)，\(\theta_d=\arccos(1-d/1734)\)。\(h\) 是单枚零点的正虚部。这里使用单位幅边输运和全图度数。弧行列式源程序中为其他计算加入的站点势和边内动力学未进入 \(H\)。[原图与带向整数][graph] · [原钟的零偏移约定][arc]

令 \(R e_{(x,y,z)}=e_{(y,z,x)}\)，\(J e_{(x,y,z)}=e_{(y,x,z)}\)，\(K\) 为站点基下的复共轭，\(T=JK\)。旋转逐边保持有向钟指数和 Berry 因子。镜像保持钟指数并共轭 Berry 因子。实负号与图度数均保留。因此 \(THT^{-1}=H(\bar z_{724},\bar z_{804})\)，其中 Berry 取向保持原值。\(JRJ=R^{-1}\)，\(KRK=R\)，\(T^2=I\)。取 \(\omega=e^{2\pi i/3}\)。\(K\) 和 \(J\) 各自把 \(\omega\) 字符送到其共轭字符，合成 \(T\) 保持原字符。下文的 \(P_\omega=\tfrac13\sum_{k=0}^2\omega^{-k}R^k\) 是完整秩六投影。以往选定三个中性素数带的构造还另用了中性谱投影。[原镜像输运][mirror] · [早先的取向选择][triality] · [早先的家族容量][capacity]

记 \(V_\omega=\operatorname{im}P_\omega\)，\(A=H|_{V_\omega}\)，\(B=TAT^{-1}\)。因 \(H\) 与 \(R\) 对易，题设 \(D_n\) 在 \(V_\omega\) 上就是 \(A^n-B^n\)。其惯性下文均按正、负、零的顺序计在这六维上。\(TD_nT^{-1}=-D_n\)，且 \(D_n\) 厄米，故 \(T\) 把每个正实特征值的本征空间送到相反实特征值的本征空间。

## 次数下界和三次判据

十八个活站分成六条三点轨道。两种钟边各有六条，全部连接两条 \((1,5,29)\) 置换轨道与 \((13,13,23)\) 的轨道，每类在两个轨道对上各三条。该计数可由闭条件 \(d\le804\) 和上式的整数点枚举复算。每条活站轨道在 \(V_\omega\) 上贡献一条单位字符线。令 \(u\) 为共同轨道的单位字符向量，令 \(w=(A-B)u\)。\(A-B\) 只在该轨道行列上有条目，对角元为零。因此令 \(U=[u,w]\) 就有
\[
 E=A-B=U S U^\dagger,\qquad S=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
特别地 \(\operatorname{rank}E\le2\)。对 \(n\ge1\)，
\[
 A^n-B^n=\sum_{j=0}^{n-1} A^j E B^{n-1-j}.
\]
每一项的像落在 \(A^j\operatorname{im}E\)，所以 \(\operatorname{rank}D_n\le\min(6,2n)\)。任意实多项式 \(p\) 的差 \(p(A)-p(B)\) 也受同样的次数界，因为所有低次项的像都落在同一列空间内。配上 \(T\) 交换正负的性质，次数小于三时正谱方向少于三条。这项下界适用于指定的反幺正多项式差类。[整数边表与复算](ch39-magnetic-cubic-family-index.py)

设
\[
 C_n(A)=[U,AU,\ldots,A^{n-1}U],\qquad C_n(B)=[U,BU,\ldots,B^{n-1}U].
\]
因 \(B=A-E\) 且 \(\operatorname{im} E\subseteq\operatorname{im} U\)，逐次乘 \(B\) 给出 \(B^jU=A^jU\) 加低次块 \(A^iU\) 的线性组合。故 \(C_n(B)=C_n(A)F_n\)，其中 \(F_n\) 是对角块为 \(I_2\) 的上三角块矩阵。上述幂差恰分解为 \(C_n(A)M_n C_n(B)^\dagger\)，其中 \(M_n\) 在反对角块上是 \(S\)，其余为零。反转大小为二的列块有正排列号，故 \(n=3\) 时
\[
 \det D_3=-|\det C_3(A)|^2.
\]
若 \(C_3(A)\) 可逆，其前 \(2n\) 列和 \(C_n(B)\) 都有满列秩。于是 \(D_1,D_2,D_3\) 的秩分别为 \(2,4,6\)，惯性分别为 \((1,1,4),(2,2,2),(3,3,0)\)。加入低次实多项式项时，\(M_3\) 仍为反三角块矩阵，反对角块变为 \(c_3S\)，其中 \(c_3\) 是首项系数。每个 \(c_3\ne 0\) 的实三次差在同一证书下都给三个正方向。这里选定单项式 \(t^3\)，无需拟合系数来取得计数。

证书还给出 \([A,D_3]\ne0\)。否则 \(A\) 与 \(B^3\) 对易。厄米矩阵 \(B\) 是 \(B^3\) 的实谱立方根，所以 \(A\) 也与 \(B\) 及 \(E\) 对易。此时 \(A\) 保持 \(\operatorname{im}E=\operatorname{im}U\)，与 \(C_3(A)\) 可逆矛盾。因而在这些零点上，只对原 \(A\) 取标量谱函数无法产生这个 \(D_3\)。

## 零点和区间证书

复算用 FLINT 输出五个低编号见证的初始包围。四个高编号取固定公开源的二进有理端点。九组端点均重新计算临界线上 Hardy \(Z\) 的相反符号，以及临界带内按重数计的计数 \((n-1,n)\)。因此每个闭区间正好包含所报编号的一枚临界线零点。对整个高度区间，192 位 Arb/ACB 外向运算围住两钟、限制矩阵及 \(|\det C_3(A)|^2\)。直接计算的三次差行列式也与分解式相交。下列整数下界使用统一分母 \(10^{14}\)，所有双端点和计数见 JSON。[原高编号闭区间][high] · [原弧读数的低编号][arc] · [完整区间证书](ch39-magnetic-cubic-family-index.json)

| 正零点编号 | \(\lvert\det C_3(A)\rvert^2\) 的下界刻度 |
| ---: | ---: |
| 1 | 407422639 |
| 35 | 53861165661044 |
| 81150 | 52689069527430 |
| 116837 | 79148179816402 |
| 137352 | 53410640719373 |
| 8533062591 | 6359 |
| 9246927185 | 1230256050639 |
| 11261467729 | 1950993348471 |
| 17407131733 | 2067374636864 |

首枚的二进有理高度闭区间是 \([15914285720325187,15914285720325188]/2^{50}\)。原编号用于证书，三次差本身没有使用编号当作拟合参数。以上区间结论的范围是这九枚个别零点。

## 换相、反幺正参考和 Wilson 质量

任取逐站酉换相 \(G\)。把 \(H,R,T\) 同时变为 \(GHG^{-1},GRG^{-1},GTG^{-1}\)，则 \(P_\omega\)、\(D_n\) 及其正谱投影也被 \(G\) 共轭，秩与惯性保持。对角 \(G\) 时新反幺正算子是 \(GJ\bar G^{-1}K\)。在原坐标图上，极点辐边的输运全为 \(1\)，可用辐边作带根的参考框架。把 \((1,5,29)\) 与 \((13,13,23)\) 的全部置换站乘 \(i\)，其余站乘 \(1\)，得到一个与 \(R,J\) 对易的 \(G\)。如果只换 \(H\) 而固定 \(JK\)，首枚零点的新一次差行列式落在 \([-153373267,-153373266]/10^{14}\)，惯性成为 \((3,3,0)\)。次数下界因此对应原比较框架及其共同变换。将坐标镜像 \(J\) 换为 \(R^kJ\) 在原图上给出同一个 \(B\)，因为 \(H\) 与 \(R\) 对易。[换相证书](ch39-magnetic-cubic-family-index.json)

取 \(P_+\) 为该三次差的正谱投影，向其余接地字符扇区延拓为零。指定自由四维周期格、单位规范链、Wilson 系数 \(r=1\) 和内部质量 \(M=2P_+-I\)。对 \(M\) 的特征值 \(m=\pm1\)，令 \(x_\mu=1-\cos p_\mu\)，\(W=\sum_\mu x_\mu\)。对应 Wilson 核及平方为
\[
 A_m(p)=(W-m)I+i\sum_\mu\gamma_\mu\sin p_\mu,\qquad
 A_m^\dagger A_m=\Big[1+2\sum_{\mu<\nu}x_\mu x_\nu+2(1-m)W\Big]I.
\]
平方谱隙恰为一。Overlap 算子 \(I+A_m(A_m^\dagger A_m)^{-1/2}\) 只在 \(m=+1,p=0\) 有零模，因为零模要求全部正弦为零，且 \(W<m\)。其核在每种指定物质表示上有三份自由 Dirac 模，自由净手征指标为零。另施加 Ginsparg–Wilson 左手约束后，每份保留两复维自旋分量。\(T\) 互换三次差的正负空间，选择哪一空间接受正 Wilson 质量以及选哪一手征都需要物理规则。自由谱隙的公式限于单位链，四维 Weyl 测度也需另行构造。[原自由 Wilson–overlap 推导][overlap]

## 对原四问的范围

第二问获得从实际双钟磁输运到一个秩三自由载体的有限构造。共同作用仍须导出反幺正比较、三次多项式及 Wilson 质量规则，决定物质表示和手征，并证明非平凡规范背景下的 Weyl 测度、镜像排除以及唯一强制三代的拓扑指标或接收窗上同调。第一问的规范阈值和 Higgs 标度、第三问的 Yukawa 谱、混合和重子数选择、第四问的洛伦兹自旋二极限与引力尺度仍需要共同作用中的各自推导。[原四问研究图谱](../README.md#统一问题研究图谱)

## 复算

在 `replay/` 使用 Python 3 与 `python-flint==0.9.0`。程序通过 SHA-256 固定读取原高编号区间文件。若所在检出更新了该文件，可将固定源另存并把其路径传给程序。[固定输入][high] · [复算程序](ch39-magnetic-cubic-family-index.py) · [机器证书](ch39-magnetic-cubic-family-index.json)

~~~sh
python3 -B ch39-magnetic-cubic-family-index.py | diff -u ch39-magnetic-cubic-family-index.json -
~~~

[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[arc]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[high]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-actual-phase-609-stiffness.json
[mirror]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-reflection-flavor-source.md
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[capacity]: https://github.com/the-omega-institute/trureturing-experiments/blob/0a82789132b98c0e2db532af2fa6f29e7b31438c/experiments/ch39-omega-research/replay/ch39-grounded-family-selection.md
[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
