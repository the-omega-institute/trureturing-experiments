# 七权磁环面的一圈平移条件与三次读数

取单位平方自旋四环面，味线 \(B\) 与规范线 \(A\) 的常曲率除以 \(2\pi\) 后为 \(z_N=e_{12}+Ne_{34}\) 和 \(\lambda=e_{13}\)，其中 \(e_{ij}=dx_i\wedge dx_j\)，\(N\) 为正整数。七条线 \(L_w=B^qA^k\) 的权依次为 \((1,2),(1,-1),(1,0),(1,-3),(-1,-2),(-1,1),(-1,3)\)。\(N=3\) 是已发布的涡旋见证。沿用其余平直项为零、味线第四周期输入 \(\Theta=\gamma_{11431}\log19\) 的约定。本文给出书面推导、有理复算，以及带给定中性剖面的有限行列式例。[七权、涡旋与谱隙][kernels] · [零点、素数、球壳差钟及探针][probe]

## 一次共同平移

令 \(\alpha,\beta\in(\mathbb R/\mathbb Z)^4\) 为 \(B,A\) 的附加平直和乐，单位为周。第 \(w\) 权读到 \(\chi_w=q\alpha+k\beta\)。对 \(t\in T^4\)，拉回联络沿单位格向量 \(e_j\) 的和乐相对原联络增加 \(K_w(t,e_j)\) 周，\(K_w=qz_N+k\lambda\)。这由沿格回路扫过的平行四边形的曲率积分得到，整数陈类保证结果与 \(t\) 的实代表无关。平移对整个七权动能算符的充要条件为
\[
\chi_w=q(-t_2,t_1,-Nt_4,Nt_3)+k(-t_3,0,t_1,0)
\quad\bmod\mathbb Z^4 .
\]
权 \((1,0)\) 和 \((1,-1)\) 已分别确定味线方程和两者之差的规范线方程。消去 \(t\) 后，得到四个充要条件
\[
\beta_2=\beta_4=0,\qquad \beta_3=\alpha_2,\qquad \alpha_4+N\beta_1=0
\quad\bmod 1.
\]
充分性可取 \(t_1=\alpha_2,\ t_2=-\alpha_1,\ t_3=-\beta_1\)，再解 \(-Nt_4=\alpha_3\)。最后一个乘法在整圈上满射。若把七权的附加和乐独立指定，则直接用上面的逐权方程。

取 \(\beta=0,\ \alpha=(0,0,0,\Theta/(2\pi))\)。这时共同平移仅在 \(\Theta\in2\pi\mathbb Z\) 时存在。固定零点的证书给 \(\Theta/(2\pi)\in(5196.894682,5196.894683)\)。单个磁权可以取 \(t_w=(0,-(k/q)\Theta/(2\pi N),\Theta/(2\pi N),0)\)，相反权共用该平移。因此逐权动能谱都恒定，而各权的谱基底所需的平移一般不同。[固定零点区间][probe]

## Yukawa 张量与一圈判据

对厄米形式中的 \(Y_{ij}\colon L_j\to L_i\)，其系数在 \(B^{q_i-q_j}A^{k_i-k_j}\) 上，并须满足完整规范表示的张量收缩。全左手 Weyl 写法 \(\psi_i\psi_j\) 的系数荷为 \(-w_i-w_j\)。两种写法在把一条腿取对偶后相合。若采用一次共同平移比较两个完整背景，除动能条件外还须有 \(Y'_{ij}=U_iY_{ij}U_j^{-1}\)，其中 \(U_i\) 是同一 \(t\) 在各线的拉回及酉规范提升。此式也须对参与传播的其他背景势成立。满足条件时完整算符酉等价，采用同一协变正则化的实谱行列式相同。固定点态 Yukawa 背景时，独立的逐权平移只有在每个耦合分块内仍能同时搬动其顶角才给出这个结论。

非零平行系数要求系数线的曲率和总和乐都平凡。曲率可写成 \(\Delta q\,z_N+\Delta k\,\lambda\)，两个二形式线性独立，所以 \(\Delta q=\Delta k=0\)。更一般地，若系数带到 \(\operatorname{Hom}\) 线的额外独立平直角色，其总角色还须按顶角的张量积规则匹配。用已发布的平行中性 Higgs 与匹配对偶联络时，七权中只有三个带电配对，序号为 \(1\leftrightarrow5,\ 2\leftrightarrow6,\ 4\leftrightarrow7\)。中微子权缺少伴侣。对 \(\beta=0\) 的第四周期味扭曲，每对及单独的中微子可分别做上面的平移，平行系数在相配的拉回下保持常数。于是齐次模型的实一圈行列式与该扭曲无关。这个结论包括各块的全谱，前提是算符的其余系数也齐次并在相同分块内。对味平直项有感的局部纯曲率项不会出现。仅用内部度规、取向和这两个常二形式的纯曲率标量也没有总三次项，因为定向保持的等距变换 \((x_1,x_2,x_3,x_4)\mapsto(x_1,-x_2,-x_3,x_4)\) 同时反转两者。[匹配中性 Yukawa][neutral]

若假设另一剖面允许在不同磁权之间传播，可在可逆、受相同协变截断的算符上令 \(G_i\) 是未混合传播子。实对数行列式在三次插入处只含
\[
\frac{1}{3}\operatorname{Re}\sum_{i,j,l}
\operatorname{Tr}(G_iY_{ij}G_jY_{jl}G_lY_{li})
\]
及行列式约定的整体符号。沿闭路的乘积必须是完整表示的单态，且带传播子的实迹须非零。若所有顶角在一个二分分级之间跳跃，奇次插入全部消失。该结论不排除偶次插入产生第三和乐谐波。

一个具体的和乐字符为 \(W=\exp[2\pi i(\alpha_4+N\beta_1)]\)。固定常曲率时，沿正第四周期的 \((1,0)\) Wilson 回路给 \(\alpha_4+Nx_3\) 周。沿正第一周期，\((1,0)\) 与 \((1,-1)\) 的 Wilson 相位之差是 \(\beta_1-x_3\) 周。于是前者的第四周期和乐乘第一周期和乐之比的 \(N\) 次幂，恰为 \(W\)，与基点无关。若完整表示允许 \(Y_{(1,0),(1,-1)}\)，它必须提供 \(A\) 荷 \(+1\) 和味荷 \(0\)。在该顶角非零处，留在 \((1,0)\) 走第四周期一次和第一周期 \(N\) 次，再切换到 \((1,-1)\) 走反向第一周期 \(N\) 次并切回，得到 \(|Y|^2W\)。闭路重复三次并加上共轭，允许实读数 \(2|Y|^6\Re W^3\)。这是张量和路径允许的读数。传播权重、重复路径的系数及其它路径间的相消要从指定的一圈算符计算。

## 涡旋与固定中性剖面

原涡旋三分量都是 \(B^3\) 截面，规范线 \(A\) 保持常曲率。用这些分量、其共轭和共变导数形成的系数只有 \((3a,0)\) 荷。七权两腿的 Weyl 味荷和为 \(0,\pm2\)，故只可用 \(a=0\)，再要求两腿的 \(k\) 相消。原涡旋不能供应上面的 \(A\) 荷 \(+1\) 张量。中性的涡旋密度及其导数仍可进入平行配对的非平行质量系数，实际顶角须由作用给出。

若把涡旋解整体搬动，须把 \(B\) 的非恒定曲率、余精确修正与三份凝聚场一起拉回，也须把 \(A\) 与其和乐一起拉回。若只加一个平直项而固定这些剖面，则它们必须在候选平移下保持不变直至规范等价。以第二因子为例，置 \(N=3\) 并写 \(n=\sum_j|s_j|^2\)，\(\widehat n_9=\int e^{-2\pi i9x_3}n\,d^4x\)。平移给 \(\widehat n_9\) 乘 \(e^{2\pi i9t_3}\)，也给 \(\beta_1\) 减 \(t_3\)。由此
\[
\widehat n_9\,e^{2\pi i9\beta_1}
\]
是整个背景的规范与共同平移不变量。取标准零和乐参考，\(B^3\) 在第二因子次数为九。每个 Landau 残数中心为 \(\ell/9\)，故在高斯密度上平均 \(e^{-2\pi i9x_3}\) 得 \(e^{-9\pi/2}\)，与 \(\ell\) 无关。周期 \(x_4\) 积分使余数间交叉项为零，第一因子只提供范数。因此 \(C\downarrow0\) 时 \(\widehat n_9/(C/e^2)\to e^{-9\pi/2}\)，由涡旋方程的归一化密度极限得到。在只移动 \(B\) 和其涡旋、固定 \(A\) 的解族，取 \(t_3=\Theta/(6\pi)\)，这个不变量恰乘 \(e^{3i\Theta}\)。该密度读数在充分小的正 \(C\) 上非零。[规范与标量方程][vortex] · [Bradlow 极限与涡旋搬动][density]

原十九点贝伦德球壳差钟另外给了一个固定中性实剖面 \(h=\cos(2\pi x_3+p)\)，其中 \(p=\gamma_{11431}[\arccos(1-724/1734)-\arccos(1-244/1734)]\)。在常通量参考上，记 \(P_w\) 为正手征零模投影。先压缩 \(e^{2\pi ix_3}\)，得到高斯因子 \(f_w>0\) 乘单位磁平移。对任何正 \(N\)，\(K_w^{-1}e_3=e_4/(qN)\)，该平移的第 \(N\) 次幂为 \(e^{-i\Theta}I\)，共轭磁平移以本原 \(N\) 次单位根轮换本征值。零模重数为 \(N\)，故压缩实乘法的本征值为 \(f_w\cos(p-\Theta/N+2\pi r/N)\)，\(0\le r<N\)。将 \(\cos^3 u=(3\cos u+\cos3u)/4\) 求和，得到
\[
\frac1N\operatorname{tr}(P_whP_w)^3=
\frac{f_w^3}{4}\,{\bf1}_{N\mid3}\cos(3p-3\Theta/N)
+\frac{3f_w^3}{4}\,{\bf1}_{N=1}\cos(p-\Theta).
\]
第一个谐波项取自三个同号 Fourier 插入，第二项取自混合符号的插入。\(N=3\) 时相位 \(3p-\Theta\) 在共同平移下不变。该三次幂是剖面的插入阶数，\({\bf1}_{N\mid3}\) 是通量整除规则。对于给定零点和剖面，有理复算给 \(N=3\) 常通量上七权的归一化三次迹全部大于 \(0.0159684\)。[七权投影与谱区间][probe] · [单向 Fourier 乘子的跨通量规则][selector]

在同一方形近临界涡旋、同一固定 \(h\) 下，若 \(0<C=e^2\tau-24\pi\le1/50000\)，上游投影差估计给每个压缩算符的变化范数至多 \(96/3625\)。常通量时每权有一个正和两个负本征值，且由零迹知最大绝对值对应正本征值。范数界小于三者的最小绝对值。按正端和负端的极小极大原理逐个比较，立方再求和，七权的归一化三次迹都严格大于 \(0.0020098\)。例如 \((1,0)\) 权的下界由 \((0.54102232-\delta)^3-(0.47946329+\delta)^3-(0.06155906+\delta)^3\) 除以三得到，\(\delta=96/3625\)。[投影差估计和本征值区间][probe] · [有理复算](ch39-seven-weight-yukawa-translation.py) · [证书](ch39-seven-weight-yukawa-translation.json)

作为实行列式的有限例子，在任一已配对零模块上显式取质量 \(mI+sP_whP_w\) 且 \(m>0,\ |s|<m\)。\(-\log|\det(mI+sP_whP_w)|\) 的 \(s^3\) 系数是 \(-\operatorname{tr}(P_whP_w)^3/(3m^3)\)，在上述涡旋范围严格为负。这里 \(s\) 是平行质量背景上的中性剖面扰动，且行列式只含零模。这个例子保留实项并给出符号。全塔、手征测度、正则化和作用里剖面的生成都需要另行计算。

## 与原四问的关系

本结果给第二问的通量选择增加了一个可核对的必要条件和一个给定剖面见证。原作用仍需给出具有所需符号和大小的全塔相对能量，处理零通量、反向通量及反作用，并证明四维离散手征实现。对第三问，平行顶角保留三重简并，涡旋三重迹允许中性非平行剖面影响零模，但实际质量矩阵、混合、轻中微子和重子数选择仍须由同一作用推得。第一问的规范匹配、Higgs 定标以及第四问的连续引力与真空能均未由这些迹或和乐确定。[原四问][four]

复算用 Python 标准库。在复算包的目录中运行下列命令，输出应逐字节等于同名 JSON。程序固定并核对上游证书摘要，用格点复查整数平移和张量荷，用有理区间计算实际素数相位和涡旋三次迹的界。连续同余的充要性来自上面的消元推导。

~~~sh
python3 -B ch39-seven-weight-yukawa-translation.py
~~~

[kernels]: https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md
[probe]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md
[neutral]: https://github.com/the-omega-institute/trureturing-experiments/blob/506bb234ef97b38d7e58aefc3809ac65da8b72d5/experiments/ch39-omega-research/replay/ch39-matched-neutral-yukawa.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md
[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
