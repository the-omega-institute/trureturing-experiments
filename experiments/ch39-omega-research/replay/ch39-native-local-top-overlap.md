# 第 2,852,211,511 枚实际零点的十九站单位局域顶角上界

在由这枚正 ζ 零点确定的十九站磁拉普拉斯上，取荷 \(1,-4\) 的轻态 \(u,v\)，允许希格斯剖面 \(h\) 在全部十九站取任意复向量。三条腿都用计数内积归一为单位态。令 \(S=\max|\sum_i u_i v_i h_i|\)。两种截断的结果如下。

| 截断 | 左右秩 | 原 Schur 严格上界 | 乘积态严格上界 | 可实现的重叠下界 |
| --- | --- | ---: | ---: | ---: |
| 单步 \(\lambda<9\) | \(3,3\) | 0.524 | 0.494832 | 0.48774738 |
| 两步 \(\lvert\lambda(\lambda-c_*)\rvert<9\) | \(5,2\) | 0.771 | 0.670728 | 0.66751504 |

原五塔参考模型在 \(1\,\mathrm{TeV}\) 所需的无量纲顶汤川输入 \(y_*\) 落在 \(J=[0.862106278470,0.862106278474]\)。若将单位系数局域顶角的最大奇异值直接用作同方案、同能标的正则顶输入，两种截断都排除精确交汇。两步截断还缺少一个右轻态，无法给出左右各三代。任意更小的希格斯轻空间继承两个上界。[目标证书][target] · [区间复算输出][output]

## 具名算术与磁投影

正零点按解析重数计数。复算在外护栏 \(1001884150.15625,1001884150.1875\) 重验完整临界带零点计数 \(2852211510,2852211511\)，再在相邻输入记录中的两个内二进端点重验 Hardy \(Z\) 的负、正号。因此唯一计重零点在内护栏，且位于临界线上。整个内区间给出首钟 \(u_{\rm clk}=0.66082244122865152\ldots\) 和差钟 \(10^9d=+93.41523259547707\ldots\) 纳周。[具名算术的相邻输入][arithmetic] · [原具名交汇][crossing]

设 \(R=867\)、极点 \(p=(17,17,17)\)，站点为非负整数三元组 \(x\) 满足 \(x\cdot x=R\)。按 \((1,5,29)\) 的排列、\((13,13,23)\) 的排列、剩余站点的顺序列出，三组各自按字典序。对 \(i<j\)，记 \(x=x_i,y=x_j,D=2(R-x\cdot y)\)，保留 \(D\le804\) 的 135 条边。设 \(\theta_D=\arccos(1-D/(2R))\)。非辐边的单位复相位取
\[
 \frac{z_{xy}}{|z_{xy}|}\,s_D\,f_D,\qquad
 z_{xy}=R(R+p\cdot x+x\cdot y+y\cdot p)-\mathrm i\sqrt R\det(p,x,y).
\]
\(D=200\) 时 \(s_D=-1\)，其余取 \(1\)。\(D\in\{724,804\}\) 时 \(f_D=\exp(\mathrm i\gamma(\theta_D-\theta_{244}))\)，其余取 \(1\)。触及极点的辐边相位取 \(1\)。从极点连向 \((1,5,29)\) 及其两次循环排列的辐边权重为 \(1-\delta\)，其他边权重为 \(1\)，其中
\[
 \delta=\frac{(23/25)2^{-20}}{\gamma^2+1/4+30+2/15},
 \qquad c_*=15-\delta/3.
\]
对荷 \(q\)，每边在 \(L_q\) 两对角各加边权 \(w\)，上三角写 \(-w\phi^q\)，下三角写其共轭。用整个高度区间以 512 位球算术包围两荷的谱，验证各自 19 条谱线两两分离，每条谱线在两种门槛上均可严格分类。归一保留的特征向量，得正交列矩阵 \(U,V\) 及投影 \(P=UU^*,Q=VV^*\)。[投影复算程序][replay] · [已发表的两步筛选][filters] · [逐站顶角约定][vertex]

## 精确变分式与两种上界

固定 \(u,v\) 后，对 \(h\) 的极值恰为 \(\|u\circ v\|_2\)，由与逐站乘积的共轭同向的单位 \(h\) 达到。令 \(u=Ua,v=Vb\)，以 \(W_{i,(j,k)}=U_{ij}V_{ik}\) 记张量积到逐站乘积的矩阵。于是
\[
 S^2=\max_{\|a\|=\|b\|=1}(a\otimes b)^*W^*W(a\otimes b)
    =\max_{\|b\|=1}\lambda_{\max}\!\left(U^*\operatorname{diag}(|Vb|^2)U\right).
\]
最大值存在。由于 \(WW^*=P\circ Q\)，将乘积限制放宽到全部单位张量给出 \(S\le\|W\|_2\)。逐个验证 \(t^2I-P\circ Q\) 的 19 个顺序主子式为正，Sylvester 判据分别认证 \(S<0.524\) 和 \(S<0.771\)。

还可直接利用乘积约束。设 \(W^*W\) 的最大和次大本征值为 \(\lambda_1>\lambda_2\)，以 \(z\) 记其首单位特征向量，将 \(z\) 按左右指标排成矩阵 \(E\)。与任意单位乘积向量的内积平方至多 \(\|E\|_2^2\)，这是 \(E\) 最大奇异值的变分式。将乘积向量向首方向及其正交补分解，得
\[
 S^2\le\lambda_2+(\lambda_1-\lambda_2)\|E\|_2^2 .
\]
程序重新隔离 \(W^*W\) 的特征值，归一首向量，再对 \(\alpha I-E^*E\) 用同一主子式判据。单步 \(\alpha=0.470380\)，两步 \(\alpha=0.510061\)。整段球算术给出表中的两条收紧上界。表中可实现下界使用 \(Pe_i/\sqrt{P_{ii}}\)、\(Qe_i/\sqrt{Q_{ii}}\)，并按上式对 \(h\) 取极值。两侧区间包住真正的最大值，仍留有极值误差。

单步的显式检验可固定 \(i=(1,29,5)\) 处的 \(h=e_i\) 以及上面的右态。该左态给出 \(\sqrt{P_{ii}Q_{ii}}\in[0.33775343,0.33775344]\)。改用 \(j=(5,1,29)\) 并将 \(Pe_j-(P_{ij}/P_{ii})Pe_i\) 归一后，其第 \(i\) 站振幅为零。归一前的范数平方在 \([0.31829886,0.31829887]\)。固定的 \(h=e_i\) 所对应的对角乘法矩阵的算子范数与 Hilbert–Schmidt 范数均为 1。这个例子比较相同局域算子上的两个矩阵元，希格斯真空须由动力学另行选定。[精确证书数据][output]

## 正则归一与交汇条件

令裸顶角系数为 \(c\)，三个正标量动能系数为 \(Z_Q,Z_{u^c},Z_H\)。在直接树级匹配下，有效乘数的模为 \(C=|c|/\sqrt{Z_QZ_{u^c}Z_H}\)。固定单位剖面 \(h\) 时顶输入为
\[
 y_t(1\,\mathrm{TeV})=C\,\sigma_{\max}\!\big(U^{\mathsf T}\operatorname{diag}(h)V\big).
\]
若动能是一般正定矩阵，先以各自逆平方根将顶角作正则归一。这里采用全左手双线性写法，第一腿的逆平方根以转置乘入。场坐标分别正重标 \(a,b,s\) 后，动能系数分别除以 \(a^2,b^2,s^2\)，裸系数除以 \(abs\)，正则读数不变。共同站点测度乘以 \(r>0\) 时，单位剖面各乘 \(r^{-1/2}\)，三线性积分乘 \(r^{-1/2}\)。对应裸系数乘 \(\sqrt r\) 才保持同一物理匹配。单位四分之一转矩阵 \(R_0\) 满足 \(R_0^\dagger=-R_0,R_0^2=-I\)，而 \(e^{\ell hR_0}\) 对任意 \(\ell>0\) 都经过 \(R_0\) 并在原点有导数 \(\ell R_0\)。物理作用还须确定正则标量的响应斜率和适用的匹配与跑动。

| 截断 | 原上界给出的必要 \(C>\) | 收紧后的必要 \(C>\) | 允许自由选全壳 \(h\) 时，一个充分条件 |
| --- | ---: | ---: | ---: |
| 单步 | 1.64524098 | 1.74222014 | \(C\ge 1.76752619\) |
| 两步 | 1.11816637 | 1.28532919 | \(C\ge 1.29151587\) |

必要栏用 \(J\) 的下端除以严格上界，再向下舍入。充分栏用 \(J\) 的上端除以可实现的正重叠，并向上舍入。取范数达到最大值的 \(h_*\)。因为 \(h\mapsto U^{\mathsf T}\operatorname{diag}(h)V\) 的像维数至多为 \(rs\in\{9,10\}\)，可取与 \(h_*\) 正交的单位核向量 \(h_0\)。单位剖面 \(th_*+\sqrt{1-t^2}h_0\) 的最大奇异值为 \(tS\)（\(0\le t\le1\)）。因此自由选全壳 \(h\) 时，命中实际根的充要条件为 \(CS\ge y_*\)，命中闭带 \(J\) 的充要条件为 \(CS\ge\min J\)。若处方直接取全壳最大值，命中实际根要求 \(CS=y_*\)。若真空先由作用选定，需要用该剖面的奇异值检验，并从作用独立得到 \(C\)。[区间预算][output]

## 规范流与有限格的范围

目标 \(J\) 来自同一具名高度的原 Wilson 差角，固定参考径向偏移为零和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。用 \(1\,\mathrm{TeV}\) 规范中心 \(g=(0.467453,0.63811,1.0583)\)、原五座 Dirac 塔、自旋 \(0011\)、体质量 \(0,10^9\,\mathrm{GeV}\) 的两档共 168 个周期复标量分量、零标量 VEV、共同固有时热权、两圈规范流与一圈顶跑动。根是物理能窗 \([10^{13},10^{15}]\,\mathrm{GeV}\) 内 \(A_i=4\pi/g_i^2\) 同时相等所需的正初值。相邻目标数据来自已公开的连续流积分与唯一性证书，此处核对其固定字节与根包围。十九站谱与局域重叠独立重算。[原流与场表][flow] · [连续流唯一性][target-proof] · [相邻目标数据][target]

已发表的有限五步格模型在热权误差至多 \(10^{-10}\) 时，认证有某个 \(y_L\in(0.86198,0.86213)\) 和共同尺度实现交汇，允许随格距重选 \(y_L\)。若同一十九站单位顶角被直接用作这个有限格见证的顶输入，也够不到见证带。较窄的 \(J\) 用于连续参考根。有限格的相互作用、场归一化与匹配若另行改变，需使用相应的顶角和流重新检验。[有限同格证书][finite]

此前味谱的可辨识性检验保持味轴而改变独立顶输入。此处固定原站点顶角，给任意单位剖面的绝对上界。原零点、水平和乐、谱截断与单位化旋转均已给定时，共同作用仍须导出从正则标量到费米子顶角的绝对响应，以及到 \(1\,\mathrm{TeV}\) 输入的匹配关系。[此前可辨识性检验][prior]

## 独立复算

在公开压缩包的解压目录使用 Python 3.12 和 python-flint 0.9.0。程序只读取相邻的两份 JSON，按公开提交的 SHA-256 核对输入。输出中的首钟与纳周角用 \(10^{15}\) 作刻度分母，其余谱值、重叠和乘数的刻度分母为 \(10^8\)。运行时启用断言。

~~~sh
python3 -B ch39-native-local-top-overlap.py > recomputed.json
cmp ch39-native-local-top-overlap.json recomputed.json
~~~

[replay]: ch39-native-local-top-overlap.py
[output]: ch39-native-local-top-overlap.json
[arithmetic]: ch39-outer-actual-zero-exact-gauge.json
[target]: ch39-prime-two-top-uniqueness.json
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[target-proof]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[finite]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-outer-same-grid-gauge-budget.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-top-input-identifiability.md
[filters]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-flavor-shell-filters.py
[vertex]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-local-light-higgs-hierarchy.py
