# 原十九站单步单位局域顶角的全双钟上界

在固定提交的十九站模型上，两只钟的相位可独立遍历整个环面。对任意 \(0\le\delta\le 3\times10^{-8}\) 的原三辐边亏额，令 \(P_1=\mathbf 1_{(-\infty,9)}(L_1)\) 为荷 \(1\) 的单步轻态投影。它处处秩为三，且
\[
\max_i\sqrt{(P_1)_{ii}}<0.747488 .
\]
取 \(u\in\operatorname{ran}P_1\)，让 \(v,h\) 在全十九站任意取值。三条腿按计数内积归一，局域顶角的系数为一。由 \(u=P_1u\) 和柯西不等式，
\[
\left|\sum_i u_i v_i h_i\right|
 \le \|u\|_\infty\,\|v\|_2\,\|h\|_2
 \le \max_i\|P_1e_i\|_2<0.747488.
\]
放开 \(v,h\) 后，第二个上界在每个背景都可达到。对使 \(\|P_1e_i\|_2\) 最大的站 \(i\)，取 \(v=h=e_i\) 及 \(u=P_1e_i/\|P_1e_i\|_2\)。原荷 \(-4\) 的轻态限制和进一步限制希格斯剖面只会缩小允许的态集。[固定顶角与归一化][vertex] · [区间证书][certificate]

具名的第 2,852,211,511 枚正零点，其参考全流在 \(1\,\mathrm{TeV}\) 所需的正则顶输入在 \([0.862106278470,0.862106278474]\)。如果把这里的单位系数单步顶角直接用作同方案和同能标的正则输入，任何原双钟背景都够不到该具名目标。全流的目标区间只用于这项比较。其他背景的规范交汇所需顶输入由各自的流决定。[具名全流根的区间与唯一性][target] · [原具名顶角证书][vertex]

## 固定算子与高度范围

令 \(R=867\)、极点 \(p=(17,17,17)\)。十九站为 \(x\cdot x=R\) 的非负整数三元组。按 \((1,5,29)\) 的排列、\((13,13,23)\) 的排列、其余站点依次列出，各组内用字典序。保留 \(D=2(R-x_i\cdot x_j)\le804\) 的 135 条无向边。对 \(i<j\)，置 \(x=x_i,y=x_j\)，非辐边相位为
\[
 \phi_{ij}=\frac{z_{xy}}{|z_{xy}|}s_D f_D,\qquad
 z_{xy}=R(R+p\cdot x+x\cdot y+y\cdot p)
    -\mathrm i\sqrt R\,\det(p,x,y).
\]
\(s_{200}=-1\)，其余 \(s_D=1\)。两钟的 \(f_{724},f_{804}\) 是任意两个单位复数，其余 \(f_D=1\)。辐边相位为 \(1\)。极点连向 \((1,5,29)\) 及其两个循环排列的三条边各权 \(1-\delta\)，其余边权为 \(1\)。每边向 \(L_1\) 的两处对角各加 \(w\)，上三角写 \(-w\phi_{ij}\)，下三角写其共轭。[固定模型的原始程序][pinned-code]

原模型对实际高度 \(\gamma>0\) 取
\[
 f_D=\exp\!\big(\mathrm i\gamma(\theta_D-\theta_{244})\big),\quad
 \theta_D=\arccos(1-D/(2R)),\qquad
 \delta(\gamma)=\frac{(23/25)2^{-20}}{\gamma^2+30+1/4+2/15}.
\]
将分母中的 \(\gamma^2\) 置零，仍得到 \(\delta<3\times10^{-8}\)。所以原规则读入任一实际正零点的高度时，其算子都在证书域内。这项覆盖对全部正高度无条件成立。

## 将格心证书延伸到整格

循环排列 \((x,y,z)\mapsto(y,z,x)\) 保持边、相位（含两钟的有向端点）及软辐边权。程序在整数连接数据上逐边核对此对称。极点固定，其余十八站为六个三循环，因此可以取三个正交酉字符块，维数为 \(7,6,6\)。较早的全相位研究用 Schur 消元认证轻带谱隙，并用固定参考线控制轻带相对角。这里对固定顶角的站点坐标另行认证，同时把亏额闭区间扩至 \(3\times10^{-8}\)。[此前的轻带谱隙][previous-gap] · [此前的参考线估计][previous-projector]

每个单位圆取 \(N=32\) 个等角格心。闭格内任一相位到相应格心的弦长至多 \(2\sin(\pi/(2N))\)。两组钟边各包含六个不同源点和三个不同目标点，每个目标恰有两个源点，且源和目标互不相交。记 \(B_D\) 为格心构造中承载钟相位的上三角矩阵。每行至多一个单位模元，每个非空列有两个，所以 \(B_D^*B_D\) 在目标站为 \(2I\)，其余为零。对任意 \(\Delta f_D\)，Hermitian 改变量 \(\Delta f_D B_D+\overline{\Delta f_D}B_D^*\) 的范数是 \(\sqrt2|\Delta f_D|\)，因为它在源、目标分解中只有两个互为伴随的非对角块。三条软辐边每条改变一个范数为 \(2\delta\) 的秩一项。对格心取 \(\delta=0\)，整格的全算子及字符块偏移均至多
\[
 e=4\sqrt2\sin\!\left(\frac{\pi}{2N}\right)+6(3\times10^{-8}).
\]

在一个格心的一个字符块中，设最低两条谱为 \(\lambda_1,\lambda_2\)，最低线投影为 \(P_0^{(k)}\)。复算认证每块在每格都有 \(\lambda_1+e<9<\lambda_2-e\)。按 Weyl 不等式，每格内的对应块恰一条轻线。设 \(w\) 是其单位本征态，\(\mu\) 是其本征值，\(A\) 是格心块，\(E\) 是扰动。将 \((A-\mu)w=-Ew\) 投到格心的最低线正交补，该处 \(A-\mu\) 的谱下界为 \(\lambda_2-\lambda_1-e>0\)。因此该块两条最低线的投影之差的算子范数满足
\[
\|P^{(k)}-P_0^{(k)}\|
 =\|(I-P_0^{(k)})w\|
 \le\frac{e}{\lambda_2-\lambda_1-e}.
\]
三个字符块正交，故全投影差的范数至多是三项中的最大值。格心投影 \(P_0\) 的第 \(i\) 个对角元为三个归一格心态在该站的模平方之和。对每个格心，将 \(\max_i\|P_0e_i\|_2\) 加上本格的投影差上界，即可控制整格内的 \(\max_i\|P_1e_i\|_2\)。

## 复算

全部 \(32^2=1024\) 个闭格均通过，环面的接缝也包含在格中。128 位 Arb 球算术包围格心的特征值、向量及所有误差项。程序核验每块的谱序与严格不等式，再将下表数值向外舍入至 \(10^{-6}\)。[复算程序][program] · [机器可读证书][certificate]

| 量 | 认证界 |
| --- | ---: |
| 格心到整格的算子偏移 | \(\le0.277569\) |
| 整格最高轻态到 9 的距离 | \(\ge0.430919\) |
| 整格最低重态到 9 的距离 | \(\ge0.884049\) |
| 格心的最大站点振幅 | \(\le0.601917\) |
| 整个环面的最大站点振幅 | \(<0.747488\) |

从公开复算压缩包解出同名程序与 JSON 后，使用 Python 3.12 和 python-flint 0.9.0。程序从整数站点直接生成模型。以 Arb 的 van der Hoeven–Mourrain 特征包围替换程序中的 Rump 算法，所得证书刻度相同。

~~~sh
python3 -B ch39-uniform-local-top-vertex.py > recomputed.json
cmp ch39-uniform-local-top-vertex.json recomputed.json
~~~

[certificate]: ch39-uniform-local-top-vertex.json
[program]: ch39-uniform-local-top-vertex.py
[vertex]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.md
[pinned-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.py
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[previous-gap]: ch39-all-zero-three-mode-gap.py
[previous-projector]: ch39-native-light-projector-pump.py
