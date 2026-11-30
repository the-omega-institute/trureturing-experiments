# 保留一条坐标平移时，净指数三需要多小的 Wilson 核隙？

在原 $13^4$ 周期格上，保留五步 Wilson 跃迁、每点一个完整弱双重态和实 Wilson 质量。允许五条酉输运链依赖站点。设系数沿 $r\ge1$ 条不同坐标轴各自平移一个格点后保持相同，其余方向可任意变化。令 $g$ 为整个周期格的厄米 Wilson 核 $H$ 到零的最小谱距，$g>0$ 时取无质量重叠指数 $I=-\operatorname{Tr}\operatorname{sgn}H/2$。则
$$
g>2\sin(\pi/13) \quad\Longrightarrow\quad 13^r\mid I .
$$
特别地，只要保留一条这样的平移，想用 $I=\pm3$ 给出净手征三代，某个实际格动量的核隙就必须小于等于 $2\sin(\pi/13)<0.479$，并且有一个连续边界扭角使核奇异。这里的扭角仅用于检验同一组有限链的谱对边界相位的响应。全部均匀时，原弱双重态另有逐动量的 Clifford 对称性，任一可逆核都给零指数。[原五步矩阵](ch39-weyl-full-clock-endpoint.py) · [均匀背景的强配对](ch39-symmetry-native-generation-chiral-pairing.md)

## 两个相邻格动量之间

沿保留平移的轴作有限傅里叶变换。$13^r$ 个动量扇区各有相同的偶数维数 $8\cdot13^{4-r}$，在每个扇区取 $i(p)=-\operatorname{Tr}\operatorname{sgn}H(p)/2\in\mathbb Z$，原格的 $I$ 为这些整数之和。四条坐标步为 $e_1,\ldots,e_4$，第五步为 $-(e_1+\cdots+e_4)$。每一条步的内部算子 $Z$ 是在其余坐标作平移并逐点作用的酉输运。沿保留轴 $\ell$ 改变 Bloch 相位 $\delta$ 时，只有第 $\ell$ 步和第五步的 $Z$ 分别乘上 $e^{i\delta}$ 和 $e^{-i\delta}$。这给出相邻两个实际格动量之间连续的有限矩阵族。

记 $\Gamma_5=\gamma_5$、$\Gamma(v)=i\gamma_5\gamma(v)$。它们反对易，且 $\Gamma(v)^2=\lVert v\rVert^2 I$。正四维单纯形的每个步向均有 $\lVert v\rVert^2=4/5$。把单步输运 $Z$ 对角化后，对应本征相位 $t$ 的厄米跃迁块为 $-\Gamma_5\cos t+\Gamma(v)\sin t$。相位从 $t$ 到 $t+\delta$ 时，差的范数平方是
$$
4\sin^2(\delta/2)
\left[\sin^2(t+\delta/2)+\tfrac45\cos^2(t+\delta/2)\right]
\le 4\sin^2(\delta/2).
$$
逐步取界即可，不需要不同链的输运可同时对角化。合计两条变化的链，使 $H$ 的算子范数改变量至多 $4|\sin(\delta/2)|$。

若某两个相邻扇区的 $i(p)$ 不同，按非降次序排列的本征值中必有某个序号，在一端至多 $-g$ 而另一端至少 $g$（或顺序相反）。厄米矩阵的逐序本征值扰动界给出 $2g\le\lVert H(p')-H(p)\rVert\le4\sin(\pi/13)$，因为边长为 $2\pi/13$。若 $g>2\sin(\pi/13)$，每条边两端的指数便相等。离散动量网格连通，把所有扇区相等的指数求和即得 $13^r\mid I$。若不整除，必有一条边两端的指数不同，连续插值中至少一个本征值经过零。

## 略微破坏平移时

若实际核 $H$ 距一个具有上述 $r$ 向平移的同格五链核 $H_0$ 的算子范数至多为 $\varepsilon$，则 $g(H)>2\sin(\pi/13)+\varepsilon$ 仍推出 $13^r\mid I(H)$。沿直线连接两核不闭隙，故二者指数相同，而 $g(H_0)\ge g(H)-\varepsilon$。对于同一质量与相同五步的两个链配置，记 $\delta_j$ 为第 $j$ 步各站酉矩阵差的最大算子范数。可以取 $\varepsilon=\sum_j\delta_j$。事实上，令 $A=\gamma_5(\gamma(v_j)-I)/2$，对应单步的实线性映射为 $T(X)=A\otimes X+A^\dagger\otimes X^\dagger$。对任意酉矩阵 $X$，逐本征相位的单步公式给出 $\lVert T(X)\rVert\le1$。每个方阵压缩算子 $Y=W|Y|$ 都是两个酉矩阵 $W(|Y|\pm i\sqrt{I-|Y|^2})$ 的平均，其中极分解的 $W$ 延拓为酉矩阵。由凸性及实数倍齐次性得 $\lVert T(X)\rVert\le\lVert X\rVert$。逐条应用于输运之差并求和即可。

仅知每个离散格动量都可逆，并不足以在一般 Bloch 族中推出指数整除。取二阶对角族 $\operatorname{diag}(-1,3/4-\cos p)$，在 $p=2\pi k/13$ 的十三点都可逆，恰在 $k=0,1,12$ 各贡献指数一。相邻扇区间的闭隙发生在 $\cos p=3/4$ 处。这个二阶例子检验离散可逆性与连续边界扭角的区别。原五链上是否有一个从主联络导出的非均匀配置能实现净三，并控制镜像、规范表示和连续统极限，仍待构造。[有限格常数与示例复算](ch39-partial-translation-index-gap.py)
