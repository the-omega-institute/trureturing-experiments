# 两枚高位 CKM 锚的共同有向高度窗

第 9,246,927,185 枚零点用 \((29,443)\)，第 17,407,131,733 枚用 \((31,389)\)。两锚共用同一个连续均匀高度偏移窗时，锚前与锚后各有一组严格通过 1 TeV CKM 闭盒的有理窗。任意共同窗若同时通过，两锚的对角源强参数 \(x=\sqrt{K_{pp}/K_{qq}}\) 必须满足 \(x_2-x_1>0.00287\)。这个下界覆盖任意实数中心及完整相容集。 [实际锚与原角消元][anchors] · [整盒相干界][coherence] · [整盒源强界][strength]

## 共同窗与宽度

设 \(t\) 为相对各自实际锚高 \(\gamma_{n_i}\) 的有符号偏移。沿用 \(S_{jr}=r^{-j(1/2+i\gamma_{n_i})}\)，PDG 行的指数依次为 \((2,1,0)\)，并以常数项 \(S_{0p}=S_{0q}=1\) 固定相位。两列在偏移 \(t\) 上分别乘以 \(e^{-it\log p_i}\) 和 \(e^{-it\log q_i}\)。交叉项对第二列取共轭。因而共用 \([a,b]=[c-h,c+h]\) 的两个归一相干量为
\[
C_i=\mathbb E e^{iL_i t}=e^{iL_i c}\operatorname{sinc}(L_i h),
\qquad L_i=\log(q_i/p_i),\qquad \operatorname{sinc}(0)=1.
\]
两个相位由同一 \(c\) 决定。沿用完整四角盒及精确归一平方谱 \((0,1/2500,1)\)，从轻列首尾模平方消去 \(\theta_{12}\) 与正支 \(\delta\) 所得的整盒外包给出以下必要条件。所有十进端点均向外取整。

| 锚编号 | 全相容集的 \(\lvert C_i\rvert\) 外包 | 必要半宽 \(h\) |
| --- | --- | --- |
| 9,246,927,185 | \([0.74340865,0.75931483]\) | \((0.458369,0.474614)\) |
| 17,407,131,733 | \([0.76785173,0.78091734]\) | \((0.469538,0.484441)\) |

当 \(h\ge1\)，\(1/(L_i h)\le1/L_i\) 已小于所需模的下界。当 \(0\le h\le1\)，\(L_i h<\pi\)。\(\sin u/u\) 在首正瓣严格递减，因为 \(\sin u-u\cos u=\int_0^u v\sin v\,dv>0\) 对 \(0<u<\pi\) 成立。复算以原完整精度模外包和有向算术检查表中四个半宽端点。任何可行共同窗的总宽严格在 \((0.939076,0.949228)\) 内。

| 共同窗方向 | \(c\)（精确） | \(h\)（精确） | 高度偏移窗（精确） | \(x_1,x_2\)（约） | 四角离盒壁最小距离 |
| --- | ---: | ---: | --- | --- | ---: |
| 锚前 | \(-1083.8465\) | \(0.47165\) | \([-1084.31815,-1083.37485]\) | \(0.201124815278,\ 0.204393152539\) | \(>9.58\times10^{-6}\) 弧度 |
| 锚后 | \(66.1861\) | \(0.47140\) | \([65.71470,66.65750]\) | \(0.200861248229,\ 0.204385006534\) | \(>1.25\times10^{-5}\) 弧度 |

这两行分别从完整盒选出一组新的严格内点。程序在每行直接从两个同中心相位构造 Gram，回读精确质量差比的有向外包、四角和正 \(J\)。素因子分解保证 \(L_2/L_1\) 无理。固定第一相位后，中心可沿 \(c=(\phi_1+2\pi k)/L_1\) 取值。\(k\to+\infty\) 与 \(k\to-\infty\) 的第二相位各自在圆上稠密。这里的两个精确见证已把所需平移限制在 \(\lvert c\rvert\le1083.8465\)，无需用稠密性证明命中。

## 共用源强的全平移排除

令 \(G=S^\dagger S\)，\(A=G_{pp}\)、\(B=G_{qq}\)、\(g=G_{qp}\)、\(D=\det G\)，并归一化 \(K_{qq}=1\)。这时
\[
K=\begin{pmatrix}x^2&xC\\x\overline C&1\end{pmatrix}.
\]
\(SKS^\dagger\) 的两个正特征值的和为 \(Ax^2+2x\Re(gC)+B\)，积为 \(D x^2(1-|C|^2)\)。设其小大比为 \(\rho=1/2500\)。消去公共尺度即得
\[
Ax^2-Fx+B=0,\qquad
F=(1+\rho)\sqrt{D(1-|C|^2)/\rho}-2\Re(gC).
\]
在共同半宽的闭外包上取 128 个等长有理闭格，每格用 \(|C_i|=\operatorname{sinc}(L_i h)\) 包围模，以整盒的 \(\Re C_i,\Im C_i\) 矩形包围线性项。逐格验证 \(F>0\)、判别式为正且大根超过原整盒源强上界。两个小根的差有共同严格下界 \(0.00287\)。这给出与中心无关的排除，包括允许逐锚重选相容角的情形。

对任意共用的偏移概率律，有
\[
|C_1-C_2|\le \mathbb E|e^{iL_1t}-e^{iL_2t}|
\le |L_1-L_2|\,\mathbb E|t|.
\]
两个相容矩形的实部与虚部各有严格分离，代入即得 \(\mathbb E|t|>1.6769\) 个高度单位。此界也适用于非均匀和离散的共同概率律。

## 连续窗口与实际零点读出

本模型直接在连续高度上平均字符。对比实验把以锚为中心的对称窗按实际零点的 Voronoi 单元裁边后平均。若在本有向窗上取 \(N\) 个等权中点，再把每个样本就近替换为实际零点，设最大高度舍入误差为 \(\eta_i\)，则第 \(i\) 锚的相干误差至多 \(L_i(h/(2N)+\eta_i)\)。第一项来自每个网格单元到中点的平均绝对距离，第二项来自字符的 Lipschitz 界。固定锚处增加 \(N\) 控制的是第一项。若锚高趋于无穷而偏移窗固定，RH 下的 \(S(T)=O(\log T/\log\log T)\) 与 Riemann–von Mangoldt 计数给出每个固定正长度区间最终含零点，故最近零点误差可趋于零。两枚固定实际锚上的有向离散窗仍需独立的误差或命中证书。 [原有限对称窗][symmetric] · [RH 下的计数误差][count]

冻结 RH 给出非平凡零点在临界线上。这里使用两份已发表的有限高度证书的交集，另以 Arb 检查有理窗和完整盒上的隔离界。自然素数对、味谱、连续盒形权及源强都是模型输入。从同一物理作用推出这些输入并选择半周 Wilson 真空，仍是第 39 章的开放问题。 [冻结声明][rh] · [OMEGA MATH 的证据边界][omega]

## 复算

用 Python 3.12 和 python-flint 0.9.0，在复算目录或下载包解压目录运行。JSON 的数值界以 \(10^{18}\) 为分母，带 exact 标记的偏移和宽度为精确有理数。程序核对已发表的输入摘要。

~~~sh
python3 -B ch39-directed-height-ckm.py > recomputed.json
cmp ch39-directed-height-ckm.json recomputed.json
~~~

[Arb 复算](ch39-directed-height-ckm.py) · [有向证书](ch39-directed-height-ckm.json) · [下载复算包](../ch39-omega-math-replay.zip)

[anchors]: ch39-adjacent-zero-coherent-kernel.md
[coherence]: ch39-nineteen-shell-source-coherence.md
[strength]: ch39-shared-strength-ckm.md
[symmetric]: ch39-actual-height-ckm-windows.md
[count]: https://arxiv.org/abs/1309.1526
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
