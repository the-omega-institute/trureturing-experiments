# 第 8,533,062,591 枚零点的双素数独立正振幅可复现中央 CKM

在固定的三个左手字符 \(e=(0,1,2)\) 上，给素数 2 和 3 各自三个独立的正实振幅。该模型在指定的同一实际零点精确复现 \(1\,\mathrm{TeV}\) 的四个中央 CKM 输入及给定的下型质量平方差比例 \(\rho=1/2500\)。上型质量平方在字符轴上实对角且非简并，可以独立指定其谱。这里的 \(\rho\) 是模型输入。参考表 2 中心的三项下型 Yukawa 值给出 \(\rho=286567/785119671\approx0.0003649978603\)，本页证书固定使用 \(1/2500\)。[Antusch、Hinze、Saad 表 2][inputs] · [PDG 标准参数化][pdg]

已公开的留出研究给出了同一中央根和冻结六振幅后的跨编号检验。本页独立复算同一根，并输出全部 CKM 模、原矩阵逐项残差以及整个近邻输入盒的统一包围。[同一中央根与三个留出][holdout]

## 同一零点与规范时间

原高度盒为 \([49834603375751943190948,49834603375751943595951]/2^{44}\)。192 位 Arb 给出全临界带端点累计计数 \(N=(8533062590,8533062591)\)。64 次 Hardy 保号二分得到端点 \([919286174487318177514880508036996436907071,919286174487318177514880508036996437312074]/2^{108}\)，端点 \(Z\) 符号为 \((-,+)\)。介值与全带计数增量共同确定这一枚临界线零点，且其重数为一。令 \(z_p=\exp(i\gamma\log p)\)。相对相位取 \(\eta=z_3\bar z_2=\exp(i\gamma\log(3/2))\)，其正分数周数约 \(0.218238862433397\)。[原编号及 CKM 障碍][equal] · [原高度盒与规范流][gauge]

同一零点的首钟约为 \(0.493954251015249\) 周。原带符号差钟严格落在 \(6.812833\) 至 \(6.812835\) 纳周之间。沿用该编号自己的光滑联络、自旋 \(0011\)、原五塔和两档共 168 个复标量，在固定 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.6508\) 及整个顶输入带 \([0.8573,0.8659]\) 上引用原全顶规范极差证书 \(\Delta_{\rm gauge}<0.000360069\)。该编号是原中支规范容差见证。原 609 路由的动力学极小由独立的势和力判据决定。[原规范流][gauge] · [原 609 势的全圆比较](ch39-609-prefix-circle-gap.md)

《OMEGA MATH》援引的冻结 RH 定理给出经典 ζ 非平凡零点的全局位置。本页的实际编号和钟相位来自上述有限计数、Hardy 符号及有向外包计算。场表、规范边界值和味算符是物理模型输入。[OMEGA MATH][omega] · [冻结 RH][rh]

## 相位方程和局部唯一性

取 PDG 标准矩阵 \(V\)，输入 \((a_{12},a_{23},a_{13},\delta)=(0.22704,0.04275,0.00377,1.139)\)，单位为弧度。写 \(F=(V_{\cdot 2}/50,V_{\cdot 3})\)，\(G=FF^\dagger\) 并令
\[
U(z)=\frac{1}{\sqrt{1+|z|^2}}\begin{pmatrix}1&z\\-\bar z&1\end{pmatrix},\qquad
W=FU(z),\qquad q_j(z)=(F_{j1}z+F_{j2})(\bar F_{j1}-\bar F_{j2}z).
\]
这里 \(q_j=(1+|z|^2)W_{j2}\bar W_{j1}\)。用 \(h_j=q_j\bar q_0\eta^{-j}\)，对 \(j=1,2\) 求解 \(f_j=\operatorname{Im}h_j=0\) 及 \(\operatorname{Re}h_j>0\)。对固定高度和 CKM 输入，\(q_j\) 是全纯二次多项式。写 \(a_j=F_{j1}\)、\(b_j=F_{j2}\)，其复导数为
\[
q'_j=a_j(\bar a_j-\bar b_j z)-\bar b_j(a_j z+b_j).
\]
若 \(D_j=\eta^{-j}q'_j\bar q_0\) 且 \(E_j=\eta^{-j}q_j\overline{q'_0}\)，则 \(f_j\) 的实雅可比行为 \((\operatorname{Im}(D_j+E_j),\operatorname{Re}(D_j-E_j))\)。

在中心 \(x_0=(0.00274262366,-0.13374397195)\)、两坐标半宽 \(2\times10^{-6}\) 的闭盒 \(X\)，用雅可比在中心的有向区间逆的二进中点构成精确可逆矩阵 \(C\)。程序输出逆的各项包围以及 \(C\) 的精确整数尾数和二进指数。逆在中心约为
\[
\begin{pmatrix}
1452581.305788612 & 57722.059474228\\
-42747170.059270247 & 18370.593054145
\end{pmatrix}.
\]
中心起算的 Krawczyk 偏移 \(-Cf(x_0)+(I-C Df(X))(X-x_0)\) 两坐标的绝对值小于 \(9\times10^{-9}\)。\(\det Df(X)\) 落在 \((4.008\times10^{-13},4.010\times10^{-13})\)，且 \(\|I-C Df(X)\|_\infty<3.63\times10^{-5}\)。故 \(x\mapsto x-Cf(x)\) 把闭盒送入其内部并严格压缩。Banach 不动点在盒内存在且唯一，\(C\) 可逆使其恰为 \(f=0\) 的根。球算术绝对值与矩阵乘法均作有向外包。

再用半宽 \(10^{-24}\) 的内盒重复证书，得到
\[
\begin{aligned}
\operatorname{Re}z&=0.00274262812336423137789\ \pm 3.00\times10^{-24},\\
\operatorname{Im}z&=-0.13374398053335975486019\ \pm 4.44\times10^{-24}.
\end{aligned}
\]
在内盒上 \(\operatorname{Re}h_1\in(1.51446605732398,1.51446605732400)\times10^{-8}\)，\(\operatorname{Re}h_2\in(2.33836872762360,2.33836872762364)\times10^{-6}\)。六个模逐个验证有严格正下界。对上述四个角度输入各给半宽 \(10^{-9}\) 弧度，将完整闭输入盒一次传入粗根盒。Krawczyk 两坐标仍在 \(1.84\times10^{-7}\) 内，\(\|I-C Df(X)\|_\infty<3.78\times10^{-5}\)，两项实部及六项模的严格正性同时成立。这给出中心周围同宽的开邻域，允许振幅随输入重算。[可执行证书](ch39-independent-prime-clock-ckm.py)

## 严格正分解、谱与九个模

记 \(A_j=|W_{j1}|\)、\(B_j=|W_{j2}|\)，并取共同行相位 \(r_j=z_2^j\bar W_{j1}/A_j\)，\(R=\operatorname{diag}(r_0,r_1,r_2)\)。第二列的共用相位取 \(c=\bar g_0/|g_0|\)，其中 \(g_j=W_{j2}\bar W_{j1}\)。在认证根上，\(h_j\) 为正实数，故 \(c\,g_j/|g_j|=\eta^j\)，包括 \(j=0\)。所以 \(S=RW\operatorname{diag}(1,c)\) 的两列精确是 \((A_j z_2^j)_j\)、\((B_j z_3^j)_j\)。两个单位列相位及 \(U(z)\) 的酉性给出
\[
R^\dagger SS^\dagger R=WW^\dagger=FF^\dagger
=V\operatorname{diag}(0,1/2500,1)V^\dagger .
\]
在物理字符基中 \(SS^\dagger=RGR^\dagger\)，与上型实对角质量平方共用的行重定相保持 CKM 的全部物理量。对任意输入的 \(\lambda_1=m_d^2\ge0\) 与 \(\Delta_m=m_b^2-m_d^2>0\)，令 \(H_d=\lambda_1 I+\Delta_m SS^\dagger\)。其质量平方依次恰为 \(\lambda_1,\lambda_1+\Delta_m/2500,\lambda_1+\Delta_m\)，CKM 在行重相位意义下等于 \(V\)。原始物理单位的两列振幅乘以 \(\sqrt{\Delta_m}\)。直接以六个振幅和两素数钟构成矩阵 \(S\) 后，复区间计算验证 \(R^\dagger SS^\dagger R-G\) 和 \(V^\dagger R^\dagger SS^\dagger RV-\operatorname{diag}(0,1/2500,1)\) 的每项都包含零，且模严格小于 \(10^{-21}\)。精确等式来自上述酉变换和已认证的根，残差用于核对直接构造。

下表列出归一振幅的区间中心近似。每个数的绝对外包半宽取 \(10^{-15}\)，重放同时输出更窄的 Arb 球。

| 字符 \(j\) | 素数 2 的 \(A_j\) | 素数 3 的 \(B_j\) |
| --- | ---: | ---: |
| 0 | 0.004008913707850 | 0.004290473730811 |
| 1 | 0.019999928344390 | 0.042490633773971 |
| 2 | 0.132503861543419 | 0.990253904829381 |

按 \(u,c,t\) 行和 \(d,s,b\) 列，九个 CKM 模如下，每项的绝对外包半宽为 \(10^{-15}\)。带符号 \(J=\operatorname{Im}(V_{ud}V_{cs}\bar V_{us}\bar V_{cd})\in(0.00003206298095038246,0.00003206298095038247)\)，重建 Gram 的三角闭路虚部除以 \(\rho(1-\rho)\) 核对同一符号和值。[Jarlskog 恒等式](https://doi.org/10.1103/PhysRevLett.55.1039)

| \(\lvert V_{ij}\rvert\) | \(d\) | \(s\) | \(b\) |
| --- | ---: | ---: | ---: |
| \(u\) | 0.974330017986442 | 0.225092876870582 | 0.003769991069568 |
| \(c\) | 0.224954563834419 | 0.973431569616510 | 0.042736676099155 |
| \(t\) | 0.008744155797226 | 0.042002095853213 | 0.999079257958712 |

## 既有障碍与作用输入

原等幅双投影强制最轻下型列有两个等模分量，等幅实权投影再加源仍有反酉对称。让任意多个正源共用一个不等振幅轮廓，归一后的相邻相关模依然相等，并且原研究已认证该条件在非负公共质量平方移量下与参考输入不容。这里的两源逐字符振幅确实独立，\(B_j/A_j\) 依次约为 \(1.07023,2.12454,7.47340\)。物理含义是两个源各有自己的味耦合轮廓，相位仍来自同一 ζ 高度及固定字符次序。若预置任何一项振幅为零，Schur 补给出不同的相位约束，在这枚编号上距离其可达相位至少 0.03324801095208 周。[原等幅双投影][equal] · [任意等幅相位的反酉障碍][antiunitary] · [共同轮廓障碍][common] · [预置零振幅的 Schur 障碍][schur]

六个振幅由输入的 CKM 和质量平方差逆算，拟合只给出指定有效味模型的可行性。统一问题还需要从共同作用推出两个逐字符耦合轮廓及其相位接线，并计算同一动力学真空、相互作用手征谱和质子衰变算符及寿命。[统一研究图谱](../README.md#统一问题研究图谱)

## 重放

在复算目录或下载包解压根目录使用 Python 3.12.13 与 python-flint 0.9.0。程序核验已发表的相位脚本和两份高度输入脚本的 SHA-256，只运行本页需要的该编号计算。标准输出为 JSON，Hardy 计数收据写入标准错误。普通模式与优化模式的输出相同。

~~~sh
python3 -B ch39-independent-prime-clock-ckm.py
~~~

[可执行证书](ch39-independent-prime-clock-ckm.py) · [完整复算包](../ch39-omega-math-replay.zip)

[equal]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee6bce472c9cbc3b2944b824da1eb8df24a9e0b1/experiments/ch39-omega-research/replay/ch39-three-character-prime-clock-cp.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[antiunitary]: https://github.com/the-omega-institute/trureturing-experiments/blob/6eb8298668c965bc5a64ba44045ee04d80aa2c47/experiments/ch39-omega-research/replay/ch39-three-character-antiunitary-ckm.md
[common]: https://github.com/the-omega-institute/trureturing-experiments/blob/a7427e61d8b64069f921b8165cbd7aaa4b6ea859/experiments/ch39-omega-research/replay/ch39-common-amplitude-prime-clock.md
[holdout]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ef93fa36cbb5316d4ee5e39c6146128472933aa/experiments/ch39-omega-research/replay/ch39-frozen-prime-amplitude-holdouts.md
[schur]: https://github.com/the-omega-institute/trureturing-experiments/blob/353067b12fc79906b9a9b77cf9b653c8305f6a16/experiments/ch39-omega-research/replay/ch39-two-prime-schur-ckm.md
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[pdg]: https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
