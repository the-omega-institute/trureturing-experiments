# 实际黎曼零点相对平滑中点的几何涨落

令 \(\gamma_n\) 是全临界带非平凡零点的第 \(n\) 个正纵坐标，按重数排序。用黎曼–西格尔函数的连续支
\[
\vartheta(u)=\Im\log\Gamma(1/4+iu/2)-(u/2)\log\pi,\qquad M(u)=1+\vartheta(u)/\pi
\]
固定平滑高度 \(M(g_n)=n-1/2\)，取上升支。以周为单位，取
\[
\theta_d=\arccos(1-d/1734),\quad
\alpha=(\theta_{724}-\theta_{244})/(2\pi)>0,\qquad
t_n=\{\alpha\gamma_n\},\quad s_n=\{\alpha g_n\}.
\]
\(D\) 是固定五步环面上循环 Serre 四点取值行列式除以其半周值所得的实函数。它解析、一周期、满足 \(D(1-u)=D(u)\)，且 \(D'(u)>0\) 于 \((0,1/2)\)，\(D'(u)<0\) 于 \((1/2,1)\)。以下导数均对周数取。秩五共振源文固定度量和原钟，循环 Serre 证书固定这里的主极化和读数。[固定源文 b4268aef][rank] · [同版复算][rank-py] · [固定实验树 c93ba236][tree] · [行列式和导数证书][inversion]

**无条件结论。** 取
\[
b_n=\frac{\log n}{\sqrt{2\log\log n}},\qquad
W_n=b_n\frac{D(t_n)-D(s_n)}{\alpha D'(s_n)} .
\]
在下文指定的每个 Korolev 短窗上，\(W_n\) 的经验分布趋于标准正态。对前 \(X\) 个编号和整个编号倍增窗 \(X<n\le2X\) 也成立。跳过 \(n<3\) 及分母为零的编号，或在这些编号上填任意有限值，得到同一个极限。公式用同编号的平滑读数作基线，直接使用上述归一化，无需减去样本均值。

## 离散输入与 Gram 编号

M. A. Korolev，*On Gram’s law in the theory of the Riemann zeta function*，*Izvestiya: Mathematics* **76**(2), 275–309 (2012)。期刊题录与作者公开稿相互对应。以下抽样定义和定理编号在作者稿的 Notations、Definitions 2–4、6 及 §2 Theorem 3 中核对，§3 Lemma 6、Theorem 10 另给直接的高度换算与分布。期刊英文全文需订阅，公式按公开作者稿核对。[期刊 DOI][korolev] · [俄文版 DOI][korolev-ru] · [作者稿全文][korolev-text]

用 \(G_j\) 表示 \(\vartheta(G_j)=\pi(j-1)\) 的上升支 Gram 点。原文记 \(t_j\)，这里留 \(t_n\) 给几何相位。包含 \(\gamma_n\) 的胞为 \(G_{m-1}<\gamma_n\le G_m\)，设 \(\Delta_n=m-n\)。等于 Gram 点时算进以该点为右端的胞。若同一纵坐标有多个零点或有重零点，各自按重数占一个编号。同一个胞内的相同高度因此可以对应不同的 \(\Delta_n\)。该定理无 RH 假设，在指定窗内对全带零点逐编号等权取样。[Definitions 2–4、6][korolev-text]

固定 \(0<\varepsilon<0.001\)，对每个充分大的整数 \(N\)，取
\[
I_N=\{N+1,\ldots,N+h_N\},\qquad
h_N=\lfloor N^{27/82+\varepsilon}\rfloor,\qquad L=\log\log N .
\]
对任意实数 \(a<b\)，定理给出
\[
\frac{\#\{n\in I_N:a<\Delta_n\le b\}}{h_N}
=\frac1{\sqrt{2\pi}}\int_{\pi a\sqrt{2/L}}^{\pi b\sqrt{2/L}}e^{-u^2/2}\,du
+O_\varepsilon\big((\log L)^{-1/2}\big)
\]
且误差对端点一致。故 \(V_{N,n}=\pi\sqrt{2/L}\,\Delta_n\) 趋于标准正态并在短窗上一致紧。定理 4 的二阶矩主项为 \(h_N L/(2\pi^2)\)。定理 10 独立写出的高度归一是 \((\gamma_n-G_n)\vartheta'(G_N)\sqrt{2/L}\)。另有 Korolev 的 *Gram’s law and the argument of the Riemann zeta function*，*Publ. Inst. Math. (Beograd) (N.S.)* **92**(106), 53–78 (2012)。该文定理 6 证明相同的偶矩主项和 \(O_k(h L^{k-1})\) 奇矩界，在 \(N^{27/82+0.9\varepsilon}\le h\le N^{27/82+\varepsilon}\) 的整数长度范围内给出同一个离散正态极限。本文用第一篇的 \(h_N\)。[定理 3、4、10][korolev-text] · [另一篇期刊 DOI][moments] · [另一篇 §5 定理 6][moments-text]

这里的 \(\Delta_n=\lceil M(\gamma_n)\rceil-n\)。若“最近 Gram 指标”按平滑计数距离取最近整数，指标为 \(\lfloor M(\gamma_n)+1/2\rfloor\)，半整数并列可任选。若按高度距离取最近的 \(G_j\)，它也只能是包含胞的两个端点之一。两个最近指标减去 \(n\) 都与 \(\Delta_n\) 相差至多 1，故有相同的归一极限。Selberg 1946 年报告的历史矩式与 Fujii 处理不同 Dirichlet \(L\) 函数零点的论证，均见 Korolev 的导言。此处使用明确证明、并处理全带重数的离散定理。[导言及 Definitions 3–6][korolev-text]

## 从 Gram 胞到实际高度

写 \(r_n=M(\gamma_n)-(m-1/2)\)，则 \(-1/2<r_n\le1/2\)，且
\[
M(\gamma_n)-M(g_n)=\Delta_n+r_n.
\]
记 \(N(u)\) 为高度不超过 \(u\) 的全带正纵坐标计数。若同高计数跳跃为 \(\kappa\)，并且 \(n=N(\gamma_n-)+j\)、\(1\le j\le\kappa\)，计数公式的左右极限给
\[
\Delta_n+r_n=-S(\gamma_n-)-j+1/2=-S(\gamma_n+)+\kappa-j+1/2,
\]
其中 \(S(u)=\arg\zeta(1/2+iu)/\pi\) 沿 \(2\to2+iu\to1/2+iu\) 延续。平滑计数用 Gamma 项，配对残差保留 ζ 辐角及重数跳跃。经典素数和近似把连续 \(S\) 与有限素数相位联系起来。这里的离散结论直接用实际零点，未以连续素数和替换离散样本。[计数、重数和式 (10)][korolev-text] · [连续 \(S\) 的素数和近似，定理 5、式 (16)][prime] · [已发布的有限素数首钟比较][inversion]

Stirling 公式给 \(M'(u)=\log(u/2\pi)/(2\pi)+O(u^{-2})\)。计数公式及 \(S(u)=O(\log u)\) 给 \(\gamma_n,g_n\sim2\pi n/\log n\)，对重数用左右计数。故介于两高度之间的每个 \(\xi_n\) 都有 \(M'(\xi_n)=(\log n+O(\log\log n))/(2\pi)\)。均值定理给
\[
Z_n:=b_n(\gamma_n-g_n)
=\frac{2\pi}{\sqrt{2\log\log n}}(\Delta_n+r_n)
 \left(1+O\!\left(\frac{\log\log n}{\log n}\right)\right).
\]
在 \(I_N\) 上 \(\log\log n/L\to1\) 一致成立，且 \(2\pi r_n/\sqrt{2\log\log n}=O(L^{-1/2})\)。在 \(|V_{N,n}|\le K\) 上，\(Z_n-V_{N,n}\to0\) 一致成立。先令 \(N\to\infty\)，再令 \(K\to\infty\)，由 \(V_{N,n}\) 的紧性可得 \(Z_n\Rightarrow\mathcal N(0,1)\)。[DLMF §5.11 的 Stirling 展开][stirling] · [Korolev 定理 1、引理 6][korolev-text]

## 平滑相位与近零斜率

把 \(g_n\) 延拓为实变量 \(g(x)=M^{-1}(x-1/2)\)。在 \([N,2N+1]\)，\(g'(x)=1/M'(g(x))\asymp1/\log N\)，并且递减。单调性可由 \(\Re\psi(1/4+iu/2)\) 的级数逐项比较取得。对固定非零整数 \(k\)，相邻增量 \(d_n=k\alpha(g_{n+1}-g_n)\) 单调，在取共轭使其为正后落在 \([c_k/\log N,C_k/\log N]\subset(0,1/2)\)。记 \(z_n=e^{2\pi i k\alpha g_n}\)，写 \(z_n=(z_n-z_{n+1})/(1-e^{2\pi i d_n})\) 后分部求和。系数的实部恒为 \(1/2\)，虚部为单调的 \(\tfrac12\cot(\pi d_n)\)，端点和总变差均为 \(O_k(\log N)\)。因此短窗 Weyl 和为 \(O_k(\log N)=o(h_N)\)。由 Weyl 判据，\(s_n\) 在每个 \(I_N\) 上趋于 Haar 分布。每个固定圆弧的端点为零测度，故任意固定有限组圆弧的频率都趋于其总长度。[DLMF §5.7 的 digamma 级数][digamma]

记 \(\lambda_N=b_N^{-1}\)、\(u_n=\alpha(\gamma_n-g_n)\)。有 \(b_n^{-1}\sim\lambda_N\) 在短窗上一致成立。在 \(|Z_n|\le K\) 上，\(|u_n|\le 2\alpha K\lambda_N\)（\(N\) 充分大）。在实轴上用周期延拓，未经重新取分数部分便有 \(D(t_n)=D(s_n+u_n)\)。令 \(B=\sup_{\mathbb R}|D''|<\infty\)，Taylor 积分余项给
\[
\left|D(t_n)-D(s_n)-D'(s_n)u_n\right|\le B u_n^2/2,
\qquad
|W_n-Z_n|\le\frac{B\alpha}{2|D'(s_n)|}\frac{|Z_n|^2}{b_n}.
\]
全圆上的 \(D'\) 带符号。若写 \(F(v)=D(v)\) 于 \(0\le v\le1/2\)，以及 \(\tau(s)=\min(s,1-s)\)，则 \(D'(s)=F'(\tau(s))\) 于下半周、\(D'(s)=-F'(\tau(s))\) 于上半周。若两端同在一个半周，折叠位移还要乘这个方向符号才恢复有号高度差。只除以正的折叠斜率会在上半周翻转主项，边际正态和相位等分布不足以裁定翻号后的极限。[全圆反射与端点的导数阶数][inversion]

取 \(E=\{0,1/2\}\)，以圆周距离量到 \(E\) 的邻域。对任意固定 \(0<\eta<1/4\)，\(\operatorname{dist}(s_n,E)\le\eta\) 的频率趋于 \(4\eta\)。在补集上 \(|D'|\) 有正的下界，故对任意 \(d>0\)，
\[
\limsup_{N\to\infty}\mathbb P_{I_N}(|W_n-Z_n|>d)
\le 4\eta+\limsup_{N\to\infty}\mathbb P_{I_N}(|Z_n|>K).
\]
令 \(K\to\infty,\eta\downarrow0\)，得到依概率收敛。也可以直接去掉收缩邻域。证书给 \(D'\) 在 \(0\) 的零点阶数为 5，在 \(1/2\) 为 1，故在 \(\operatorname{dist}(s,E)>\eta\) 上有 \(|D'(s)|\ge c\eta^5\)，其中 \(c>0\) 对充分小的 \(\eta\) 固定。取 \(\eta_N=\lambda_N^{1/6}\)，在 \(|Z_n|\le K\) 上余项 \(O_K(\lambda_N/\eta_N^5)=O_K(\lambda_N^{1/6})\)。任意固定小邻域最终包含该收缩邻域，所以其编号频率也趋零，无需在收缩尺度上假设等分布误差。恰有零分母的编号落在每一个此类邻域内。上述界只用了坏事件的并集上界，允许 \(s_n\) 与 \(\Delta_n\) 任意相关。由 \(Z_n\) 的分布极限及正态分布函数的连续性，\(W_n\Rightarrow\mathcal N(0,1)\)。删去密度为零的编号，并把留下的编号重新归一，也给同一极限。[导数证书 §§2–3][inversion]

## 编号范围与平滑基线

短窗结论对每个充分大的整数起点成立。令 \(\beta=27/82+\varepsilon<1\)，从 \(\lfloor\sqrt X\rfloor\) 起，取完整窗后把起点推进到 \(N+h_N\)，直到下一个窗将超过 \(X\)。丢掉的前缀和尾段共 \(O(\sqrt X+X^\beta)\) 项。对任一固定阈值，各完整窗的频率与 \(\Phi\) 的差在最小起点趋于无穷时一致趋零，所以其加权平均趋零。前 \(X\) 个编号的极限由此成立，倍增窗 \(X<n\le2X\) 直接以两次前缀计数作差。这个拼接也适用于平滑相位的 Weyl 和及上述坏集合频率。任意更短的滑窗或只挑出的子序列不在此推导范围内。[原短窗的起点和长度][korolev-text]

平滑侧 \(D(s_n)\) 的平均趋于 \(\int_0^1D(u)\,du\)，其边际分布是 \(D\) 下的 Haar 推前。因为 \(u_n\to0\) 于经验概率且 \(D\) 连续有界，实际侧 \(D(t_n)\) 有同一边际极限及平均。固定阈值 \(0<d<1\) 的极限频率为 \(2F^{-1}(d)\)。连续圆周上的测试函数也给出 \(t_n\) 的 Haar 极限，所以实际侧击中相位 \(0\) 的编号频率趋零。把读数理解为从 Serre 联络重建的五点几何时，两侧都可删去相位 \(0\) 的编号再归一，因为导数证书给出 \(D>0\) 于其余相位，而这正是四点取值行列式所需的非零条件。[半周期反演与边际分布][inversion] · [联络重建的相位条件][geometry] · [固定实验 c93ba236 的实际零点等分布][haar]

逐号读 \(D(s_n)\) 与 \(D(t_n)-D(s_n)\)，并用有向的局部斜率把差值换回高度尺度，即可比较 \(W_n\) 的正态波动。仅以平滑高度作为实际输入时，这个配对差恒为零。若把实际输入换成任何 \(|H_n-g_n|=O(1/\log n)\) 的逐号修正，相同去邻域证明使几何归一差依概率趋零，因为 \(b_n(H_n-g_n)=O((\log\log n)^{-1/2})\)。共同的原始读数倍率在分子和斜率中约去，因此采用预登记的 \(D_{\rm raw}=A D\) 也给同一统计量。临界点附近的除法可能放大有限样本的极端值，所证极限是分布收敛。[原始读数标尺][inversion]

## 重建距离的精确斜率

设 \(Y(s)\) 为五点配置中任意两点的最短测地距离平方。固定的 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 把标记格等距送到 \(A_4^*\)。原格证书取 \(\tau=\min(s,1-s)\)，比较零提升和一个最短非零提升，得
\[
Y(s)=\min(2\tau^2,\;3/10+2(\tau-1/2)^2).
\]
切换发生于 \(\tau=2/5\)。在四个开区间 \((0,2/5),(2/5,1/2),(1/2,3/5),(3/5,1)\) 上，有号斜率依次是 \(4s,\ 4s-2,\ 4s-2,\ 4(s-1)\)。\(2/5,3/5\) 是折点，\(0,1/2\) 是零斜率点。对每个 \(I_N\) 先去掉这四点的固定 \(\eta\) 邻域（极限总频率 \(8\eta\)，取 \(0<\eta<1/20\)）。在 \(|Z_n|\le K\) 上，对充分大的 \(N\)，整个有向相位提升从 \(s_n\) 到 \(s_n+u_n\) 留在同一二次支。于是
\[
Y(t_n)-Y(s_n)=Y'(s_n)u_n+2u_n^2,\qquad
\frac{Y(t_n)-Y(s_n)}{\alpha Y'(s_n)}
=(\gamma_n-g_n)+\frac{2u_n^2}{\alpha Y'(s_n)} .
\]
同一去邻域及紧性论证给 \(b_n[Y(t_n)-Y(s_n)]/[\alpha Y'(s_n)]\Rightarrow\mathcal N(0,1)\)。固定邻域也可换为上面的 \(\eta_N\)，因为在所留部分 \(|Y'|\ge4\eta_N\)、\(\lambda_N/\eta_N\to0\)。在同一二次支上还有逐对恒等式
\[
\frac{2\,[Y(t_n)-Y(s_n)]}{\alpha\,[Y'(s_n)+Y'(t_n)]}=\gamma_n-g_n .
\]
分母两项同号。这个平均斜率由格度量和已选的相位支精确给出，计算斜率无需素数输入。若用距离 \(d=\sqrt{Y}\)，可取 \(d'=Y'/(2\sqrt{Y})\) 在相同开区间上作局部归一，并把平方距离的精确公式写为 \(Y(t_n)-Y(s_n)=(d(t_n)-d(s_n))(d(t_n)+d(s_n))\)。更简单的固定原点读数 \(r_0=\sqrt{4/5}\,\tau\) 在每个开半周上线性，整段留在半周时用 \(r_0'(s_n)=\pm2/\sqrt5\) 就能逐对精确还原高度差。无向距离自身可有多个相位原像，读取平均斜率需要两端所属的有号分支。平方距离的渐近式只需基线 \(s_n\) 的分支，基线由平滑高度给出。[格提升、反演与原点距离][geometry]

## 取自已发布留出的有限复算

从固定提交 75cd5e9bc 的第 2–257 枚留出中，选取 4、47 检查相反方向的阈值分歧，170、200 检查两侧最小读数，6、16 检查第二距离分支和跨折点，127、136 检查两种符号的非零 Gram 胞偏移。这是从已公布结果中挑选的算术例子。复算以固定脚本的计数和 Hardy 异号核对实际编号，二分校验相同编号的平滑中点。小表列的是外向区间的近似值。第四列用 \(D'(s_n)\) 的符号，末列在不跨距离折点或零斜率点时用平均斜率公式。[75cd5e9bc 固定评分][holdout] · [同版复算][holdout-py]

| \(n\) | 胞偏移 \(\Delta_n\) | 最近平滑计数整数减 \(n\) | \(\operatorname{sgn}D'(s_n)\) | \(Z_n\) | \(W_n\) | 平方距离局部斜率归一 | 平均斜率精确归一 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0 | 0 | − | 1.177241 | 0.217815 | 0.641701 | 1.177241 |
| 6 | 0 | 0 | + | 0.546548 | 0.449972 | 0.441792 | 0.546548 |
| 16 | 0 | −1 | + | −0.102774 | −0.103900 | −0.058657 | 跨折点 |
| 47 | 0 | 0 | + | 1.535789 | 232.803551 | 3.605792 | 1.535789 |
| 127 | +1 | 0 | + | 2.280362 | 0.065651 | 0.065598 | 跨半周 |
| 136 | −1 | −1 | + | −2.274593 | −3.026325 | 1.503798 | 跨折点 |
| 170 | 0 | −1 | − | −0.593194 | −419.546745 | −1.806736 | −0.593194 |
| 200 | 0 | −1 | + | −1.102079 | −0.171513 | −0.510660 | 跨零相位 |

第 47 和 170 枚的平滑折叠相位分别约为 \(0.01593652\) 和 \(0.00334942\)。五阶小斜率使线性化后的 \(D\) 读数比高度归一值大得多。第 136 枚越过最短格提升切换，平方距离的基线斜率给出的归一值翻号。第 200 枚跨过整周，几何公式的周期延拓仍用于 \(D\)。这些输出只核对指定编号的公式、方向及分支。

在本目录用 Python 3.12.13 和 python-flint 0.9.0（FLINT 3.6.0）运行。脚本核对固定证书的 SHA-256，以单线程 256 位 Arb 复算全半周导数界及有限样本，并复用有理格提升枚举。退出码 0，标准错误为空。标准输出 1924 字节，SHA-256 为 3ae76a848b519008d8b839b87f2ce4be750e8b0493218c6b4ef4d1453e1f2d04。[本篇复算](ch39-selberg-fluctuations-geometric-readout.py)

~~~sh
python3 -B ch39-selberg-fluctuations-geometric-readout.py
~~~

上述结论属于固定极化和首钟下的零点几何。原 §33.9 的四问仍开放，包括规范阈值与电弱标度、四维相互作用手征三代、统一味与质子选择、洛伦兹引力与暗能量。[原书 §33.9][book] · [《Omega 统一》四问总账][omega]

[rank]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[rank-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[holdout]: https://github.com/the-omega-institute/trureturing-experiments/blob/75cd5e9bc400ba815677501f0d985582fb694129/experiments/ch39-omega-research/replay/ch39-cyclic-serre-zero-holdout-score.md
[holdout-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/75cd5e9bc400ba815677501f0d985582fb694129/experiments/ch39-omega-research/replay/ch39-cyclic-serre-zero-holdout-score.py
[inversion]: ch39-cyclic-theta-readout-phase-inversion.md
[geometry]: ch39-cyclic-serre-reconstructible-zero-geometry.md
[korolev]: https://doi.org/10.1070/IM2012v076n02ABEH002583
[korolev-ru]: https://doi.org/10.4213/im5558
[korolev-text]: https://arxiv.org/pdf/1011.3997v1
[moments]: https://doi.org/10.2298/PIM1206053K
[moments-text]: https://arxiv.org/pdf/1106.0516
[prime]: https://arxiv.org/pdf/2010.10675
[stirling]: https://dlmf.nist.gov/5.11
[digamma]: https://dlmf.nist.gov/5.7.E6
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
