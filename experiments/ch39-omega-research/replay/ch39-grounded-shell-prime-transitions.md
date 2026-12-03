# 接地十九点球壳的素数跃迁

接地拉普拉斯的九个能级给出 36 个正对数比值窗。沿用已发表的 \(\mathrm{sinc}^4\) 公式与半宽 \(2^{-15}\)，只有 \(11/1,17/1,19/1\) 三窗含素数幂，且都在窗中心。两方向合计给出秩 18 的素数算子。扣除极点和伽马项后，高度 \(2^{23}\) 的每块读数离精确素数项小于 \(0.815746\)。证据为整数矩阵计算、显式公式的书面推导与 Arb 区间复算。[球壳图](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py) · [原平滑读数](https://github.com/the-omega-institute/trureturing-experiments/blob/55d382ed704ef9f71cd74110e169f018deec4b92/experiments/ch39-omega-research/replay/ch39-shell-prime-resolution.md)

## 谱与素数窗

取平方半径 867 的 19 个非负整数点，平方弦长不超过 804 时连边。计算原图度数后，删去唯一坐标置换不动点 \((17,17,17)\) 的行和列。所得 \(18\times18\) 实对称整数矩阵的特征多项式为
\[
 (x-1)(x^2-28x+191)(x^3-41x^2+537x-2201)^2
 [(x-11)(x-17)(x-19)]^3.
\]
升序重数为 \((1,2,3,1,2,1,3,2,3)\)。令 \(a=2^{-17}\)、\(b=4a\)，取 \(c=\log(\lambda_j/\lambda_i)\)，\(j>i\)。区间运算证明所有 \([c-b,c+b]\) 严格落在 \((0,\log20)\)，逐窗检查其中全部候选 \(2,3,4,5,7,8,9,11,13,16,17,19\) 的对数。三枚命中由一次因子给出精确比值，其余 33 窗的所有候选均在边界之外。

写 \(H_c(t)=(\sin(at)/(at))^4\cos(ct)\)，用 \(\widehat H(v)=\int H(t)e^{-itv}dt\)。令 \(g_a\) 为四个 \([-a,a]\) 上的单位质量均匀密度的卷积。在正频率包中 \(\widehat H_c(v)=\pi g_a(v-c)\)，包质量为 \(\pi\)，支撑为 \([c-b,c+b]\)。两个均匀密度先卷积成三角密度，其平方积分给出 \(g_a(0)=1/(3a)\)。显式公式加总两频率方向，素数项为 \(-K(c)\)，其中
\[
 K(c)=\sum_{q=p^r\,:\,|\log q-c|\le b}\frac{\log p}{\sqrt q}\,g_a(\log q-c)
 =\begin{cases}
 \dfrac{2^{17}\log p}{3\sqrt p} & c=\log p,\quad p\in\{11,17,19\},\\
 0 & \text{其余 33 窗}.
 \end{cases}
\]
[Guinand–Weil 公式](https://arxiv.org/abs/1309.1526v1)

## 极点、伽马项与实际零点

记 \(S_T(c)=2\sum_{0<\gamma\le T}H_c(\gamma)\)，按重数计实际零点。有限临界线验证覆盖至 \(V=2^{40}\)，故 \(S_T\) 等于显式公式中相应的有限零点和。设 \(R_T\) 为全零点和中省去的尾项。则
\[
 S_T=P+A-K-R_T,\qquad
 P=2\cosh(c/2)\left(\frac{\sinh(a/2)}{a/2}\right)^4 .
\]
因为 \(\widehat H_c(0)=0\)，常数项消去。将 digamma 积分中的变量换为 \(v=u/2\)，得
\[
 A=-\int_{c-b}^{c+b}g_a(v-c)F(v)\,dv,\qquad
 F(v)=\frac{e^{-v/2}}{1-e^{-2v}},\qquad
 -F(c-b)\le A\le-F(c+b).
\]
最后一步用到 \(F\) 在正轴递减及 \(g_a\) 的单位质量。最小谱隙 \(c=\log(\lambda_8/17)\) 的 \(A\) 落在 \([-16.927666,-16.893777]\) 之内。JSON 逐窗给出极点、伽马项、原始有限和及修正和的外包端点。[digamma 积分与原推导](https://github.com/the-omega-institute/trureturing-experiments/blob/dea01a679b0e75338f8f84a88a9c60a84a47ade2/experiments/ch39-omega-research/replay/ch39-vortex-prime19-finite-zero-bias.md#archimedean-term-and-absolute-truncation-error)

在 \(T<|\gamma|\le V\) 使用 \(|H_c(\gamma)|\le a^{-4}|\gamma|^{-4}\)。在 \(V\) 之外允许整个临界带。写 \(z_\rho=(\rho-1/2)/i\)，则 \(|\sin(a z_\rho)|\le\cosh(a/2)<2\)，且 \(|\cos(c z_\rho)|\le\cosh(c/2)<3\)。令 \(Z_k\) 为用零点计数误差分部积分所得的 \(\sum_{\gamma>2^k}\gamma^{-4}\) 有理上界。两方向的统一误差为
\[
 |R_T|\le E=2a^{-4}(Z_{23}+48 Z_{40})<0.815746,\qquad
 |P+A-S_T-K|\le E .
\]
\(T=8\,388\,608\) 内有 \(17\,495\,678\) 枚正零点。以两个伽马界的中点 \(A_0\) 作数值扣除时，逐窗再计入界宽的一半，统一得到 \(|P+A_0-S_T-K|<0.832690\)。有素数的三块读数均大于 \(29512.25\)。复算另逐项求出全部 36 个 \(S_{4096}\) 的区间，\(S_T\) 的证书使用显式公式和尾界。[有限临界线验证](https://arxiv.org/abs/2004.09765v1) · [零点计数界](https://arxiv.org/abs/2107.06506v1) · [有理尾界源码](https://github.com/the-omega-institute/trureturing-experiments/blob/dea01a679b0e75338f8f84a88a9c60a84a47ade2/experiments/ch39-omega-research/replay/ch39-vortex-prime19-finite-zero-bias.py)

## 算子秩与适用范围

设 \(P_i\) 为第 \(i\) 个能级的谱投影。在 \(\operatorname{End}(\mathbb C^{18})\) 上按块 \(P_jXP_i\) 乘对应的 \(K(c)\)。反向块取同一系数，因为 \(H_c=H_{-c}\)。同能级整块置零。异能级投影秩为 \(324-\sum_i m_i^2=282\)，排除同能级子空间的 42 维。三个素数分别保留一个一重与三重能级之间的两个三维块，各给秩 6，总秩 18。核在全空间为 306 维，在异能级子空间为 264 维。对有限修正读数保留绝对值大于 1 的块，得到相同支撑和秩。未加阈值的有限修正算子由本证书得秩在 \([18,282]\) 内。

此结果约束指定接地图与平滑权下的中性壳谱块。原四问仍需从同一微观作用导出规范交点和希格斯质量、拓扑荷与镜像排除、汤川层级及质子选择定则、以及引力传播子和尺度。将这里的块系数识别为物理耦合，仍需推导平滑谱权和算子在该作用中的来源。[原四问研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/3da0cdd1bae6a9fa8b22a26157d44e252791d3ca/experiments/ch39-omega-research/README.md#统一问题研究图谱)

## 复算

用 Python 3.12 和 `python-flint==0.9.0`，在 `replay/` 或公开 ZIP 解压目录运行。源码核对三个输入的 SHA-256。JSON 的整数区间端点统一乘 \(10^{-12}\)，每行同时覆盖正、反方向。

~~~sh
python3 -B ch39-grounded-shell-prime-transitions.py | diff - ch39-grounded-shell-prime-transitions.json
~~~

[复算程序](ch39-grounded-shell-prime-transitions.py) · [36 窗证书](ch39-grounded-shell-prime-transitions.json)
