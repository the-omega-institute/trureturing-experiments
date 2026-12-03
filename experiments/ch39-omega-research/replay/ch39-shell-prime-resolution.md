# 在有限零点高度上分开球壳的近频与真正的素数 19

取十九点球壳上的有向钟地址 \((342,-295)\)，在高度零校准固定几何相位。记它的频率为 \(\nu\)，目标素数频率为 \(L=\log19\)。二者在高度 4096 以内累积相位相差不到 0.155 弧度。现对二者使用同一平滑权和同一截止。到高度 \(2^{23}=8{,}388{,}608\)，真正素数的实读数落在 \((-29509.531,-29507.898)\)，球壳近频的读数落在 \((3.542,5.175)\)。这给出一个有限高度上的判别。[球壳频率与边定义](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-census.py) · [平滑显式公式及零点计数尾界](https://github.com/the-omega-institute/trureturing-experiments/blob/dea01a679b0e75338f8f84a88a9c60a84a47ade2/experiments/ch39-omega-research/replay/ch39-vortex-prime19-finite-zero-bias.md)

## 素数落在哪个频带里？

写 \(\theta_d=\arccos(1-d/1734)\)，则 \(\nu=342(\theta_{724}-\theta_{244})-295(\theta_{804}-\theta_{244})\)。取 \(a=2^{-17}\)，\(w(t)=(\sin(at)/(at))^4\)，在零处取一。对中心频率 \(c\) 比较

\[
 S_T(c)=2\sum_{0<\gamma\le T}w(\gamma)\cos(c\gamma).
\]

令 \(H(t)=w(t)\cos(ct)\)。取变换 \(\widehat H(v)=\int H(t)e^{-itv}\,dt\)。它的正频率包非负，总积分为 \(\pi\)，支撑在 \([c-4a,c+4a]\)。对于 \(c=L\)，此包只含一个整数的对数，即 \(\log19\)。切换为 \(c=\nu\)，整个包严格落在 \((\log19,\log20)\) 中，因为频差约为 \(0.000037720007\)，大于半宽 \(4a=1/32768\)。这两条包含关系都由端点外包验证。

在 Guinand–Weil 显式公式中，加上两个频率方向，前一包给出素数项大小 \(K=\log19/(3a\sqrt{19})\)，后一包为零。系数来自中心值 \(\widehat H(c)=\pi/(3a)\)。例如，把四个单位质量的均匀密度 \(\mathbf 1_{[-a,a]}/(2a)\) 卷积，四重卷积在零的值是三角密度的平方积分 \(1/(3a)\)。乘 \(2\pi\) 作反变换，再乘余弦给单包系数 \(1/2\)。[显式公式与 Fourier 约定](https://arxiv.org/abs/1309.1526)

## 有限截止的误差

对 \(z_\rho=(\rho-1/2)/i\)，全体零点之和等于 \(P+A-K\)，其中
\[
P=2\cosh(c/2)\left(\frac{\sinh(a/2)}{a/2}\right)^4,
\qquad -F(c-4a)\le A\le-F(c+4a),
\quad F(v)=\frac{e^{-v/2}}{1-e^{-2v}} .
\]
后一对界来自上述非负包的积分和 \(F\) 在正轴的单调性，推导见所引平滑证书。全和只用于包住指定的有限读数。取 \(V=2^{40}\)，它落在已验证临界线的高度以内。对 \(T<|\gamma|\le V\) 用 \(|H(\gamma)|\le a^{-4}|\gamma|^{-4}\)。在 \(|\gamma|>V\) 的整个临界带中，\(|\sin(az_\rho)|\le\cosh(a/2)<2\)，\(|\cos(c z_\rho)|\le\cosh(c/2)<3\)。于是两种中心共同适用的绝对尾界是
\[
 E_k=2a^{-4}(Z_k+48 Z_{40}),\qquad T=2^k ,
\]
其中 \(Z_k\) 是固定源码中 \(\sum_{\gamma>2^k}\gamma^{-4}\) 的有理上界，由正零点计数估计分部积分得到。在 \(k=23\) 处 \(E_k<0.815746\)。[有限临界线验证](https://arxiv.org/abs/2004.09765) · [有理尾界程序](https://github.com/the-omega-institute/trureturing-experiments/blob/dea01a679b0e75338f8f84a88a9c60a84a47ade2/experiments/ch39-omega-research/replay/ch39-vortex-prime19-finite-zero-bias.py)

| 高度截止 | 正零点数 | 素数 19 | 球壳近频 | 验证方式 |
| --- | ---: | --- | --- | --- |
| 4096 | 3573 | \((-876.183,-876.182)\) | \((-872.732,-872.731)\) | 对有序零点逐项求和 |
| \(2^{22}\) | 8,285,132 | \((-29514.930,-29502.499)\) | \((-1.857,10.574)\) | 显式公式与有限截止尾界 |
| \(2^{23}\) | 17,495,678 | \((-29509.531,-29507.898)\) | \((3.542,5.175)\) | 同一方法，尾界小于 0.816 |

分开两个读数的原因可直接在素数侧定位。目标包中保留一个大小超过 29513 的素数项，近频包只有极点项和小的伽马因子贡献。选择相位原点或使用其他平滑权会改变所测的量。这里固定同一零高度校准与同一窗口，只处理这条已指定的带标签闭路。由球壳作用选出通量、代数和规范耦合还需要另行推导。[复算程序](ch39-shell-prime-resolution.py) · [数值证书](ch39-shell-prime-resolution.json)
