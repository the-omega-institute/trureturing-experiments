# 实际零点上的规范误差与牛顿常数

若十九点贝伦德球壳的规范阈值与裸 Regge 项共用一个实际零点高度，按实验中心值匹配牛顿常数、并要求局域宇宙学系数非负，会给规范匹配留下可量化的误差。允许任意正零点概率分布，允许固有时截断与高度相关。在下述一圈有效作用中，三个规范分量的最大绝对余差，其期望严格大于 $0.345$，单位为 $2\pi\alpha^{-1}$。至少 $21.25\%$ 的概率必须落在高度 $8192$ 以下，那里每个实际零点均偏离规范投影目标。证据为有限区间复算与对其余全部高度的书面不等式。[源规范方程][gauge] · [证书](certificate.json)

## 固定的规范读数

使用 $H[\mathrm{end},\mathrm{start}]$ 取向、正旋转字符、三种重 Dirac 荷 $(-4,6,1)$ 和同一首一三次多项式。对 $X,E,C$ 三个扇区分别取正本征值的几何平均质量 $m_X,m_E,m_C$。在共同尺度重阈值的一圈近似中，正本征值乘积由六列 Krylov 行列式给出，且与三次式的两个低次系数无关。令 $H$ 为含轻场跑动的三个逆耦合余差，符号为高能端加重阈值减去跑动后的低能端，$L=(115,-333,218)$。轻场位移为 $\delta$，源参数为 $\epsilon$。 投影的共同质量单位精确消去。[规范作用与质量乘积][gauge]

$$
D=\frac{L\cdot H}{804}=r-\log R,\qquad
r=-\log\epsilon-\frac{L\cdot\delta}{804},\qquad
R=\frac{m_X m_E^{23/67}}{m_C^{90/67}}.
$$

在三种质量乘积为正时这些对数有定义。若某扇区的重粒子质量为零，使用全部重粒子已解耦的这套规范匹配公式须另行处理。以下对容许的重阈值谱作结论。读数取 $g_i(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)$、$g_{10}/g_5=1$、$M_P=1.22089\times10^{19}\,\mathrm{GeV}$。保留同一源的锁定标量及矢量谱、裸 Einstein 项和有符号的一圈曲率展开，裸体积项和经典真空能的绝对常数均取零。[裸 Regge 系数][regge] · [诱导体积和 Einstein 系数][heat]

## 有限表和全部更高零点

高度 $8192$ 以下恰有 $8049$ 枚正零点，按整个临界带中的重数计。使用固定文件中每一行的实际高度栏，行内另一栏保存平滑参照高度。源验证程序用独立的零点包围区间逐行核对第一栏，并核对总数。对每个高度区间，复算程序构造全部三种荷的 $6\times6$ 矩阵和 Krylov 行列式。第 $4847$ 枚唯一取得表内最大的 $\log R$，其值在 $(8.16389,8.16391)$ 内。同一源的耦合轻场流在全部高度给出 $r>8.94731$。因此表内处处有 $D>0.7834$。[零点表与验证器][heights] · [区间程序](replay.py)

记 $b=M_{\rm bare}^2/M_P^2$。对每个表内高度，用同一高能尺度 $v$、耦合 $g_{\rm low}$ 和该高度的 $\gamma^2+1823/60$ 计算 $b$。对全部 $8049$ 行，程序验证加强的不等式 $D-1.06(1.27-b)>0.002$。对 $\gamma>8192$，用 $\gamma^2>8192^2$ 和 $v/g_{\rm low}$ 的统一下界即可得到 $b>1.27$。取正部 $D_+=\max(D,0)$，于是对每个容许的实际高度均有

$$
D_+\ge1.06(1.27-b).
$$

## 由引力归一化得到的期望界

按同一个概率分布平均有效作用的系数，写 $K=\mathbb E b+\mathbb E K_{\rm ind}$。实测牛顿常数对应 $K=1$。在上述固定玻色场计数、任意非负费米子质量及共同的正截断分布下，非负局域宇宙学系数给出 $|\mathbb E K_{\rm ind}|<4.4\times10^{-7}$。这个估计来自 $B\ge223 x^2-D_*x$、$|A|\le(404/6)x$ 与 $K_{\rm ind}=A/(2\pi)$，对任意零点边缘分布成立。取系数期望存在的分布。[有符号热核与共同截断不等式][heat]

因此 $\mathbb E b<1+4.4\times10^{-7}$，逐点不等式给出

$$
\mathbb E D_+>1.06(1.27-1-4.4\times10^{-7})=0.2861995336.
$$

又因 $\|L\|_1=666$，每个高度有 $\|H\|_\infty\ge804D_+/666$，从而得到开头的分量误差界。令 $p$ 为高度不超过 $8192$ 的概率。由 $b\ge0$ 及表外 $b>1.27$ 得 $1.27(1-p)\le\mathbb E b$，故 $p>6749989/31750000$。这允许分布把权重集中在任意素数读数上，也允许在更高的零点出现任意接近规范目标的读数。[双钟极限根与实际零点的固定容差][gauge]

## 允许带符号的规范余差相消

若每次抽到的背景都满足九个重费米子质量的物理窗 $1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v$，则可以直接约束三个**平均余差**。仍用同一零点分布和同一作用系数的平均。令 $w=(5,3,-8)$、$\sigma=w\cdot\delta/12$，并记 $\ell_j$ 为扇区 $j$ 三个正无量纲本征值几何平均数的对数。由源文的两条规范匹配方程，有

$$
Q\cdot H=r+\tfrac34\sigma-f,\qquad Q=L/804-w/16,\qquad
f=\ell_X-\tfrac{109}{268}\ell_E-\tfrac{159}{268}\ell_C.
$$

对临界带内高度 $19000$ 以下的全部 $21211$ 枚正零点，区间复算给出 $f-4(b-1)<6.25$。取区间上端计算最大值，第 104 枚的该量介于 $6.247405850721$ 与 $6.247405850807$ 之间。对更高的高度，两个正权相加等于一，质量窗直接给出 $f<\log(\sqrt{4\pi}\,v/1000)<29$。由于 $v/g_{\rm low}$ 与 $\epsilon^{260/7}$ 成正比且随高度递增，有 $b>b(19000)>6.8$，从而 $f-4(b-1)<5.8$。同一轻场跑动在全部高度给出 $r+3\sigma/4>7.238$。[带符号余差的复算](signed_ensemble.py) · [有限证书](signed-certificate.json)

因此 $Q\cdot\mathbb E H>0.988-4(\mathbb E b-1)$。若两条平均规范差都消失，裸逆牛顿系数必须满足 $\mathbb E b>1.247$。反过来，匹配牛顿常数并保持局域宇宙学系数非负时，$\mathbb E b<1+4.4\times10^{-7}$。由 $\|Q\|_1=310/201$ 得

$$
\max_i |\mathbb E H_i|>0.6406\qquad(2\pi\alpha^{-1}\text{ 单位}).
$$

即使放开局域宇宙学系数的符号，在源模型的轻手征场无质量、九个重费米子逐样本满足物理窗时，所有正 Einstein 权重的质量平方仍至多为 $48v^2$。由 $E_2(y)\ge1-2\sqrt y$ 及配方，$K_{\rm ind}>-3.77\times10^{-5}$，故 $K=1$ 仍要求 $\max_i |\mathbb E H_i|>0.6405$。[配方与场计数][regge]

整个比较固定低能中心输入、裸引力归一化、绝对真空项和指定的匹配阶数。改变这些物理输入需要重算。连续统自旋二传播及四问的共同微观推导仍开放。

## 复算

使用 Python 3.12、python-flint 0.9、SymPy 1.14 和 NumPy。默认按不可变提交读取并校验输入。在包含源提交的 Git 仓库中也可用离线方式复算。下列命令在本实验目录运行。

~~~sh
set -o pipefail
python3 replay.py | diff -u certificate.json -
python3 signed_ensemble.py | diff -u signed-certificate.json -
python3 replay.py --repo "$(git rev-parse --show-toplevel)" --bits 256 | diff -u certificate.json -
~~~

[gauge]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[heights]: https://github.com/the-omega-institute/trureturing-experiments/tree/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge
[regge]: https://github.com/the-omega-institute/trureturing-experiments/tree/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros
[heat]: https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge
