# 用显式零点计数界排除每个足够高的局部味窗

把正高度的 ζ 非平凡零点按解析重数编号为 $0<\gamma_1\le\gamma_2\le\cdots$。在第 39 章的自然双素数局部相干模型中，原 1 TeV 完整 CKM 角盒和平方质量差比 $\rho\in[0.000396,0.000404]$ 要求

$$
W_n=\gamma_{n+H}-\gamma_{n-H}>\frac{291}{2000}.
$$

这个必要条件允许在每枚锚重选素数对、非负归一权和两条正强度。这里给出显式逐锚排除高度。对 $H=3,4,9,609$，每个满足 $\gamma_n\ge 2^{k_0}$ 的锚都无法通过完整味盒，其中 $k_0=2^{96}$。固定两组已知素数对可降低门槛。[宽度证书][width]

## 显式误差与计重端点

经典黎曼猜想由冻结声明 $\mathrm{riemannHypothesis}$ 提供。它一方面将模型的素数幂振幅固定在临界线，另一方面满足下列文献定理的 RH 前提。Aleksander Simonič，*Journal of Number Theory* **231** (2022), 464–491，Theorem 1，式 (10)，给出

$$
 |S(t)|\le
 \left(0.759282+\frac{20.1911}{(\log t)^{0.285}\log\log t}\right)
 \frac{\log t}{\log\log t},\qquad t\ge10^{2465}.
$$

$S(t)$ 是沿 $2\to2+it\to 1/2+it$ 连续取辐角后除以 $\pi$ 的值。以下先在非零点高度使用此式。[冻结声明][rh] · [Simonič DOI][s-doi] · [Theorem 1 原文][s-text]

Richard P. Brent、David J. Platt、Timothy S. Trudgian，*Mathematics of Computation* **90** (2021), 2923–2935，式 (4)–(5) 及 Lemma 2 给出

$$
 N(t)=F(t)+S(t)+R(t),\qquad
 F(t)=\frac{t}{2\pi}\left(\log\frac{t}{2\pi}-1\right)+\frac78,\qquad
 |R(t)|\le\frac{1}{150t}\quad(t\ge2\pi).
$$

在非零点高度， $N(t)$ 按解析重数计 $0<\gamma\le t$。令 $N_-(t)$ 计 $0<\gamma<t$， $N_+(t)$ 计 $0<\gamma\le t$。从非零点高度分别取左、右极限，连续误差带对两种计数均成立。于是开区间 $(t,t+w)$ 内的计重个数是 $N_-(t+w)-N_+(t)$，两端的全部重数都排除。重复高度的零点各自占一个编号。[Brent–Platt–Trudgian DOI][b-doi] · [Lemma 2 原文][b-text]

## 固定宽度开区间中的有限下界

取 $k_0=2^m$， $t\ge 2^{k_0-1}$， $x=\log t$， $y=\log x$， $Y=(m-1)\,693/1000$。下表的 $m$ 均满足 $m\ge39$。由 $\log 2>2(1/3+1/81+1/1215)>693/1000$，

$$
 x\ge(k_0-1)\log 2>2^{m-1}>2465\cdot3,\qquad y>Y>26 .
$$

所以 $t>10^{2465}$，其中 $\log10<3$。又有 $x^{0.285}>(2^{38})^{0.285}>2^{21/2}>1400$，从而

$$
 0.759282+\frac{20.1911}{1400\cdot26}<\frac{19}{25}.
$$

令 $a=19/25$。在上述范围，两个端点的计数误差分别以 $a\log u/\log\log u+1/(150u)$ 控制，其中 $u=t,t+w$。

当 $0<w<1$ 时， $\log(t+w)<x+1$， $\log\log(t+w)\ge y$。另一方面， $F'(t)=\log(t/(2\pi))/(2\pi)$ 单调递增。用 $2\pi<44/7$、 $\log(2\pi)<2$ 和两端余项之和小于 $1$，得到

$$
\begin{aligned}
N_-(t+w)-N_+(t)
 &> \frac{7w}{44}(x-2)-\frac{a(2x+1)}{Y}-1\\
 &= x\left(\frac{7w}{44}-\frac{2a}{Y}\right)
       -\left(\frac{14w}{44}+\frac aY+1\right).
\end{aligned}
$$

末括号小于 $2$。令 $C=7w/44-2a/Y$，各行 $C>0$，开区间计重个数严格大于 $2^{m-1}C-2$。表中每个整数下界都覆盖 $2H\le1218$。这些数由显式误差带推出，计算只用有理数和整数。[有理复算][code] · [精确结果][data]

| 完整味盒适用的素数对 | 必要条件 $W_n>w$ 所用 $w$ | $m$ | $k_0=2^m$ | 有理数 $C$ | $\lfloor 2^{m-1}C-2\rfloor$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 逐锚任意选对 | $291/2000$ | 96 | $2^{96}$ | $331/5544000$ | $2365126424262400409763981$ |
| $(29,443)$ | $161/500$ | 44 | $2^{44}$ | $13043/59598000$ | $1925021664$ |
| $(31,389)$ | $371/1000$ | 39 | $2^{39}$ | $3611/2772000$ | $358075078$ |

## 从开区间到每个编号窗

设 $\gamma_n\ge 2^{k_0}$，取表中相应的 $w$。区间 $(\gamma_n-w,\gamma_n)$ 的起点大于 $2^{k_0-1}$，其中至少有 $H$ 个计重零点，全都排在第 $n$ 枚之前。因此 $n>H$ 且 $\gamma_{n-H}>\gamma_n-w>2^{k_0-1}$。再用开区间 $(\gamma_{n-H},\gamma_{n-H}+w)$。其中至少有 $2H$ 个计重零点，全都排在第 $n-H$ 枚之后，故 $\gamma_{n+H}<\gamma_{n-H}+w$，即 $W_n<w$。同高的重复编号只会增加已覆盖的编号数，两步均适用于任意重数。与味盒的必要宽度相冲突即完成排除。

这里的 $2^{k_0}$ 是充分排除高度。较低高度的完整窗仍需单独判定，实际最后一次命中的编号未知。此前提交 **acce042a2** 用渐近误差证明了逐点尾部有限性。**fcf19cd8b** 上的证书给出二进高度段内的计重成功比例上界。固定核首返仍使用跨锚固定的核。此处限制的是每枚锚从自身编号窗重建的核。[渐近逐锚证明][asymptotic] · [二进高度段比例][dyadic] · [固定核密度][density]

冻结 RH、文献中的显式估计和有限有理校验共同给出实际零点的算术筛选。自然双素数矩阵、局部相位的非负权、平方质量差比和 CKM 盒是物理模型输入。通过味筛的低高度候选还需共同动力学选出半周 Wilson 角并证实真空稳定。已公布的候选真空约束各有其模型与高度范围。[OMEGA MATH 证据范围][omega] · [已有候选真空约束][vacuum]

在复算目录运行下列命令。新脚本读取同目录中的已有宽度证书，标准输出应与对应 JSON 逐字节相同。

~~~sh
python3 -B ch39-dyadic-local-flavor.py | diff - ch39-dyadic-local-flavor.json
python3 -B ch39-effective-local-flavor-tail.py | diff - ch39-effective-local-flavor-tail.json
~~~

[width]: ch39-dyadic-local-flavor.md#轻列筛和有理宽度
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[s-doi]: https://doi.org/10.1016/j.jnt.2021.05.014
[s-text]: https://arxiv.org/pdf/2010.13307v2#page=3
[b-doi]: https://doi.org/10.1090/mcom/3652
[b-text]: https://arxiv.org/pdf/2009.13791#page=4
[code]: ch39-effective-local-flavor-tail.py
[data]: ch39-effective-local-flavor-tail.json
[asymptotic]: https://github.com/the-omega-institute/trureturing-experiments/blob/acce042a26a6e93f6cfd09a0b63c5c6169cb49aa/experiments/ch39-omega-research/replay/ch39-local-zero-kernel-width.md
[dyadic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcf19cd8b3459e40374c85fd543e239b5417d047/experiments/ch39-omega-research/replay/ch39-dyadic-local-flavor.md
[density]: ch39-frozen-kernel-wilson-density.md
[vacuum]: ch39-ckm-density-609-vacuum.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
