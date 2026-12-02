# 自然双源 CKM 对有限高度窗的反射不对称要求

在两个自然素数幂源的常数项都固定为正实 $1$ 的规范中，令 $C=K_{pq}/\sqrt{K_{pp}K_{qq}}$，$p<q$。考虑共同的非负有限高度窗。以指定零点 $\gamma_n$ 为锚，令 $h_j=\Delta\gamma_j$、$\kappa=\log(q/p)$。窗的归一化交叉读数为

$$
C=\sum_j w_j e^{i\kappa h_j},\qquad w_j\ge0,\qquad \sum_jw_j=1.
$$

这是相位概率 $\mu$ 的第一矩。反射 $\mu^*$ 将 $z$ 送到 $\bar z$，总变差 $d_{\mathrm{TV}}(\mu,\mu^*)$ 取半 $L^1$ 距离。三个公开 CKM 见证的完整闭盒都要求正的反射不对称。第 $9\,246\,927\,185$ 枚的下界超过 $0.73005$。[三个原见证][prior] · [左逆重构][inverse]

## 第一矩的锐下界

记 $C=x+iy$、$u=|x|$、$v=|y|$。可行域为闭单位圆盘。对 $v=0$，最小总变差为 $0$，包括 $|x|=1$ 时在 $x$ 的单点质量。其余情形有 $u<1$，精确最小值为

$$
\eta_{\min}(C)=
\begin{cases}
v,&u+v\le1,\\
\dfrac{(1-u)^2+v^2}{2(1-u)},&u+v>1.
\end{cases}
$$

设 $\eta=d_{\mathrm{TV}}(\mu,\mu^*)$。逐点取 $\mu$ 与 $\mu^*$ 质量的较小值，得到反射对称的共同部分，质量为 $1-\eta$。其第一矩在 $(1-\eta)[-1,1]$ 上。余下正测度质量为 $\eta$，其第一矩模至多为 $\eta$。因此

$$
\operatorname{dist}\bigl(C,(1-\eta)[-1,1]\bigr)^2
= v^2+\max(0,u-1+\eta)^2 \le \eta^2.
$$

特别有 $\eta\ge v$。若 $u+v>1$，则 $u-1+\eta>0$，平方条件化为 $2(1-u)\eta\ge(1-u)^2+v^2$。这逐一排除了所有严格小于分段公式的值。

当 $u+v\le1$ 时，在 $+1,-1,\operatorname{sgn}(y)i$ 上分别放质量 $(1-v+x)/2,(1-v-x)/2,v$。取 $v=0$ 时省去第三项。其第一矩是 $C$，两实点反射固定，余项与其反射的支撑分离，所以总变差恰为 $v$。当 $u+v>1$ 时，取 $s=\operatorname{sgn}(x)$、$\eta=\eta_{\min}(C)$，令

$$
z=\frac{C-(1-\eta)s}{\eta}.
$$

平方条件取等说明 $|z|=1$，且 $\operatorname{Im}z=y/\eta\ne0$。取 $(1-\eta)\delta_s+\eta\delta_z$ 即达界。若 $C$ 在非实圆周上，上述构造给出质量 $1$ 的单相位原子。在纸面证明和区间复算中也可将公式写成

$$
v+\frac{\max(0,u+v-1)^2}{2(1-u)}\qquad (u<1).
$$

它对 $u$ 和 $v$ 分别非减，因此可用两者的有向下端点计算每格下界。

## 有限高度与平滑窗

任一相位 $z=e^{i\vartheta}$ 可由 $h=\vartheta/\kappa$ 实现，取主辐角即有 $|h|\le H=\pi/\log(q/p)$，一个相位周期为 $2H$。实相位 $+1$ 放在 $h=0$，实相位 $-1$ 的质量均分在 $\pm H$，其余用主辐角。如此得到最多四个高度原子，且高度反射总变差也恰等于 $\eta_{\min}$。高度表以 zeta 纵坐标为单位。

一般地，若 $\nu$ 是高度偏移概率，$\nu^-(E)=\nu(-E)$，则相位投影与反射交换，由总变差的事件定义得 $d_{\mathrm{TV}}(\mu,\mu^*)\le d_{\mathrm{TV}}(\nu,\nu^-)$. 投影会认同相差 $2H$ 的偏移。例如 $\pm2H$ 两个单点的相位都为 $1$。所以这里得到的是任何能复现目标的高度窗的必要下界。若只允许支撑在真实的零点差，仍需给定那些差和权重来检验可达性。

任意正实偶窗都逐项或逐对消掉正弦矩。此结论也适用于截断到对称有限区间后重新归一化的中心 Poisson 窗。若允许自行选择非对称的连续正窗，任一 $|C|<1$ 都可以精确实现。取足够窄的非负偶光滑概率密度 $b$，使 $m=\int b(h)\cos(\kappa h)\,dh>|C|$。先实现 $C/m$ 的原子窗，再与 $b$ 卷积。卷积保持归一化并将相位矩乘以 $m$。窗仍有紧支撑，且卷积和相位投影均使反射总变差不增。当 $b$ 收窄，$m\to1$，上界 $\eta_{\min}(C/m)$ 趋于 $\eta_{\min}(C)$。对 $y\ne0$，等号强制余质量集中在一个相位。绝对连续窗的相位投影也绝对连续，因此这类窗的下确界由窄窗逼近，有限原子窗则达到最小值。

## 三个完整 CKM 闭盒

沿用 1 TeV 四角闭盒

$$
[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]
$$

以及归一平方质量谱 $(0,1/2500,1)$。设 $\alpha=p^{-1/2-i\gamma_n}$、$\beta=q^{-1/2-i\gamma_n}$。公开高度区间固定这两个算术相位，并固定可直接读取的相对相位 $\alpha\overline\beta/|\alpha\beta|=e^{i\kappa\gamma_n}$。三个素数对采用相同的指数行顺序 $(2,1,0)$。在该顺序下，令 $L=(S^\dagger S)^{-1}S^\dagger$，令 $W$ 为源矩阵伴随的归一核向量。在相容点以 $D_{ii}=W_i/V_{id}$ 重相位，由

$$
K=L D V\operatorname{diag}(0,1/2500,1)V^\dagger D^\dagger L^\dagger
$$

取得唯一的正定核。该恒等式保留三条谱线、全部 CKM 模和有号 $J$。用轻列两项模平方逐点消去 $\theta_{12}$ 和 $\delta$ 后，覆盖 $(\theta_{23},\theta_{13})$ 的整张有理闭矩形。与原闭盒严格分离的格子排除，其余格在 Arb 中计算 $C$ 与总变差下界，直到全域与有理内点给出的可达上界夹距小于 $1/100000$。确定见证后用重构 Gram 的谱投影和有向三边积独立读回四角。复算记录保留二分网格统计、直接谱读数和有限高度窗的权重及偏移。[四角消元][prior] · [证书源码](ch39-natural-two-source-reflection-tv.py) · [有向数据](ch39-natural-two-source-reflection-tv.json)

| $(n,p,q)$ | 严格下界 | 可行上界 | 检查格 | 未决 | 见证 $H$（约） |
| --- | ---: | ---: | ---: | ---: | ---: |
| $(1,29,431)$ | 0.2236383832 | 0.2236483312 | 2,433 | 0 | 1.1640649111 |
| $(9246927185,29,443)$ | 0.7300545927 | 0.7300645653 | 26,149 | 0 | 1.1523393183 |
| $(17407131733,31,389)$ | 0.6155399606 | 0.6155499511 | 8,459 | 0 | 1.2419364391 |

三个上界都由各自的精确内点构造，表中下端向下取整、上端向上取整。第三组见证位于 $|\operatorname{Re} C|+|\operatorname{Im} C|>1$ 的分支。该组的严格总变差下界也高于原证书的全盒 $|\operatorname{Im} C|$ 最小值的可行上界，用虚部下界会漏掉必要的实部条件。[原虚部证书][prior]

## 有限证据与开放输入

冻结的经典 RH 声明 $\texttt{D5/S3/Zeros/GRH.riemannHypothesis}$ 提供非平凡零点的临界线位置。三个指定纵坐标来自原有限零点证书，本次按文件 SHA-256 复用其有向二进制高度端点。两个自然素数源、质量比、CKM 盒及共同正窗矩都是模型条件。算术实测相位是 $e^{i\kappa\gamma_n}$，上述可行窗则从重构的 $C$ 选出。区间判断排除本模型中的中心反射对称窗。物理上还缺在实际零点差上给出权重的作用或观测，并须由同一作用检验 Wilson 真空选择。整个证明只用有限矩及有向网格。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega]

用 Python 3.12、python-flint 0.9.0、192 位 Arb 及单线程。从复算目录运行。

~~~sh
python3 -B ch39-natural-two-source-reflection-tv.py > recomputed.json
cmp ch39-natural-two-source-reflection-tv.json recomputed.json
~~~

JSON 中有向整数端点的分母为 $10^{18}$，二进高度盒与有理见证坐标各按自身标度读取。[下载复算包](../ch39-omega-math-replay.zip)

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ed64b5042f08634afeca9f28d9a99c6ff783d44/experiments/ch39-omega-research/replay/ch39-natural-two-source-cp-phase.md
[inverse]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
