# 固定两枚 CKM 锚的共同高度平移与最近零点

固定第 $9{,}246{,}927{,}185$ 与 $17{,}407{,}131{,}733$ 枚正零点，两组素数对 $(29,443)$、$(31,389)$，以及原自然双源的行幂 $(2,1,0)$。取一份等权十九态壳，三档权数 $(6,7,6)$，半步 $h=702.5938195$，双源平方强度比 $x^2=1/24$。存在同一个有理平移

$$
c=1216.2192923+jN,\qquad N=2^{2^m},\quad m=10^{15},\quad 1\le j\le 10^{28},
$$

使得两锚分别在 $\gamma_{n_i}+c-h,\gamma_{n_i}+c,\gamma_{n_i}+c+h$ 读取最近的实际正零点时，四个 1 TeV CKM 角、正向 $J$ 和平方质量差比 $1/2500$ 的相对 $\pm1\%$ 窗同时严格达标。两组源矩阵仍用各自原锚的高度，平移只作用在三个读出目标上。[原连续见证 8b4555a30][shell-fixed]

## 同一个平移量使两组字符同时回返

设 $c_0=1216.2192923$，$L_i=\log(q_i/p_i)$。有理见证的连续相干量为

$$
C_i^*=e^{iL_i c_0}\frac{7+12\cos(L_i h)}{19}.
$$

令 $Q=10^{14}$，把半开单位方形 $[0,1)^2$ 划成 $Q^2$ 个边长 $1/Q$ 的半开格。将 $kN(L_1,L_2)/(2\pi)$ 的分量小数部分放入方形，$k=0,\ldots,Q^2$。有两个不同指标落在同一格，取正指标差 $j$。对两个频率，$jNL_i/(2\pi)$ 离某个整数都严格小于 $1/Q$，故

$$
|e^{iL_i jN}-1|< 2\pi/Q.
$$

同一个差值适用于两锚。这个有限抽屉论证适用于任意两个实频率。

## 每个目标高度的实际零点

冻结声明 $\mathrm{riemannHypothesis}$ 给出所有非平凡零点的临界线位置，并满足 Simonič 定理 1 的 RH 前提。用 Simonič 的显式 $S(t)$ 界与 Brent–Platt–Trudgian 的式 (4)–(5) 及引理 2，在非零点高度有

$$
\mathcal N(t)=F(t)+S(t)+R(t),\qquad
F(t)=\frac{t}{2\pi}\left(\log\frac{t}{2\pi}-1\right)+\frac78,\qquad
|R(t)|\le\frac1{150t}.
$$

对 $t\ge N$，令 $u=\log t$，$Y=(m-1)\,693/1000$。由 $\log2>693/1000>1/2$，有 $u>2^{m-1}>2^{60}>2465\log 10$，以及 $\log u>Y>26$。由于 $u^{0.285}>2^{21/2}>1400$，Simonič 的系数上界 $0.759282+20.1911/(1400\cdot26)$ 小于 $a=19/25$，故 $|S(t)|<a\log t/\log\log t$。[冻结 RH][rh] · [Simonič 定理 1][s] · [Brent–Platt–Trudgian 引理 2][b]

取 $w=10^{-13}$。用左右极限延拓计数误差带，得到开区间 $(t,t+w)$ 的计数为 $\mathcal N_-(t+w)-\mathcal N_+(t)$，其中 $\mathcal N_-$ 和 $\mathcal N_+$ 分别排除和纳入端点的全部解析重数。由 $2\pi<44/7$、$\log(2\pi)<2$、$\log(t+w)<u+1$ 和两端余项绝对值之和小于 $1$，有

$$
\begin{aligned}
\mathcal N_-(t+w)-\mathcal N_+(t)
 &> \frac{7w}{44}(u-2)-\frac{a(2u+1)}{Y}-1\\
 &=u\,B-D,\qquad B=\frac{7w}{44}-\frac{2a}{Y},\quad
 D=1+\frac{14w}{44}+\frac aY .
\end{aligned}
$$

这里 $B=380199999999999559/27719999999999972280000000000000>0$。保留精确的端点损失 $D$，有 $2^{60}B-D>15812$。因此每个这样的开区间至少含 $15{,}813$ 枚计重零点。[既有端点推导 e68ab4161][count] · [本次有理证书][data]

三个目标 $T_{i,k}=\gamma_{n_i}+c+kh$，$k=-1,0,1$，均满足 $T_{i,k}-w>N$，因为 $j\ge1$、$\gamma_{n_i}>0$、$c_0-h>w$。所以每个目标两侧的开区间 $(T_{i,k}-w,T_{i,k})$ 与 $(T_{i,k},T_{i,k}+w)$ 都有实际零点。零点谱局部有限，取最近零点时按计重编号选最小的平局编号，距离严格小于 $w$。同高重复零点的字符相同。每锚三档的读出高度互异，因为 $h>2w$。

## 两个味谱的严格余量

最近零点高度记为 $\widehat T_{i,k}$。相干量取正号字符

$$
\widehat C_i=\frac1{19}\sum_{k=-1}^{1}b_k e^{+iL_i(\widehat T_{i,k}-\gamma_{n_i})},
\qquad (b_{-1},b_0,b_1)=(6,7,6).
$$

用 $|C_i^*|\le1$ 及单位字符的 Lipschitz 界，得到

$$
|\widehat C_i-C_i^*|<2\pi/Q+L_iw
<L_i\left(\frac{44}{7Q}+w\right)<L_i10^{-12}.
$$

中间一步用 $L_i>2(q_i-p_i)/(q_i+p_i)>1$。实部、虚部各自的偏差都在原 Arb 证书的 $L_i10^{-12}$ 余量内。原源矩阵 $S_i=(p_i^{-r(1/2+i\gamma_{n_i})},q_i^{-r(1/2+i\gamma_{n_i})})_{r=2,1,0}$ 与核

$$
K_i=\begin{pmatrix}1/24 & \widehat C_i/\sqrt{24}\\
\overline{\widehat C_i}/\sqrt{24} & 1\end{pmatrix}
$$

直接读出以下严格外包。质量栏为 $2500\lambda_-/\lambda_+-1$，$\lambda_\pm$ 是 $S_iK_iS_i^\dagger$ 的两个正特征值。表中十进端点已向外放宽。[原矩形及共强度复算][shell]

| 锚 | $\theta_{12}$ | $\theta_{23}$ | $\theta_{13}$ | $\delta$ | 质量相对误差 |
| --- | --- | --- | --- | --- | --- |
| 9,246,927,185 | (0.22629262840, 0.22629262843) | (0.04235899954, 0.04235899955) | (0.00383534183, 0.00383534184) | (1.12968060, 1.12968502) | (0.00000002824, 0.00000002843) |
| 17,407,131,733 | (0.22624363142, 0.22624363145) | (0.04314452116, 0.04314452127) | (0.00382227979, 0.00382227985) | (1.16077890, 1.16078300) | (0.0021607277, 0.0021607280) |

## 有限结论与物理边界

两枚锚的共同 $\pm609$ 高度域约为 $[-185.53,185.85]$。此前的 Voronoi 穷举在这个域内排除共同最近零点读出。本构造的三个偏移均远在域外。直接在 $c=c_0$ 舍入时，两锚的质量比相对误差约为 $-4.2143\%$ 和 $+27.9906\%$，且两个角盒均失配。此次证明给出一次共同平移的有限搜索上界，保留同一个 $h$ 和 $x^2$，也保留两个固定锚的源相位。[共同有限域排除][local] · [未平移舍入证书][unshifted]

这里保证的是质量比容差。满足条件的具体 $j$、六个最近零点编号及其最小可行高度仍待定位。抽屉原理与显式计数界足以证明存在性。理想化的壳权、取最近零点的制备规则以及 1 TeV 味盒是物理模型输入。从同一作用得到共同平移、半周 Wilson 角、真空驻定和稳定性仍是第 39 章的开放问题。《OMEGA MATH》中的冻结 RH 依据只用于临界线和条件计数估计。[《OMEGA MATH》的证据边界][omega]

## 复算

在复算目录或解压的复算包中运行。第一条链用 Python 3.12 与 python-flint 0.9.0 从固定源高度和素数重算连续证书及扩大后的矩形。第二条链用 Python 标准库校验该输入的 SHA-256、精确分数和严格余量。两条均应给出逐字节一致的 JSON。

~~~sh
python3 -B ch39-common-three-height-shell.py | diff - ch39-common-three-height-shell.json
python3 -B ch39-fixed-anchor-actual-zero-translation.py | diff - ch39-fixed-anchor-actual-zero-translation.json
~~~

[程序](ch39-fixed-anchor-actual-zero-translation.py) · [精确证书][data] · [复算包](../ch39-omega-math-replay.zip)

[shell]: ch39-common-three-height-shell.md
[shell-fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/8b4555a30/experiments/ch39-omega-research/replay/ch39-common-three-height-shell.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[s]: https://arxiv.org/pdf/2010.13307v2#page=3
[b]: https://arxiv.org/pdf/2009.13791#page=4
[count]: https://github.com/the-omega-institute/trureturing-experiments/blob/e68ab4161/experiments/ch39-omega-research/replay/ch39-effective-local-flavor-tail.md
[data]: ch39-fixed-anchor-actual-zero-translation.json
[local]: ch39-equal-s3-height-ckm.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[unshifted]: ch39-common-three-height-nearest.md
