# 固定实际双素数复钟的同联络真空比较

第 9,246,927,185 枚的实际差钟给出 $d_*=-6.815134001655\ldots$ 纳周。固定原光滑 Serre 联络 $A(u)$、参考质量 $M_0=2\times10^{16}\,\mathrm{GeV}$ 和等权实际素数复钟 $(29,443)$。若该联络在 $d_*$ 驻定，Arb 认证 $+10.5$ 纳周的能量更低。无论驻定等式是否成立，$d_*$ 都不能是自由连续 Wilson 短线的全局最低点。若等式成立，它沿原短线仍是严格局部极小。[原配对和短线证书][pair] · [有向证书][data]

这里的 \(+10.5\) 纳周是在固定 \(A,\gamma\) 与场表后独立变动 \(d\) 的试探角。在原中支固定能标 \(t=\log(\mu/1\,\mathrm{TeV})=26.6508\) 处，对整个顶输入带 \(y_t\in[0.8573,0.8659]\)，该试探角的逆耦合极差严格大于 \(0.08504126\)，而实际候选的极差小于 \(0.000309079\)，共同有限格误差小于 \(4\times10^{-8}\)。试探角超出该固定尺度的 \(10^{-3}\) 规范容差，故这项降能证书单独不能判断规范约束下的最低点。若候选驻定，同一联络上另有闭环带 \(6.718\le10^9|d|\le6.900\) 的严格最低证书。[原规范流][gauge] · [闭环带、固定尺度子集与复算][annulus]

## 固定相位与镜像

物质项 $F_A(d)=[V_A(de)-V_A(0)]/M_0^4$ 沿 $e=(0,0,1,-1)$ 为偶函数。场表沿用原五塔、自旋 $0011$、两档共 168 个周期复标量分量和零 VEV。取 $\lambda=1/20000000$、$b=(29^{+i\gamma}+443^{+i\gamma})/2$。将同一 $\gamma$ 和同一 $b$ 用于每个试探角。令 $N=21\cdot609=12789$，$Y$ 为 29 汇的标记加权壳复荷。归一能量为
$$
\xi(d)=b\frac{e^{2\pi i d}-1}{\lambda},\qquad
L(d)=N^{-1}\log\mathbb E_0 e^{N\Re(Y\xi(d))},\qquad
H_A(d)=F_A(d)-\lambda^2L(d).
$$
$L$ 使用壳权 $7,6,6$ 的完整 609 有限配分函数。Arb 在每个试探角计算正系数装载多项式的 29 次幂并取 $N$ 次系数。候选处用另一种卷积核对迹并计算矩。导数取带号角 $d$，于是 $G=i b e^{2\pi i d}$，$\xi'=2\pi G/\lambda$，$G'=2\pi iG$。所需刚度 $K=\lambda^2L'(d_*)/d_*$ 约为 $12.292077918$。[原装载迹与同汇、异汇矩][pair]

令 $t=|d_*|$。偶性使原项逐项消去，故 $H_A(d_*)-H_A(t)=\lambda^2[L(t)-L(d_*)]$。归一能差约为 $-1.892469081\times 10^{-18}$，候选比镜像低。指定平坦壁同样适用该等式。该壁在 $d_*$ 的带号斜率约为 $-4.034910095\times10^{-8}$，且 $H_{\rm flat}(0)-H_{\rm flat}(d_*)$ 落在 $[-125.579361,-125.579360]\times10^{-18}$。[平坦壁曲率][wall] · [有向证书][data]

## 从驻定等式积分到竞争极小

在 $[-93.49,93.49]$ 纳周内，已有 $|F_A''(s)-F_A''(0)|<D=2.46\times10^{-8}$。若 $d_*$ 驻定，偶性给出 $F_A'(t)=Kt$。令 $D_t$ 为原程序的逐角漂移上界，在 $[0,t]$ 上成立。先从零积分得 $|F_A''(0)-K|\le D_t$，再从 $t$ 积分两次得
$$
\left|F_A(s)-F_A(d_*)-\tfrac12K(s^2-t^2)\right|
\le \tfrac12(D+D_t)(|s|-t)^2.
$$
误差在等模角处为零，在邻近幅值处按距离平方缩小。驻定等式是对该号实际联络的必要条件，逐角漂移界对整个原光滑联络族成立。[循环等变曲率证书][curvature]

下表各行均为试探角或区间最低点减去候选，能量单位为 $10^{-18}M_0^4$。

| 同一光滑联络的比较位置 | 驻定条件下的有向能差 |
| --- | ---: |
| 零角 | [11.912903, 11.912905] |
| $+10.4$ 纳周 | [−5.524211, −5.524209] |
| $+10.5$ 纳周 | [−5.537254, −5.537253] |
| $+10.65$ 纳周 | [−5.526150, −5.526148] |
| $[10.4,10.65]$ 纳周内的最低点 | [−5.621215, −5.537253] |

竞争极小落在 $(10.4,10.65)$ 纳周，因为闭区间两端均比内部的 $10.5$ 纳周更高。要下包该区间的极小能差，沿 $\xi(a_{\rm ang})$ 和 $\xi(b_{\rm ang})$ 的弦用 $\log Z/N$ 的凸性，沿弧用 $|Y|\le 1$ 得到它关于 $\xi$ 的 1-Lipschitz 界。弧与弦的距离至多为 $|b|(2\pi)^2(b_{\rm ang}-a_{\rm ang})^2/(8\lambda)$，其中 $a_{\rm ang}$、$b_{\rm ang}$ 是以周计的端点。将弦给出的仿射上包与物质二次下包相减，取该二次式的最小值。上包来自 $10.5$ 纳周的试探值。该区间给出至少一个局部极小，并给出其中最低值的有向区间。[复算][code] · [有向证书][data]

候选处的条件二阶导数约为 $1.413686$。在 $d_*\pm0.00002$ 纳周内，$\xi$ 与 $G$ 的偏差分别至多为 $2\pi|b|\varepsilon/\lambda$ 和 $2\pi|b|\varepsilon$，其中 $\varepsilon$ 以周计。两 Gibbs 权的归一密度比位于 $[e^{-2N|\Delta\xi|},e^{2N|\Delta\xi|}]$。方差是对常数中心取下确界的均方偏差，故在同一观测量上乘相应的两侧密度界，再用标准差的三角不等式计入 $G$ 的变化。连同条件物质曲率界，得整段 $H_A''>0.706758913$。这给出严格短线局部极小的充分邻域。实际光滑联络的驻定值及其他方向的局部稳定性仍需各自的读数。[有向证书][data]

## 算术范围与重放

冻结 RH 的 `D5.S3.Zeros.GRH.riemannHypothesis` 给出非平凡零点的临界线位置。本次复算在原封存外盒重计全带端点，在内盒核对 Hardy 异号，从同一个高度盒推出两只复钟。有限算术证书确定这枚零点及相位的包围。冻结配分函数、物质场表和曲率界属于指定物理模型。由原作用独立导出路由荷、零点选择及精确规范交汇，仍属开放问题。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega]

在复算目录或下载包的解压目录，用 Python 3.12 与 python-flint 0.9.0 重放并逐字段比较。[下载包][archive]

~~~sh
python3 -B -O ch39-flavor-pair-609-vacuum.py --compare ch39-flavor-pair-609-vacuum.json
~~~

[gauge]: ch39-three-scale-reflected-zero-pairs.md
[annulus]: ch39-flavor-pair-609-annulus.md
[pair]: ch39-flavor-pair-609.md
[curvature]: ch39-c5-serre-curvature.md
[wall]: ch39-serre-integer-wall-haar-curvature.md
[code]: ch39-flavor-pair-609-vacuum.py
[data]: ch39-flavor-pair-609-vacuum.json
[archive]: ../ch39-omega-math-replay.zip
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
