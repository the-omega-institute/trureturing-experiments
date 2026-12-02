# 等幅素数相位的统计平均与短线 Wilson 角

固定原五座 Dirac 味塔、自旋结构 $0011$、两档普通周期味单态复标量、零标量 VEV 和 $M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$。对每个允许的稳定味联络 $A$，沿 $b=de$、$e=(0,0,1,-1)$ 取周数 $|d|\le1/2$。令 $F_A(d)=[V_A(de)-V_A(0)]/M^4$。沿用同一素数钟的两条等幅反号路径 $P(d,z)=\lambda\Re[z(1-e^{2\pi i d})]$ 与预设 $\lambda=\beta=10^9\,\mathrm{GeV}/M=5\times10^{-8}$。本次取均匀相位的归一化配分积分，以无量纲 $\tau>0$ 定义有效势
$$
H_\tau(d)=F_A(d)-\tau\log\int_{|z|=1}e^{-P(d,z)/\tau}\,d\mathrm{Haar}(z)
         =F_A(d)-\tau\log I_0(2\lambda\sin(\pi d)/\tau).
$$
$\tau=(\mu/M)^4$ 是对该统计模型的尺度选择。物理温度、相位采样和这种尺度关系都需要独立的作用量输入。$H_\tau$ 为偶函数，且 $H_\tau(0)=0$。[原交叉作用、逐实际相位能隙与零温曲率][cross] · [固定场表和实际零点][fixed]

| 采用的 $\tau$ | 所有连续全局极小角 | 固定规范流中的排除 |
| --- | --- | --- |
| $\tau\ge1.17\times10^{-14}$，含 $\mu\in[10^{13},10^{15}]\,\mathrm{GeV}$ 给出的 $[6.25\times10^{-14},6.25\times10^{-6}]$ | 唯一 $d=0$ | $\Delta>0.00118$ |
| $0<\tau\le6\times10^{-20}$，含 $\beta^4=6.25\times10^{-30}$ | $9.27<10^9|d|<73.82$ | $\Delta>0.0035$ |

表中规范流采用 1 TeV 规范中心 $g=(0.467453,0.63811,1.0583)$、整个 1 TeV 顶输入带 $[0.8573,0.8659]$ 及整个规范动量尺度窗 $[10^{13},10^{15}]\,\mathrm{GeV}$。取 $\tau=\beta^4$ 时，此处规范动量尺度仍可在整个原窗内独立选择。排除沿用原共同热权两圈规范和一圈 SM 顶方程，额外势只进入角向选择。把区间界换算成 $M\tau^{1/4}$，低温上端在 $(3.13016,3.13018)\times10^{11}\,\mathrm{GeV}$，高温下端在 $(6.57773,6.57774)\times10^{12}\,\mathrm{GeV}$。两段之间的极小角未分类。[零角全尺度证书 c8376465][zero-flow] · [恢复闭带全尺度证书 39ca25cd][band-flow]

## 全圆、近角及高温

写 $t=|d|$、$x(t)=2\lambda\sin(\pi t)$、$r_0=93.49\times10^{-9}$、$r=4\times10^{-5}$、$L=4.2566196$、$U=33.888472$。原相对势满足 $F_A(0)=F_A'(0)=0$、全圆 $F_A(d)\ge0.0081858d^2$、$F_A''>4.2522$ 于 $[0,r]$、$L<F_A''<U$ 于 $[0,r_0]$。复算以原径向脚本枚举的 122460 个绕行代表为输入，对每个长度箱核对二次矩。零角曲率使用质量衰减下界 $1-\beta^2\pi^2q_*/3$，曲率变差使用直径 $10^6$ 内的四次矩及其外的二次矩尾。全圆界采用九份重家族抵消可能的 Dirac 降幅、第一壳下界及重质量修正。覆叠空间热核支配及固有时归一化来自原证明。[原势与曲率推导][cross] · [全环面势界][mass] · [径向格壳复算][radial]

令 $H_0(t)=F_A(t)-x(t)$。由 $\log I_0(s)\le s$ 得 $H_\tau\ge H_0$。对 $r\le t\le1/2$ 有 $H_0(t)\ge t(0.0081858t-2\pi\lambda)>0$。在 $0<t\le r$，由 $I_0(s)=\sum_{j\ge0}(s^2/4)^j/(j!)^2\le e^{s^2/4}$ 得
$$
H_\tau(t)>t^2(4.2522/2-\pi^2\lambda^2/\tau).
$$
右边在表列高温区间严格为正。在题设 $\tau\ge6.25\times10^{-14}$ 时，熵修正至多 $0.4t^2$。

## 低温与左边界

记 $a=9.27\times10^{-9}$、$b=73.82\times10^{-9}$。对 $s>0$，令 $R(s)=I_0'(s)/I_0(s)$。积分表示给 $R(s)<1$。Bessel 方程给 $R'=1-R/s-R^2$。取 $v(s)=s/(s+2)$，它满足
$$
1-v/s-v^2-v'=3s/(s+2)^2>0 .
$$
零点展开给 $R=s/2+O(s^3)$ 与 $v=s/2-s^2/4+O(s^3)$。若由 $R>v$ 首次相等，该点的 $(R-v)'$ 严格为正，与首次相等矛盾。因此 $R(s)>s/(s+2)$ 对全部 $s>0$ 成立。

对于 $0<t\le a$，$x$ 的凹性给 $x(t)\ge x(a)t/a$ 和 $x'(t)\ge x'(a)>0$。于是
$$
H_\tau'(t)=F_A'(t)-x'(t)R(x(t)/\tau)
<t\left(U-\frac{x'(a)x(a)}{a(x(a)+2\tau)}\right).
$$
复算给 $x(a)(x'(a)/(Ua)-1)/2>6\times10^{-20}$，故右边在低温段严格为负。对 $b\le t\le r_0$，$H_\tau'(t)>Lt-2\pi\lambda>0$。对 $r_0\le t\le r$，也有 $H_\tau'(t)>4.2522t-2\pi\lambda>0$。加上外区正值和 $H_\tau(0)=0$，所有全局极小严格落入 $(a,b)$ 的正负两带。论证逐个固定 $A$，可对每个允许联络独立使用。

在 $[0,r]$ 上 $H_0''>4.2522$。它的正半侧唯一极小 $d_A$ 在 $(0,r_0)$，因为 $H_0'(0+)=-2\pi\lambda$ 而 $H_0'(r_0)>0$。驻点方程和曲率界给
$$
9.27038\times10^{-9}
<\frac{2\pi\lambda\cos(\pi r_0)}{U}<d_A
<\frac{2\pi\lambda}{L}<73.805\times10^{-9}.
$$
由 $I_0(s)=\pi^{-1}\int_0^\pi\exp(s\cos\theta)\,d\theta$，限制到 $0\le\theta\le1/\sqrt{1+s}$ 并用 $\cos\theta\ge1-\theta^2/2$，得 $I_0(s)\ge e^{s-1}/(\pi\sqrt{1+s})$。从而
$$
0\le H_\tau(t)-H_0(t)\le E(\tau)
=\tau\left(1+\log\pi+\tfrac12\log(1+2\lambda/\tau)\right).
$$
若 $t$ 是 $H_\tau$ 的全局极小绝对角，则在近段有 $4.2522(t-d_A)^2/2\le H_0(t)-H_0(d_A)\le E(\tau)$。在 $\tau=\beta^4$ 时，复算给 $|t-d_A|<9.03\times10^{-15}$ 周。此宽度小于零温左端到 9.27 纳周的已证间隔 $3.8\times10^{-13}$ 周。

统一试点取 $t_*=2\pi\lambda/U$。二次上界给 $H_0(t_*)<-1.45\times10^{-15}$。在整个低温区间，$E(\tau)$ 随 $\tau$ 增加，试点加上最大误差仍小于 $-1.45\times10^{-15}$。由 $H_\tau\ge H_0$ 及近角二次下界，极小值大于 $-(2\pi\lambda)^2/(2L)>-1.16\times10^{-14}$。故最低有效角能相对同一联络的零角，乘回 $M^4$ 后处于 $(-1.856\times10^{51},-2.32\times10^{50})\,\mathrm{GeV}^4$。

## 有限均匀相位

用任意旋转的 $K$ 个等距相位及权 $1/K$ 替代积分。对 $K\ge3$，相位项均值为零、范围在 $[-x(t),x(t)]$。Hoeffding 引理给熵修正至多 $x(t)^2/(2\tau)$。因此 $\tau\ge2.33\times10^{-14}$ 时仍只有零角极小，覆盖同一高能尺度窗。

对 $0<\tau\le5\times10^{-27}$ 且 $10^6\le K\le10^{12}$，在任一零温极小 $|d|=d_A$，最近采样点离最佳相位至多 $\pi/K$ 弧度。归一化配分和保留该项后，有限相位自由能比 $H_0(d_A)$ 至多高
$$
x(d_A)\frac{\pi^2}{2K^2}+\tau\log K.
$$
用 $d_A<2\pi\lambda/L$ 和两项各自的最坏 $K$ 端点，复算所得误差小于 $H_0$ 由强凸性给出的两条闭带边界能隙，也小于负试点的余裕。有限相位自由能处处至少为 $H_0$，所以所有极小的绝对角仍落入 $(a,b)$。此低温保证要求给定的 $K$ 范围。更稀疏的相位集合会引入角采样误差，单独的 $\tau\log K$ 只控制相对有限集合最低项的熵修正。

## 算术输入与模型范围

近期的零温计算已经给出同一交叉作用的连续极小角及六枚实际零点的有符号相位能隙。39ca25cd 已覆盖恢复角闭带内的全尺度规范流。本次增加正 $\tau$ 下的两段极小定位、边界误差和有限网格结论，核对范围是公开实验分支的固定基线及上述两份排除证书。[零温比较][cross] · [全尺度闭带][band-flow]

《OMEGA MATH》引用的冻结 RH 声明给出经典非平凡零点的全局临界线位置。32a07d22 中两枚实际匹配编号由全临界带计重与 Hardy $Z$ 异号隔离，各自的 $|d|$ 超过 93 纳周，均在本页两段的极小角之外。实际算术相位 $2^{i\gamma_n}$ 和按 Haar 积分的统计相位各有自己的输入。双钟 Haar 可用于逼近开放角窗，精确命中连续极小角以及有限前缀中的最低编号需要各自的证书。还需由共同作用量确定味联络基线、相位权、角与径向联合稳定性及同减除处方中的相互作用阈值。第 39 章的统一问题仍开放。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限实际编号][fixed] · [原全圆径向结果][radial]

## 复算

在本目录或公开复算包解包目录使用 Python 3.12 和 python-flint 0.9.0。程序核对径向源码摘要，以精确分数枚举绕行矩，用 192 位 Arb 包围曲率、能量、角位移和统计区间。规范排除沿用各自的固定公开复算，入口见表后链接。普通与优化模式的标准输出一致，SHA-256 为 `5779e0057506e1ff5b969d942446edbd7f217b3a235bad74919a49ed27d09af7`。[复算脚本][replay]

~~~sh
python3 -B -O ch39-two-fixed-mass-statistical-prime-phase.py
~~~

[replay]: ch39-two-fixed-mass-statistical-prime-phase.py
[cross]: https://github.com/the-omega-institute/trureturing-experiments/blob/3dbefb870e3f19212926be071a3fc6a6099a5e79/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-prime-clock-cross-action.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[zero-flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/c837646511f50ffa8ce4a56e71502d0f372b0c4a/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[band-flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
