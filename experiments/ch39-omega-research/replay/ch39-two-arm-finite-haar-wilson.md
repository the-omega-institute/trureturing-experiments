# 两臂素数相位的有限 Haar 积分选择四枚内支 Wilson 角

固定原五座 Dirac 味塔、自旋 \(0011\)、七行两档普通周期味单态复标量、零标量 VEV 和 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。对每枚实际零点固定其首钟选择的联络 \(A=A(u_n)\)，沿 \(b=de\)、\(e=(0,0,1,-1)\) 变动 Wilson 角，约定 \(t=|d|\in[0,1/2]\) 以周计。原相对势 \(F_A(d)=[V_A(de)-V_A(0)]/M^4\) 为偶函数。保留 fdaa33dc 预定的 \(\lambda=5\times10^{-8}\)，把同一素数相位 \(x\in\mathbb T\) 的两臂干涉项 \(P(d,x)=\lambda\Re[e^{2\pi i x}(1-e^{2\pi i d})]\) 按 Haar 积分。四枚低、中支零点各有唯一 \(\tau>0\) 使自身实际角驻定，曲率严格为正，且该角是固定 \(A\) 时唯一的全圆最小绝对角。有号圆周有两个极小点 \(\pm t\)。两枚外支在每个 \(\tau>0\) 上都有严格的向零降能方向。[原干涉项和六角证书][arms] · [原场表和外支证书][outer] · [复算][replay]

## 有限相位积分

以归一化能量为 \(\tau\) 的单位。指数权的有效逆能量系数是 \(1/\tau\)。\(\tau\) 是统计模型的能量尺度，实测温度和它的关系没有模型输入。写 \(a(t)=2\lambda\sin(\pi t)\)、\(b(t)=a'(t)=2\pi\lambda\cos(\pi t)\)。两臂共用同一个 \(x\)，而 \(x\) 和连续角坐标 \((u,d)\) 独立。旋转积分变量给出
\[
\begin{aligned}
Z_\tau(A,d)&=\int_0^1 e^{-[F_A(d)+P(d,x)]/\tau}\,dx
       =e^{-F_A(d)/\tau}I_0(a(t)/\tau),\\
H_\tau(t)&=-\tau\log Z_\tau(A,d)=F_A(t)-\tau\log I_0(a(t)/\tau).
\end{aligned}
\]
积分用归一化 Haar，故 \(H_\tau(0)=0\)。在 \(0<t<1/2\) 记 \(s=a(t)/\tau\)、\(R(s)=I_1(s)/I_0(s)\)。则
\[
H_\tau'(t)=F_A'(t)-b(t)R(s).
\]
在密度与 \(e^{s\cos\theta}\) 成比例的圆周上，\(R\) 是 \(\cos\theta\) 的平均，\(R'\) 是其严格正的方差。\(R(0)=0\)，且 \(s\to\infty\) 时测度集中到 \(\cos\theta=1\)，所以 \(R(s)\uparrow1\)。对任意固定内支角 \(t_0\)，\(a(t_0)/\tau\) 随 \(\tau\) 连续严格地从 \(+\infty\) 降到零。因此当且仅当 \(r=F_A'(t_0)/b(t_0)\in(0,1)\) 时，存在唯一的正尺度 \(\tau=a(t_0)/R^{-1}(r)\)。

## 六个严格数值区间

在 \(0<t\le d_*:=93.49\times10^{-9}\) 上，8c908aef 的固定联络曲率界积分给出 \(4.2566196<F_A'(t)/t<33.888472\)。对下表的每个逆 Bessel 区间 \((s_l,s_u)\)，Arb 严格验证 \(R(s_l)<4.2566196\,t/b(t)\) 和 \(R(s_u)>33.888472\,t/b(t)\)，计算覆盖实际角的整个有理包围。由 \(a/s_u<\tau<a/s_l\) 得所列开区间。曲率按 \(M^4\) 归一化，角变量以周计。[原曲率与热核主控][curvature] · [有限零点和匹配编号][six] · [复算][replay]

| 正零点编号 | 所需 \(r\) | \(s=a/\tau\) | \(10^{15}\tau\) | 驻点的 \(H_\tau''(t_0)\) |
| ---: | ---: | ---: | ---: | ---: |
| 11261467729 | (0.029953, 0.238468) | (0.0599329, 0.4911744) | (1.413970, 11.588062) | (0.00381, 1.946) |
| 17407131733 | (0.030101, 0.239648) | (0.0602298, 0.4937550) | (1.413542, 11.588016) | (0.00385, 1.966) |
| 8533062591 | (0.092308, 0.734904) | (0.1854095, 2.2504680) | (0.951053, 11.543719) | (0.03632, 20.049) |
| 9246927185 | (0.092339, 0.735152) | (0.1854726, 2.2523298) | (0.950587, 11.543687) | (0.03634, 20.064) |
| 1665780304 | (1.26522, 10.07289) | | | |
| 2852211511 | (1.26570, 10.07674) | | | |

对最后两枚，\(H_\tau'(t_0)>8.332\times10^{-8}\) 和 \(H_\tau'(t_0)>8.347\times10^{-8}\) 分别对每个 \(\tau>0\) 成立。六枚的原规范容差来自三对固定能标，沿用它要求附加相位积分的作用独立于原规范跑动。39ca25cd 排除的完整恢复角带从 \(9.27\times10^{-9}\) 周开始，四个有限 \(\tau\) 的内支驻点均在该带下方。[闭带全尺度排除][band]

## 曲率

原绕行展开的每项写成 \(B_{rw}(\cos(\kappa t)-1)\)，其中 \(\kappa=2\pi q_r(w_3-w_4)\)。它对 \(F''(t)-F'(t)/t\) 的贡献为 \(-B_{rw}\kappa^2(\cos(\kappa t)-\operatorname{sinc}(\kappa t))\)，约定 \(\operatorname{sinc} y=\sin(y)/y\)。近壳用
\[
|\cos y-\operatorname{sinc}y|
\le \int_0^1|\cos y-\cos(vy)|\,dv
\le y^2/3,
\]
其中第二步在 \(v\) 上积分，并用 \(|\sin(vy)|\le v|y|\)。远壳用 \(2\)。取直径截断 \(J=10^6\)、源场表矩 \(W_2=2214\)、\(W_4=40518\) 和每壳计数 \(20j^3+10j\)。近壳为原 \(F''(t)-F''(0)\) 界的 \(2/3\)，远壳不变。由此得到 \(0<t\le d_*\) 上的统一误差 \(\lvert F_A''(t)-F_A'(t)/t\rvert<1.66\times10^{-8}\)，以及 \(\lvert F_A''(t)-F_A''(0)\rvert<2.46\times10^{-8}\)。[绕行系数与近远壳原式][shell] · [复算][replay]

圆周上对 \(\sin\theta\,e^{s\cos\theta}\) 积分其导数，得 \(\mathbb E_s[\sin^2\theta]=R/s\)，故 \(R'=1-R/s-R^2\)。令 \(D(s)=R(s)-sR'(s)=2R(s)-s(1-R(s)^2)\)。事实上 \(R''<0\) 对所有 \(s>0\) 成立。原点级数 \(R(s)=s/2-s^3/16+O(s^5)\) 给出近零的负号。若 \(R''\) 有第一个正零点，那里由一次求导有 \(2R R'=D/s^2>0\)，再求导得到
\[
R'''=2R'/s^2-2R/s^3-2(R')^2
     =-2D/s^3-2(R')^2<0.
\]
这与从左侧负值首次到零矛盾。因此 \(D'(s)=-sR''(s)>0\)，而 \(D(0)=0\)。证书在每枚的 \(s_l,s_u\) 上用 Arb 直接包围 \(D\)，由单调性覆盖整段。尤其在最小的 \(s_l=0.0599329\) 已有严格正值。

在驻点，由 \(F'_A=bR\) 得
\[
H_\tau''=F_A''-\frac{F_A'}{t}
  +\frac{b}{t}\big[D(s)+(1-bt/a)sR'(s)\big]+\pi^2 a R(s).
\]
写 \(x=\pi t\)。在此小角域 \(0<1-bt/a=1-x\cot x\le x^2\)，因为 \(x\cot x\ge\cos x\ge1-x^2/2\)，而 \(\sin x-x\cos x>0\)。又 \(0<sR'<R<1\)。将 \(F_A''-F_A'/t\) 的两侧误差和两个非负几何项合并，得到表中严格曲率区间。此导数也等于相应有号 \(d\) 方向的二阶导数。

## 固定联络上的全圆比较

对某枚内支取其唯一的 \(\tau\)，写 \(t_0\) 为已认证的实际绝对角。定义 \(Q(t)=b(t)R(a(t)/\tau)/t\)、\(M_A(t)=F_A'(t)/t\)、\(g(t)=M_A(t)-Q(t)\)，于是 \(H_\tau'(t)=tg(t)\) 且 \(g(t_0)=0\)。在 \(0<t<1/2\) 上
\[
-t Q'(t)=\frac{b(t)}t\left[D(s)+(1-bt/a)sR'(s)\right]+\pi^2 a(t)R(s)
\ \ge\ \frac{b(t)}tD(s)>0 .
\]
每枚有 \(t_0>2.21\times10^{-9}\) 和 \(\tau<1.16\times10^{-14}\)。因此在 \(t_0/2\le t\le d_*\) 有 \(s>0.029\)。Arb 计算 \([b(d_*)/d_*]D(0.029)-1.66\times10^{-8}>10^{-5}\)，故 \(t g'(t)>10^{-5}\)。这给出 \(t_0/2\le t<t_0\) 上的负斜率和 \(t_0<t\le d_*\) 上的正斜率。还给出 \(g(t_0/2)<-10^{-5}\log2\)。在更小的 \(t\) 上，\(Q(t)\ge Q(t_0/2)\)，而 \(|M_A(t)-F_A''(0)|<2.46\times10^{-8}\)，所以 \(g(t)\) 仍严格为负。

在 \(d_*\le t\le4\times10^{-5}\)，原近远壳曲率界在 \(4\times10^{-5}\) 处仍给出 \(F_A''(t)>4\)。又 \(F_A'(d_*)>4.2566196\,d_*>2\pi\lambda\)，故该段 \(H_\tau'>0\)。再远处用 \(I_0(s)\le e^s\)、\(\sin(\pi t)\le\pi t\) 和原全圆下界 \(F_A(t)\ge0.0081858t^2\)，得到 \(H_\tau(t)\ge0.0081858t^2-2\pi\lambda t>0\) 对 \(t\ge4\times10^{-5}\) 成立。\(H_\tau(t_0)<H_\tau(0)=0\)，所以这一比较覆盖整个短线圆。结论的变分域是单个固定 \(A\) 的 Wilson 短线。[全圆能量下界][gap] · [曲率扩大区间的原证书][arms]

## 算术平均与模型范围

《OMEGA MATH》引用的冻结 RH 给出经典非平凡零点的全局临界线位置。基于该声明和其余书面算术输入，公开的联合等分布给出 \((u_n,d_n,x_n)\) 按实际编号重数取平均的乘积 Haar 极限，其中 \(x_n=\gamma_n\log 2/(2\pi)\bmod1\)。归一化分母为 \(N(T)\) 或前缀实际计重编号数。有限六编号的角证书另用全临界带计数差一及 Hardy \(Z\) 异号。它们各自的真实 \(x_n\) 都是一个确定相位。[联合 Haar 与高度归一的区别][prime] · [《OMEGA MATH》][omega] · [冻结 RH][rh]

固定连续变量 \(u,d\) 时，乘积 Haar 的自然条件分布对 \(x\) 为均匀分布。按实际零点复现此条件积分，可先在预设的正体积 \((u,d)\) 窗内用窗内的计重编号数归一，再在编号数取极限后缩窗。对连续相位核，这给出同一点的相位积分。精确固定某一 \(A(u_n)\) 或某一编号，等分布只提供这种缩窗陈述。对 \(\log Z_\tau\)，应先平均指数权，再取对数。若衡量整个序列的配分，还须积分保留的 \(u,d\) 及相应联络权重。此前把相位固定到真实素数钟或在自由相位上求最小的实验，计算的是各自的能量和驻定条件。这里比较的是有限 \(\tau\) 的边缘自由能。[真实相位驻定证书][arms] · [自由相位极小证书][free]

同一 \(\lambda\) 用于四枚。每个 \(\tau\) 由该枚实际角反解，现有区间重叠，未判定四者是否相等。共同作用若预先固定 \(\tau\)，还须由该作用确定有效权、味联络基线、径向及混合稳定性，以及附加项对质量、标量 VEV 和有质量相互作用阈值的反馈。590c3795 的正壳前缀属于原模型的径向证据。本实验没有比较不同联络的绝对能量。固定尺度的有限规范容差仍留下两个独立规范差严格同时为零的问题。[原径向证书][radial] · [闭带规范证书][band]

## 重放

在本目录或下载包解压根目录以 Python 3.12.13、python-flint 0.9.0 运行。程序核对固定公开依赖的 SHA-256，重放有理曲率证书、六枚实际编号的 Arb 隔离以及 Bessel 端点和全部严格比较。普通与 `-O` 模式均退出 0，标准错误为空，标准输出 SHA-256 同为 `ea287a88eff28c035ade639206d0b347552cad8da249d21d1b6ae3ba357ae2d0`。

~~~sh
python3 -B -O ch39-two-arm-finite-haar-wilson.py
~~~

[replay]: ch39-two-arm-finite-haar-wilson.py
[arms]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdaa33dc/experiments/ch39-omega-research/replay/ch39-native-clock-interference-stationarity.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813c/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/8347fe75/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-absolute-vacuum-gap.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c3795/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a10/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[free]: ch39-two-fixed-mass-prime-clock-cross-action.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
