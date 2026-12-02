# CKM 占据闭盒内的 609 真空裁决

对第 9,246,927,185 枚的整个占据闭盒 $\lambda_{\rm pop}\in[0.03853393,0.04022508]$，若 $d_*=-6.815134001655\ldots$ 纳周驻定，零角、镜像和 $+1$ 纳周的能量都严格更低。若 $d_*$ 的导数非零，它已排除在最低点之外。合并已有的两枚自然味谱排除与另一枚的负曲率排除，四枚原规范候选均不能在这个耦合中同时给出自然双素数 CKM 谱和全局最低点。[CKM 占据闭盒][density] · [逐号味筛][fit] · [有向证书][data]

## 同一联络的能差

固定实际高度 $\gamma$、素数对 $(29,443)$、复钟绝对相位、原光滑 C5 Serre 联络 $A(u)$ 和参考质量 $M_0=2\times10^{16}\,\mathrm{GeV}$。沿 $e=(0,0,1,-1)$ 以周为单位记 $d$，物质相对能量为 $F_A(d)=[V_A(de)-V_A(0)]/M_0^4$。原五塔、自旋 $0011$、两档共 168 个周期复标量分量和零 VEV 的物质项沿此线为偶函数。温比为 $29/21$，$\epsilon=m/M_0=1/20000000$。占据 $\lambda_{\rm pop}=K_{11}/\operatorname{Tr}K$ 来自拟合味盒的核 $K$。令
$$
b=z_q+\lambda_{\rm pop}(z_p-z_q),\quad z_j=e^{i\gamma\log j},\quad
\xi(d)=b\frac{e^{2\pi i d}-1}{\epsilon},\quad
L(d)=N^{-1}\log\mathbb E_0 e^{N\Re(Y\xi(d))},\quad
H_A(d)=F_A(d)-\epsilon^2L(d).
$$
这里 $N=21\cdot609$，$|Y|\le1$。完整有限配分函数用原壳权 $7,6,6$，取第 29 次幂装载多项式的第 $N$ 系数，除以零倾斜时该系数。候选导数用同一配分函数的原矩卷积。[原矩与配分计算][moments] · [等权真空比较][equal]

设 $t=-d_*$，$g=ib e^{2\pi i d_*}$。驻定条件是 $F_A'(t)/t=K_{\rm req}$，其中 $K_{\rm req}=2\pi\epsilon\,\mathbb E_{\xi(d_*)}[\Re(Yg)]/d_*$。公开的 C5 界给出 $|F_A''(r)-F_A''(0)|\le D=2.46\times10^{-8}$ 在 $|r|\le93.49$ 纳周成立。以同一原界在 $[0,t]$ 求更紧的 $D_t$，积分得 $|F_A''(0)-K_{\rm req}|\le D_t$。再从 $t$ 积分得
$$
\left|H_A(s)-H_A(d_*)-\frac{s^2-t^2}{2}K_{\rm req}
+\epsilon^2[L(s)-L(d_*)]\right|
\le \tfrac12(D+D_t)(|s|-t)^2 .
$$
镜像 $s=t$ 的物质能量精确相消。零角用 $L(0)=0$，且原壳期望 $\mathbb E_0Y=1/19$ 给出 $H'_A(0)=2\pi\epsilon\Im b/19$。[C5 曲率界][curvature]

## 占据响应与有向能差

把闭盒在精确中点 $0.039379505$ 切成两个闭段。每段在左右端和中点重算候选矩和试探配分。若 $f$ 凸，端点弦 $C_f$ 的差 $C_f-f$ 非负且凹，故全段弦差至多为中点弦差的两倍。该界适用于仿射倾斜量上的 $\log Z$。

候选投影写作 $g=g_0+(\lambda_{\rm pop}-0.039379505)g_1$。正观测 $A_i=1+\Re(Yg_i)$ 的 $\log(Z\,\mathbb E A_i)$ 也凸。减去 $\log Z$ 的弦余项即得 $\log\mathbb E A_i$ 的弦余项。指数化时计入指数函数对弦的凸性余项。线性占据因子乘投影均值时，再计入两仿射因子乘积的弦余项，其系数为 $-\theta(1-\theta)(\lambda_R-\lambda_L)$ 乘端点均值差，其中 $\theta$ 为占据段内坐标。先用同一个 $\theta$ 把 $K_{\rm req}$ 和两处配分的端点值组合成能差弦，再加各余项和物质漂移，得整段能差。试探配分的倾斜球误差用 $L$ 的 1-Lipschitz 界包住。[有向计算][code]

表中能量为驻定条件下的 $H_A(s)-H_A(d_*)$，等价于未归一能差以 $10^{-18}M_0^4$ 为单位。曲率对以周计的角求导。

| 同联络试探角（纳周） | 全占据盒能差（$10^{-18}$） |
| ---: | ---: |
| $0$ | [-6.236484, -6.021091] |
| $+6.815134001655\ldots$（镜像） | [-3.375189, -3.357257] |
| $+1$ | [-8.290683, -8.068621] |
| $+10.4$ | [41.559027, 41.939471] |
| $+10.5$ | [43.582713, 43.977714] |
| $+10.65$ | [46.709664, 47.126864] |
| $-93.49$ | [35309.209869, 35352.225485] |
| $+93.49$ | [38943.819859, 39006.851821] |

零角导数严格为负，$+10.5$ 纳周比候选高，而零角比候选低。连续性将 $[0,10.5]$ 纳周的一个最低点放到开区间内，$+1$ 纳周给出该最低能量的上包。镜像沿同一联络和同一复钟的短线变分。其物质项相消，表中的镜像能差也适用于非驻定的候选。改变零点编号、味核或联络属于不同的比较。

第 17,407,131,733 枚的实际占据窗内，驻定时短线曲率严格为负。第 8,533,062,591 和 11,261,467,729 枚的自然双素数 CKM 条件已在原四角闭盒内排除。第 9,246,927,185 枚的实际精确刚度决定它是否驻定，整片全局排除覆盖两种情况。[全占据曲率][density] · [逐号味筛][fit]

冻结 RH 的 D5.S3.Zeros.GRH.riemannHypothesis 给出非平凡零点的临界线位置。程序从固定有理外区间重数全带零点，从有理内区间的 Hardy 异号包住实际高度，再用同一高度计算相位和角。占据与能差是给定物理模型下的有限结论。原作用如何产生味核、路由与零点选择，以及规范、质量和质子通道如何在同一真空匹配，仍是开放问题。[冻结 RH][rh] · [OMEGA MATH 的证据边界][omega]

## 复算

在复算目录或解压的复算包中使用 Python 3 和 python-flint 0.9.0。计算用 256 位 Arb。JSON 以 $10^{24}$ 为能量分母向外取整，并保存每段所需刚度、条件零角刚度、配分差和能差。

~~~sh
python3 -B -O ch39-ckm-density-609-vacuum.py --compare ch39-ckm-density-609-vacuum.json
~~~

[density]: ch39-ckm-density-609.md
[fit]: ch39-natural-coherent-two-prime-five-zeros.md
[curvature]: ch39-c5-serre-curvature.md
[moments]: ch39-actual-phase-609-stiffness.md
[equal]: ch39-flavor-pair-609-vacuum.md
[code]: ch39-ckm-density-609-vacuum.py
[data]: ch39-ckm-density-609-vacuum.json
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
