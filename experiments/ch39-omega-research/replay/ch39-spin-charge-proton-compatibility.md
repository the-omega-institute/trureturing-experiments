# 保留标准模型电荷时的 Spinᶜ 指标与 QQQL 选择定则

在闭光滑定向四维流形上，用同一 $G=S(U(3)\times U(2))$ 规范联络和五个左手表示比较第 39 章第二、三问。把 Spinᶜ 行列式及其变换律绑定为弱块行列式的 $k$ 次幂，且只允许用原群的整字符修正各表示。**保留全部原超荷恰要求 $k$ 为偶数，每个表示的补偿字符唯一，且把指标还原为普通自旋指标。** 奇数 $k$ 的已知三代指标构造因此无法兼顾原电荷。另加独立的、三代荷表相同的连续 $U(1)_X$ 时，若没有额外带弱荷的手征费米子贡献且 $SU(2)^2 U(1)_X$ 局域反常系数为零，单个 $QQQL$ 的连续 $X$ 荷必为零。[共同 Spinᶜ 指标的已有构造](ch39-spin-c-common-determinant.md) · [离散剩余的已有构造](ch39-flavor-remnant-proton-selection.md)

## 原群字符与半行列式

用 $(V,W)$ 记秩三、秩二定义丛，令 $\chi=\det W$ 表示原群的弱块行列式字符及其关联线，$x=c_1(W)$。因 $\chi$ 满射且核 $SU(3)\times SU(2)$ 无连续一维字符，所有 $G$ 字符都是 $\chi^m$，$m\in\mathbb Z$。用覆盖
$$
\pi(A,B,t)=(t^{-2}A,t^3B),\qquad
\ker\pi=\langle(\omega_3 I_3,-I_2,\zeta_6)\rangle ,
$$
其中 $\zeta_6=e^{2\pi i/6}$、$\omega_3=\zeta_6^2$。该核由 $A=t^2I_3$、$B=t^{-3}I_2$、$t^6=1$ 得出。沿 $t$ 圆，$\chi=t^6$，超荷归一为 $q=6Y$。若 $a$ 为色三重性、$b$ 为弱中心奇偶，普通表示下降至 $G$ 当且仅当 $2a+3b+q=0\bmod 6$。五个原表示如下。[普通自旋下的五个关联丛](ch39-sm-five-index-image.md)

| 左手场 | 关联丛 | $a$ | $b$ | $q$ |
| --- | --- | ---: | ---: | ---: |
| $Q$ | $V\otimes W$ | $1$ | $1$ | $1$ |
| $L$ | $W^*$ | $0$ | $1$ | $-3$ |
| $u^c$ | $\Lambda^2V$ | $-1$ | $0$ | $-4$ |
| $d^c$ | $V^*$ | $-1$ | $0$ | $2$ |
| $e^c$ | $\det W$ | $0$ | $0$ | $6$ |

固定行列式线为 $\chi^k$，即 $d=kx$，并由同一规范联络诱导行列式联络。联合提升群为
$$
H_k=\{([s,z],g)\in\mathrm{Spin}^c(4)\times G:z^2=\chi(g)^k\}.
$$
旋量由 $[s,z]$ 作用为 $z$ 乘通常的自旋作用。覆盖 $(s,A,B,t)\mapsto([s,t^{3k}],\pi(A,B,t))$ 的核由
$$
\big((-1)^k,\omega_3 I_3,-I_2,\zeta_6\big)
$$
生成。因为在 $\pi$ 的生成元上 $t^{3k}=(-1)^k$，该符号由自旋中心抵消。每个原表示 $R$ 再张量 $\chi^{m_R}$ 后，全旋量的整数中央荷为
$$
q'_R=q_R+3k+6m_R .
$$
在色、弱表示固定时，内部作用对 $\ker\pi$ 生成元的相位为 $\zeta_6^{\,2a_R+3b_R+q'_R}=(-1)^k$。偶数 $k$ 时它本身下降至 $G$。奇数 $k$ 时，它作为内部作用下降至 $\pi$ 的三阶子核对应的二重覆群
$$
\widetilde G_k=\{(z,g):z^2=\chi(g)^k\},
$$
而全旋量下降至 $H_k$。对奇数 $k$，覆群可以用 $\widetilde G_1$ 表示，映射为 $(z,g)\mapsto(z\chi(g)^{-(k-1)/2},g)$。这是群字符层面的限制，具体背景上行列式线可开平方也无法改变覆盖核上的相位。[行列式与规范联络的联合提升](ch39-spin-c-common-determinant.md#行列式字符提升与费米子规范作用)

原群的中心由 $(t^{-2}I_3,t^3 I_2)$ 参数化，其逆坐标是两块标量的乘积。唯一非单位中心对合 $t=-1$ 只给 $Q,L$ 负号。更一般地，$q_{d^c}-q_Q=1$，若某个中心元在这两场上都取 $-1$，其比值迫使 $t=1$，从而两个相位都为 $+1$。因此无法用原 $G$ 的颜色弱中心组合充当全体费米子宇称。这与 $\widetilde G_k$ 中投到原群单位元的核符号不同。

逐场解 $q'_R=q_R$ 得 $m_R=-k/2$。这个等式必须在整字符格中成立，故解恰为 $k=2m$ 且各场统一张量 $\chi^{-m}$，包含 $k=0$ 的平凡补偿。即使只检查 $QQQL$ 的合计中央荷，也会漏掉逐场条件。合计偏移为 $12k+6(3m_Q+m_L)$，任意 $k$ 都可让合计偏移为零，例如取 $m_Q=0,m_L=-2k$。奇数 $k$ 时每个场仍有不可取消的覆盖核符号与超荷偏移。

## 补偿后的三代障碍

存在联合提升要求 $w_2(TM)=d\bmod2$. 当 $k=2m$ 时，$w_2(TM)=0$。具体给定联合提升后，以 $\chi^m$ 的半行列式作用从 Spinᶜ 提升中分离出一个 Spin 提升，群上的映射取 $([s,z],g)\mapsto([s,z\chi(g)^{-m}],g)$，其中旋量侧已落入 $\ker\det=\mathrm{Spin}(4)$。指标式中同样有
$$
\widehat A(TM)e^{d/2}\operatorname{ch}(R\otimes\chi^{-m})
=\widehat A(TM)\operatorname{ch}(R).
$$
置 $\Delta=I_{e^c}-I_{u^c}+I_{d^c}$，各 $I$ 是计入全部颜色和弱权的复手征指标。对应虚表示的秩为 $1$，四次 Chern 特征项相消，故 $\Delta=\widehat A[M]\in 2\mathbb Z$。偶性来自闭自旋四维上未扭曲半旋量的四元数结构，在 $T^4$ 上更有 $\Delta=0$。共同三代目标 $(18,6,9,9,3)$ 要求 $\Delta=3$，所以在保荷条件下重现原障碍。[三个弱单态的公式与偶性](ch39-sm-singlet-spin-index.md) · [五指标整数像](ch39-sm-five-index-image.md)

作为对照，未补偿的奇数 $k$ 构造可用 $(S^2\times S^2)\#24\,\overline{\mathbb{CP}}^{\,2}$，取特征类 $x=2e+6f+\sum h_j$，其中 $e\cdot f=1$、$e^2=f^2=0$、$h_j^2=-1$，各块正交。于是 $x^2=0$、$\sigma=-24$、$d^2=dx=0$，而未扭曲 Spinᶜ 指标为 $(d^2-\sigma)/8=3$。取两规范丛第二陈数为零便给出三个秩向量。此例用上节的联合提升时，旋量有共同的超荷偏移 $3k$。若独立选择 Spinᶜ 线及联络，使其在 $G$ 变换下保持独立，则属于另一类背景，本节的整字符补偿条件只适用于绑定了变换律的情形。[奇数 $k$ 的已有见证与独立 Spinᶜ 背景](ch39-spin-c-common-determinant.md)

## 独立连续 U(1) 的必要条件

令 $X_R$ 为独立紧 $U(1)_X$ 的左手场荷，三个世代取同样的荷。归一为 $2T(\mathbf2)=1$。单代中，$Q$ 的每种颜色给一个弱双重态，$L$ 给一个，三个弱单态的 Dynkin 指数为零。无额外带弱荷的手征费米子贡献时，混合三角系数和局域算符荷分别为
$$
\mathcal A_{SU(2)^2X}=3(3X_Q+X_L),\qquad
X(QQQL)=3X_Q+X_L .
$$
连续局域反常相消给出实数等式 $\mathcal A_{SU(2)^2X}=0$，故单个 $QQQL$ 的 $X$ 荷严格为零，任意味指标组合都一样。这里检验的是 $SU(2)^2X$ 的费米子迹，以及它能否提供一个禁戒字符。$QQQL$ 的原超荷也为零，故把 $X$ 加上任意倍的原超荷同样无法产生禁戒字符。该算符确有非零收缩，其系数和质子寿命仍需动力学计算。[非零收缩](ch39-first-family-proton-selection.md#含轻-n-的九维见证与无-n-的十一维见证)

- **离散剩余。** 上述连续圆群的任何子群对 $QQQL$ 的作用也平凡。单独施加弱瞬子顶点的 $\mathbb Z_n$ 中性只约束 $3X(QQQL)=0\bmod n$，因为单位 $SU(2)$ 瞬子的费米子零模在每代有三份 $Q$、一份 $L$。模三时一个 $QQQL$ 可有荷一而三份乘积中性。这是纯弱瞬子扇区的必要检验，离散规范相容性还须核对其他背景和反常。[三代重子三重对称与连续完成](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch09-proton-stability-and-baryon-triality.md#sec-ch09-triality-uv)
- **代不普适。** 混合反常只约束 $\sum_i(3X_{Q_i}+X_{L_i})=0$。例如 $L_e-L_\mu$ 在三代取 $X_Q=0$、$X_L=(1,-1,0)$、$X_{e^c}=-X_L$，其余为零。全谱局域反常迹均消去，而以各代轻子为外线的 $QQQL$ 分别带荷 $1,-1,0$。
- **额外带弱荷的手征谱。** 有贡献时 $\mathcal A=3X(QQQL)+\sum_i\dim(R_{3,i})\,2T(R_{2,i})X_i$。仅弱单态或在全群下荷相反的矢量配对无法提供该项。公开的 $X=3B+L$ 完成保留原超荷，用两份对 $G$ 矢量型、对 $X$ 同为 $-6$ 的重双重态抵消三代轻谱的 $+12$。该完成还加入所需的弱单态。荷为 $3,12$ 的凝聚留下 $\mathbb Z_3$，单个 $QQQL$ 的荷为 $4\equiv1\bmod3$。它说明放宽弱荷手征谱后可以禁戒该算符。[完整反常表与质量项](ch39-flavor-remnant-proton-selection.md#三轻族三个狄拉克中微子与一组重旁观场)

公开实验已分别处理给定离散剩余下的最低算符维数、同代 $uud$ 的非零投影，以及同一五链与 Yukawa 数据允许的不同剩余荷。本项合并检验两个额外要求。在同一 $G$ 的整字符内，行列式修复与原超荷无法并存。独立连续 $X$ 在指定最小弱荷谱上也无法给 $QQQL$ 非零荷。第二问仍需从圆弧主联络导出三代及相互作用格点外尔测度，第三问仍需导出 Yukawa 及重子算符选择，原四问均开放。[离散剩余的算符维数](ch39-remnant-baryon-operator-bound.md) · [五链与余荷的可辨识性](ch39-arithmetic-remnant-identifiability.md) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录用 Python 3.10 或更新版本运行下列命令。脚本用标准库复用共同 Spinᶜ 指标及离散剩余的已有证书，逐一核对覆盖核的六个元素、$k$ 的两个奇偶类、三代指标与反常行 $(9,3,0,0,0)$。闭四维的指标偶性和全部整数 $k$ 的分类由上文给出。[复算脚本](ch39-spin-charge-proton-compatibility.py)

~~~sh
python3 -B ch39-spin-charge-proton-compatibility.py
~~~
