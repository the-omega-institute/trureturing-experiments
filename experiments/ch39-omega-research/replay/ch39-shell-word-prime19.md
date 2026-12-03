# 原球壳弧词能否在所有黎曼零点上给出素数 19 的钟？

在原十九点球壳上，任何预先固定、仅通过原双钟连续读取的弧词信号，与 $19^{i\gamma}$ 精确相等的正黎曼零点具有**计重自然密度零**。这包括固定有向路径与固定权的有限相干叠加。因而在每枚正零点上相等会迫使两条实高度曲线恒等，而原双钟读出与素数钟无此恒等式。对单个单位模弧词，精确相等的计重比例有 $O(1/\log T)$ 上界。算术部分是使用冻结临界线定理的书面证明。路径、几何相位和第一枚零点另有可复算证书。[原矩阵][matrix] · [原差钟路径][paths] · [已有双钟与素数的联合等分布][joint] · [复算](ch39-shell-word-prime19.py)

## 固定原几何与证明所需的相位

对平方弦长 $d$，原角 $\theta_d=\arccos(1-d/1734)$。取

$$
\alpha=\theta_{724}-\theta_{244},\qquad
\beta=\theta_{804}-\theta_{244},\qquad
(U,V,W)(t)=(e^{it\alpha},e^{it\beta},e^{it\log19}).
$$

这里 $t$ 是实高度，角速度以弧度计，原初相为零。原有向弧的钟因子为 $U,V$ 或 $1$，反向取逆。弦长决定的径向权在所选传播尺度固定。任一有向词的信号为 $cU^aV^b$，其中 $(a,b)\in\mathbb Z^2$，$c$ 包含固定几何因子与径向振幅。有限叠加给 Laurent 多项式 $F(U,V)$。更一般的连续读出也只需同一 $F$ 定义在原双钟环面上。例如两条带标签三角形相干叠加并除以固定振幅，恢复 $s=U/V$。闭路 $0\to7\to2\to8\to0$ 的几何运输为一，给 $s^2$。[原矩阵与钟定义][matrix] · [十九站、135 弧与路径][paths]

写 $z_d=e^{i\theta_d}=(a_d+i\sqrt{r_d})/867$。对 $d=244,724,804$，有 $a_d=745,505,465$ 和 $r_d=196664,496664,535464$。三者的迹 $z_d+z_d^{-1}=2a_d/867$ 均为非整数有理数。单位根及其逆都是代数整数，故三个 $z_d$ 都有无限乘法阶。三个 $r_d$ 及它们的两两乘积都非平方，因此相应的虚二次子域各异。

在三域的复合域 $K$ 中，每个 $z_d$ 由相应的非平凡二次特征 $\chi_d$ 控制，即 $g(z_d)=z_d^{\chi_d(g)}$。若 $\prod_d z_d^{v_d}=1$，对全部 $g\in\operatorname{Gal}(K/\mathbb Q)$ 施加共轭，各以 $\chi_j(g)$ 为指数后相乘。不同特征的积求和为零，同一特征平方求和为 $[K:\mathbb Q]$。因此 $z_j^{[K:\mathbb Q]v_j}=1$，由无限阶得每个 $v_j=0$。对 $(m,n)\ne(0,0)$，取 $v=(-m-n,m,n)$，便有 $z=e^{i(m\alpha+n\beta)}\ne1$，且 $z$ 为代数数。[同一算术输入的先前核对][joint]

## 三维联合等分布与误差

字符 $(m,n,k)$ 的实频率为 $\lambda=m\alpha+n\beta+k\log19$。若 $(m,n)\ne(0,0)$，令 $b=m\alpha+n\beta$。Gelfond–Schneider 定理用于代数底数 $z=e^{ib}\ne0,1$ 和代数无理指数 $-i$。选择 $ib$ 作为 $z$ 的一个复对数，其幂值 $\exp((-i)ib)=e^b$ 为超越数。于是 $e^\lambda=19^k e^b$ 和 $x=e^{|\lambda|}$ 都是超越数。特别地，这类字符的频率非零，且没有素数幂主项。若 $(m,n)=(0,0)$ 且 $k\ne0$，则 $x=19^{|k|}$，恰为纯素数共振。[Gelfond–Schneider 定理][gs] · [原联合钟共振分类][joint]

记 $N(T)$ 为 $0<\gamma\le T$ 的全部非平凡零点数，计入解析重数。冻结定理 `D5.S3.Zeros.GRH.riemannHypothesis : RiemannHypothesis` 给 $\rho=1/2+i\gamma$。对固定非零 $\lambda$，Landau 公式除以 $\sqrt x$ 后给

$$
\sum_{0<\gamma\le T} e^{i\gamma\lambda}
=-\frac{T\Lambda(x)}{2\pi\sqrt{x}}+O_x(\log T),\qquad x=e^{|\lambda|}.
$$

负频时取共轭。$\Lambda(x)$ 仅在整数素数幂处非零。由 $N(T)\sim T\log T/(2\pi)$，每个非平凡字符的归一平均趋零。含弧频字符的归一误差为 $O_x(1/T)$，纯素数 19 的字符保留 $O(1/\log T)$ 的归一主项。由 Weyl 判据，$(U(\gamma),V(\gamma),W(\gamma))$ 在 $(S^1)^3$ 上按乘积 Haar 等分布。正测度开集在任意高处都有命中。[冻结 RH][rh] · [Landau 公式 (1.1)、零点计数 (1.6)][ford]

## 精确相等的密度与误差

对固定连续 $F:(S^1)^2\to\mathbb C$，集合 $E=\{(u,v,w): F(u,v)=w\}$ 在三维环面上闭。固定 $(u,v)$ 时，$w$ 的截面至多是一点。由 Fubini，$E$ 的 Haar 测度为零。弱收敛对闭集的上界给出

$$
\lim_{T\to\infty}\frac{\#\{0<\gamma\le T:F(U(\gamma),V(\gamma))=W(\gamma)\}}{N(T)}=0.
$$

如果只问“零点上恒等但实轴不同”能否发生，连续差值在稠密的三维联合零点轨道上处处为零会迫使它在整个环面为零，再限制回实高度轨道。这又要求固定的 $F(u,v)$ 同时等于任意 $w\in S^1$，所以全体正零点相等本身已被排除。以 $W^{-1}$ 或任意 $W^h$（$h\ne0$）为目标，或同时取两侧的实部，同一截面证明仍适用。这里的密度结论允许少数零点偶然精确碰撞。

**固定单位模弧词。** 设 $F=cU^aV^b$，$|c|=1$。其相对相位 $F/W=c e^{it\tau}$，其中 $\tau=a\alpha+b\beta-\log19\ne0$。它在圆上均匀分布。当 $0\le\varepsilon\le2$ 时，圆弧的 Haar 长度给出弦距至多 $\varepsilon$ 的计重自然密度 $2\arcsin(\varepsilon/2)/\pi$。Ford–Zaharescu 引言所述的 Hlawka 界给出固定 $|\tau|/(2\pi)$ 时的星差异 $O_\tau(1/\log T)$。普通圆弧的计数误差至多是星差异的两倍，两种端点约定可由单侧极限取得。收缩到单点后，精确相等的计重次数至多 $O_\tau(N(T)/\log T)=O_\tau(T)$。这些界给出误差阶，未代入具体起算高度。[Hlawka 误差在 Ford–Zaharescu 引言第 2 页的陈述][ford]

**固定有限叠加。** 对 $F(u,v)=\sum c_{mn}u^m v^n$，把同地址项先合并。$|F|^2$ 的非恒定项只含弧频，$F\bar W$ 只有常数地址乘 $\bar W$ 贡献素数幂主项。上式逐项给出

$$
\frac{1}{N(T)}\sum_{0<\gamma\le T}|F(U(\gamma),V(\gamma))-W(\gamma)|^2
=1+\sum_{m,n}|c_{mn}|^2+
\frac{T\log19}{\pi\sqrt{19}\,N(T)}\Re c_{00}
+O_F\!\left(\frac{\log T}{N(T)}\right).
$$

误差常数依赖固定频率与系数。若 $c_{00}=0$，这里直接给出 $O_F(1/T)$ 的均方收敛误差。均方公式使用复弦距。原通量三读出的基频为 $W^{-1}$，受上述方向无关的精确相等排除约束。[三次磁平移及方向][cubic] · [实变量 Landau 公式][ford]

## 实际零点复算与四问范围

在第一枚正零点，使用原边的相位函数及 Arb 外包球得到 $14.134<\gamma_1<14.135$，$1.418<|s-W|<1.419$，$0.769<|s^2-W|<0.770$。这些区间只检验指定的两个路径读数。全列排除来自联合等分布及 Haar 零测证明。用 Python 和 python-flint 0.9.0 在复算目录或 ZIP 解压根目录运行以下命令，可逐字节重建 JSON。脚本验证原矩阵和原路径源码摘要、三个根式、各迹的非整数性与两两不同的二次特征所需的整数条件。[JSON 证书](ch39-shell-word-prime19.json) · [复算程序](ch39-shell-word-prime19.py)

```sh
python3 -B ch39-shell-word-prime19.py
```

这是对第二问手征三代的一项必要推导的排除，条件是拟议的三通量选择需要以原弧词连续恢复每枚实际零点上的素数绕圈输入。三次磁平移及其共享相位的自由能比较，仍需导出等效探针、归一化、扇区概率和规范反作用。允许独立素数相位、非连续规则、只指定有限高度，或要求较弱的合计布居相同，都改变了命题。第一问的两圈规范与电弱尺度、第三问的汤川与质子稳定、第四问的洛伦兹引力与暗能量均仍待同一作用导出。这个结果没有完成任一整问。[原四问][questions] · [固定三次探针][cubic] · [共同相位的自由能][thermal]

[matrix]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py#L6-L47
[paths]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[ford]: https://arxiv.org/pdf/math/0405459v2
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[thermal]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/en/ch15-unified-verdict-and-open-roadmap.md#153-the-four-refined-open-problems
