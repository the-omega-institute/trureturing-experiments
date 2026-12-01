# 两枚实际联合零点的色与电弱 Cartan 反常

在原单位色链、共同半角嵌入下，第 99,596 枚的 Wilson 三线净指数为 $(3,0,2)$，第 4,194,321 枚为 $(3,0,3)$。把净指数解释为独立的四维全左手外尔谱，并令它独自承担反常时，前一谱只允许保留色群，后一谱还允许唯一的 Cartan 方向 $X\propto q-3w$。两谱没有共同的非零消反常电弱 $U(1)$。

## 权与局域反常

取 $q=6Y$、$w=2T_3$，边输运的有号线幂为 $k=(q+w)/2$。自由线 $F(0)=0$，原自旋矩阵的反幺正共轭给 $F(-k)=F(k)$。记 $(A,B,C)=(F(1),F(2),F(3))$。正净数按表中的左手表示计。负净数可用相同绝对重数的左手共轭表示计，其色表示共轭且 $q,w$ 同时反号，对下列四个反常恰好等于带号求和。 [原物质权](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-sm-clock38-representation-indices.md) · [反幺正等谱](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-reducible-weak-index-holonomy.md#两条弱线为何给出相同的指数)

| 权 | 色表示 | $(q,w)$ | $k$ | 净重数 | $X=aq+bw$ | $Q_{\rm em}=Y-T_3$ |
| --- | --- | --- | ---: | ---: | --- | ---: |
| $Q_+$ | $\mathbf 3$ | $(1,1)$ | 1 | $A$ | $a+b$ | $-1/3$ |
| $Q_-$ | $\mathbf 3$ | $(1,-1)$ | 0 | 0 | $a-b$ | $2/3$ |
| $L_+$ | $\mathbf 1$ | $(-3,1)$ | −1 | $A$ | $-3a+b$ | $-1$ |
| $L_-$ | $\mathbf 1$ | $(-3,-1)$ | −2 | $B$ | $-3a-b$ | 0 |
| $u^c$ | $\overline{\mathbf 3}$ | $(-4,0)$ | −2 | $B$ | $-4a$ | $-2/3$ |
| $d^c$ | $\overline{\mathbf 3}$ | $(2,0)$ | 1 | $A$ | $2a$ | $1/3$ |
| $e^c$ | $\mathbf 1$ | $(6,0)$ | 3 | $C$ | $6a$ | 1 |

重数按色表示计算。例如一个 $Q_+$ 是一个色三重态，在引力混合迹和三次阿贝尔迹中计三个分量。取 $SU(3)^3$ 的基本表示系数为 $+1$，反基本表示为 $-1$。取二次指标 $2T(\mathbf 3)=2T(\overline{\mathbf 3})=1$。四个局域反常系数在这些归一化下为

$$
\begin{aligned}
\mathcal A_{SU(3)^3}&=-B,\\
\mathcal A_{SU(3)^2X}&=(3a+b)A-4aB,\\
\mathcal A_{\mathrm{grav}^2 X}&=(6a+4b)A-(15a+b)B+6aC,\\
\mathcal A_{X^3}&=(36a^2b+4b^3)A+
  \bigl[(-3a-b)^3-192a^3\bigr]B+216a^3 C.
\end{aligned}
$$

$SU(3)X^2$ 迹含单个无迹色生成元，逐表示为零。色三次项先迫使 $B=0$。若 $A\ne0$，混合色项再迫使 $b=-3a$，后两项随即成为 $6a(C-A)$ 和 $216a^3(C-A)$。若 $A=0$，只剩 $e^c$ 的 $6aC$ 和 $216a^3C$。因此下表覆盖任意整数净指数和实系数方向。嵌入紧 Cartan 环面的一参数圆子群可取整系数方向，唯一有非平凡作用的解可取 $(a,b)=(1,-3)$。

| 净指数条件 | 四项同时为零的 $(a,b)$ | 对净谱的作用 |
| --- | --- | --- |
| $B\ne0$ | 无，连色群单独也有三次反常 | — |
| $B=0,\ A=C=0$ | 任意 | 净谱为空 |
| $B=A=0,\ C\ne0$ | $a=0$，$b$ 任意 | $e^c$ 的弱权为零，所有解作用平凡 |
| $B=0,\ A\ne0,\ C=A$ | $b=-3a$ | $a\ne0$ 时作用非平凡 |
| $B=0,\ A\ne0,\ C\ne A$ | $(0,0)$ | 只剩色群 |

精确复算逐权展开 $A,B,C$ 三个基向量的反常多项式系数，另在 $A,B,C\in[-3,3]$、$a,b\in[-4,4]$ 的 27,783 个整数组合逐一核对分类和作用是否平凡。任意取值的穷尽性来自上述方程消元。

## 两枚实际零点的配对

两枚均有三个 $Q_+$ 色三重态、三个 $d^c$ 色反三重态、三个 $L_+$ 色单态，分别另有两个或三个 $e^c$。在唯一候选方向取 $a=1,b=-3$ 时，色对的 $X$ 荷为 $(-2,2)$，轻子对为 $(-6,6)$。对任意非零方向，两类共轭配对分别要求 $(a+b)+2a=0$ 和 $(-3a+b)+6a=0$，都等价于 $b=-3a$。在这一方向上可作如下表示配对。

| 实际正零点 | $Q_+,d^c$ 矢量类对 | $L_+,e^c$ 矢量类对 | 未配对净谱 | $(\mathcal A_{SU(3)^3},\mathcal A_{SU(3)^2X},\mathcal A_{\mathrm{grav}^2 X},\mathcal A_{X^3})$ |
| ---: | ---: | ---: | --- | --- |
| 99,596 | 3 | 2 | 一个 $L_+$，$X=-6$ | $(0,0,-6,-216)$ |
| 4,194,321 | 3 | 3 | 空 | $(0,0,0,0)$ |

在其他非零方向，$b=3a$ 时三个 $L_+$ 为中性色单态，$a=0$ 时所有 $e^c$ 为中性色单态。这两种情况下，中性场在该剩余群下各自为实表示，容许中性双线性项。$X=0$ 时三个色对仍可配，全部 $3+C$ 个单态都为中性。

从全左手记号改写为左右手记号时，左手 $d^c$ 或 $e^c$ 的洛伦兹与规范共轭给右手 $d$ 或 $e$，与对应左手分量同荷，夸克也归到同一色表示。这给出可组成 Dirac 表示的配对。弱群的 Weyl 反射是另一个操作。若用 $T'_3=-T_3$ 重新标记弱权，同一候选方向写为 $Q_{\rm em}=Y+T'_3$，同时交换双重态两权的标签和对应重数。原标记下 $X=6a Q_{\rm em}$。两枚净谱均缺 $Q_-$（上型左手夸克）、$u^c$ 和 $L_-$（中性左手轻子）。第 99,596 枚还少一个 $e^c$ 才能将所有 $L_+$ 配齐。这里的 $Q_{\rm em}$ 是荷比较所用的生成元。实际低能电磁解释需要另给希格斯背景与对称破缺动力学。

## 共同闭自旋背景的五指标

计入色和弱权后，五表示完整指数为 $(3A,A+B,3B,3A,C)$。对同一闭光滑自旋四流形和同一个 $G=S(U(3)\times U(2))$ 规范丛，公开五指标判据要求

$$
D=I_Q-3I_L-4I_{u^c}+2I_{d^c}+6I_{e^c}=0,\qquad
\Delta=I_{e^c}-I_{u^c}+I_{d^c}\in 2\mathbb Z.
$$

指定 $T^4$ 时还须 $\Delta=0$。在当前权表中，$D=\mathcal A_{\mathrm{grav}^2 X}\vert_{(a,b)=(1,0)}$。换成消反常候选 $X$ 后的荷迹并不改变原五指标判据。 [公开五指标整数像](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-sm-five-index-image.md)

| 实际正零点 | $(I_Q,I_L,I_{u^c},I_{d^c},I_{e^c})$ | $D$ | $\Delta$ |
| ---: | --- | ---: | ---: |
| 99,596 | $(9,3,0,9,2)$ | 30 | 11 |
| 4,194,321 | $(9,3,0,9,3)$ | 36 | 12 |

两枚都因 $D\ne0$ 排除共同闭自旋 $G$ 背景，第 99,596 枚还违反偶性。两枚也都违反四环面的 $\Delta=0$。这个排除检验适用于上述原五表示的共同背景。

## 高度切口、三线 Schur 惯性和复算

程序从公开提交 `f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b` 读取十份源码并逐份核验 SHA-256。对每枚固定有理切口，在 192 位 Arb 球算术中重算两端的全临界带计数和 Hardy $Z$ 符号。因此各开区间恰含对应编号的一枚临界线零点。两个编号的交汇来自原始镜像模型的公开证书，本次独立重算的是实际编号和三条磁线。 [第 99,596 枚切口](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-squared-tower-five-representations.md) · [第 99,596 枚交汇](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-99596-minimum-joint-height-word.md) · [第 4,194,321 枚切口和交汇](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-raw-mirror-enriched-4194305-reveal.md)

| 编号 | 切口分子 | 分母 | 两端计数 | 两端 $Z$ 符号 |
| ---: | --- | --- | --- | --- |
| 99,596 | $[1252427438599,1252427438600]$ | $2^{24}$ | $(99595,99596)$ | $(+,-)$ |
| 4,194,321 | $[4918464076523573853,4918464076523573855]$ | $2^{41}$ | $(4194320,4194321)$ | $(-,+)$ |

令 $\theta_d=\arccos(1-d/1734)$，从整个高度闭区间包围原角 $\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，再按 $k=1,2,3$ 分别乘角。磁核沿用原 $13^4$ 周期格、Wilson 质量 $139/40$ 和闭合第五链。自由 Fourier 纤维给 $F(0)=0$。运行时重建含 425 条改边和 259 个站点的纹理，以及 1036 阶自由逆压缩；在 128 位下认证自由 Schur 惯性 $(518,518)$ 及三个逐幂扰动的惯性。自由块逆误差小于 $10^{-9}$，按区间合同裕量扣除误差，并经 Woodbury 界换算成完整 Wilson 核隙。若 Schur 负惯性为 $n_-$，净指数为 $n_--518$，完整核惯性为 $(0,57122+F(k),57122-F(k))$。 [固定 Schur 实现](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-free-reference-candidate-magnetic-index.py) · [第五链闭合规则](https://github.com/the-omega-institute/trureturing-experiments/blob/f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b/experiments/ch39-omega-research/replay/ch39-closed-five-link-three-clock38.md)

| 编号 | $k=1$ Schur 惯性 $(n_-,n_+)$ | $k=2$ | $k=3$ | $(F_1,F_2,F_3)$ | Wilson 三线谱隙严格下界（$10^{-12}$） |
| ---: | --- | --- | --- | --- | --- |
| 99,596 | $(521,515)$ | $(518,518)$ | $(520,516)$ | $(3,0,2)$ | $(2249,2239870,2249)$ |
| 4,194,321 | $(521,515)$ | $(518,518)$ | $(521,515)$ | $(3,0,3)$ | $(22498,2239870,2249)$ |

在包含该固定 Git 对象的公开实验检出中，从本文件所在目录运行。将变量 cache 设为已存在的项目缓存绝对路径。使用 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0、FLINT 3.6.0。Git 只读，临时源码写入该缓存，BLAS 与 FLINT 各一线程。

~~~sh
python3 -B ch39-two-joint-zeros-electroweak-anomalies.py --scratch "$cache" > "$cache/two-joint-anomalies.jsonl"
shasum -a 256 "$cache/two-joint-anomalies.jsonl"
~~~

完整复算退出 0，耗时 119.20 秒。五行 JSONL 含精确多项式系数、依赖摘要、逐号切口与逐幂谱隙、净谱和连续统检验。标准输出含末尾换行的 SHA-256 为 `a349001eba2cf5150ae25b4a2352c451c4b1ac29d546edda8a972f5d02fce067`。

证据分级为有限 Wilson 指数的区间认证、反常系数和分类的精确代数，以及在共同闭自旋假设下的条件排除。反常检验假定净指数作为四维全左手谱充分代表手征内容，且无旁观场或反常流入。表示配对只判定该剩余群下的规范荷，质量、汤川耦合、实际破缺背景、完整标准模型及其相互作用连续极限均需要独立证据。原第 39 章四问仍开放。
