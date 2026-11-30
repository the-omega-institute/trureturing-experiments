# 四环面上共同辅助线的五指标整数像

在光滑自旋四环面 $T^4$ 上，固定五个全左手表示的同一手征定向，以同一个 $G=S(U(3)\times U(2))$ 主联络诱导各自的联络。另选一条带联络的厄米线丛 $B$。若五个关联丛都张量 $B$，五个完整指标的整数像恰由 $20\mid D$ 给出。若 $Q,L$ 张量 $B$，$u^c,d^c,e^c$ 张量 $B^*$，整数像恰由 $12\mid D$ 给出。两种都是额外的物质模型选择。第 38 枚的完整指标 $(9,5,6,9,0)$ 在后一模型有显式见证。有限格的输入来自固定纹理的区间惯性证书。[无辅助丛的整数像](ch39-sm-five-index-image.md) · [固定提交的第 38 枚证书](https://github.com/the-omega-institute/trureturing-experiments/blob/bbae4186984d52d4ecae922e7c877a670b830fd9/experiments/ch39-omega-research/replay/ch39-sm-clock38-representation-indices.md)

## 五种指标和反解

令 $V,W$ 分别为定义秩三、秩二丛，配有 $\det V\otimes\det W\simeq\mathbf 1$。五个未再扭曲的丛依次是 $V\otimes W,W^*,\Lambda^2V,V^*,\det W$。令 $x=c_1(W)=-c_1(V)$，$z=c_1(B)$。下文以尖括号表示在 $[T^4]$ 上求值，记

$$
a=\tfrac12\langle x^2\rangle,\quad t=\tfrac12\langle z^2\rangle,\quad
h=\langle xz\rangle,\quad b=\langle c_2(V)\rangle,\quad c=\langle c_2(W)\rangle.
$$

四环面的整交配对为偶型，故这五个量均为整数。它的切丛平凡，扭曲 Dirac 指标只读取 $\langle\operatorname{ch}_2\rangle$。对秩 $r$ 的丛 $E$ 和符号 $s=\pm1$，

$$
\operatorname{ch}_2(E\otimes B^s)=\operatorname{ch}_2(E)+s\,c_1(E)z+r z^2/2.
$$

令 $\epsilon=+1$ 表示 (i)，$\epsilon=-1$ 表示 (ii)。$Q,L$ 固定取 $s=+1$，三个单态取 $s=\epsilon$。例如 $c_1(V\otimes W)=2(-x)+3x=x$，而 $c_1(\Lambda^2V)=2c_1(V)=-2x$。对张量积展开 Chern 特征类并求值得下表。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715) · [定义丛和未扭曲的五行](ch39-sm-five-index-image.md)

| 表示 | 秩 | $c_1(E)$ | 扭曲后的完整指标 |
| --- | ---: | ---: | ---: |
| $Q$ | 6 | $x$ | $3a-2b-3c+6t+h$ |
| $L$ | 2 | $-x$ | $a-c+2t-h$ |
| $u^c$ | 3 | $-2x$ | $2a-b+3t-2\epsilon h$ |
| $d^c$ | 3 | $x$ | $a-b+3t+\epsilon h$ |
| $e^c$ | 1 | $x$ | $a+t+\epsilon h$ |

用 $D=I_Q-3I_L-4I_{u^c}+2I_{d^c}+6I_{e^c}$ 和 $\Delta=I_{e^c}-I_{u^c}+I_{d^c}$ 消元，得到

$$
D=(4+16\epsilon)h,\qquad \Delta=t+4\epsilon h.
$$

给定整数五元组，反解为

$$
\begin{aligned}
h&=D/(4+16\epsilon), &t&=\Delta-4\epsilon h,\\
a&=I_{e^c}-t-\epsilon h=I_{u^c}-I_{d^c}+3\epsilon h,\\
b&=a+3t+\epsilon h-I_{d^c}, &c&=a+2t-h-I_L.
\end{aligned}
$$

条件 $20\mid D$ 或 $12\mid D$ 保证相应反解全部为整数。后四行由反解和 $\Delta$ 恢复，首行由 $D$ 恢复。$\Delta$ 无额外同余限制。

## 用两对二次类和两处离合实现反解

取定向整基 $e_1,\ldots,e_4$ 于 $H^1(T^4;\mathbb Z)$，令 $e_{ij}=e_i\smile e_j$。取两组双曲基

$$
(p_1,q_1)=(e_{12},e_{34}),\qquad (p_2,q_2)=(e_{13},-e_{24}).
$$

每组的两类平方均为零，$\langle p_iq_i\rangle=1$，两组正交。任意给定 $a,t,h\in\mathbb Z$，取

$$
x=p_1+a q_1,\qquad z=h q_1+p_2+t q_2.
$$

于是 $\langle x^2\rangle=2a$、$\langle z^2\rangle=2t$、$\langle xz\rangle=h$。按第一陈类选线丛 $A,B$ 实现 $x,z$。从 $V=A^{-1}\oplus\mathbf 1^{\,2}$、$W=A\oplus\mathbf 1$ 出发，在两个不交四球内，分别改变 $V$ 的秩二块和 $W$ 的 $SU(2)$ 边界离合映射。$\pi_3(SU(2))\simeq\mathbb Z$ 的生成元可按 $S^4$ 上第二陈数 $+1$ 定向。两个带号次数分别选为 $b,c$，独立改变两个第二陈数，行列式平凡化和 $x,z$ 保留。所得主丛上取一个光滑联络，$B^*$ 用 $B$ 的对偶联络。[离合的第二陈数与单位生成元](ch39-sm-five-index-image.md#实现构造)

## 第 38 枚及共同味丛的障碍

原 $13^4$ 周期格、质量 $139/40$ 和闭合第五链的区间惯性给出逐幂读数 $(F(1),F(2),F(3))=(3,2,0)$。计入颜色和弱权得 $(9,5,6,9,0)$，故 $D=-12$、$\Delta=3$。[第 38 枚五表示与方盒证书](ch39-sm-clock38-representation-indices.md)

模型 (ii) 的唯一陈数反解为

$$
(a,t,h,b,c)=(-6,7,1,5,2),\qquad
x=e_{12}-6e_{34},\qquad z=e_{34}+e_{13}-7e_{24}.
$$

直接求值得 $(\langle x^2\rangle,\langle z^2\rangle,\langle xz\rangle)=(-12,14,1)$。两处离合给 $(b,c)=(5,2)$。五行代回为

$$
(-18-10-6+42+1,\ -6-2+14-1,\ -12-5+21+2,\ -6-5+21-1,\ -6+7-1)
=(9,5,6,9,0).
$$

模型 (i) 的排除还覆盖任意秩的同号共同复味丛 $F$。此时

$$
\operatorname{ch}_2(E\otimes F)=\operatorname{rk}(F)\operatorname{ch}_2(E)
+c_1(E)c_1(F)+\operatorname{rk}(E)\operatorname{ch}_2(F).
$$

$D$ 加权的未扭曲 $\operatorname{ch}_2$ 和秩各自相消，$c_1$ 加权和为 $20x$。因此任何这样的共同味丛都给出 $D=20\langle x c_1(F)\rangle\in20\mathbb Z$，排除 $-12$。这个排除也适用于一般闭自旋四维流形，因为 $D$ 的秩项同样相消。

## 保留原单线同态或提升规范群

先只限制 $x\in mH^2(T^4;\mathbb Z)$，让 $b,c$ 继续独立。模型 (ii) 的精确附加条件是 $h\in m\mathbb Z$ 和 $a\in m^2\mathbb Z$。必要性来自 $x=m x_0$。充分性令 $x=m(p_1+(a/m^2)q_1)$、$z=(h/m)q_1+p_2+tq_2$，并使用同样的离合。用指标写成同余即

$$
D\equiv0\pmod{12m},\qquad I_{u^c}-I_{d^c}+D/4\equiv0\pmod{m^2},
$$

其中 $D/4$ 由第一条保证为整数。

- 原投影颜色平凡的单线同态为 $u\mapsto (u^{-1}I_3,\operatorname{diag}(u^2,u))$。令 $\lambda=c_1(A)$、$n=\langle\lambda^2\rangle/2$，则 $x=3\lambda$，且实际保留该同态时 $(a,b,c)=(9n,6n,4n)$。于是 $D\in36\mathbb Z$。若要求这条同态构造的主丛也可提升到下述直积群，$\lambda$ 还须是偶整类。[原单线同态和定义丛](ch39-sm-five-index-image.md#第-38-枚固定方盒和共同超荷线)
- 标准六重覆盖 $(A_3,A_2,u)\mapsto(u^{-2}A_3,u^3A_2)$ 下，提升等价于 $x\in6H^2(T^4;\mathbb Z)$。若有提升，$V=V_0\otimes Y^{-2}$、$W=W_0\otimes Y^3$，其中 $V_0,W_0$ 有平凡化的行列式而 $Y$ 为单位超荷线。于是 $\det W=Y^6$。反之，取 $c_1(Y)=x/6$ 并选定 $Y^6\simeq\det W$，可对 $V\otimes Y^2,W\otimes Y^{-3}$ 取相容的行列式平凡化。令 $y=c_1(Y)$、$n=\langle y^2\rangle/2$，则 $a=36n$，$b=\langle c_2(V_0)\rangle+24n$，$c=\langle c_2(W_0)\rangle+18n$，且 $h=6\langle yz\rangle$。因此 $D\in72\mathbb Z$。[覆盖的归一化和全局表示](ch39-sm-five-index-image.md#从共同规范丛推出必要性)

第 38 枚要求 $h=1$ 和 $a=-6$，分别违反两种限制的混合陈数与半平方同余。严格保留原单线同态时，$b=5,c=2$ 也无法写成上述同一 $n$ 的第二陈数。

## 若将辅助输运也作为手征规范场

这里的陈数构造允许给定外部辅助联络。若要求完整四维手征物质在微扰层次自行抵消含一个超荷流的所有规范反常及混合引力反常，对每个费米子多重态 $R$，将整数超荷记为 $q_R$，全联络曲率记为 $\mathcal F_R$。这要求 $\sum_R q_R\operatorname{Tr}_R(\mathcal F_R^2)=0$ 作为不变二次多项式成立，并有 $\sum_R q_R\operatorname{rk}R=0$。由同一扭曲 Dirac 指标公式，任意这样的闭自旋四维背景均满足 $\sum_R q_R I_R=0$。该说法假定超荷中心作用在各列出的多重态上为标量，并由费米子谱自身抵消反常。

将本节的辅助线作为额外 $U(1)$ 规范因子，两个分配的混合迹 $\sum_R(\operatorname{rk}R)q_R^2\epsilon_R$ 分别为 $120$ 与 $-72$，其中 $\epsilon_R=\pm1$ 指该处取 $B$ 或 $B^*$。在实现第 38 枚的模型 (ii) 中，这五种场给 $D=-12$。要使扩充物质谱满足上述消反常条件，新增场在同一背景上的超荷加权完整指标合计必须为 $+12$。零超荷场的贡献为零。一对在全部规范表示上互为对偶的左手场也贡献零，因为闭自旋四维有 $I(E^*)=I(E)$ 且二者超荷互反。这个整数是附加物质内容的一项必要检验。

## 与有限格和世代的关系

这个构造在另选的光滑 $G$ 背景及辅助线丛上实现同样五个净整数。要将第 38 枚原格点联络及同一五链读出识别为某个光滑极限，需要具体的细化序列、联络及其辅助线输运的极限，以及五个格点算子与连续算子的指标对应。保留原单线同态的光滑读法已被上面的同余排除。动力学世代还需要实际作用选择物质丛与联络，并确定轻谱、镜像模与相互作用。Dirac 指标只给两个手征核维数之差。原四问仍开放。[原格点算子、输运与世代约束](ch39-sm-clock38-representation-indices.md)

在本目录运行 `python3 -B ch39-flavor-twisted-five-index-image.py`。复算使用 SymPy 的精确多项式和整数运算，检查 Chern 根、两个整数像的反解、交配对、共同味丛项、显式见证和两种提升约束。第 38 枚的惯性数取自固定证书。[复算脚本](ch39-flavor-twisted-five-index-image.py)
