# 中性轻子连续统指标障碍与电磁反常

本页固定七个有符号的四维左手 Weyl 权重计数
$$
(x,y,z,p,u,d,e)
$$
分别对应 $Q_{\rm up},Q_{\rm down},L_{\rm neutral},L_{\rm charged},u^c,d^c,e^c$。
每个夸克数是每色计数。电磁生成元的整数三倍按题设为
$$
3Q=(2,-1,0,-3,-2,1,3).
$$
因此完整五个 $G=S(U(3)\times U(2))$ 指标是
$$
(I_Q,I_L,I_{u^c},I_{d^c},I_{e^c})
=(3(x+y),z+p,3u,3d,e).
$$

## 四个微扰方程

取基本色表示的 $SU(3)^3$ 系数为 $+1$，反基本色表示为 $-1$。在 $SU(3)^2\mathrm{EM}$ 中，两种色表示的二次 Dynkin 指标相同，可同时约去。四个方程为
$$
\begin{aligned}
A_{333}&=x+y-u-d=0,\\
A_{33Q}&=2x-y-2u+d=0,\\
A_{\mathrm{grav}^2Q}&=2x-y-p-2u+d+e=0,\\
A_{Q^3}&=8x-y-9p-8u+d+9e=0.
\end{aligned}
$$
后两行分别将带颜色维数的电荷迹和电荷立方迹除以公因子 $3$。原迹为
$$
6x-3y-3p-6u+3d+3e=0,\qquad
24x-3y-27p-24u+3d+27e=0.
$$

这些方程的整数解恰为
$$
x=u,\qquad y=d,\qquad e=p.
$$
前两式的和给 $3(x-u)=0$，第一式的两倍减第二式给 $3(y-d)=0$，第三式减第二式给 $e-p=0$。中性权 $z$ 的电荷为零。最后一式由前三式决定
$$
A_{Q^3}=6A_{333}-18A_{33Q}+9A_{\mathrm{grav}^2Q}.
$$
含单个色生成元的迹因其无迹而为零。以上充要条件适用于仅有这七类权、没有额外手征物质或反常流入的四维微扰模型。

## 与五个完整指标的整数像

令
$$
\Delta=I_{e^c}-I_{u^c}+I_{d^c},\qquad
D=I_Q-3I_L-4I_{u^c}+2I_{d^c}+6I_{e^c}.
$$
把 $x=u,y=d,e=p$ 代入，得到
$$
\Delta=p+3(d-u),\qquad D=3\bigl(\Delta-z\bigr).
$$

允许选取闭光滑定向自旋四维流形时，共用 $S(U(3)\times U(2))$ 主联络且无额外味丛的完整指标像恰满足
$$
D=0,\qquad \Delta\in2\mathbb Z.
$$
在指定的光滑 $T^4$ 上则恰满足
$$
D=0,\qquad\Delta=0.
$$
充分性覆盖五个完整总数。七个给定权的几何实现需要另给规范丛约化和相容联络。[公开五指标判据](ch39-sm-five-index-image.md)

因此，在反常已经相消的条件下，任何闭自旋背景都强迫
$$
z=\Delta.
$$
在 $T^4$ 上进一步有
$$
z=\Delta=0.
$$
$\Delta=\widehat A[M]=\operatorname{ind}_{\mathbb C}D^+$ 是未扭曲自旋 Dirac 指标。四维半自旋丛的四元数结构使两个手征核的复维数均为偶数，故 $z$ 为偶数。四环面切丛平凡，故其 $\widehat A$ 数为零。逐权皆为 $3$ 的三代记录满足四条微扰方程，却因 $z=3$ 被任何这样的闭自旋背景排除。[指标公式与奇偶性](ch39-sm-five-index-image.md)

反常相消且五个总数落在未扭曲 $T^4$ 指标像内的全部记录为
$$
(x,y,z,p,u,d,e)
=(a,b,0,3(a-b),a,b,3(a-b)),\qquad a,b\in\mathbb Z.
$$
例如
$$
(1,0,0,3,1,0,3)
$$
给出
$$
(I_Q,I_L,I_{u^c},I_{d^c},I_{e^c})=(3,3,3,0,3),
\qquad(\Delta,D)=(0,0),
$$
四个反常均为零，五个总数落在整数像中。下文另给一个有非零磁通、直接实现七个权指数的背景。

## 锁定 $h=s$ 时钟

公开第 38 枚证书给出
$$
(F(0),F(1),F(2),F(3))=(0,3,2,0).
$$
在固定电磁标签下，整数超荷为
$$
q=(1,1,-3,-3,-4,2,6),
$$
其中 $w=(1,-1,1,-1,0,0,0)$，$3Q=(q+3w)/2$。锁定 $|h|=|s|$ 时将共同的 $h$ 吸收进有效角，单线幂为 $k=(q+\sigma w)/2$。$\sigma=+1,-1$ 分别表示弱输运顺序与固定电磁标签同序、反序。同时共轭输运与电磁生成元时，各电磁荷及其计数的配对保持原样。表中后两项采用未除以 $3$ 的原迹。
$$
\begin{array}{c|c|c|c}
\sigma & (k_1,\ldots,k_7)&(x,y,z,p,u,d,e)&
(A_{333},A_{33Q},3A_{\mathrm{grav}^2Q},3A_{Q^3})\\ \hline
+1&(1,0,-1,-2,-2,1,3)&(3,0,3,2,2,3,0)&(-2,5,9,-21)\\
-1&(0,1,-2,-1,-2,1,3)&(0,3,2,3,2,3,0)&(-2,-4,-21,-129)
\end{array}
$$
绝对值取自 $F(-k)=F(k)$。闭方盒的两个角各可偏移 $0.00015$ 弧度，两行的完整指标都为
$$
(9,5,6,9,0),\qquad \Delta=3,\qquad D=-12.
$$
两种排序均留下微扰反常，且 $D=-12,\Delta=3$ 排除未扭曲五指标提升。反常未消时应使用一般恒等式 $D=3(\Delta-z+A_{333}+e-p)$。[第 38 枚固定闭方盒](ch39-sm-clock38-representation-indices.md) · [整数幂与 Weyl 交换](ch39-all-powers-remnant-identifiability.md)

一般地，设 $f_i=F(i)$ 为有效角的读数。同序时的 $(x-u,y-d,e-p)=(f_1-f_2,-f_1,f_3-f_2)$，故反常相消恰须 $f_1=f_2=f_3=0$。反序时这三项为 $(-f_2,0,f_3-f_1)$，全部相消的形式记录来自
$$
(F(1),F(2),F(3))=(k,0,k)
$$
得到记录 $(0,k,0,k,0,k,k)$，其四个反常均为零，但
$$
(\Delta,D)=(4k,12k).
$$
因此在锁定时钟内，两种排序的反常相消条件与未扭曲五指标判据合取后都只留下零记录。这也适用于允许改变闭自旋四维流形的情形，因为两种背景都要求 $D=0$。反序的整数族本身未提供任何实际时钟相位。

## 两种味线扭曲

五个表示都张量同一个味线 $B$ 时，聚合五指标像恰由 $20\mid D$ 给出。$Q,L$ 张量 $B$，而 $u^c,d^c,e^c$ 张量 $B^*$ 时，聚合像恰由 $12\mid D$ 给出。[公开味线五指标判据](ch39-flavor-twisted-five-index-image.md)

在本页的反常相消关系 $D=3(\Delta-z)$ 下，这两条条件等价于
$$
\boxed{z\equiv\Delta\pmod {20}}\quad\text{和}\quad
\boxed{z\equiv\Delta\pmod 4},
$$
两个模数分别是 $20/\gcd(20,3)=20$ 和 $12/\gcd(12,3)=4$。对反常相消记录且给定 $x,y,p$，同余类的代表为 $\Delta=p+3(y-x)$。两种模型的未扭曲自旋指标仍为零，但五个扭曲指数的组合 $\Delta$ 可为任意整数。聚合判据中，第 38 枚的总数只通过 $12\mid D$。它的两种逐权记录都带有上表所列的反常。

反序时钟的 $k=1$ 记录
$$
(0,1,0,1,0,1,1)
$$
满足所有四个电磁反常方程，并给出
$$
(I_Q,I_L,I_{u^c},I_{d^c},I_{e^c})=(3,1,0,3,1),
\qquad(\Delta,D)=(4,12).
$$
第二种 $12\mid D$ 聚合像包含整个反序整数族，第一种 $20\mid D$ 聚合像恰取 $5\mid k$。在 $k=1$，第二种模型的陈数反解给出
$$
(a,t,h,b,c)=(0,0,-1,-2,0),
$$
代回公开公式返回 $(3,1,0,3,1)$。为区分聚合指标与规范约化，可取同号模型的另一条反常相消记录 $(0,0,0,20,0,0,20)$。其 $(\Delta,D)=(20,60)$，陈数反解为 $(a,t,h,b,c)=(9,8,3,36,2)$。约化到标准电磁圆群所需的 $W=A^3\oplus\mathbf 1$ 有 $c_2(W)=0$，这一聚合见证的 $c=2$ 排除了该约化，也排除了以 $W$ 的处处非零中性 Higgs 截面实现该约化。仅要求一个平行电磁生成元时，弱丛可分解为两条非平凡线，未必有平凡的中性线。这样的较弱约化也须检查实际和乐与逐权指数。

## 具有非零磁通的标准电磁约化

取标准电磁圆群同态
$$
\xi\longmapsto \bigl(\xi^{-1}I_3,\operatorname{diag}(\xi^3,1)\bigr)\in G.
$$
令 $A$ 是四环面上的单位电磁线，取 $V=A^{-1}\otimes\mathbb C^3$、$W=A^3\oplus\mathbf 1$，使用直接和联络。两个行列式相消，过渡函数落在该圆群内。联络的和乐与整个色群和标准电磁圆群对易，且 $W$ 的平凡中性线有平行单位截面。沿此圆群，$V\otimes W$ 的两条每色线为 $A^2,A^{-1}$，$W^*$ 的两条线为 $\mathbf 1,A^{-3}$，三个弱单态的每色或无色线分别为 $A^{-2},A,A^3$。原锁定输运 $V=A^{-1}\otimes\mathbb C^3,\ W=A^2\oplus A$ 取的是弱幂 $(2,1)$。反序形式记录 $k=1$ 的混合陈数 $h=-1$ 也不符合这里的 $h=3\langle c_1(A)c_1(B),[T^4]\rangle$。

写 $\lambda=c_1(A)$、$\beta=c_1(B)$，定义
$$
n=\tfrac12\langle\lambda^2,[T^4]\rangle,\quad
t=\tfrac12\langle\beta^2,[T^4]\rangle,\quad
m=\langle\lambda\beta,[T^4]\rangle.
$$
对每个电荷 $r=3Q$，味线指数 $\eta=+1$ 或 $-1$，由四维指标公式逐权计算
$$
I(A^r\otimes B^\eta)=r^2 n+r\eta m+t.
$$
未扭曲时取 $B$ 平凡。令 $\epsilon=+1$ 对应同号扭曲，$\epsilon=-1$ 对应 $B/B^*$。三个反常相消差 $(x-u,y-d,e-p)$ 为 $(1+\epsilon)m(2,-1,3)$，且 $z=t,\ \Delta=t+12\epsilon m,\ D=3(4+16\epsilon)m$。同号相消要求 $m=0$，异号相消允许任意 $m$。取 $T^4$ 上的两对双曲基 $(P_1,Q_1)=(e_{12},e_{34})$、$(P_2,Q_2)=(e_{13},-e_{24})$，令 $\lambda=P_1+Q_1$、$\beta=mQ_1+P_2+tQ_2$。这实现表中的陈数，未扭曲一行可直接用 $\beta=0$。

| 模型 | $(n,t,m)$ | 七个逐权指数 | $(\Delta,D)$ |
| --- | --- | --- | --- |
| 无味线扭曲 | $(1,0,0)$ | $(4,1,0,9,4,1,9)$ | $(0,0)$ |
| 同号味线 | $(1,1,0)$ | $(5,2,1,10,5,2,10)$ | $(1,0)$ |
| $B/B^*$ | $(1,1,1)$ | $(7,1,1,7,7,1,7)$ | $(-11,-36)$ |

三个例子的 $n=1$ 给非零电磁磁通，表中的两条扭曲记录直接实现 $z=1$。味线 $B$ 是外加背景，电磁圆群在其纤维上作用平凡。表中验证了丛上的平行电磁作用和七个净权重的四项微扰反常。若将味线作用纳入规范群，须另查含味线电流的反常。例如按一套五个物质多重态、以 $r=3Q$ 计，混合迹 $\operatorname{Tr}(r^2\eta)$ 在两种味线分配下分别为 $48$ 和 $0$。逐权指标公式采用 Atiyah–Singer 指标定理，DOI 10.2307/1970715。[味线作为额外规范因子时的公开检查](ch39-flavor-twisted-five-index-image.md)

如果额外保留原锁定单线同态，用锁定幂 $k_i$ 代替公式中的 $r_i$。同序的 $y-d=0$ 给 $m=-\epsilon n$，代入 $x-u=0$ 给 $(5+\epsilon)n=0$。反序的 $x-u=0$ 给 $m=2\epsilon n$，代入 $e-p=0$ 给 $(14+2\epsilon)n=0$。两种味线和两种排序均强迫 $n=m=0$，只余共同的味线自交贡献 $t$。电磁荷仍按固定的 $3Q$ 取值。$n=0$ 允许非零且自交为零的第一陈类。

## 公开来源、复算与范围

复算程序只用 Python 标准库整数运算。它在七个基向量上核对四个反常线性式、三次式的消元恒等式、两种弱排序、反序时钟例子、$T^4$ 的聚合指数族、两种味线的整除条件以及标准电磁约化的三个显式例子。

```sh
python3 -B ch39-neutral-lepton-continuum-index-obstruction.py
python3 -B ch39-neutral-lepton-continuum-index-obstruction.py | shasum -a 256
```

复算退出码为 0，输出 10 行。标准输出原字节的 SHA-256 为 `607e1898b6be6f4f7ec116f4fef4cc8ebcf1779a3a49e59e3ba096cbcb01a16c`。脚本的 SHA-256 为 `ec4da9abc92061cad9dcf25803b3693efd9a6d08b36b6c05edb86e461723eaa3`。[整数复算脚本](ch39-neutral-lepton-continuum-index-obstruction.py)

证书原字节取自实验仓固定提交 a635500c3d12f0856e440b08ab03707429acb5aa，与表中的公开提交逐文件相符。

| 文件 | 公开提交 | SHA-256 |
| --- | --- | --- |
| [ch39-sm-five-index-image.md](ch39-sm-five-index-image.md) | `0964234361bb4acedae1bbbbd510269ad3eea779` | `814e3dc60a69aa9e135746c2bf53d47954e0e755b13e343bd7357f5cb3b3f8ad` |
| [ch39-flavor-twisted-five-index-image.md](ch39-flavor-twisted-five-index-image.md) | `b7a60e2da04faa1692aae1dc1dd3521c66a921ad` | `0f47649e74b9ecd96c1e72918c0138fd2337fa95542b4c706049f4e78e79317b` |
| [ch39-sm-clock38-representation-indices.md](ch39-sm-clock38-representation-indices.md) | `bbae4186984d52d4ecae922e7c877a670b830fd9` | `1e8d7bbd11ceeb84a1e14fabe881574b09c306bdf39085368da6198ba20bd0ff` |
| [ch39-all-powers-remnant-identifiability.md](ch39-all-powers-remnant-identifiability.md) | `547283b5a5545ac88f1d683c36abda3a8ea87e26` | `e4b217b784e3aaff49e4cdb290342d06d24ed1c13190f9e5225628d077fbdb09` |

标准模型电荷反常的冻结来源是锁定 `trureturing@dev` 提交 `8a5f3e72049ce3567c5f61062104bf531ddaeecd` 中的
`D5/S3/Quantum/Gauge/FiniteSpectralTripleSM.anomaly_cancel`。权重与共轭表示的公开形式化来源还包括
`D5/S3/Quantum/Gauge/SU5SO10GrandUnification4D.su5_fermion_weight_actions` 和
`D5/S3/Quantum/Gauge/SU5SO10GrandUnification4D.su5_cubic_anomaly_cancellation`。
已在书库提交 aedcbb8db718f346b588da7c0d7d0682e7749b52 的锁文件核对这三条的实际签名，并读取固定的 Golden/Frozen/state 中对应模块，三条类型均为 theorem。第一条只证明固定单代超荷迹，后两条只证明对角权作用与固定外平方加对偶的三次迹。这里的任意七重数消元、连续自旋指标及味线构造采用书面代数证明和公开指标定理，证据级别为模型内推导及整数复算。对应冻结文件为 Golden/Frozen/state/D5/S3/Quantum/Gauge/ 下的 FiniteSpectralTripleSM.lean.json 与 SU5SO10GrandUnification4D.lean.json。

结论只适用于没有额外手征物质、没有反常流入、使用普通自旋四维 Dirac 指标的连续统模型及上述两种外加味线扩展。格点连续极限、轻模配对和相互作用仍是第二问的开放条件，原四问仍开放。
