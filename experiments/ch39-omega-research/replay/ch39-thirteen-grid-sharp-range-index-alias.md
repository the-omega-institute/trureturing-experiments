# 同一完整十三格 Bloch 矩阵的连续 Dirac 指数何时分歧

在固定 Bloch 角和固定周期轨道基下，定义坐标跃迁程数 $R=\max_{H_\nu\ne0}\|\nu\|_\infty$。在每轴含原点的十三个等距角组成的 $13^4$ 格上，**$R=7$ 是完整采样矩阵可以对应不同连续 Dirac 净味指数的最小程数**。在固定公开的四带 $(1,3)$ 模型的全部 28,561 个采样矩阵上，四个有隙延拓给出指数 $3,2,0,1$。Dirac 算子取定向平坦自旋四环面，用最低带谱线作扭曲。原见证用 $k_3$ 绕数 $3,16$，对应的较大程数为 $16$，指数为 $3,16$。这里保留其中的原始 $3$ 绕模型，只改第二个 Pauli 因子，把出现歧义所需程数从 $16$ 压到锐界 $7$。[固定公开见证 §5](https://github.com/the-omega-institute/trureturing-experiments/blob/8abd3c4be6489513308e87b98fea7e0476c23aa5/experiments/ch39-omega-research/replay/ch39-finite-range-berry-curvature-fourier-obstruction.md#5-十三格采样坐标和度量)

## 1. 完整矩阵的唯一性与首次混叠

设 $H(k)=\sum_{\nu}H_\nu e^{i\nu\cdot k}$，其中 $\nu\in\mathbb Z^4$，$H_{-\nu}=H_\nu^\dagger$。若各坐标的频率都在 $[-6,6]$，它们逐轴给出模 $13$ 的全部互异余类。离散正交性逐矩阵元给出

$$
H_\nu=13^{-4}\sum_{m\in\{0,\ldots,12\}^4}H(2\pi m/13)\,e^{-2\pi i m\cdot\nu/13}.
$$

因此在该程数内，采样矩阵唯一确定连续 $H$。固定同一孤立带及同一底空间识别，谱线和 Dirac 指数随之唯一。此下界适用于任意固定矩阵维数，也允许各轴的 Fourier 模共同出现在同一个跃迁项中。

取 Pauli 矩阵 $\sigma=(\sigma_x,\sigma_y,\sigma_z)$，并定义

$$
\begin{aligned}
h(k_1,k_2)&=(\sin k_1,\sin k_2,-1+\cos k_1+\cos k_2)\cdot\sigma,\\
H_t(k)&=h(k_1,k_2)\otimes I_2+I_2\otimes (d_t(k_3,k_4)\cdot\sigma),\\
z&=e^{ik_3},\qquad p_t(z)=z^3+t(z^6-z^{-7}),\\
d_t(k_3,k_4)&=(\operatorname{Im}p_t(z),\sin k_4,-1+\operatorname{Re}p_t(z)+\cos k_4).
\end{aligned}
$$

当 $t=0$，第二因子恰为 $h(3k_3,k_4)$。当 $z^{13}=1$，$z^6-z^{-7}=z^{-7}(z^{13}-1)=0$，所以 $H_t(k)=H_0(k)$ 逐项成立。实部和虚部分别带出相反频率，故 $t\ne0$ 时 $k_3$ 方向的最大绝对频率恰为 $7$，其余三轴均为 $1$。程 $6$ 与程 $-7$ 之间的混叠直接发生在一对同余模上。

## 2. 谱隙和度数的取向

写 $p_t=v+iw$，则

$$
|d_t|^2=w^2+1+(v-1)^2+2(v-1)\cos k_4,\qquad
\min_{k_4}|d_t|=\min(|p_t|,|p_t-2|).
$$

所以第二因子有隙当且仅当 $p_t(S^1)$ 避开 $0,2$。写 $A=|(\sin k_1,\sin k_2,-1+\cos k_1+\cos k_2)|$、$B=|d_t|$，四个本征值是 $\pm A\pm B$，最低本征值到其余谱的距离为 $2\min(A,B)$。第一因子满足 $A^2=1+2(1-\cos k_1)(1-\cos k_2)$，故 $A\ge1$。

取二维环面的取向 $dk_3\wedge dk_4$、球面外法向、Pauli 约定 $[\sigma_i,\sigma_j]=2i\epsilon_{ij\ell}\sigma_\ell$。对 $n=d_t/|d_t|$，下带投影 $P=(I_2-n\cdot\sigma)/2$ 的实 Berry 曲率 $i\operatorname{Tr}(P\,dP\wedge dP)$ 是球面积形式拉回的一半。下带第一陈数等于 $\deg(n)$。北极的原像满足 $w=0$，并且或者 $k_4=0,\ v>0$，或者 $k_4=\pi,\ v>2$。在每个横截原像处，$(n_x,n_y)$ 的正向 Jacobian 为 $\partial_{k_3}w\cos k_4/|d_t|^2$。对 $p_t-c$ 而言，向上穿越正实射线计 $+1$，向下计 $-1$。两类原像由 $\cos k_4$ 给出相反符号，因而

$$
d=\deg(n)=\operatorname{wind}(p_t,0)-\operatorname{wind}(p_t,2).
$$

若射线交点不横截，可给 $w$ 加任意充分小的通用实常数。两条绕数和球面度数都在这段有隙同伦上恒定。第一因子按同样约定具有下带陈数 $+1$，北极唯一原像为 $(0,0)$ 且局部度数为 $+1$。

## 3. 整数根计数与正谱隙证书

取 $t=a/b$ 且 $b>0$。对 $c=0,2$，

$$
P_c(z)=b z^7(p_t(z)-c)=a z^{13}+b z^{10}-bc z^7-a.
$$

若 $N_c$ 是 $P_c$ 在开单位盘内按重数的根数，则辐角原理给 $\operatorname{wind}(p_t,c)=N_c-7$。这在 $a=0$ 也成立。此时 $P_c=z^7(z^3-c)$，直接给 $(N_0,N_2)=(10,7)$。

复算使用 Cayley 变换 $z=(1+s)/(1-s)$，开单位盘对应 $\operatorname{Re}s<0$。取 $D=\deg P_c$ 和 $S(s)=(1-s)^D P_c((1+s)/(1-s))$。下表各例均有 $P_c(-1)\ne0$，所以 $S$ 保持 $D$ 次，且 $S(1)\ne0$。Routh 表前两行由 $S$ 的降幂系数交错取得。记相邻两行为 $u,v$，补零后下一行的第 $j$ 项可取 $\operatorname{sgn}(v_0)(v_0u_{j+1}-u_0v_{j+1})$，再除以各项的正公因数。这与通常 Routh 表只差正的行缩放，故保留首列符号。首列各项非零，右半平面根数等于首列变号数。下面的正谱隙证书也单独排除了虚轴根，因而 $N_c=D$ 减去变号数。

| $t$ | $c=0$ 首列符号 | $c=2$ 首列符号 | $(N_0,N_2)$ |
| --- | --- | --- | --- |
| $0$ | `+++++++++++` | `++++-+++++-` | $(10,7)$ |
| $2/3$ | `+-+++++-++++++` | `--+++-+---+++-` | $(9,7)$ |
| $1$ | `+-+++++-++-+++` | `--+++-+---+++-` | $(7,7)$ |
| $2$ | `+-+++++-++-+++` | `+-+++-+---+++-` | $(7,6)$ |

当 $t=0$，$|p_0|=1$ 且 $|p_0-2|\ge1$。对后三例分别取 $m=16,16,5$。令 $x=z+z^{-1}\in[-2,2]$，把 $|b(p_t-c)|^2$ 的共轭 Laurent 项配对，用 $C_0=2,\ C_1=x,\ C_{j+1}=xC_j-C_{j-1}$ 代入 $z^j+z^{-j}=C_j(x)$。这样 $F(x)=m^2|b(p_t-c)|^2-b^2$ 是整数多项式。把 $[-2,2]$ 切成 $L=128$ 个闭区间，每段代入 $x=(-2L+4i+4u)/L$，其中 $0\le i<L,\ 0\le u\le1$。若 $A_j$ 是 $L^{13}F(x(u))$ 的幂基系数，则其第 $r$ 个 Bernstein 系数为 $\sum_{j=0}^r A_j\binom rj/\binom{13}j$。复算乘上 $\operatorname{lcm}_{j=0}^{13}\binom{13}j$ 后，六组各 $128\times14$ 个整数全部为正。最小值见脚本输出。每段 Bernstein 基非负且总和为一，故 $F>0$ 覆盖整个实区间，得到 $|p_t-c|>1/m$。结合第一因子的谱界，即得下表的全环面最低带隙。

## 4. 四维陈类与全区间相图

令 $e_{ij}=[dk_i\wedge dk_j/(2\pi)^2]$，四环面取 $dk_1\wedge dk_2\wedge dk_3\wedge dk_4$ 定向。最低带 $L_t$ 是两个下带的张量积，故 $c_1(L_t)=e_{12}+d e_{34}$，并有 $\int_{T^4}c_1(L_t)^2=2d$。四环面切丛平凡，$\widehat A=1$，对用 $L_t$ 扭曲的手征自旋 Dirac 算子，指标公式给 $\operatorname{ind}D^+_{L_t}=\int_{T^4}\operatorname{ch}_2(L_t)=\frac12\int_{T^4}c_1(L_t)^2=d$。若按两个张量因子分别选下带或上带，两项陈周期分别乘以相应的 $+1$ 或 $-1$。最高带也孤立，平方积分和指数与最低带相同。两个混合张量因子各给 $-2d,-d$，这两条联合本征线在 $A=B$ 处对应 $H_t$ 的同一中间本征值。

| $t$ | 坐标程数 | $(\operatorname{wind}(p_t,0),\operatorname{wind}(p_t,2))$ | $c_1(L_t)$ | $\int c_1^2$ | $\operatorname{ind}D^+_{L_t}$ | 最低带隙 |
| --- | --- | --- | --- | --- | --- | --- |
| $0$ | $3$ | $(3,0)$ | $e_{12}+3e_{34}$ | $6$ | $3$ | $2$ |
| $2/3$ | $7$ | $(2,0)$ | $e_{12}+2e_{34}$ | $4$ | $2$ | $>1/8$ |
| $1$ | $7$ | $(0,0)$ | $e_{12}$ | $0$ | $0$ | $>1/8$ |
| $2$ | $7$ | $(0,-1)$ | $e_{12}+e_{34}$ | $2$ | $1$ | $>2/5$ |

对所有实 $t\in[0,2]$，可直接求出闭隙点。因 $p_t(\bar z)=\overline{p_t(z)}$，令 $z=e^{2iu}$ 并先看 $0\le u\le\pi/2$。乘以 $e^{iu}$ 后，等式 $p_t(z)=c$ 等价于

$$
\cos(7u)=c\cos u,\qquad \sin(7u)+2t\sin(13u)=c\sin u.
$$

在 $u=0$，$p_t=1$。在 $u=\pi/2$，$p_t=-1+2t$，所以 $t=1/2$ 对应 $c=0$，$t=3/2$ 对应 $c=2$。在 $0<u<\pi/2$，若 $c=0$，第一式给 $u=\pi/14,3\pi/14,5\pi/14$。此时 $\sin(13u)=\sin u$，因为 $\cos(14u)=-1$ 且 $\sin(14u)=0$。这三个角中只有 $u=3\pi/14$ 有 $\sin(7u)=-1$，故唯一正参数为

$$
t_*=\frac{1}{2\sin(3\pi/14)}=\frac{1}{2\cos(2\pi/7)}.
$$

由七次单位根和可知 $X=2\cos(2\pi/7)$ 满足 $X^3+X^2-2X-1=0$。所以 $t_*$ 满足 $t^3+2t^2-t-1=0$。几何表达式给 $2/3<t_*<1$，因为 $\pi/6<3\pi/14<\pi/4$ 且 $\sqrt2/2<3/4$。该多项式在 $[2/3,1]$ 的导数为正，并在 $801/1000$ 和 $802/1000$ 处异号，给出有理隔离区间。

若 $c=2$ 且 $0<u<\pi/2$，令 $x=2\cos(2u)$，则

$$
\frac{\cos(7u)}{\cos u}-2=x^3-x^2-2x-1=(x+1)(x^2-2x)-1.
$$

在 $[-2,-1]\cup[0,2]$ 上乘积 $(x+1)(x^2-2x)\le0$。在 $[-1,0]$ 上取 $y=-x$，该乘积是 $(1-y)y(y+2)\le3y(1-y)\le3/4$，因此第一式无解。合并共轭角，三个参数的闭隙点 $(k_3,k_4)$ 依次是 $(\pi,0)$、$(\pm3\pi/7,0)$、$(\pi,\pi)$。每个点允许任意 $(k_1,k_2)$。指标在各有隙连通区间恒定，依次为

| 参数区间 | $[0,1/2)$ | $(1/2,t_*)$ | $(t_*,3/2)$ | $(3/2,2]$ |
| --- | --- | --- | --- | --- |
| $\operatorname{ind}D^+_{L_t}$ | $3$ | $2$ | $0$ | $1$ |

## 5. 采样矩阵、谱与 Wilson 读数

只有本征值时，即使知道每个连续动量上的整个谱，也可以得到相反的指数。把原见证的第二因子改为 $h(-3k_3,k_4)$，范数只依赖 $\cos(3k_3),\cos k_4$，所以四条能量逐点相同，第二因子的陈数却由坐标反射从 $+3$ 变为 $-3$。这两个等谱模型的程数均为 $3$。

对本实验的四个同矩阵见证，由采样矩阵及共同规则构造的离散读数完全相等，例如用网格最低带投影和固定重叠规则得到的有限 Wilson 环。由离散 Fourier 变换得到的周期格算子也相同。若还指定每条实际跃迁的规范耦合或改变边界扭角，输入就可以包含更多信息。例如把第三轴的边界扭角设为 $\alpha$ 后，采样满足 $z^{13}=e^{i\alpha}$，第二因子的差由 $p_t-p_0=t z^{-7}(e^{i\alpha}-1)$ 给出。只要 $t\ne0$ 且 $\alpha\notin 2\pi\mathbb Z$，这些点的矩阵便可区分。固定公开的有限 Wilson 重叠证书使用闭合第五链和质量 $139/40$ 的 Wilson 核，其指标按自身核定义。把某个有限格指标与本实验的连续谱线指标等同，需要给定连续延拓、底空间识别和指标比较定理。[原有限 Wilson 证书](https://github.com/the-omega-institute/trureturing-experiments/blob/930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa/experiments/ch39-omega-research/replay/ch39-4194321-actual-joint-continuation.md)

这里采用给定的四带可分模型和谱线扭曲，证明第二问中从完整有限网格读数选择连续净味指数的条件性障碍。由同一圆弧主联络选中物理延拓仍是开放问题，原四问维持开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 6. 从实验仓库克隆复算

在含本证明与伴随脚本的 `trureturing-experiments` 克隆根目录执行下列命令。脚本只用 Python 3.9+ 标准库，整数核对过程独立于网络和 Git。方向、闭隙方程完备性与 Dirac 指标公式见上文。[复算脚本](ch39-thirteen-grid-sharp-range-index-alias.py)

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-thirteen-grid-sharp-range-index-alias.py
~~~

| 精确内容 | SHA-256 |
| --- | --- |
| 固定实验提交 `8abd3c4be6489513308e87b98fea7e0476c23aa5` 的实验 README | `d4509712919d5fa0f67466f5557abeb31bde227728087b281c1cfec8ab6dd9e0` |
| 同提交的 `ch39-finite-range-berry-curvature-fourier-obstruction.md` | `2096a487576b5b4400a16c6f1562a69ed1023d402cd93422244c92b4a66a6410` |
| 同提交的 `ch39-finite-range-berry-curvature-fourier-obstruction.py` | `18cde9aeb45cfa674a4f31eb7acb09fdb3a6ceedb74998c2397a5d8e50e5926e` |
| 同一源脚本的标准输出 | `27757cbc857c71504aae9059ce5e0b235dd544cd50748b0be9c52e9a76db16d6` |
| 固定实验提交 `930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa` 的十三格证书 Markdown | `11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb` |
| 固定书库提交 `884e2b35cf9b4309568b0c0f0f76d3080f21d004` 的 §33.9 所在 Markdown | `d3eedcd204c545f864bcc04afda2bbcec71a3637a8dd8bbb229e0117f14a37df` |
| 本次 Python 源码 | `45e8fb27c1fa3a83d6a6637611e406e053b5761076ff0c37905abc07beb159e4` |
| 本次标准输出（含末尾换行） | `b9f35a2be4b3f26ae13a604e62bcd9a61456345ec7b683236f4cebc94efa6a92` |
