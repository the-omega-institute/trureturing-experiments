# 共同 $G$ 联络上的五个 Spinᶜ Dirac 指标

沿用 $G=S(U(3)\times U(2))$ 以及五个左手关联丛
$(V\otimes W,W^*,\Lambda^2V,V^*,\det W)$，按 $(Q,L,u^c,d^c,e^c)$ 顺序取复指标。三代目标是三个秩向量，即 $(18,6,9,9,3)$。在 $T^4$ 上，一个独立选择的 Spinᶜ 行列式可以实现该目标。若把行列式限定为 $G$ 字符所给的 $d=k\,c_1(W)$，则 $T^4$ 对每个 $k$ 都排除目标。在可变闭光滑定向四流形上，字符情形恰在 $k$ 为奇数时可实现目标，且任何实现的签名均为 $-24$。[普通自旋基线](ch39-sm-five-index-image.md)

## 指标与整数反解

取闭连通光滑定向四流形 $M$。$V,W$ 的行列式带有共同平凡化 $\det V\otimes\det W\simeq\mathbf 1$，因此同一 $G$ 主联络诱导所有五个扭曲联络。设 $x=c_1(W)=-c_1(V)$，设 $d$ 为 Spinᶜ 行列式的第一陈类。记

$$
A=\langle x^2,[M]\rangle,\qquad B=\langle dx,[M]\rangle,\qquad
b=\langle c_2(V),[M]\rangle,\qquad c=\langle c_2(W),[M]\rangle,
\qquad g=\frac{\langle d^2,[M]\rangle-\sigma(M)}8.
$$

对指定的行列式线，Spinᶜ 提升的存在条件是 $d\bmod 2=w_2(TM)$。具体而言，$\mathrm{Spin}^c(4)\to SO(4)\times U(1)$ 是二重覆盖，局部标架与行列式过渡函数的提升在三重交上的符号障碍分别由 $w_2(TM)$ 和 $d\bmod 2$ 给出，联合障碍是两者的和。吴公式给 $A\equiv B\pmod2$。由 Spinᶜ 指标定理和签名定理，$g$ 是未扭曲的整数指标。四次顶项来自
$\widehat A(TM)e^{d/2}\operatorname{ch}(E)$，也就是

$$
I(E)=\operatorname{rk}(E)g+
\left\langle \operatorname{ch}_2(E)+\tfrac12 d\,c_1(E),[M]\right\rangle .
$$

这里 $\widehat A$ 的四次项为 $-p_1(TM)/24$，而 $\langle p_1(TM),[M]\rangle=3\sigma(M)$。[Atiyah–Singer 指标定理](https://doi.org/10.2307/1970715) · [Lawson–Michelsohn, *Spin Geometry*](https://press.princeton.edu/books/paperback/9780691085425/spin-geometry) · [Milnor–Stasheff, *Characteristic Classes*](https://press.princeton.edu/books/paperback/9780691081229/characteristic-classes)

用形式根 $v_i,w_j$ 表示 $V,W$，它们的和分别为 $-x,x$。五行依次取根 $v_i+w_j,-w_j,v_i+v_j\ (i<j),-v_i,w_1+w_2$。根和给出 $c_1(E)$，平方和的一半给出 $\operatorname{ch}_2(E)$。例如 $Q$ 的平方和的一半为 $2(x^2/2-c_2(V))+3(x^2/2-c_2(W))-x^2$。这给出

| 表示 | 秩 | $c_1(E)$ | 完整指标 |
| --- | ---: | ---: | ---: |
| $Q$ | 6 | $x$ | $6g+(3A+B)/2-2b-3c$ |
| $L$ | 2 | $-x$ | $2g+(A-B)/2-c$ |
| $u^c$ | 3 | $-2x$ | $3g+A-B-b$ |
| $d^c$ | 3 | $x$ | $3g+(A+B)/2-b$ |
| $e^c$ | 1 | $x$ | $g+(A+B)/2$ |

用原来的整数超荷 $q=6Y=(1,-3,-4,2,6)$ 定义 $D=\sum_E q_E I_E$，并令 $\Delta=I_{e^c}-I_{u^c}+I_{d^c}$。表中给出 $D=10B$、$\Delta=g+2B$ 以及唯一的反解

$$
B=D/10,\qquad g=\Delta-2B,\qquad A=2(I_{e^c}-g)-B,\qquad
b=2g+I_{e^c}-I_{d^c},\qquad c=g+I_{e^c}-B-I_L .
$$

对整数五元组，$D\in10\mathbb Z$ 恰保证所有反解参数为整数且 $A\equiv B\bmod2$。代回五行得到原指标。因此拓扑实现只需处理反解的 $g,A,B$ 和两个任意第二陈数。给定 $M,d$ 时，精确条件是 $g=(\langle d^2,[M]\rangle-\sigma)/8$，且存在整类 $x$ 同时给出 $A,B$。给定 $M$ 并允许选择 Spinᶜ 结构时，再在所有满足 $d\bmod2=w_2(TM)$ 的整类中取存在量词。普通 spin 令 $d=0$，于是 $D=0$ 且 $\Delta=\widehat A[M]=-\sigma/8$。普通未扭曲 spin 指标为偶数，$T^4$ 上为零。[普通自旋的整数像与拓扑实现](ch39-sm-five-index-image.md)

## 独立选择 Spinᶜ 行列式

**允许改变 $M$ 时，整数像恰为 $D\equiv0\bmod10$。** 设 $H$ 为双曲型交配对，基 $e,f$ 满足 $e^2=f^2=0,\ e\cdot f=1$，由 $S^2\times S^2$ 实现。连通和 $\mathbb{CP}^2$ 后另有平方 $+1$ 的基 $h$。再连通和 $|g|$ 个同符号对角块，符号取 $\operatorname{sgn}(g)$，由 $\mathbb{CP}^2$ 或其反向实现。交配对是各块的正交直和。取 $\varepsilon\in\{0,1\}$ 为 $A\bmod2$，置

$$
x=e+\tfrac{A-\varepsilon}{2}f+\varepsilon h,\qquad
d=(B-\varepsilon) f+h+3\sum_{j=1}^{|g|}h_j.
$$

$x^2=A$、$dx=B$。$d$ 在双曲型块坐标均偶，在每个对角块坐标均奇。交配对在模二上非退化，故按吴公式 $d\bmod2=w_2(TM)$。这些构造的 $H^2$ 无挠，逐块取平方即得 $\langle d^2,[M]\rangle-\sigma=8g$。

**在 $T^4$ 上，整数像恰为 $D\equiv0\bmod20$。** 标准四环面的交配对是 $3H$，可用四个次数一生成元的六个楔积成对配基并调整配对符号。$w_2=0$，而 $H^2$ 无挠，所以 $d$ 必为偶类，$B$ 必为偶数。反向对任意偶 $A,B$ 及任意 $g$，在两块分别取

$$
x=e_1+\tfrac A2 f_1,\qquad d=Bf_1+2e_2+2g f_2 .
$$

这给出所需的 $x^2,dx,d^2=8g$。三代目标的反解是 $(g,A,B,b,c)=(3,0,0,0,0)$。显式取 $x=e_1,\ d=2e_2+6f_2$。取平凡切标架给出的 spin 结构，再用第一陈类 $e_2+3f_2$ 的线丛扭曲旋量，就得到这个 Spinᶜ 结构。用同一规范丛和同一规范联络改回普通 spin 时，这五个指标全为零。

若允许变动流形但限定切丛可自旋，独立 Spinᶜ 行列式的整数像仍为 $D\equiv0\bmod20$。在任一 spin 流形上 $d\bmod2=0$ 强制 $d$ 为两倍整类。上面的 $T^4$ 已覆盖全部满足该同余式的五元组。

以上构造的 $b,c$ 由同一种规范丛施工给出。取 $c_1(A_x)=x$ 的线丛，先置 $V=A_x^{-1}\oplus\mathbf1^2,\ W=A_x\oplus\mathbf1$，可直接采用它们的行列式平凡化。分别在两个不交四球边界按所需次数用 $SU(2)$ 离合，其中 $V$ 用秩二子块。离合保留第一陈类和行列式平凡化。第二陈数改变量由 $S^4$ 上离合丛给出，次数一对应四元数 Hopf 线，其单位球丛 $S^7\to S^4$ 的 Gysin 序列给顶陈数 $\pm1$。带号次数因此可独立得到任意 $b,c$。三代实例直接用 $b=c=0$ 的直和丛。各构造中的线丛存在性来自复线丛由 $H^2(M;\mathbb Z)$ 分类，交配对直和来自连通和的 Mayer–Vietoris 分解。[规范丛离合的原构造](ch39-sm-five-index-image.md#实现构造) · [Gompf–Stipsicz, *4-Manifolds and Kirby Calculus*](https://doi.org/10.1090/gsm/020)

## 限定为原群字符

$G$ 的行列式映射 $(U,V_2)\mapsto\det V_2$ 满射，核为 $SU(3)\times SU(2)$。此核无连续一维字符，故任意 $G$ 字符均为 $\chi_k=(\det W)^k$，这里 $\det W$ 在群上表示弱块行列式。令 Spinᶜ 行列式为 $(\det W)^{\otimes k}$，则 $d=kx$。下列条件都施于五元组的唯一整数反解，$b,c$ 始终自由。

| 流形与字符 | 整数像的充要条件 |
| --- | --- |
| $T^4$，偶数 $k$ | $B=kA$，$A\in2\mathbb Z$，$g=k^2 A/8$ |
| $T^4$，奇数 $k$ | $B=kA$，$A\in8\mathbb Z$，$g=k^2 A/8$ |
| 可变闭光滑定向 $M$，$k=2m$ | $B=kA$，$A\in2\mathbb Z$，$g-m^2 A/2\in2\mathbb Z$ |
| 可变闭光滑定向 $M$，奇数 $k$ | $B=kA$，任意整数 $A,g$ |

在 $T^4$ 上，必要性来自 $\sigma=0$、偶交配对及 $kx$ 是偶类。偶数 $k$ 可取 $x=e+(A/2)f$。奇数 $k$ 须 $x=2y$，可取 $y=e+(A/8)f$。可变 $M$ 的偶数 $k=2m$ 强制 $w_2=0$，所以 $g=\widehat A[M]+m^2 A/2$。用 $S^2\times S^2$ 实现 $A$，再连通和适当定向的 K3 实现任意偶 $\widehat A$，每个 K3 或反向分别贡献 $2$ 或 $-2$，并令 $x$ 在新增块上为零。[自旋、K3 与 $\widehat A$ 的构造](ch39-sm-five-index-image.md#实现构造)

奇数 $k$ 时取 $x\bmod2=w_2(TM)$。用 $|A|$ 个符号为 $\operatorname{sgn}(A)$ 的对角块，令 $x$ 在每块坐标为 $1$，得到 $x^2=\sigma=A$。需要时用 $x=0$ 的 $S^2\times S^2$ 作共同起点。对 $s=\pm1$，再用一个双曲型块及八个符号为 $-s$ 的对角块拼成一个连通和。在双曲型块取 $x=2e+2s f$，在每条对角线上取坐标 $1$。这个块上 $x^2=8s-8s=0$，$\sigma=-8s$，且 $x$ 仍为特征类。令 $d=kx$，每块使 $g$ 增加 $s$。初始值 $(k^2-1)A/8$ 是整数，故添适当数量和符号的块可得到每个 $g$。

三代目标令 $A=B=b=c=0,\ g=3$。因此 $d=kx$ 蕴涵 $d^2=0$ 和 $\sigma=-24$，排除 $T^4$。偶数 $k$ 强制 spin，$\widehat A=-\sigma/8=3$ 与普通 spin 指标偶性冲突。对于每个奇数 $k$，取同一个显式背景

$$
M=(S^2\times S^2)\ \#\ 24\,\overline{\mathbb{CP}}^{\,2},\qquad
x=2e+6f+\sum_{j=1}^{24} h_j,\qquad h_j^2=-1 .
$$

于是 $x^2=24-24=0$、$\sigma=-24$，且 $kx$ 在双曲型块坐标为偶、对角坐标为奇，满足提升条件。取 $d=kx$ 和上文 $b=c=0$ 的直和规范丛。五个指标各为 $3\,\mathrm{rk}(E)$。一般构造还允许把 $g=3$ 换成其他整数，显示此处的三来自选定的拓扑数据。

## 行列式字符、提升与费米子规范作用

仅指定 $d$ 或行列式线，仍须给定覆盖定向标架的 Spinᶜ 提升。固定标架丛和行列式线的识别后，存在的二重提升构成 $H^1(M;\mathbb Z/2)$ 挠子，来自局部提升之差的符号过渡函数。若忘掉行列式线的具体识别，按线丛扭曲使行列式类增加其第一陈类的两倍，故 $H^2$ 的二挠也可产生相同行列式类的不同 Spinᶜ 结构。若另行选择 Spinᶜ 背景，原 $G$ 在五个扭曲丛上保持原作用，Spinᶜ 旋量携带独立的几何作用与联络。若把行列式线和其变换律都绑定到规范联络，可用字符诱导行列式联络，再以

$$
\{(s,g_0)\in\mathrm{Spin}^c(4)\times G:\ \det(s)=\chi_k(g_0)\}
$$

描述联合提升。局部写 $s=[u,z]$，则 $\det(s)=z^2$，而旋量因子取 $z$。在固定标架上，对应内部变换为 $\{(z,g_0):z^2=\chi_k(g_0)\}$。这说明旋量携带行列式因子的一半，在奇数 $k$ 时该半字符只能在提升后的群上作用。

具体地，在覆盖 $(A_3,B_2,t)\mapsto(t^{-2}A_3,t^3B_2)$ 上，$\chi_k=t^{6k}$。沿 $z=t^{3k}$ 的联合提升，五个全旋量的局部中央权为
$(1,-3,-4,2,6)+3k(1,1,1,1,1)$。这是一项共同平移。改变 $Y$ 与整数 $q=6Y$ 的换算只会共同缩放。原来的五个表示按秩加权的中央权之和为零，联合提升后的和为 $45k$。偶数 $k$ 有原群平方根字符 $\chi_{k/2}$，固定标架的内部二重覆盖可以分裂，按该分裂全旋量的五个内部表示各张量同一个 $\chi_{k/2}$。奇数 $k$ 沿覆盖的核 $\mu_6$ 上有 $t^{3k}=-1$ 的元素，故这个平方根无法下降成原 $G$ 字符。即便特定背景上的行列式线可开平方，群字符的障碍仍存在。

原群中心由 $t\mapsto(t^{-2}I_3,t^3I_2)$ 参数化。确实中心标量 $a,b$ 满足 $a^3b^2=1$，取 $t=ab$ 即得。五个中心相位分别为 $t^q$。若 $Q,d^c$ 同取 $-1$，两者之比给 $t=1$，随即与 $Q$ 的相位矛盾。唯一非平凡中心对合 $t=-1$ 只给 $Q,L$ 负号。因此原 $G$ 没有可与旋转双覆盖的负号配对、且对五种原费米子都作用为 $-1$ 的中心元素。联合提升的内部二重覆盖有对全旋量作共同负号的核元 $(-1,1_G)$，它投影到原群的单位元。

两种三代拓扑实例只给出净手征指标。原第二问要求同一圆弧主联络作用量选出三代，并构造有规范不变测度、严格局域性和连续极限控制的相互作用四维格点外尔理论。此处需要指定四维拓扑及 Spinᶜ 提升，字符联合提升还可能改变费米子的全规范作用。核的绝对维数和动力学选择仍待证明，原四问保持开放。[原第二问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [相互作用格点验收条件](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 复算

在本目录用 Python 3.10 或更新版本运行 `python3 -B ch39-spin-c-common-determinant.py`。脚本只用 Python 标准库，以有理数展开五个形式根族，核对整数像基及反解、三代目标、交配对构造和中心权。在旧固定方盒的 $(9,5,6,9,0)$ 上，反解得到 $B=-6/5$，故该五元组也超出任意闭四维共同 Spinᶜ 扭曲的整数像。程序复算代数和交配对，流形及丛的存在性由上文构造证明。[复算脚本](ch39-spin-c-common-determinant.py) · [旧固定方盒的五指标](ch39-sm-five-index-image.md#第-38-枚固定方盒和共同超荷线)
