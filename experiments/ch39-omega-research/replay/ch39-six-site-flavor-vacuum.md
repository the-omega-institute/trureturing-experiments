# 十九站壳的六站吸引势自发选择味真空

在原壳六外站上引入一个单位范数复场。取原零能磁拉普拉斯 $L$ 的平方在六外站上的压缩 $K$，加逐站吸引 $-\lambda\sum_j|\psi_j|^4$。对任意两钟相位、两个 Berry 取向及 $\lambda\ge928/7$，每个全局极小元都有唯一一站承载超过 $7/8$ 的概率。由场密度读出的旋转荷一序参量 $z$ 满足 $\operatorname{Im}(z^3)\ne0$。取向读数 $s=b$ 进一步排除酉反射与 CP 的合成不动点。沿用已给的三味有效顶角，每个极小元都给简单、正的上下质量平方谱与 $J\ne0$。这是新增有限变分模型的书面推导，结论覆盖整张双钟环面。

已有标记模型在指定某站之后读出 $z$。已有全壳 Higgs 势也有特定输入处的循环破缺见证。这里的独立结果是用同一个六维变分式给出**全钟、全极小元**的解析阈值，并同时核对原壳两种取向与反射 CP。 [选站读出](https://github.com/the-omega-institute/trureturing-experiments/blob/c2aa85ba0f7780f7d385c53050c637bb6cca644c/experiments/ch39-omega-research/replay/ch39-shell-reflection-flavor-source.md) · [公开全壳味动力学对照](https://github.com/the-omega-institute/trureturing-books/blob/55c02ced587b4e5c4e1603e5fa61f6c19d5bdb66/books/omega-unification/zh/ch08-flavor-boundaries-and-gates.md#sec-ou-ch08-dynamical-z3-higgs-blind-transfer-strong-cp)

## 从原有向边压缩动能

原壳的站点是第一卦限球面 $|x|^2=867$ 的十九个整数点。六个外站是 $(1,5,29)$ 的全排列。两站平方弦距 $d\le804$ 时连边。写 $w=(e^{i\alpha},e^{i\beta})$，分别给 $d=724,804$，写 $o=(17,17,17)$。原有向边相位是
$$
\begin{aligned}
u_{xy} &=
\frac{867(867+o\cdot x+x\cdot y+y\cdot o)-i\sqrt{867}\det(o,x,y)}
{\big|867(867+o\cdot x+x\cdot y+y\cdot o)-i\sqrt{867}\det(o,x,y)\big|},\\
U_{xy}(b,w)&=\nu_{xy}\,u_{xy}^{\,b}\,w_1^{\chi_{724}(x,y)}w_2^{\chi_{804}(x,y)} .
\end{aligned}
$$

$\nu_{xy}=-1$ 当且仅当 $d=200$。相应钟边从外六站指向 $(13,13,23)$ 的某一排列时 $\chi_d=+1$，反向取 $-1$，其余取零。取 $L_{xx}=\deg(x)$，有边时 $L_{xy}=-U_{xy}$，无边时为零。它是原零能算子的边动能部分。令 $E:\mathbb C^6\to\mathbb C^{19}$ 按外站零延拓，定义

$$
K_{b,w}=E^\dagger L_{b,w}^{\,2}E,\qquad
\mathcal E_{b,w}(\psi)=\psi^\dagger K_{b,w}\psi-\lambda\sum_{j=1}^6p_j^2,\qquad
p_j=|\psi_j|^2,\quad\|\psi\|^2=1.
$$

此处选用整壳先平方再压缩，以保留走进内站再返回外站的输运。六外站按字典序从 0 编号。$K_{01}$ 的六条两步路径分别给 $w_1,w_1^{-1},1,1,1,1$，$K_{05}$ 对 $w_2$ 有同一结构。两个极端频率的系数都是单位模的路径相位。因此 $|K_{01}|^2$ 的 $w_1^2$ 系数非零，$|K_{05}|^2$ 的 $w_2^2$ 系数也非零。换规范不改变这些模平方。 [零能算子及原相位](https://github.com/the-omega-institute/trureturing-experiments/blob/f9fd88dd35f2fe6a258b74e7a36352d68b5eb284/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [原图整数定义](https://github.com/the-omega-institute/trureturing-experiments/blob/b754f024533fd2d608e461b59019be2597208763/experiments/ch39-omega-research/replay/ch39-true-arc-hodge-period-rank.py)

用 $P_gf(x)=f(g^{-1}x)$ 表示站点置换，用 $\kappa$ 表示固定站点取共轭。$\rho(x_1,x_2,x_3)=(x_2,x_3,x_1)$ 保持 Berry 行列式，$M(x_1,x_2,x_3)=(x_1,x_3,x_2)$ 将其反号。两者都保持点积、$\nu$、钟类与钟边方向。$\kappa$ 同时翻转 Berry 取向和钟相位。定义反幺正 $C=P_M\kappa$ 并在味读出上将它识别为 CP。按顺序 $\rho,M,\kappa,C$，$K$ 的协变式为

$$
\begin{aligned}
 K_{b,w}&=P_\rho K_{b,w}P_\rho^{-1},&
 K_{-b,w}&=P_MK_{b,w}P_M^{-1},\\
 K_{-b,\bar w}&=\overline{K_{b,w}},&
 K_{b,\bar w}&=P_M\overline{K_{b,w}}P_M^{-1}.
\end{aligned}
$$

这些等式先在全壳逐边成立，经矩阵平方及外站压缩传递下来。$U_{yx}=\overline{U_{xy}}$ 给自伴性。任意逐站相位变换 $L\mapsto GLG^\dagger$ 给 $K\mapsto G_{\rm out}KG_{\rm out}^\dagger$，同时 $p_j$ 保持不变。在换规范后的表示中，相应的对称作用也随基变换。$\mathcal E$ 的四次项在这些操作下不变。

## 全局极小元的集中界

单位球面紧，故固定 $(b,w)$ 时极小元存在。原图上每个外站的全图度为 10。外站诱导子图恰有三条互不相交的 $d=32$ 边。令 $A_{\rm out}$ 为其带相位邻接矩阵，则 $A_{\rm out}^2=I$，所以外块 $L_{\rm out}=10I-A_{\rm out}$ 满足 $L_{\rm out}^2\ge81I$。记余下十三站到六外站的反向块为 $B^\dagger$，即 $B$ 将外站场送往余下十三站，则

$$
K=L_{\rm out}^2+B^\dagger B\ge81I,\qquad
K_{jj}=\sum_x|L_{xj}|^2=10^2+10=110 .
$$

任意单站单位矢量的能量都是 $110-\lambda$。这个试态的能量对于有限 $\lambda$ 严格高于最小值。对其匹配邻站，$K$ 的相应非对角元含模为 20 的直接边项和九个单位模的共同邻站项，故模至少为 11。取该邻站的一阶复振幅扰动，可选相对相位使二次型的一阶变化严格为负，而单位范数和四次项的一阶变化为零。这也排除了有限 $\lambda$ 时概率恰为一的极小元。

因此每个全局极小元都满足 $\lambda(1-\sum_jp_j^2)<29$。更一般地，与最优单站试态比较时，非严格版本的右端可取 $\min_j K_{jj}-\lambda_{\min}(K)$，并且该数不超过 $2\inf_{c\in\mathbb R}\|K-cI\|$。在本壳上 $\lambda\ge928/7$ 给

$$
\sum_jp_j^2>\frac{25}{32},\qquad
\sum_jp_j^2\le m,\qquad
\sum_jp_j^2\le m^2+(1-m)^2,\qquad m=\max_jp_j.
$$

前两式给 $m>1/2$。第三式的右端在 $m>1/2$ 上单调递增，且在 $m=7/8$ 时等于 $25/32$，故 $m>7/8$。每个极小元只在一个外站达到这个权重。写 $\varepsilon=1-m$，还得 $2\lambda\varepsilon(1-\varepsilon)<29$。$928/7$ 是本比较法所得充分阈值，最小吸引强度仍待确定。

## 三条 CP 不动线与等能轨道

取 $\omega=e^{2\pi i/3}$，用原标记坐标 $Z(x)=x_1+\omega^2x_2+\omega x_3$ 读出 $z=\sum_j p_jZ(x_j)$。在 $\rho$ 下 $z\mapsto\omega z$，在 $M,C$ 下 $z\mapsto\bar z$。极点辐边相位为一。同钟三角 $o\to x\to j_d(x)\to o$ 的 Berry 相位按几何符号 $\epsilon=\pm1$ 分组后，$W_{d,\epsilon}=w_d(a_d+i b\epsilon c_d)/\sqrt{a_d^2+c_d^2}$，其中 $(a_d,c_d)$ 为 $(10\sqrt3,1)$ 或 $(23\sqrt3,-2)$，$w_d$ 指对应钟相位。因此
$$
s=\frac{a_d^2+c_d^2}{2a_dc_d}\operatorname{Im}(W_{d,+}\overline{W_{d,-}})=b .
$$

两只钟都给这个值。$s$ 在 $\rho,C$ 下不变，在 $M$ 下变号。 [两组 Wilson 三角与取向约定](https://github.com/the-omega-institute/trureturing-experiments/blob/c2aa85ba0f7780f7d385c53050c637bb6cca644c/experiments/ch39-omega-research/replay/ch39-shell-reflection-flavor-source.md)

$z^3$ 为实数的充要条件是 $\operatorname{Im}(\omega^k z)=0$ 对某个 $k\in\{0,1,2\}$ 成立。对每条线，六个站点的 $\operatorname{Im}(\omega^k Z(x))/\sqrt3$ 为 $-14,-12,-2,2,12,14$。若 $x_*$ 承载 $m=1-\varepsilon$，沿每条线取使 $Z(x_*)$ 为正的法向，则相应的有向投影至少为

$$
\sqrt3\bigl(2(1-\varepsilon)-14\varepsilon\bigr)>0 .
$$

所以 $z$ 与 $Z(x_*)$ 关于三条线都在同侧。恒等式 $\operatorname{Im}(z^3)=-4\prod_{k=0}^2\operatorname{Im}(\omega^kz)$ 给 $\operatorname{Im}(z^3)$ 与 $\operatorname{Im}(Z(x_*)^3)$ 同号。仅凭最大站点权重排除这些线时，$7/8$ 恰为临界值。在线的一侧把 $7/8$ 权重给投影为 $2\sqrt3$ 的站，余下给投影为 $-14\sqrt3$ 的站，所得混合正在线上。

对 $g=\rho^k$，$gC$ 的标量不动条件是 $z=\omega^k\bar z$，因此已被排除。对 $g=\rho^kM$，$gC$ 翻转非零的 $s$，也没有不动点。结论成立于标量读出，故逐站换规范或整体调相也无法使原态成为 $gC$ 不动点。

固定 $w$ 并同时允许两种 $b$ 时，每个全局极小元在 $\langle\rho,M\rangle$ 下产生一个等能六元轨道，整体相位已取商。非恒等旋转移动唯一最大站，任何酉反射改变 $b$。固定一个 $b$ 时，每个这样的轨道在该取向留下三个等能点。CP 保持 $b$，把极小元从 $w$ 映到 $\bar w$，并翻转 $s\,\operatorname{Im}(z^3)$。在 $w=\bar w$ 的四处钟背景，CP 因而给同一背景下至少两个不同的等能六元轨道。如果两钟本身也在整张环面中变分，紧性给联合极小元，CP 同样给至少两个等能酉轨道。一般固定 $w$ 时，CP 配对的等能性跨 $w,\bar w$ 成立。每个集中区域内的唯一性以及轨道总数仍待确定。

## 给定有效顶角的 Jarlskog 不变量

沿用已有有效顶角。设 $A=\operatorname{diag}(1,2,3)$，$S_{12}=S_{23}=S_{31}=1$ 且其余元为零，$P$ 交换第二、第三味。令 $F_u(z)=A$，$F_d(z)=A+zS$，并取

$$
Y_f(z,s)=\frac{1+s}{2}F_f(z)+\frac{1-s}{2}P F_f(\bar z)P .
$$

以 $\operatorname{diag}(1,\omega^2,\omega)$ 实现旋转，以 $P$ 实现酉反射，以味基共轭实现 CP。复算对任意复 $z$ 和实 $s$ 检验了三条顶角协变式。在 $s=b=\pm1$ 时，令 $H_f=Y_fY_f^\dagger$，直接展开给

$$
\det[H_u,H_d]=1440\,i\,s\,\operatorname{Im}(z^3),\qquad
|\det Y_d|=|6+z^3| .
$$

上型平方谱为 $1,4,9$。下型平方谱严格为正，因为 $6+z^3$ 的虚部非零。若三维厄米下型矩阵有重根，它可写成 $tI$ 加秩至多一的厄米矩阵，与 $H_u$ 的交换子秩至多二，将使上式行列式为零。因此 $\Delta_d=\prod_{i<j}(m_{d,j}^2-m_{d,i}^2)>0$，其中质量平方按升序排列。用 $\det[H_u,H_d]=2iJ\Delta_u\Delta_d$ 的约定且 $\Delta_u=120$，得到每个极小元上
$$
J=\frac{6s\,\operatorname{Im}(z^3)}{\Delta_d}\ne0 .
$$

它在酉轨道内符号不变，CP 配对时变号。单站 $(1,5,29)$ 的旧校验值 $J^2=6858432/9341486107$ 只用于复算顶角公式。实际有限 $\lambda$ 的极小元有非零的站外权重，$J$ 由各极小元自己的 $z$ 决定。 [有效反射协变顶角](https://github.com/the-omega-institute/trureturing-experiments/blob/b966ceb407d8da3c0dcdff91401aedd3e0767cda/experiments/ch39-omega-research/replay/ch39-three-cover-reflection-flavor-cp.md) · [Jarlskog 恒等式](https://doi.org/10.1103/PhysRevLett.55.1039)

## 适用范围及复算

新增前提是六站可独立优化的单位范数复场、动能的平方压缩选择、吸引项、同时纳入两个取向以及所沿用的味顶角和壳 CP 识别。单位范数使负局域四次项有下界。若解除范数约束，单独该项沿站点射线向 $-\infty$ 发散。加 $\eta\|\psi\|^4$ 且 $\eta>\lambda$ 则总齐次四次项严格为正，并在单位球面只加常数。若物质模型要求的是**逐站排斥** $+\lambda\sum p_j^2$，上述集中证明失去适用条件。对本 $K$，用六站等权试态和 $K\ge81I$ 比较，反而得到排斥势的任何极小元满足 $\sum_j(p_j-1/6)^2\le82/\lambda$。这里用每行的非对角绝对值和至多 $29+4\cdot6=53$，故 $K\le163I$。原壳的正逐站 Higgs 势有自己的驻点和字符结论。 [正逐站荷三 Higgs 模型](https://github.com/the-omega-institute/trureturing-books/blob/55c02ced587b4e5c4e1603e5fa61f6c19d5bdb66/books/omega-unification/zh/ch08-flavor-hierarchy-and-ckm.md)

$\lambda$ 与味耦合系数是有效模型数据。从同一主联络作用量推出集中势、选择 Berry 部门、决定轻空间的代数与手征动力学、推导观测质量和混合依然开放。均一的公式适用于实际零点代入的钟相位，但没有给零点高度选择、实际 CKM 标定、原图镜像到同一三盖的周期交织，或任何由 RH 导出的耦合。 [原壳与三盖的周期障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/c2aa85ba0f7780f7d385c53050c637bb6cca644c/experiments/ch39-omega-research/replay/ch39-shell-reflection-flavor-source.md#与三盖反射之间的周期障碍) · [四问的第一性原理范围](https://github.com/the-omega-institute/trureturing-books/blob/55c02ced587b4e5c4e1603e5fa61f6c19d5bdb66/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录用 Python 3.10 以上与 SymPy 运行。几何输入为同目录的 ch39-true-arc-hodge-period-rank.py，固定来源见上文的原图整数定义。脚本另用平方和与点积枚举核对原图，核验 270 个定向边记录、两钟整数指数、临界投影和一般 $z$ 的味恒等式。全局极小元的结论来自以上不等式。 [精确复算](ch39-six-site-flavor-vacuum.py)

~~~sh
python3 -B ch39-six-site-flavor-vacuum.py
shasum -a 256 ch39-six-site-flavor-vacuum.md ch39-six-site-flavor-vacuum.py ch39-true-arc-hodge-period-rank.py
~~~
