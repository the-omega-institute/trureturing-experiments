# 原双钟共同弦响应的 Cartan 条件数与五步味通量

给三条味线赋予行列式为一的相位，令三线读取同一套有限非负整数谐波权。非零响应相对于基本表示的迹内积，Cartan 条件数至多为 $3$。在原五步证书使用的通量坐标中，对角比的环面上确界为 $(3+\sqrt5)/2$，每个有定义的相位点都严格低于它。把原十九点壳的两个标量钟相位嵌入这三条味线后，实际零点上的同一上确界依赖外部等分布输入。相反，原五步 Einstein–Dirac 模型的七权三代目标要求两条零指标味线的对角刚度相差五倍，因而排除这里的动能模型。

## 共同弦响应与精确等号

设 $z_i\in S^1$、$z_1z_2z_3=1$，给定有限组 $a_m\ge0$、$m\in\mathbb Z$。取
$$
w_i=\sum_m a_m|1-z_i^m|^2,\qquad d_i=\sqrt{w_i}.
$$
零频对响应无贡献。若没有正系数的非零频率，则 $w=0$。其余情形记活跃非零频率绝对值的最大公因数为 $g$。由非负性和 Bézout 恒等式，$w_i=0$ 当且仅当 $z_i^g=1$。两个零响应必推出三个皆零。若恰有一个零响应，另外两条线在每个活跃频率上互为逆，因而其正响应相等。在二维相位环面上，全零点恰是 $z_1^g=z_2^g=1$ 的 $g^2$ 个点。

在有限复向量空间中取 $X_m=\sqrt{a_m}(1-z_1^m)$ 和 $Y_m=\sqrt{a_m}\,z_1^m(1-z_2^m)$。两者的长度为 $d_1,d_2$，而 $\|X+Y\|=d_3$，故 $d_3\le d_1+d_2$。轮换得到其余两条。若 $d_1,d_2>0$，取等要求 $Y=tX$ 且 $t>0$。选 $X_m\ne0$ 的分量，则单位圆上的 $1,z_1^m,z_1^mz_2^m$ 是同一直线上的三个不同点，矛盾。因此指定一条不等式取等，当且仅当右边至少有一条零边。恰有一条零边时有两条等式，三边皆零时有三条等式。

## 迹内积与通量坐标的两种界

在 $H=\{h\in\mathbb R^3:\sum_i h_i=0\}$ 上取 $q_w(h)=\sum_i w_i h_i^2$ 和基本迹内积 $\langle h,h\rangle=\sum_i h_i^2$。写 $h=(h_1,h_2,-h_1-h_2)$，两者的矩阵为
$$
K=\begin{pmatrix}w_1+w_3&w_3\\w_3&w_2+w_3\end{pmatrix},
\qquad
M=\begin{pmatrix}2&1\\1&2\end{pmatrix}.
$$
这正是五步证书反例所用的两独立通量坐标。记 $S=\sum_i w_i$、$P=\sum_{i<j}w_iw_j$、$D=\sqrt{S^2-3P}$。方程 $\det(K-\lambda M)=3\lambda^2-2S\lambda+P=0$ 给迹内积下的两个本征值 $\lambda_\pm=(S\pm D)/3$。以 $d_i$ 为三角形的边，海伦式给 $4P-S^2=16\,\mathrm{Area}^2\ge0$。因此 $D\le S/2$，且
$$
\frac S6\le\lambda_-\le\lambda_+\le\frac S2,
\qquad \kappa_{\rm tr}(K)=\frac{S+D}{S-D}\le3\quad(S>0).
$$
任一非零响应给正定形式。条件数等于 $3$ 当且仅当三线响应是 $(0,W,W)$ 的置换且 $W>0$，这也恰是两端本征值各自取界的情形。条件数等于 $1$ 当且仅当三个响应相等且非零。对每套有活跃频率的权，前者可令 $z_3=1$ 并取 $z_1^g\ne1$ 达到，后者可取 $z_1=z_2=e^{2\pi i/(3g)},\,z_3=z_1^{-2}$ 达到，因为至少有一个活跃 $m/g$ 不被三整除。全零时两个本征值皆零，条件数和对角比都无定义。 [五步证书记号](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#5-任意正定-cartan-动能下的原度量反例)

令 $R=K_{11}/K_{22}$。若 $w_3=0$ 且 $S>0$，则 $R=1$。在 $w_3>0$ 时，令 $x=d_2/d_3$。三角不等式给
$$
R\le F(x)=\frac{(x+1)^2+1}{x^2+1}.
$$
令 $L=(3+\sqrt5)/2$、$x_*=(\sqrt5-1)/2$。有
$$
L-F(x)=\frac{(L-1)(x-x_*)^2}{1+x^2}.
$$
若 $R=L$，须同时有 $x=x_*>0$ 和 $d_1=d_2+d_3$，与对应三角不等式的严格性矛盾。若恰有一个零响应，按零响应在线 $1,2,3$ 上，$R$ 依次为 $1/2,2,1$。交换 $1,2$ 取倒数，故 $1/L<R<L$ 且两端都不能在任何点达到。这里的 $R$ 使用上列两个长度同为 $\sqrt2$ 的通量坐标生成元。

## 有理构造逼近锐界

固定任一有活跃频率的响应，记最大活跃绝对频率为 $B$。令 $C(s)=(1+is)/(1-is)$。取 $z_2=C(xt)$、$z_3=C(t)$、$z_1=(z_2z_3)^{-1}$，其中 $0<x\le1$ 且 $0<t\le1/(2B)$。设 $b=(1+x,x,1)$。由 $s-s^3/3\le\arctan s\le s$ 与 $v-v^3/6\le\sin v\le v$ 在所用的 $0\le s,v\le1$ 区间上成立，对每项 $0<|m|\le B$ 有
$$
2|m|t\,b_i(1-B^2t^2)\le |1-z_i^m|\le2|m|t\,b_i .
$$
具体地，绝对半角的正弦变量介于 $|m|t b_i(1-t^2/3)$ 与 $|m|t b_i$，上界至多 $2Bt$。乘入正弦下界，两项相对损失之和至多 $t^2/3+2B^2t^2/3\le B^2t^2$。逐频平方、乘同一非负权并相加，给 $R\ge(1-B^2t^2)^2F(x)$。

对整数 $n\ge1$，取 $x=2^{-n}\lfloor2^n x_*\rfloor$、$t=1/(B2^n)$。所有相位的实虚部有理，且 $L-R<8\cdot4^{-n}$。这个界由 $F(x)\le L$、$L-F(x)\le(L-1)4^{-n}$ 以及 $3L-1<8$ 得到。于是每一套固定的非平凡响应都具有同一锐上确界。交换线 $1,2$ 得到锐下确界。复算取 $B=5,n=12$，即 $x=2531/4096$、$t=1/20480$，逐项核验 $m=1,\ldots,5$ 的对角比均超过 $2618033903744/10^{12}$，且距锐界小于 $1/2097152$。混合后的比率是各逐频比率按其分母加权的均值，因此同一包围适用于这些频率的一切非零共同非负混合。负频率读同一弦长。

## 实际零点与原十九点壳的两只钟

原壳半径平方为 $867$。用三条平方弦长定义
$$
\theta_d=\arccos(1-d/1734)\quad(d=244,724,804),
\qquad \alpha=\theta_{724}-\theta_{244},\quad \beta=\theta_{804}-\theta_{244}.
$$
在高度 $T$ 取 $U=e^{iT\alpha},\,V=e^{iT\beta}$，选味相位映射 $(z_1,z_2,z_3)=(U,V,(UV)^{-1})$。这是从壳的两个标量角到对角 $SU(3)_F$ 的模型输入。对调味线只改变读出的坐标顺序。 [此前双钟几何与算术论证](https://github.com/the-omega-institute/trureturing-books/issues/948#issuecomment-7080372713)

频率有理独立可直接复核。依弦长顺序，$e^{i\theta_d}$ 位于三个虚二次域的合成域，平方类为 $-49166,-2534,-14874$。每个非空子积的绝对值都不是平方，所以任一个平方根符号可独立翻转。若 $p\alpha+q\beta\in2\pi\mathbb Z$，指数化后翻转 $724$ 或 $804$ 的平方根符号，分别给 $e^{2ip\theta_{724}}=1$ 或 $e^{2iq\theta_{804}}=1$。两底数均非单位根，因为 $2\cos\theta_d$ 是非整数有理数，单位根与其逆之和须为代数整数。故 $p=q=0$。特别地 $\alpha/\beta$ 无理。若 $T\ne0$ 且 $w=0$，则 $gT\alpha,gT\beta$ 同为 $2\pi$ 的整数倍，与无理比矛盾，所以全部实际正零点的 $R$ 均有定义，且都严格低于 $L$。

两枚已有独立编号证书的正零点可直接传递区间。表中用单谐波 $a_1=1$ 及上述固定的味线顺序。每次将整个有理高度闭窗送入 Arb，得到所列开区间。 [有限 Dirichlet 和、异号与绝对计数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/96b9379aba5bda8223d5ba867742676bfbe84eb7/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-finite-dirichlet-count.md)

| 正零点编号 | $K_{11}/K_{22}$ |
| ---: | ---: |
| $99\,596$ | $(9962/10000,9964/10000)$ |
| $4\,194\,321$ | $(9522/10000,9524/10000)$ |

如果采用已知的外部等分布输入，则实际零点上的上确界也等于 $L$。具体可在 RH 下使用 Landau 固定 $x>1$ 的零点指数和。对非平凡钟字符令 $c=p\alpha+q\beta\ne0$、$x=e^{|c|}$。RH 给 $x^\rho=x^{1/2}e^{i\gamma\log x}$，而 Landau 和为 $O_x(T)$，计重数的正零点数为 $\asymp T\log T$。除以计数，并按 $c$ 符号取共轭，Weyl 判据给二维 Haar 等分布。对每个正余量，有理构造给一个分母为正且比率大于 $L$ 减该余量的点。连续性给包含该点的开集，等分布保证任意高的实际正零点进入该集。有限证书提供上述两点的编号和读数。任意逼近的结论使用外部零点和及 RH，且无任何实际点精确取得。 [双钟等分布的既有来源](https://github.com/the-omega-institute/trureturing-books/issues/948#issuecomment-7080372713)

## 原五步度量上所有适用整味通量的刚度比

取固定标记四环面、原五步度量 $G=I_4-J_4/5$ 或正的常数倍、无源欧氏 Einstein 方程、常数整通量、全局平行味线分裂、标记的标准模型规范约化及 74e4 的 Yukawa 味赋号。要求七个逐色或无色权的实际 Dirac 手征核皆为 $(3,0)$，并以正定二次动能计算总应力。固定证书证明标准模型曲率为零，并证明实际曲率空间在 Hodge 星下稳定。此处在其上补充适用于所有味通量轨道的整格论证。记味通量为 $f_1+f_2+f_3=0$，避免与味相位混淆。 [固定原证书 74e4](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md)

设 $n_i=\frac12\int f_i\wedge f_i$。由实际核条件各 $n_i\ge0$，且和为三。非零曲率空间 $\mathcal W$ 至多二维，由整形式生成。在这个有理空间上 $A=\sqrt5\,\star$ 是有理算子且 $A^2=5I$，所以空间恰有两维。正、负两个星本征方向都出现，否则 $A$ 在有理空间上须是无理标量。楔积在 $\mathcal W$ 的符号因此为 $(1,1)$。在 $(f_1,f_2)$ 中楔积矩阵为
$$
\begin{pmatrix}
2n_1&n_3-n_1-n_2\\
n_3-n_1-n_2&2n_2
\end{pmatrix}.
$$
这排除 $(1,1,1)$。若排序为 $(2,1,0)$，两条零平方线的整代表可取 $f_1+f_2$ 与 $-f_1-2f_2$，配对恰为 $1$。

在这样的 Hodge 稳定平面，任意两条整零平方线若有配对为 $1$ 的代表，两个代表均原始且可分别写成两个整余切向量的楔积。理由是零平方的二形式可分解，因子平面为有理面，其饱和整子格的基楔积生成所有整二形式。配对为 $1$ 使四个整因子组成幺模基。星交换两条零平方线，因此两个因子平面在 $G^{-1}=I_4+J_4$ 下正交。这样原偶整格就分解成两个正交秩二整格。每块的正行列式 $4ac-b^2$ 模四为 $0$ 或 $3$，至少为三，乘积却须等于五，矛盾。因此只剩 $(0,0,3)$ 的置换。 [原证书中的整格分解判据](https://github.com/the-omega-institute/trureturing-experiments/blob/74e4e30da23bff786ff160f495e13a66706b6b98/experiments/ch39-omega-research/replay/ch39-native-five-link-coupled-seven-weight-obstruction.md#3-七权目标迫使标准模型规范曲率为零)

把指标三的线放在第三位，令 $u=f_1,v=f_2$。此时 $u\cdot v=3$。将二者写成正整数倍的原始整向量，则原始向量之配对为三的正因子，配对为一已被排除，因此 $u,v$ 本身原始。星交换两条零平方线并使 $u\cdot\star u>0$，故 $Au=r v$、$Av=(5/r)u$，其中 $r>0$。原标记上 $A$ 为整矩阵，由原始性得 $r,5/r$ 都是正整数，只有 $r=1$ 或 $5$。

对纯味曲率在 $(u,v)$ 坐标上用动能 $K$ 收缩，零应力等价于 $AK=KA^{\mathsf T}$，这里 $A$ 写为曲率平面在该基下的矩阵。因为在星本征基中，零应力恰要求自对偶与反自对偶之间的那项系数为零，换回原基便得到这个等价式。代入 $A=\begin{pmatrix}0&5/r\\r&0\end{pmatrix}$ 给
$$
\frac{K_{11}}{K_{22}}=\frac5{r^2}\in\{5,1/5\}.
$$
这项必要条件与 $K_{12}$ 无关，覆盖上述假设下所有整味通量，无须先枚举格轨道。因为两个通量坐标生成元长度相同，相对迹内积的条件数也至少为 $5$。若相位和通量读同一组平行味线，共同弦响应的条件数最多为 $3$，而且对角比严格介于 $1/L$ 和 $L$，两个判据均排除该响应作为这里的味动能。全零响应不能提供该证书要求的正定纯味块。结论依赖固定度量、常整通量、给定味赋号、经典欧氏场方程及指定动能。第 39 章从同一主联络导出动能与四项读数的四问仍开放。 [书中四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录运行以下入口。默认只用 Python 3 标准库，检查 100 个有理相位和权表组合、近锐界见证、三条弦的平方类及通量分类的有限整算术。固定五步复算及其有理外代数依赖按字节摘要加载。加入实际零点选项后，用单线程 Arb 复算原两枚零点的四个端点计数、读取整个有理闭窗再验证表中比率。解析证明给出全环面和全通量结论。 [复算脚本](ch39-zero-clock-chord-flavor-conditioning.py)

~~~sh
python3 -B ch39-zero-clock-chord-flavor-conditioning.py
python3 -B ch39-zero-clock-chord-flavor-conditioning.py --actual-zeros
~~~
