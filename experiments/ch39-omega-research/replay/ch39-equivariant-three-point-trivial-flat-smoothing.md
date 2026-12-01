# 五循环荷三联络在三个固定点分别冒泡，极限和乐平凡

在首零点 Serre 构造的标记四环面、度量 $G_0$ 和 $C_5$ 旋转下，存在一个解析平坦圆盘族。每个充分小的非零参数给出斜率稳定、行列式平凡的等变秩二丛及物理取向的荷三自对偶 $SU(2)$ 联络。五个固定点的光滑纤维权与首零点逐点相同。整个穿孔圆盘趋向同一个 Donaldson–Uhlenbeck 端点。底联络沿四个标记周期的和乐均为恒等，泡循环为 $[p_0]+[p_1]+[p_{-1}]$。穿孔纤维与首零点在同一个等变稳定模空间连通分支中。原首钟的实相位曲线在整周相位处收敛到互逆的非平凡五阶角色，泡循环为 $3[p_0]$。[首零点与局部模空间，968d192c8][moduli] · [原曲线冒泡，919d1d912][old-bubble] · [原曲线的平坦和乐，ad85f436e][old-flat]

## 1. 标记、极化和中心层

设 $X=\mathbb R^4/\mathbb Z^4$，$R$ 循环 $e_1,e_2,e_3,e_4,-\mathbf 1$，$G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$。记 $f=(0,1,-1,0,1,0)$（坐标 $12,13,14,23,24,34$），$S=\sqrt5*_{\rm phys}$，$f_+=(f-Sf/\sqrt5)/2$，并取 $\omega=\sqrt2 f_+/|f_+|_{G_0}$。所诱导的常系数复结构保留 $R$，复取向反于物理取向。$f^2=2$，$f$ 为正整 $(1,1)$ 类且给主极化，$\operatorname{NS}(X)_\mathbb R=\mathbb R f+\mathbb R Sf$。$S$ 是整矩阵且 $S^2=5I$。这些恒等式也固定下文的实极化与手征约定。[原格与完整 Néron–Severi 格，§1][native] · [首零点的实际极化][first]

令 $p=(-4,-3,-2,-1)/5$，$p_j=jp\bmod\mathbb Z^4$。$(R-I)p=e_1$ 且 $\det(R-I)=5$，故这五点是全体固定点。令 $\chi(R)=\zeta=e^{2\pi i/5}$。截面以逆底映射和正向纤维提升作变换。全纯切权为 $1,3$，在每个固定点的线性坐标 $x,y$ 作为函数权为 $4,2$，自然 $K_X$ 的权为 $1$。以下 $\mathcal O\chi^a$ 表示底层全纯平凡线配常字符 $a$。令 $L_0$ 为 $f$ 类中唯一对称、$R$ 不变的主线丛，取原点提升为权零。其在 $p_j$ 的权为 $w_j=3j^2\bmod5$，$H^0(L_0)$ 权为 $2$，$H^0(L_0^2)$ 的权为 $0,1,3,4$。取 $L=L_0\chi$。原自由五点扩张 $0\to L^{-1}\to E_*\to LI_{Z_*}\to0$ 的五处纤维权为 $\{\pm(1+w_j)\}$。沿 $j=0,1,2,3,4$ 依次为 $\{1,4\},\{1,4\},\{2,3\},\{2,3\},\{1,4\}$。[切权、Appell–Humbert 权与 Lefschetz 计算，§§1–3][characters] · [原提升及固定点，§2][moduli] · [固定纤维荷同余，§§1–3][congruence]

令 $Z=\{p_0,p_1,p_{-1}\}$ 带约化结构，$A=I_Z\chi^2$，$B=\mathcal O\chi^3$，$F=A\oplus B$。$F^{**}=\mathcal O\chi^2\oplus\mathcal O\chi^3$，而 $F^{**}/F=\mathcal O_Z\chi^2$ 在三处各长一。$\det F\simeq\mathcal O$ 等变平凡，$\operatorname{ch}(F)=2-[Z]$，故复取向的 $c_2(F)=3$。对任一 Kähler 类，$F$ 是平凡多稳定丛的同斜率子层，所以斜率半稳定。其自同构含分别作用于两个直和项的标量，固定行列式后仍有连续稳定子。

## 2. 同时积分三个局部平滑方向和一个全局方向

### 消障碍与取圆盘

等变 Serre 对偶识别 $\operatorname{Ext}^2(F,F)^{C_5}$ 与 $\operatorname{Hom}(F,F\otimes K_X)^{C_5}$ 的对偶。两条对角 Hom 都只有权 $1$，因为 $\mathcal Hom(I_Z,I_Z)=\mathcal O$。从 $A$ 到 $B\otimes K_X$ 的全局 Hom 是权 $2$ 的一维空间，因为 $\mathcal Hom(I_Z,\mathcal O)=\mathcal O$。这些同构可在删去 $Z$ 后标量化，再用 Hartogs 延拓。剩下从 $B$ 到 $A\otimes K_X$ 的权差为零，但空间是 $H^0(I_Z)=0$。故 $\operatorname{Ext}^2(F,F)^{C_5}=0$。

可用带框的 Quot 空间实现所选的等变形变。取充分大的 $m$，让 $F\otimes L^m$ 被全局截面生成且高阶上同调消失。设 $V=H^0(F\otimes L^m)$，$W=V\otimes L^{-m}$，$\mathcal K=\ker(W\to F)$。$C_5$ 固定的 Quot 子概形参数化 $W$ 的不变核，并在商上诱导线性化。$\operatorname{Ext}^1(W,F)=0$，对 $0\to\mathcal K\to W\to F\to0$ 取 Ext 及不变部，得到
$$
\operatorname{Hom}(\mathcal K,F)^{C_5}\twoheadrightarrow
\operatorname{Ext}^1(F,F)^{C_5},
\qquad
\operatorname{Ext}^1(\mathcal K,F)^{C_5}=0.
$$
对任一小扩张，Quot 的标准障碍位于 $\operatorname{Ext}^1(\mathcal K,F)$ 张量小扩张的核。障碍自然，故对不变商取值于不变部。障碍为零时提升形成 $\operatorname{Hom}(\mathcal K,F)$ 张量该核的仿射挠空间，对提升取群平均得到固定提升。因此固定 Quot 在此点光滑。将选定的 Ext 向量提升至其切空间，在光滑解析坐标中取具有此导数的圆盘并拉回通用商。这一步使用带框参数空间，允许中心有自同构。[Stacks Project，Quot 障碍 99.7.9][quot]

### 两个 Ext 分量

对理想列应用 $\operatorname{Ext}^\bullet(-,B)$，并取 $C_5$ 不变部。局部 $\operatorname{Ext}^2(\mathcal O_Z\chi^2,B)$ 的每个分量是权零，因为它对偶于 $K_X|_{p_j}\chi^{2-3}$。$H^2(\mathcal O)\chi^{3-2}$ 也是权零。以同一个非零截面平凡化 $K_X\chi^{-1}$，末箭头是常数限制到三点的对偶。于是
$$
0\longrightarrow \operatorname{Ext}^1(A,B)^{C_5}
\longrightarrow \mathbb C^3
\xrightarrow{(r_0,r_1,r_{-1})\mapsto r_0+r_1+r_{-1}}
\mathbb C\longrightarrow0 .
$$
这里 $H^1(\mathcal O)$ 的权 $1,3$ 来自全纯余切的复共轭，故 $H^1(\mathcal O)\chi^{3-2}$ 无不变部。选 $a\in\operatorname{Ext}^1(A,B)^{C_5}$ 对应 $(1,1,-2)$。

反向分量为 $\operatorname{Ext}^1(B,A)=H^1(I_Z)\chi^{2-3}$。$H^1(I_Z)$ 是 $\mathbb C^3/\mathbb C$ 与 $H^1(\mathcal O)$ 的扩张，前者是两份平凡角色。反向分量的四个权为 $4,4,0,2$。选非零 $b\in\operatorname{Ext}^1(B,A)^{C_5}$。用上述 Quot 圆盘积分 $\xi=a+b$，记所得平坦族为 $\mathcal E$，纤维为 $E_t$。$b$ 来自全局 $H^1$，在每个局部环上限制为零，因为 $B$ 局部自由。

### 局部自由及五处纤维权

在任一个 $p_j\in Z$，中心模块为 $\mathfrak m\chi^2\oplus\mathcal O\chi^3$。其三生成元权为 $1,4,3$，对应 $x,y$ 及自由项。唯一关系由 $(-y,x,0)^{\mathsf T}$ 生成，权为 $3$。过圆盘提升三生成元并用 Reynolds 平均取指定权，Nakayama 引理给总空间模块的满射。平坦性保证核模 $t$ 正是中心的关系模。提升关系并取权 $3$，再用 Nakayama 得核由该向量生成。于是实际解析局部表示为秩一到秩三自由模的列
$$
(a_1(x,y,t),a_2(x,y,t),h(x,y,t))^{\mathsf T},
\qquad
(a_1,a_2,h)|_{t=0}=(-y,x,0).
$$
把该列模 $t^2$，自由项方向的系数 $\partial_t h(x,y,0)\bmod(x,y)$ 正是 $\operatorname{Ext}^1_{\mathcal O_{X,p_j}}(\mathfrak m\chi^2,B)$ 中的局部参数。用中心自由解计算此 Ext，改变生成元仅给该系数加上 $(x,y)$ 中的项。它等于 $r_j$ 乘局部比较所选的非零基因子。因此 $h=t\,u(x,y,t)$ 且 $u(0,0,0)\ne0$。缩小坐标邻域令 $u$ 为单位，整个邻域在每个 $t\ne0$ 的纤维都局部自由。这样也排除了紧随参数移动的新奇点。在 $X\setminus Z$ 的中心点，同一平坦性和 Nakayama 论证提升自由基，给总空间上的局部自由。紧性允许选统一小圆盘，覆盖所有点。

在固定截面 $x=y=0$ 上，$a_1,a_2$ 有非平凡函数权，因而恒为零。非零参数只消去第三生成元，光滑纤维权为 $\{1,4\}$。在 $p_{\pm2}$ 处局部自由跨过中心，权为 $\{2,3\}$。因此五处光滑权与 $E_*$ 完全相合。总空间局部有有限自由解，可取行列式线，限制到每个纤维给通常的行列式。平坦性使陈数恒定。行列式的底层全纯类落在 $\operatorname{Pic}^0(X)^{C_5}$，此群因 $\det(R-I)=5$ 只有五个元素，所以在连通圆盘内恒取中心的平凡类。行列式线的直像在缩小圆盘后给全纯平凡化，其字符随 $t$ 恒定，中心为零，故可取等变平凡化。[五条固定平坦线，§2][characters]

## 3. 实际 $G_0$ 下每个小非零纤维都斜率稳定

先排除正斜率。真实 $[\omega]$ 在 $\operatorname{NS}(X)_\mathbb R$ 的丰沛锥中。因为该锥在二维实空间开，可在 $[\omega]$ 射线两侧取两个有理丰沛类，乘正整数得到整丰沛类 $H_-,H_+$，使 $[\omega]=\alpha H_-+\beta H_+$，$\alpha,\beta>0$。中心对两者都斜率半稳定。对 Quot 上的通用平坦族分别使用固定整丰沛类的代数斜率半稳定开性，再拉回圆盘。缩小后每个纤维对两类同时半稳定。对任一秩一子层，度数关于极化线性，所以也对实际 $[\omega]$ 至多为零。此法使用两个整极化的开性及实际类的正线性组合。[Huybrechts–Lehn，第 2 版，§2.3][HL] · [Buchdahl–Teleman–Toma，Remark 2][BTT]

再排除零斜率。令 $E_t$ 为光滑纤维。饱和的秩一子层 $M\subset E_t$ 是线丛。其双对偶可映入 $E_t$，且 $M^{**}/M$ 是零维的，饱和性排除这段差。若 $M\cdot\omega=0$，则 $c_1(M)$ 的平坦调和代表为实本原 $(1,1)$ 形式，在复取向下反自对偶，在物理取向下自对偶。对有理格向量 $c=c_1(M)$，$Sc=\sqrt5\,c$ 只能给 $c=0$。故 $M\in\operatorname{Pic}^0(X)$。这里的论证覆盖全部整 $(1,1)$ 类。若有两条不同的零斜率饱和子线，它们在泛点独立，因为同一泛线的饱和子层唯一。楔积给 $M_1^{-1}M_2^{-1}$ 的非零截面。度数为零且所有非零有效除子度数为正，故这截面处处非零，得到 $E_t=M_1\oplus M_2$，与 $c_2=3$ 矛盾。唯一的零斜率饱和子线若存在，必须被 $R$ 保持，因此只需检查五条底层固定平坦线 $P_j$。这些线沿四个标记周期的和乐均为 $\zeta^j$，$P_0=\mathcal O$。[整 Hodge 星与平坦线，§1][native] · [固定平坦线的和乐公式，§2][characters]

对 $j\ne0$，$H^0(F\otimes P_j^{-1})=0$，因为非平凡平坦线无非零全纯截面且 $F\subset\mathcal O^2$。上半连续性同时给四种消没。对 $P_0$，$H^0(F)$ 由 $B$ 的常截面 $s=1$ 生成。沿一阶圆盘得到 $0\to F\to E_{\mathbb C[t]/(t^2)}\to F\to0$，连接同态把 $s$ 送到 $\xi\circ s\in H^1(F)$。因 $s$ 落在 $B$，此像就是 $b$ 在 $H^1(A)$ 的对应非零类。允许截面按任意字符变换时这个障碍仍成立，源权和目标权均为 $3$。

具体地，在圆盘上可用一个有限自由解析复形计算逐纤维上同调，次数从 $0$ 开始。对 $d^0$ 在中心的非零子式作消元，留下对应中心唯一截面的一列 $v(t)$，满足 $v(0)=0$。该列一阶项模 $\operatorname{im}d^0(0)$ 给上述连接同态，因而至少有一个非零的一阶系数。于是缩盘后该列在每个 $t\ne0$ 都非零，$H^0(E_t)=0$。等价地，若非零截面在圆盘上持续存在，把相对截面除去在 $0$ 的最高公共 $t$ 因子，即可延拓出中心非零截面到一阶，与该连接同态矛盾。排除这五条线后 $E_t$ 对实际 $\omega$ 斜率稳定。[上半连续性和基变换，Huybrechts–Lehn，§2.1][HL]

## 4. 等变 HYM 联络与三处单位失荷

Uhlenbeck–Yau 给每个 $t\ne0$ 的 Hermitian–Yang–Mills 联络。用等变行列式平凡化归一行列式度量。固定行列式后，由稳定性给出的唯一性使 $R$ 保持 HYM 联络。曲率为迹零本原 $(1,1)$，故物理取向下自对偶，$\int_{\rm phys}\operatorname{ch}_2(E_t)=3$。固定的复取向下，直接应用 Buchdahl–Teleman–Toma 定义 2.1 和定理 2.2。$G_0$ 为 Kähler，因而是 Gauduchon 度量。圆盘约化，族平坦，所有纤维无挠秩二、行列式相同、$c_2=3$ 且在所用度量下斜率半稳定。中心的双对偶是两条平凡线的直和，双对偶的分裂滤过贡献零泡长，故泡循环完全来自 $F^{**}/F$。连续性给出每条趋向 $0$ 的穿孔参数序列的同一个端点
$$
\bigl([d_{\mathcal O^2}],\ [p_0]+[p_1]+[p_{-1}]\bigr).
$$
按基本表示的负迹归一，曲率能量测度趋于 $8\pi^2(\delta_{p_0}+\delta_{p_1}+\delta_{p_{-1}})$。[Uhlenbeck–Yau 主定理][UY] · [Buchdahl–Teleman–Toma，arXiv:1612.09451v1，§2，Def. 2.1 与 Thm. 2.2][BTT]

每个点也有重标度后的一单位泡。沿任一趋零序列取点外光滑收敛的子列，在三个互不相交的小闭球内各取曲率最大点。点外收敛到平坦联络而每球的能量趋于 $8\pi^2$，所以最大点趋于泡点且最大值 $M_n\to\infty$。在最大点以尺度 $M_n^{-1/2}$ 重标度，曲率范数在扩张域上至多一，在原点等于一。对每个紧集，均匀曲率界使充分小球内能量低于 Uhlenbeck 阈值，局部规范及自对偶正则性给进一步子列的光滑极限。三个球可取同一子列。每个 $\mathbb R^4$ 极限非平坦且能量至多 $8\pi^2$。反演并在无穷远应用可去奇点定理，得到 $S^4$ 上的光滑瞬子，量子化给正整数荷，故能量恰为 $8\pi^2$ 且荷为一。重标度取自各序列的曲率峰值。[局部规范与小能量控制][ucompact] · [可去奇点][urem] · [Chern–Weil 与瞬子紧化，Donaldson–Kronheimer，第 4 章][DK]

在避开 $Z$ 的 $R$ 不变紧集上，规范收敛所搬运的提升是覆盖 $R$ 的平行酉同构。方程和酉界让其沿光滑收敛的子列再取光滑极限。行列式一和五阶关系保持，平凡底联络下它在平行框内为常矩阵，延拓过 $Z$。$p_{\pm2}$ 未冒泡，两处继承权 $\{2,3\}$，从而常矩阵的 $SU(2)$ 共轭类已确定，与 $F^{**}$ 的等变提升相符。四个周期上的和乐恒等，基底旋转的提升仍有非零字符。原曲线端点的和乐和集中位置则由 $919d1d912$ 与 $ad85f436e$ 给定。[旧端点及其提升的规范比较，§4][old-flat]

## 5. 接回首零点所在的等变稳定分支

记 $\Theta$ 为 $L_0$ 的唯一 theta 除子。它光滑且亏格二。$X$ 无椭圆子曲线，因为其整 $(1,1)$ 格二次型没有非零平方零类。每个不可约除子平方至少二，$\Theta^2=2$ 迫使它不可约且约化，其正规化亏格至少二，于是光滑。固定字符迫使 $\Theta$ 包含 $Z$。$R$ 在 $\Theta$ 上有效，Riemann–Hurwitz 给恰三个固定点。$L$ 的截面 $\vartheta$ 权为 $3$，在 $p_0$ 的局部线性项是 $y$ 的非零倍，在 $p_{\pm1}$ 是 $x$ 的非零倍，因为三处函数权分别为 $3-1=2$ 与 $3-4=4$。在 $p_{\pm2}$ 处 $\vartheta$ 非零。[小面积判据、theta 光滑性与固定点，§§1–2][punctual]

$F\otimes L=(I_Z L)\chi^2\oplus L\chi^3$ 的 $H^0$ 权为 $0,1$，第一项的截面是 $(\vartheta,0)$。从 $0\to I_Z L\to L\to L|_Z\to0$，$\vartheta$ 在 $Z$ 全消失且 $H^{>0}(L)=0$，所以 $H^1(F\otimes L)$ 权为 $3,1,1$，$H^2=0$。相对上同调取群平均投影后可用上半连续性和基变换。高阶不变部继续消失，Euler 特征给 $H^0(E_t L)^{C_5}$ 在全小圆盘内维数一，形成相对截面线，因而 $(\vartheta,0)$ 延拓为相对不变截面。三个冒泡点的中心纤维值由 $\vartheta$ 在 $\mathfrak m/\mathfrak m^2$ 中的非零线性项给出，且落在权零生成元上。第 2 节的等变列在固定截面上只涉及第三生成元。张量 $L$ 后该第三生成元在三处的权分别为 $4,2,2$，故不变部分在固定截面上为自由的一条线，非零的中心值在附近保持非零。其余两点跨中心局部自由，也保持非零。

在任一小非零纤维中，若截面含非零除子 $D$，则在 $E_t$ 中产生饱和子线 $L^{-1}(D)$。固定证书的实面积界给 $D\cdot\omega\ge f\cdot\omega$，故该子线与稳定性矛盾。截面零集因而零维，为局部完全交，长度 $c_2(E_t\otimes L)=3+2=5$。它避开五个固定点且 $C_5$ 不变，必须恰为单个自由轨道 $Z_{x(t)}$，每点长度一。于是 $E_t$ 带有原形式的等变 Serre 序列 $0\to L^{-1}\to E_t\to LI_{Z_{x(t)}}\to0$。[有效除子实际面积下界，§2][native] · [Serre 零概形，Huybrechts–Lehn，Thm. 5.1.1][HL]

具体地，取 $U\subset X$ 为固定点和五张 $R$ 不变 theta 平移的补集。不同 theta 平移交数为二，所以包含某个自由轨道的 theta 平移至多一张。若存在，唯一性使它 $R$ 不变。对每个 $x\in U$，等变 Serre 扩张的局部残量空间是自由轨道的正则表示。$H^1(L^{-2})=0$，而 $H^2(L^{-2})^{C_5}=0$，因为 $H^0(K_X L^2)$ 的权为 $1,2,3,4$。故不变全局扩张类由任意非零不变局部残量组唯一给出，五条残量都非零，得到局部自由丛。由实际面积界和 $U$ 的定义，丛斜率稳定。反过来，若某个 theta 平移 $\Theta'$ 含 $Z_{x(t)}$，从 $M=L\otimes\mathcal O(-\Theta')$ 到 $LI_{Z_{x(t)}}$ 的非零映射提升到 $E_t$，因为 $H^1(L^{-1}M^{-1})=0$，由负丰沛线的 Serre 对偶及 Kodaira 消没得出。$M$ 为平坦线，与稳定性矛盾，故 $x(t)\in U$。

五点相对 Ext 的不变直线随起点全纯变化，在小邻域选非零生成元给相对扩张。换生成元只改扩张标架，诱导的丛同构可乘常标量调为行列式一。于是 $U$ 连续映入实际度量下的等变稳定模空间。$U$ 路径连通，因为从复曲面移去有限个点和复曲线后，可将连接两点的路径扰动到其补集。$U$ 同时包含 $x(t)$ 和原首零点起点 $x_*$. 这证明二者属于同一个连通分支。原局部自由五点坐标还要求四点取值同构，这些行列式的非零性在 $x_*$ 成立，该开集在连通 $U$ 中稠密。通过 $U$ 的 Serre 族可连接到这个开集，也可把每个 $x(t)$ 任意逼近为满足四点条件的起点。由其模空间连续性和光滑模空间嵌入 Uhlenbeck 紧化，对于任一 $t_n\to0$，可逐项选足够近的合格点，使两列有同一理想极限。$968d192c8$ 证明首零点附近的两复维坐标，上述路径论证处理该局部坐标以外的空间。原首钟从 $0<t<1$ 回到整周时只有旧端点，两种边界因此都可在同一连通分支中出现。[四点取值与局部坐标，§4][moduli] · [实首钟全内相位证书][phase] · [旧端点，919d1d912 与 ad85f436e][old-bubble] · [旧端点和乐][old-flat]

## 6. 周期自旋和两种自旋共振角列

令 $e=(0,0,1,-1)$，物理自旋符号角色为 $\sigma\in\{0,1/2\}^4$，原短线扭转为 $qd e$。在平凡底联络上，负手征平方谱除以 $4\pi^2$ 等于 $\|n+\sigma+qd e\|_{G_0^{-1}}^2$，$n\in\mathbb Z^4$。每个动量有两根负手征旋量与两个味分量，故贡献四重。端点零动量当且仅当 $\sigma=(0,0,a,a)$ 且 $qd\equiv a\bmod1$，其中 $a=0,1/2$。带荷的两种自旋分别给 $d=j/|q|$ 和 $d=(2j+1)/(2|q|)$（$0\le j<|q|$），即同一角列的两种半步偏移。对 $q=0$，周期自旋在每个 $d$ 都有端点零动量。对 $q=1,-4,2,-3,6$ 的全部角由附带脚本列出。[短线谱、场表与归一化，ad85f436e，§§2–4][spectrum]

固定任一共振角色，在每个光滑 $t\ne0$ 上，负手征 Weitzenböck 公式给协变 Laplace 算子。不可约性及 $c_2>0$ 排除平行截面，所以正谱严格为正。取平坦底的四个常平行模，乘以避开 $Z$ 的截断，半径 $r$ 的三个球上总截断梯度量满足 $\|d\eta_r\|_2=O(r)$。先固定 $r$ 用点外规范光滑收敛搬运这四维空间，再令 $r\downarrow0$，min–max 给四个最低本征值趋零。该论证适用于每条趋零序列的收敛子列，结合唯一端点即给整族极限。取固定 KK 标尺时四个正质量随之趋零。相同证明也适用于扭转收敛至共振角色的序列。周期共振 $d=0$ 上五个带荷塔使用同一个总角色，原场表的三支逆耦合差仍消去共同塔贡献。原双钟相位对这些小谱的访问、全塔阈值匹配以及原四问的共同主联络选择仍须原问题所要求的推导，目前为 $0/4$。[原谱收敛的 min–max 上界与共同阈值抵消，ad85f436e，§§2、6][spectrum] · [原书 §33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 复算

在本目录运行

```sh
python3 -B ch39-equivariant-three-point-trivial-flat-smoothing.py
```

脚本以 SHA-256 核对十份本地输入，复用已有几何和角色程序。它核对整 Hodge 星、局部函数和 syzygy 权、五处光滑纤维与荷同余、两个 Ext 分量、扭转截面权以及全部十六种自旋的精确共振角。Python 3.12.13 实跑退出 0，标准错误 0 字节，标准输出 769 字节（含末尾换行），SHA-256 为 **b6fcd1998824ed6c9832e46009fe92756e3d9fb10939ef631c65bc32f80bb649**。圆盘的存在、实际斜率稳定、连通分支及规范极限依据第 2–6 节的书面证明。[复算程序][replay]

[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[moduli]: https://github.com/the-omega-institute/trureturing-experiments/blob/968d192c833de5189a910c37409c3dd5dbfe2924/experiments/ch39-omega-research/replay/ch39-cyclic-serre-invariant-moduli-dimension.md
[old-bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/919d1d912cff0c70cf909897497a3a806d2e40c6/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[old-flat]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[native]: ch39-cyclic-five-step-orbit-serre-index.md
[congruence]: ch39-cyclic-fixed-fiber-charge-congruence.md
[punctual]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd/experiments/ch39-omega-research/replay/ch39-cyclic-serre-punctual-charge-two.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
[quot]: https://stacks.math.columbia.edu/tag/0CZU
[HL]: https://doi.org/10.1017/CBO9780511711985
[UY]: https://doi.org/10.1002/cpa.3160390714
[BTT]: https://arxiv.org/pdf/1612.09451v1
[ucompact]: https://doi.org/10.1007/BF01947069
[urem]: https://doi.org/10.1007/BF01947068
[DK]: https://doi.org/10.1093/oso/9780198535539.001.0001
[replay]: ch39-equivariant-three-point-trivial-flat-smoothing.py
