# 紧空间平稳真空的等距时间单值与五个三代指标

完整纯 $\Lambda$ 真空加上全局标准平稳和闭空间截面，迫使 $\Lambda=0$，空间度规 $h$ 平坦。对任意保持实际 $h$ 的保向时间单值 $f$，令 $r=\dim_{\mathbb Q}\ker(f^*-1\mid H^1(\Sigma;\mathbb Q))$。三环面只容许 $r=3,1$。四个循环和乐空间只容许 $r=1,0$，其中没有反射的半转空间度规只容许 $r=1$。Hantzsche–Wendt 空间恒有 $r=0$。在时间映射环面上，独立 Spinᶜ 行列式给出五个完整三代指标当且仅当 $r>0$。若同时要求原规范类 $x=c_1(W)$ 有非零自由部分，则仅三环面的平移单值可行。把行列式直接绑定为原规范字符 $d=kx$ 时，六类均排除目标。[固定版本的映射环面证书](https://github.com/the-omega-institute/trureturing-experiments/blob/1d7b0e85d88596a5420b4e0daec2b553acf7998c/experiments/ch39-omega-research/replay/ch39-stationary-compactification-three-indices.md) · [固定版本的平稳真空计算](https://github.com/the-omega-institute/trureturing-experiments/blob/1d7b0e85d88596a5420b4e0daec2b553acf7998c/experiments/ch39-omega-research/replay/ch39-stationary-three-topology-growth.md)

## 从真空方程到时间商

在 $\mathbb R_t\times\Sigma$ 取 $g=-V^2(dt-\beta)^2+h$，其中 $\Sigma$ 闭连通有定向，$V>0$，$V|\beta|_h<1$，$K=\partial_t$ 是处处类时的 Killing 场，$V,h,\beta$ 都定义在全局截面上。令 $F=dK^\flat$。按所引证书的取向约定，$\operatorname{Ric}_g=\Lambda g$ 给 $d(*F)=2\Lambda *K^\flat$。截面上 $*K^\flat$ 的积分绝对值为 $\int_\Sigma V\,d\operatorname{vol}_h>0$，Stokes 定理给 $\Lambda=0$。再用 $\mathcal L_K(*F)=0$ 得 $d(V^3*_h d\beta)=0$。以全局 $\beta$ 分部积分给 $\int_\Sigma V^3|d\beta|_h^2=0$，于是 $d\beta=0$。其余方程使 $V$ 调和，从紧连通性得 $V$ 常数。局部消去闭 $\beta$ 后 $\operatorname{Ric}_h=0$，在三维即 $h$ 平坦。反过来，任意这样的平坦 $h$ 与 $V=1,\beta=0$ 给完整真空解。球面和 $S^2\times\mathbb R$ 紧商也可以通过零向 Ricci 检查，但已被完整方程排除。[真空积分与号规](ch39-stationary-three-topology-growth.md#反向度规与物理边界)

取时间周期 $T>0$，定义 $M_f$ 的粘合为 $(T,z)\sim(0,f(z))$，取向先时间后空间。保向 $f$ 使四维定向下降。在空间万有覆叠中写 $\Sigma=\mathbb R^3/\Gamma$，$F_0=(A,b)$ 表示 $f$ 的一个仿射等距提升。空间群在时间坐标上恒等，新增生成元 $(t,z)\mapsto(t+T,F_0^{-1}z)$ 共轭空间群到自身。任何非零时间幂沿时间移动至少 $T$，时间幂为零的非平凡元素由空间群自由作用。紧集相交只允许有限个时间幂，每个幂下再用空间群的适当不连续性。基本域可取时间段乘空间紧基本域，商上 $dt^2+h$ 是闭平坦黎曼度规。更换仿射提升保留所得空间群扩张。若要粘合某个已给的洛伦兹真空解，还需 $f^*\beta=\beta$，$V$ 已为常数。对选定的 $\beta$，下文的等距群须与其稳定子相交。比如四个循环类的 $[\beta]\ne0$ 时，反轴单值已不能固定该类。本文表列的是 $h$ 固定而各线性部可达的结果，可由 $\beta=0$ 同时实现。闭时间商用于椭圆指标。非紧 $\mathbb R\times\Sigma$ 的普通四次上同调为零，其 Dirac 算子需要单独给定定义域和指标条件。[非紧边界](ch39-stationary-compactification-three-indices.md#非紧平稳时空与两问的边界)

## 六类空间与实际度规的等距线性部

若把同一个时间识别重复 $m$ 次，得到 $M_{f^m}$ 到 $M_f$ 的 $m$ 重覆叠。其时间周期为 $mT$，但它对纤维作用的是 $f^m$。例如循环类反轴单值的二重覆叠有 $r=1$，原商仍有 $r=0$。三环面非恒等线性部的阶数倍覆叠有 $r=3$，原商仍有 $r=1$。在洛伦兹万有覆叠上，闭 $\beta$ 有全局原函数，换时间坐标得到 Minkowski 度规，所以原标准平稳真空及能粘合的时间商均测地完备。

令 $L$ 是 $\Gamma$ 的平移格，$H=\Gamma/L$ 是线性和乐，$G$ 是格基中的正定 Gram 矩阵。等距提升的线性部满足 $A\in\mathrm{GL}(3,\mathbb Z)$、$A^{\mathsf T}GA=G$、$\det A=1$。对每个 $R\in H$，选一个仿射代表 $(R,v_R)$。用 $(A,b)$ 共轭得到 $(Q,A v_R+(I-Q)b)$，其中 $Q=ARA^{-1}$。下降的充要条件是
$$
Q\in H,\qquad A v_R+(I-Q)b-v_Q\in L
\quad\text{对每个 }R\in H .
$$
这给出包含到自身。因平移格映到自身，且 $H$ 有限、共轭为双射，包含即等号。保向等距群是保向等距正规化子模 $\Gamma$。下表给提升线性部，模 $H$ 才给等距映射的线性陪集。有限覆盖 $\mathbb R^3/L\to\Sigma$ 的有理转移给 $H^1(\Sigma;\mathbb Q)=(L^\vee\otimes\mathbb Q)^H$。提升在这个子空间的作用是 $A^{\mathsf T}$，平移项和更换提升均不改变该作用。对任意给定 $G$，可逐列枚举线性等距，列 $v_j$ 满足 $v_j^{\mathsf T}Gv_j=G_{jj}$，故 $|(v_j)_i|\le\sqrt{G_{jj}(G^{-1})_{ii}}$，随后核对交叉内积和行列式。[六种定向平坦三流形的分类与模型](https://arxiv.org/abs/math/0311476)

记 $C_m$ 为 $m$ 元旋转群，$D_m$ 为包含反射、阶 $2m$ 的平面二面体群。范数和长度均用实际度规。$P=(p_{ij})$ 表示平面 Gram 矩阵，$O(P,\mathbb Z)$ 是保该矩阵的所有二维整矩阵。

| 空间和乐 $H$ | 保向提升的全部线性部 $A$ | 固定实际度规时可达的 $r$ |
| --- | --- | --- |
| $1$，三环面 | $A^{\mathsf T}GA=G,\ \det A=1$ 的整矩阵 | 恒等线性部给 $3$，任一非恒等给 $1$。只有平凡保向点群的度规仅有 $3$ |
| $C_2$，半转 | $\operatorname{diag}(B,\det B)$，$B\in O(P,\mathbb Z)$，平面群可为 $C_2,D_2,D_4,D_6$ | $C_2$ 度规仅有 $1$，其余有 $0,1$ |
| $C_3$，三转 | 同一分块式，平面群 $D_6$ | $0,1$ |
| $C_4$，四转 | 同一分块式，平面群 $D_4$ | $0,1$ |
| $C_6$，六转 | 同一分块式，平面群 $D_6$ | $0,1$ |
| $C_2\times C_2$，Hantzsche–Wendt | 行列式 $+1$ 的带符号轴置换，只可互换等长轴 | $0$ |

三环面中，任何保格的正交线性部在有限群中。三维实保向正交变换的特征值为 $1,e^{i\theta},e^{-i\theta}$，迹为整数，所以 $2\cos\theta\in\{-2,-1,0,1,2\}$，阶恰可能为 $1,2,3,4,6$。非恒等时固定轴只有一维。旧证书中给 $r=2$ 的剪切与给 $r=0$ 的整矩阵分别违反正交可对角化与保向三维正交变换的固定轴条件，故换成任何正定度规也不能实现。立方格给阶 $2,3,4$，六角格与一条垂轴的直积给阶 $6$。一般度规只有恒等保向线性部。例如重放中的 Gram 矩阵取对角 $(10,15,21)$，上三角非对角项依次为 $(1,2,3)$，枚举得到一个保向元素。线性部为恒等时 $f$ 是任意平移，映射环面同胚于 $T^4$，在总群上还可用四个独立平移生成元直接看出。

### 四个循环类

把平移格写成 $L=L_{\mathrm{pl}}\oplus\mathbb Ze_3$，空间群由 $L$ 与螺旋 $s=(\operatorname{diag}(R,1),e_3/n)$ 生成，$n=2,3,4,6$。这种分解也可直接从无挠性读出。设正交轴投影格为 $a\mathbb Z$，纯轴平移格为 $ka\mathbb Z$。把螺旋横向位移移入坐标原点后，设其轴位移为 $pa/n$。前 $n-1$ 次幂与平移复合均须无不动点，故 $\gcd(p,n)=1$。螺旋的 $n$ 次幂及平移的 $n$ 项旋转和分别给 $k\mid p$、$k\mid n$，所以 $k=1$。可选轴位移 $a/n$ 的和乐生成元。这个生成元与基向选择允许 $R$ 或 $R^{-1}$，两种选择的正规化条件一致。

$A$ 保和乐的公共固定轴，度规正交性使它分块。写 $A=\operatorname{diag}(B,\epsilon)$，保向性给 $\epsilon=\det B$。平面旋转在 $B$ 下共轭为 $R^\epsilon$，半转时同样成立。对仿射项 $b=(b_{\mathrm{pl}},b_z)$，唯一附加条件是
$$
(I-R^\epsilon)b_{\mathrm{pl}}\in L_{\mathrm{pl}}.
$$
因此每个表中线性部均以 $b=0$ 下降。任意 $b_z$ 可取。$H^1$ 由轴的协向量生成，所以 $\epsilon=+1$ 给 $r=1$，反轴给 $r=0$。反轴的空间等距仍保向，因为它在平面内同时作反射。在模 $H$ 的线性陪集中，两种轴符号仍不同。

在平面格基中可取
$$
R_2=-I,\qquad R_4=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
R_6=\begin{pmatrix}0&-1\\1&1\end{pmatrix},\qquad R_3=R_6^2 .
$$
$R_4$ 和 $R_6$ 分别保持 $I_2$ 和 $\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$。相应反射可取 $\operatorname{diag}(1,-1)$ 和交换两格基向量。三转格也保持 $-I$，因而有六转。对四转或六转格，取最短非零向量与其四转或六转像。它们张成的方格或三角格的覆盖半径严格小于最短向量长度，故若原格还有格点，减去最近子格点将产生更短非零向量。由此原格就是方格或三角格，反射对实际度规始终存在。半转平面格的旋转群含 $-I$；整数迹只允许再增加到四转或六转，若增加则已有相应反射。否则有反射便给 $D_2$。例如 $P=\left(\begin{smallmatrix}5&1\\1&7\end{smallmatrix}\right)$ 只有 $\pm I$，而 $P=\operatorname{diag}(1,2)$ 允许反射。半转的度规对称性会改变 $r=0$ 是否可达。三、四、六转中，改变比例或轴长不会消去反射。

### Hantzsche–Wendt 类

令 $D_i$ 固定第 $i$ 轴、反转另外两轴。和乐是 $\{I,D_1,D_2,D_3\}$，三个特征轴互相正交。对每条轴应用上面的半转投影格论证，得到整平移格 $L=\bigoplus_i\mathbb Ze_i$，每个 $D_i$ 的提升在自己的轴上有半格位移。平移坐标原点可以把首个螺旋在第二、第三轴的位移归置为 $1/2,0$，并把第二个在第一轴的位移设为零。首两个螺旋的乘积在第三轴须有半格位移，决定了第二个在第三轴的剩余位移模一。于是可取
$$
s_1=(D_1,(\tfrac12,\tfrac12,0)),\quad
s_2=(D_2,(0,\tfrac12,\tfrac12)),\quad
s_3=(D_3,(\tfrac12,0,\tfrac12)),
\qquad s_1s_2=s_3^{-1}.
$$
三个非平凡线性陪集都因半格轴位移而无不动点。正规化子必须置换这三个特征轴，且按实际轴长限制其置换。写 $\pi$ 为轴置换，整轴单位下符号不改变半格位移模一。若 $\pi$ 为偶置换，循环后继保持，共轭差要求每个 $b_j\in\tfrac12\mathbb Z$。若 $\pi$ 为奇置换，循环后继反转，每个非固定坐标产生半格差，故 $b_j\in\tfrac14+\tfrac12\mathbb Z$。两条规则均充分。三轴长度全异、仅两轴相等、三轴相等时，保向提升线性部分别有 $4,8,24$ 个，模 $H$ 得同长轴的 $1,2,6$ 种置换。例如交换轴一、二并反转轴三，配 $b=(1/4,1/4,1/4)$，可在前两轴等长时下降。若把这个提升的 $b$ 改为零，共轭条件失败。共同不变协向量始终为零，故这些额外对称性不改变 $r$。

## 挠群与三代判据

四个循环空间的基本群也可写成 $L_{\mathrm{pl}}\rtimes_R\langle s\rangle$，纯轴平移是 $s^n$。其交换化为 $\mathbb Z[s]\oplus T_n$，$T_n=L_{\mathrm{pl}}/(R-I)L_{\mathrm{pl}}$。将上述矩阵代入，$T_2=(\mathbb Z/2)^2$、$T_3=\mathbb Z/3$、$T_4=\mathbb Z/2$、$T_6=0$。记 $w=(I-R^\epsilon)b_{\mathrm{pl}}$。仿射共轭在交换化中把 $[s]$ 送到 $\epsilon[s]+\bar w$，在 $T_n$ 上作用为 $B$。若 $\epsilon=+1$，时间商的 $\operatorname{Tor}H^2(M_f;\mathbb Z)$ 因而为
$$
T_n/\big((B-I)T_n+\langle\bar w\rangle\big).
$$
这里用 $H_1(M_f;\mathbb Z)\simeq\mathbb Z\oplus\operatorname{coker}(f_*-I)$ 及万有系数定理。比如半转在 $B=I,b=0$ 时保留两支二挠，取 $b_{\mathrm{pl}}=(1/2,0)$ 后仅剩一支，六角度规下取 $B=R_6,b=0$ 可消去两支。四转的 $B=R_4,b=0$ 保留 $\mathbb Z/2$，$B=I,b_{\mathrm{pl}}=(1/2,1/2)$ 消去它。六转本来无这类挠，故在 $r=1$ 时 $x$ 必须为零。三转可保留 $\mathbb Z/3$，也可用 $B=R_6,b=0$ 消去。

在 Hantzsche–Wendt 类，$s_i^2=t_{e_i}$，各 $t_{e_i}$ 可被另一螺旋共轭为逆元。在交换化中于是有 $4[s_i]=0$ 及 $\sum_i[s_i]=0$。这些关系完整。把 $s_i$ 送到满足这组关系的生成元 $a_i$，把 $t_{e_i}$ 送到 $2a_i$，得到反向同态。螺旋共轭平移时只改变符号，$2a_i$ 的阶为二。循环有序的两个异轴螺旋的乘积为第三个的逆元，逆序乘积相对该逆元在每轴各差一有符号单位平移，合计为 $2\sum_i a_i=0$。因此 $H_1(\Sigma;\mathbb Z)=(\mathbb Z/4)^2$。若某个正规化子把 $s_i$ 送到 $t_{w_i}s_{\pi(i)}$，则诱导作用为 $[s_{\pi(i)}]+2\sum_j(w_i)_j[s_j]$。对时间单值取恒等、上节的带符号交换、等长三轴的循环置换，所得时间商的 $H^2$ 挠部分分别为 $(\mathbb Z/4)^2,\mathbb Z/2,0$。三例的自由交格都为零。

对于全五个指标，沿用固定证书的表示顺序 $(Q,L,u^c,d^c,e^c)$ 及原群 $S(U(3)\times U(2))$。Wang 列给 $b_2(M_f)=2r$ 和半秩全零配对子空间，交格实惯性为 $(r,r)$，所以签名为零。对目标 $(18,6,9,9,3)$，五个指标的反解给
$$
\langle d^2,[M_f]\rangle=24,\qquad
\langle x^2,[M_f]\rangle=\langle dx,[M_f]\rangle
=\langle c_2(V),[M_f]\rangle=\langle c_2(W),[M_f]\rangle=0,\qquad
d\bmod2=w_2(TM_f).
$$
$G$ 的所有连续一维字符都由 $\det W$ 的整数次幂给出。若取 $d=kx$，上式同时要求 $d^2$ 的交数为 $24$ 和 $k^2\langle x^2,[M_f]\rangle=0$。独立的 $d$ 则按固定证书的整格构造当且仅当 $r>0$ 可选。更具体地，固定 $h$ 的三环面及四种循环纤维在这里给自旋时间商。三环面可用常标架，粘合的标架变化是常数 $A\in SO(3)$。对循环类，若 $R$ 角为 $\theta$、轴坐标 $z$ 以 $e_3$ 为单位，将平面标架旋转 $n\theta z$。此标架对格平移及螺旋等变。在 $f$ 下的相对标架变化恒定，因为 $B\operatorname{Rot}(\phi)=\operatorname{Rot}(\epsilon\phi)B$ 且 $z\mapsto\epsilon z+b_z$。两种情形都可沿时间段用 $SO(3)$ 中的路径吸收常数粘合，故竖直切丛平凡。在 $r>0$ 的偶双曲交格中，取一对基 $e_1,y_1$ 满足 $e_1^2=y_1^2=0,\ e_1y_1=1$，并取整提升 $d=2(e_1+3y_1)$。该类可由自旋结构张量一个线丛得到。把该线丛看作额外的自旋几何输入。[五指标反解、整格及线丛构造](ch39-stationary-compactification-three-indices.md#任意单值的整格构造)

| $r$ | 独立 $d$，允许 $x=0$ | 独立 $d$，同时要求 $x$ 非挠 | 原群字符 $d=kx$ |
| --- | --- | --- | --- |
| $0$ | 无 | 无 | 无 |
| $1$ | 有 | 无 | 无 |
| $3$ | 有 | 有 | 无 |

当 $r=1$，$d^2>0$ 的正交补负定，于是 $x^2=dx=0$ 迫使 $x$ 的自由部分为零，挠类可以满足这两个数值条件。当 $r=3$，$M_f$ 是三环面平移的时间商，可取 $x=e_2$ 为另一双曲平面的原始类。令 $A_x$ 为 $c_1=x$ 的线丛，取 $V=A_x^{-1}\oplus\mathbf1^2$、$W=A_x\oplus\mathbf1$，以共同平凡化确定一个 $S(U(3)\times U(2))$ 规范丛。此构造同时见证非挠及原始自由类两个版本。$x$ 非挠与行列式是原规范字符是独立的要求，若两者同时加上，仍由字符矛盾排除。[原群字符与全旋量规范作用](ch39-spin-c-common-determinant.md#行列式字符提升与费米子规范作用)

## 同一主联络的缺口

本检验的存在见证输入了满足 $d^2=24$ 的独立 Spinᶜ 行列式，并对可达单值给出判据。$d$ 有非零实类，因此其联络的曲率非零，底度规仍可平坦。若把这个曲率纳入动力学，需从同一主联络导出其作用量以及对引力方程的贡献，并核对所得度规是否仍满足此处的真空假设。原群字符不足以提供所需行列式。第二问仍需由共同作用量选择三代，并构造四维相互作用外尔测度与连续极限。净指标条件允许额外的相反手征配对。第四问仍需从有限算术变量导出洛伦兹自旋二传播、牛顿常数和辐射稳定的微正暗能量。若要求正的 $\Lambda$ 且坚持本节的全局紧标准平稳完整纯真空假设，Killing 积分已经排除。四问仍处于原书的开放状态。[第 39 章四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [第二问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice) · [第四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## 重放

在本目录用 Python 3.10 或更新版本运行。

~~~sh
python3 -IB ch39-stationary-vacuum-monodromy-chirality.py
~~~

程序用整数及有理数枚举三个三环面 Gram、七个循环类 Gram 和三个 Hantzsche–Wendt Gram 的保向整点群，检查空间仿射陪集闭合、轴位移、共轭及共同固定秩。它核对 1,536 个 Hantzsche–Wendt 仿射候选、八个保轴循环时间商的挠群见证及三个 Hantzsche–Wendt 时间商的挠群见证。它调用固定证书的秩、交配对与五指标例程核对 $r=0,1,3$。对任意实际度规的穷尽性由上文给出的正规化条件与格论完成。[本项脚本](ch39-stationary-vacuum-monodromy-chirality.py) · [复用的公开重放](ch39-stationary-compactification-three-indices.py)
