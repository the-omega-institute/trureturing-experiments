# 五步相邻和轨道的半周期三点起泡

保留原生五步的标记、度量 $G_0$、旋转 $R$ 与主极化线丛 $L$。用首钟 $u$ 驱动 $Z(u)=\{u(v_i+v_{i+1})\}_{i=1}^5$。在 $u_*=1/2$ 的一个复圆盘上存在行列式等变平凡、第二陈数为三的全纯向量丛族。各穿孔纤维斜率稳定。中心纤维局部自由且严格斜率半稳定，其分次双对偶为 $\mathcal O_X\chi^3\oplus\mathcal O_X\chi^2$，缺陷循环为 $[p_0]+[p_1]+[p_{-1}]$，其中 $p_j=j(-4,-3,-2,-1)/5\bmod\mathbb Z^4$。因此任意内点序列趋近半周期时，Hermitian–Einstein 联络的 Donaldson–Uhlenbeck 极限是平凡和乐的平坦联络，每个指定点浓缩 $8\pi^2$。相邻求和是一项离散模型输入。原单步轨道的半周期稳定，整周期的旧退化则给一对非平凡五阶和乐和单点循环 $3[p_0]$。 [首枚原步见证][first] · [原步半周期证书][half-step] · [旧整周期退化][integer-bubble] · [旧退化的双对偶和和乐][old-limit]

## 1. 标记、特征与 Weierstrass 点

令 $X=\mathbb R^4/\mathbb Z^4$，$v_i=e_i$（$1\le i\le4$），$v_5=(-1,-1,-1,-1)$，$Rv_i=v_{i+1}$，下标按模五。度量与整二形式分别为
\[
 G_0=I_4-\boldsymbol1\boldsymbol1^{\mathsf T}/5,\qquad
 f=(0,1,-1,0,1,0),
\]
其中二形式按 $12,13,14,23,24,34$ 排列。取反于物理取向的复取向。令 $S=\sqrt5\,*_{\rm phys}$、$f_+=(f-Sf/\sqrt5)/2$，并令 $\omega=\sqrt2 f_+/|f_+|_{G_0}$。这给出 $R$ 不变的复结构与原度量的 Kähler 形式。$f$ 是正主极化，复取向下 $f^2=2$。记 $L_0$ 为唯一的 $R$ 不变对称主极化线丛，$\Theta_0$ 为其 theta 除子，$L=L_0\otimes\chi$ 的提升在第 2 节固定。 [原度量和周期标记，5e5fe96ff §1–2][first] · [原生五步构造，61933acbd][orbit]

在辛基 $(e_1,e_2,e_3,e_3+e_4)$ 中，对标记向量 $x$ 写 $r=(x_1,x_2)$、$s=(x_3-x_4,x_4)$。唯一 $R$ 不变的二次细化及其 theta 特征为
\[
 q(x)=x_1+x_2+x_3+x_4+x_1x_3+x_1x_4+x_2x_4
     =r^{\mathsf T}s+r_1+r_2+s_1\pmod2,\qquad
 (2\alpha;2\beta)=(1,1;1,0).
\]
不变性的唯一性来自 $R-I$ 模二可逆。该特征的奇偶指数为 $(2\alpha)^{\mathsf T}(2\beta)=1$。把反演在原点的线丛纤维作用归一为 $+1$，其在 $x/2$ 上的符号为 $(-1)^{q(x)}$，而唯一 theta 截面是奇的。$\Theta_0$ 是光滑属二曲线。具体地，$\mathrm{NS}(X)$ 的基 $h=(1,0,0,1,0,1),f$ 的交矩阵为 $\left(\begin{smallmatrix}-2&1\\1&2\end{smallmatrix}\right)$，无非零平方零类，故 $X$ 简单。任一不可约曲线的自交至少为二，由 Hodge 指标其 $f$-度也至少为二。因 $f\cdot\Theta_0=2$，$\Theta_0$ 约化且不可约。伴随公式给算术属二，奇点会使正规化的属至多一，与简单性及阿贝尔曲面上无有理曲线矛盾。 [二阶纤维符号、面积与光滑性][half-step] · [特征与辛基，5e5fe96ff §2][first] · [四阶喷射的同一几何，61933acbd][jet]

在二阶点，比较截面的最低非零齐次项有 $-1=(-1)^{q(x)+\operatorname{mult}_{x/2}\Theta_0}$。重数只可能是零或一，故 $\Theta_0\cap X[2]$ 恰为 $q=0$ 的六点，含原点。它们就是曲线反演的固定点。对该二阶作用用 Riemann–Hurwitz 得 $2=2(2g'-2)+6$，所以商属为零，六个分歧点就是属二曲线的 Weierstrass 点。

令 $w_i=(I+R)v_i=v_i+v_{i+1}$。因 $R$ 的特征多项式为 $\Phi_5$，$\det(I+R)=\Phi_5(-1)=1$，且 $\det(R-I)=5$。$w_i$ 组成一条原序循环。$q(v_1)=q(v_2)=1$ 且 $f(v_1,v_2)=0$，故 $q(w_1)=0$，循环上同样为零。复算得到按 $i=1,\dots,5$ 排列的整步和模二读数。

| $i$ | $w_i$ | $w_i\bmod 2$ |
| ---: | --- | --- |
| 1 | $(1,1,0,0)$ | $1100$ |
| 2 | $(0,1,1,0)$ | $0110$ |
| 3 | $(0,0,1,1)$ | $0011$ |
| 4 | $(-1,-1,-1,0)$ | $1110$ |
| 5 | $(0,-1,-1,-1)$ | $0111$ |

所以 $Z(1/2)$ 恰为五个非零 Weierstrass 点。它们彼此不同，在 $R$ 下组成自由轨道。$R$ 的固定群阶为五，与 $X[2]$ 只交于原点。由于 $I+R$ 是格自同构且每个 $v_i-v_j$ 本原，对实 $u$，五点碰合要求 $u\in\mathbb Z$。下文的全纯族只需半周期附近的复圆盘。 [原生二阶循环的已知分类][half-step] · [本篇复算][replay]

## 2. 自由轨道上的相对 Serre 扩张

固定 $\zeta=e^{2\pi i/5}$、$\chi(R)=\zeta$。对覆盖 $R$ 的纤维提升 $\Phi_R$，截面作用为 $(R\sigma)(z)=\Phi_R\sigma(R^{-1}z)$。$T^{1,0}$ 的权为 $(1,3)$，所以自然 $K_X$ 的权为 $1$，底层全纯线平凡。$p=(-4,-3,-2,-1)/5$ 满足 $(R-I)p=e_1$。固定群为 $p_j=jp$，$j\bmod5$。$L_0$ 采用原点权零的提升。在 $p_j$ 处，Appell–Humbert 框的二次相位为 $(-1)^j e^{\pi i j^2/5}=\zeta^{3j^2}$，其中 $f(p,e_1)=1/5$。对 $L_0^m$，$m=1,2$，全纯 Lefschetz 的非单位元 $\zeta^k$ 迹为
\[
 \frac{\sum_{j=0}^4\zeta^{3kmj^2}}{(1-\zeta^{-k})(1-\zeta^{-3k})}.
\]
连同 Kodaira 消没和 $h^0(L_0^m)=m^2$，精确分圆计算给 $H^0(L_0)=\chi^2$、$H^0(L_0^2)=\chi^0\oplus\chi^1\oplus\chi^3\oplus\chi^4$。取 $L=L_0\otimes\chi$，得 $H^0(L)=\chi^3$，且 $H^0(K_X L^2)$ 的权为 $1,2,3,4$。因此
\[
 H^0(L^{-2})=H^1(L^{-2})=0,\qquad H^2(L^{-2})^{C_5}=0
\]
由负度及等变 Serre 对偶成立。 [线性化与精确迹][characters] · [同一固定点约定，968d192c8 §2][moduli] · [Atiyah–Bott 全纯 Lefschetz][lefschetz]

记 $\Delta$ 为 $u_*$ 的小复圆盘。用 $X$ 的复结构把 $u\mapsto uw_i$ 解释为全纯映射到 $X$。五张图在 $\Delta\times X$ 中互不相交，也避开 $\Delta\times X^R$，缩小圆盘即可。其并 $\mathcal Z$ 相对于 $\Delta$ 有限平坦，且在乘积空间中是余维二局部完全交。下文用同一符号记从 $X$ 拉回的线丛。取 $0\to I_{\mathcal Z}\to\mathcal O\to\mathcal O_{\mathcal Z}\to0$ 的 Ext 长正合列。由于局部 Koszul 解只有第二阶给出 $\mathcal E xt^2(\mathcal O_{\mathcal Z},L^{-2})$，这个 Ext 层是 $\mathcal Z$ 上的线丛。圆盘是 Stein，乘积上 $H^1(L^{-2})=0$ 且 $H^2(L^{-2})^{C_5}=0$。取 $C_5$ 不变部是正合操作，所以自然箭头给出
\[
 \operatorname{Ext}^{1}_{\Delta\times X}(I_{\mathcal Z},L^{-2})^{C_5}
 \;\simeq\;
 H^0\!\left(\Delta\times X,\mathcal E xt^2(\mathcal O_{\mathcal Z},L^{-2})\right)^{C_5}.
\]

选第一张图上一个处处非零的全纯留数框，再以 $R$ 搬运到其余四张图。五个留数框按正则表示循环，不变部分由五份系数全为一的向量生成。它给出一个全纯扩张，限制到每个纤维时在全部五个点的局部留数皆非零。具体地，在任一图旁取横坐标 $a,b$，理想为 $(a,b)$。Koszul 扩张 $0\to\mathcal O\to\mathcal O^2\to(a,b)\to0$ 的类是局部 Ext 模的生成元。所选留数在图上为单位，其局部提升也是单位，所以中间项局部自由，纤维上的留数由同一解限制得到。等变 Ext 直接给等变扩张，也可用 $\operatorname{Hom}(I_{\mathcal Z},L^{-2})=0$ 保证保持端点的提升满足五阶群律。张量 $L$ 之后得到
\[
 0\longrightarrow L^{-1}\longrightarrow\mathcal E
 \longrightarrow L I_{\mathcal Z}\longrightarrow0 .
\]
行列式在图外由两条逆线的乘积等变平凡化，该平凡化与逆跨余维二延拓。每个纤维满足 $\int_X c_2(E_u)=5-f^2=3$。更换留数框只会把类乘以底上的全纯单位，各纤维的丛同构，行列式同构可用局部平方根归一。这一证明在中心也成立。中心上 $\Theta_0$ 的截面平方在五点消失，四点满秩条件在此失效。等变扩张只需要局部留数正则表示中的不变线和全局不变阻碍消没。 [Hartshorne–Serre 与局部自由][hl] · [相对 Ext 的旧整周期用法，ad85f436e §2][old-limit]

## 3. 中心半稳定与穿孔稳定

实际 Kähler 类上记 $a_L=f\cdot\omega$。非零有效除子 $D$ 的自交非负，这是由于一般平移与原除子适当相交。$\mathrm{NS}(X)$ 中无非零平方零类。若 $D\cdot\omega\le a_L$，Hodge 指标给 $0<D^2\le 1+\sqrt5/2<4$，故 $D^2=2$。令 $V=1/\sqrt5$ 为单胞体积，$d=[D]$。对常系数 $(1,1)$ 代表有 $|d|_{G_0}^2=(D\cdot\omega)^2/V^2-D^2/V$，因此 $|d|_{G_0}^2\le |f|_{G_0}^2=5$。而 $|mh+nf|_{G_0}^2=5(m^2+n^2)$，故正面积与平方二共同强制 $d=f$、$D\cdot\omega=a_L$。主极化同态把同类的线丛写成 $L_0$ 的平移，每条线丛有唯一有效除子。因此每个面积至多 $a_L$ 的非零有效除子都是 $\Theta_0$ 的平移，且面积等于 $a_L$。 [实 Kähler 类的面积证书][half-step] · [同一面积界，61933acbd][jet]

若 $M\subseteq E_u$ 是饱和秩一子层，则 $M$ 为线丛。延拓 $M^{**}\to E_u$ 后，有限支撑的商 $M^{**}/M$ 会成为无挠商 $E_u/M$ 的子层，所以该商为零。若 $M\to LI_{Z(u)}$ 为零，$M$ 映入 $L^{-1}$，故 $\deg_\omega M\le -a_L$。否则在 $L M^{-1}$ 中得到一个在全部五点消失的非零截面。五点非空，此截面作为线丛截面一定有非零有效零除子，其面积是 $a_L-\deg_\omega M$。若 $\deg_\omega M\ge0$，面积界强制 $\deg_\omega M=0$ 且该除子是 theta 平移。这证明在整个小圆盘上斜率半稳定。等价地，截面无除子时会平凡化 $LM^{-1}$，而 $H^0(I_{Z(u)})=0$。

任何含有整条自由轨道的 theta 平移 $D$ 必须 $R$ 不变。否则 $D$ 与 $RD$ 是两张不同的不可约曲线，交数只有 $f^2=2$，却共享五点。由主极化同态，不变平移恰是 $\Theta_0+p_j$。对每张这样的曲线，全纯映射 $\mathbb C\to X,\ u\mapsto u w_1$ 的逆像是离散集。若逆像有聚点，整条像将落进该曲线。此时映射可提升到该属二曲线的万有覆盖单位圆盘，Liouville 定理令提升恒定，而 $w_1\ne0$。缩小 $\Delta$，五个逆像在其中至多含中心。故 $0<|u-1/2|<\varepsilon$ 时没有非负度秩一子层，$E_u$ 斜率稳定。$\varepsilon$ 的存在由解析性得到。 [五张不变 theta 的标签][first] · [实度量模空间与等变提升][moduli]

## 4. 中心商与三点理想极限

在中心 $Z(1/2)\subset\Theta_0$，theta 定义截面给等变映射 $\mathcal O_X\chi^3\to LI_{Z(1/2)}$。$H^1(L^{-1}\otimes\chi^{-3})=0$ 由 Kodaira 消没和对偶性成立，$H^0(L^{-1})=0$，故映射唯一提升到 $E_{1/2}$，因唯一性而等变。它的除子零部若非空，饱和后会生成严格正度子线，与半稳定性矛盾。等价地，局部用无公因子的两个分量写该截面，商由行列式配对识别为其零概形的理想乘行列式线。故提升给饱和子线 $\mathcal O_X\chi^3$，其零概形 $B$ 为有限局部完全交，且
\[
 0\longrightarrow\mathcal O_X\chi^3
 \longrightarrow E_{1/2}\longrightarrow I_B\chi^2
 \longrightarrow0,\qquad \operatorname{length}B=c_2(E_{1/2})=3 .
\]
这里 $\chi^2=\chi^{-3}$ 来自行列式平凡。零长等式也可通过 Chern 特征 $\operatorname{ch}_2(I_B)=-[B]$ 得出。

各 $p_j$ 均在 $\mathcal Z$ 之外，故纤维权对为 $\{1+3j^2,-(1+3j^2)\}\bmod5$。取坐标代表于 $[0,1)^4$，起泡标签中的 $p_1=(1,2,3,4)/5$、$p_{-1}=(4,3,2,1)/5$。

| $p_j$ | $E_u$ 的纤维权 | 权 $3$ 截面是否被迫为零 |
| --- | --- | --- |
| $p_0,p_1,p_{-1}$ | $\{1,4\}$ | 是 |
| $p_2,p_{-2}$ | $\{2,3\}$ | 否 |

等变截面在前三个点的值必为零。三个点互异且各贡献长度至少一，所以 $B$ 恰为这三个约化点，彼此各贡献一，其他位置无零点。$\mathcal O_X\chi^3$ 的存在也证明中心严格半稳定。其底层分次双对偶为 $\mathcal O_X^{\oplus2}$，带提升为 $\mathcal O_X\chi^3\oplus\mathcal O_X\chi^2$。 [固定纤维的原始权，968d192c8 §2][moduli] · [本篇固定点复算][replay]

Buchdahl–Teleman–Toma 的定义 2.1 对局部自由而严格半稳定的秩二层取斜率等号序列，双对偶缺陷项为零，商线的零维理想给循环 $[B]$。本族全纯、局部自由、对圆盘平坦，行列式固定，$c_2=3$，且 $G_0$ 是 Gauduchon 度量。这些是定理 2.2 的输入。由连续性及 Kobayashi–Hitchin 对应，对**每条**穿孔相位序列 $u_\nu\to1/2$，其规范类趋于同一理想联络。对点外光滑规范收敛，可从任意这样的序列抽取子序列，在 $X\setminus B$ 的紧集上作酉识别。平坦底线 $\mathcal O_X$ 的 Hermitian–Einstein 联络具有平凡和乐，两个 $\chi$ 标记是离散群的纤维角色。若跟踪解析端的提升，可在点外规范中取原提升的子序列极限。原提升是平行酉同构，在一个底点抽取收敛值后由平行方程得到局部光滑收敛，其极限平行提升在穿孔球的平行框中为常数，故延拓。它在未起泡的 $p_{\pm2}$ 处继承 $\{2,3\}$，也就是平坦底的常纤维权对。 [BTT，Def. 2.1、Thm. 2.2][btt] · [旧极限的固定点规范比较](ch39-cyclic-bubble-charge-boundary.md#4-中心余丛的识别)

按 $-\operatorname{tr}_{\mathbb C^2}$ 计能量并用 $\operatorname{tr}F=0$，普通自对偶作用为 $8\pi^2 c_2=24\pi^2$，复取向反自对偶等价于物理取向自对偶。理想极限的能量测度为
\[
 |F_{A_{u_\nu}}|^2\,dV_{G_0}\ \rightharpoonup\
 8\pi^2(\delta_{p_0}+\delta_{p_1}+\delta_{p_{-1}}).
\]
这是三个浓缩位置与三个整数重数的结论。重标度尺度和曲率轮廓未计算。 [BTT，§2 的紧化及 §4 式 (12)][btt] · [同一迹与能量约定，919d1d912 §5–6][integer-bubble]

## 5. 连续 Dirac 谱与半周期自旋

固定穿孔纤维的平凡行列式 Hermitian–Einstein 联络。对每个自旋符号角色 $\sigma\in\{0,1/2\}^4$ 和任一额外平坦角色 $\theta\in\mathbb R^4/\mathbb Z^4$，原物理手征的 $D^+D^-$ 是负手征协变 Laplace 算子。理由是 $G_0$ 平直，且自对偶曲率在负手征上的 Clifford 项为零。稳定性及标量平坦扭转排除平行味截面，故光滑纤维的两手征核维数为 $(3,0)$，其中三来自指数。对周期自旋及无额外扭转，等变长正合列还给 $H^1(E_u)$ 的权集 $\{0,2,4\}$。五点截面空间是正则表示，先去掉 $H^0(L)$ 的权 $3$，再去掉 $H^2(L^{-1})=H^0(K_X L)^\vee$ 的权 $1$。加入周期自旋平方根的权 $3$，得正手征核的权集 $\{0,2,3\}$。 [原味与自旋的等变约定][characters] · [有限序号的谱比较，ad85f436e §2][spectrum]

本例极限的负手征平方谱，包括零并按重数升序，给定为
\[
 \lambda_k(*,\sigma,\theta)=
  \operatorname{sort}_k\left\{
  4\pi^2\left(\sum_i a_i^2+\Big(\sum_i a_i\Big)^2\right)
  \ \middle|\ a=n+\sigma+\theta,\ n\in\mathbb Z^4,\
     \text{每个 }n\text{ 重数 }4
  \right\}.
\]
四重来自两根负手征旋量乘两条平坦味线。若 $\theta_\nu\to\theta_*$，对每个固定 $k$ 都有 $\lambda_k(u_\nu,\sigma,\theta_\nu)\to\lambda_k(*,\sigma,\theta_*)$。ad85f436e §2 的比较证明适用于这三个点。各点取半径 $r$ 的截断，$\|d\eta_r\|_2=O(r)$，用极限本征空间给 min–max 上界，包括零本征值。Kato 不等式和固定度量的 Sobolev 界给能量有界单位截面在三球并中的 $L^2$ 质量为 $O(r^2)$。点外 Rellich 紧性保全内积而给下界，$\|d\eta_r\|_4=O(1)$ 和极限截面的局部 $L^4$ 绝对连续性使截断收敛于全局 $H^1$。 $\theta_\nu$ 在一张局部提升中使额外平坦联络系数光滑收敛。每条相位序列的任意子序列都可再抽取有相同平坦极限的子序列，故固定序号的结论对整条序列成立。 [ad85f436e §2–3 的谱比较与量纲][spectrum]

若再选用原短线扭转 $\theta=Q_Y d(e^3-e^4)$ 和共同半周期自旋 $\sigma=(0,0,1/2,1/2)$，取 $d\to1/2$，其中 $Q_Y=6Y$ 是整数超荷，则 $\sigma+\theta_*=0\bmod\mathbb Z^4$ 恰对奇数 $Q_Y$ 成立。原场表中 $Q,L$ 的荷为 $1,-3$，所以这两塔各有四个负手征平方本征值趋零，在每个稳定纤维中分别与正手征正谱配对。其下一极限平方质量为 $2M_{\rm KK}^2$，重数为 $80$。因为周期一约定给 $m^2/M_{\rm KK}^2=\lambda/(4\pi^2)$，这里的 $2$ 来自 $20$ 个范数平方为二的整动量。偶数荷 $u^c,d^c,e^c$ 及中性 $N^c$ 的极限最低平方质量为 $M_{\rm KK}^2/2$，重数为 $8$。相应两个最低动量的第 3、4 坐标是互反的两个半整数，第 1、2 坐标为零。其余自旋的格下沿和上述壳层均在程序中用有理数核对。这给出指定短线和指定自旋下的两塔半周期共振。连续核结论量化于所有扭转，二塔共振属于这里列明的共同扭转。有限序号的极限未给出质量衰减率或一圈耦合交点。 [原短线角色与荷表][short] · [半周期自旋的角门槛][spin-audit] · [本篇格谱复算][replay]

## 6. 实际正零点与原四问

设 $\gamma_n>0$ 为全部非平凡黎曼零点的正纵坐标，按高度和重数排序。设 $\vartheta_D=\arccos(1-D/1734)$，$a=\vartheta_{724}-\vartheta_{244}$、$b=\vartheta_{804}-\vartheta_{244}$，原钟为
\[
 (u_n,v_n)=\frac{\gamma_n}{2\pi}(a,b)\bmod\mathbb Z^2,\qquad d_n=u_n-v_n\bmod1 .
\]
三个相位 $e^{i\vartheta_D}$ 的实部分子为 $745,505,465$，公分母 $867$，根号内整数分别为 $196664,496664,535464$。这些整数本身及两两乘积均非平方，三个虚二次特征互异。三相位的二倍实部是非整数有理数，所以都非单位根。在三个虚二次域的复合域上，按任一二次特征对关系的各 Galois 共轭加权取积，便单独抽出相应相位的一个幂。于是三个相位乘法独立，$h_1a+h_2b\ne0$ 对所有非零整数对 $(h_1,h_2)$ 成立。Hlawka 的零点高度等分布定理与 Weyl 判据给原双钟的 Haar 等分布，不需要黎曼假设。剪切 $(u,v)\mapsto(u,u-v)$ 是整环面自同构，保持 Haar，故 $(u_n,d_n)$ 同样等分布。 [原双钟逐字符证明][haar] · [Ford–Zaharescu §1][ford]

取 $\eta_m\downarrow0$ 且 $0<\eta_m<\min(\varepsilon,1/4)$。两个矩形
\[
 (1/2-\eta_m,1/2)\times(1/2-\eta_m,1/2+\eta_m),\qquad
 (1/2,1/2+\eta_m)\times(1/2-\eta_m,1/2+\eta_m)
\]
各有 Haar 面积 $2\eta_m^2>0$ 且边界零面积。每个固定矩形含无穷多实际计重编号。逐次选更高纵坐标，便得到从首钟两侧分别趋向 $1/2$ 且 $d_n$ 同时趋向 $1/2$ 的两条实际子序列。相同的几何与谱极限适用于任何满足这些逼近条件的实际子序列。若在某个正高度精确命中该角对，原钟的两个实提升都为有理数，从而 $a/b\in\mathbb Q$，与频率分离矛盾。单独首钟是否精确命中半周期，以及给定矩形的首个命中编号仍待确定。

离散相邻和、扫描方向和额外平坦扭转是模型输入。构造涵盖纯味 $SU(2)$ 联络、连续三重手征核以及有限序号谱。第 39 章原四问仍开放，即规范作用和电弱阈值、相互作用手征格点、味与质子、洛伦兹引力与暗能量。 [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 重放

在本目录执行。程序只使用 Python 标准库，校验三个本地算术源的 SHA-256，复用原度量、二次细化、固定点及分圆迹证书。它重算相邻步特征、定点权、循环长度、半周期低谱和双钟的有限算术前提。全纯存在性、稳定性、BTT 比较、谱收敛和实际零点量词由上文给出。 [本篇复算][replay]

~~~sh
python3 -B ch39-adjacent-step-weierstrass-triple-bubble.py
~~~

Python 3.12.13 实测退出状态 0，stderr 为空。含末尾换行的 stdout 为 733 字节，SHA-256 为 **afc597233fe460f351ae73761a5804b7558a1f00ebf334232c0b361d72adce9a**。其中关键读数为

~~~text
det(I+R)=1, characteristic=(11;10), Arf=1
adjacent half-period orbit: 1100 -> 0110 -> 0011 -> 1110 -> 0111
tangent weights: 1 3 | K weight: 1
K L^2 weights: 1 2 3 4 | invariant residues: 1 1 1 1 1
fixed fibers j=0,1,2,3,4: (1, 4) (1, 4) (2, 3) (2, 3) (1, 4)
p_1: (1/5, 2/5, 3/5, 4/5)
p_4: (4/5, 3/5, 2/5, 1/5)
lift/quotient weights: 3,2 | c2=3 | simple bubble labels: 0,1,4
periodic untwisted positive Dirac kernel weights: 0 2 3
flat resonant spectrum through m^2/M_KK^2=2: 0 x 4, 2 x 80
half-spin minima Q,U,D,L,E,N: 0 1/2 1/2 0 1/2 1/2
~~~

从本文链接中的固定提交直接读取并逐字节比较，本地的 5e5fe96ff 首枚见证、61933acbd 通用五步与四阶喷射、968d192c8 固定模空间、919d1d912 整周期退化、ad85f436e 旧双对偶与谱比较共七份文稿全部一致。所复用的家族角色程序也与 7aff91102 的对应文件逐字节一致。BTT PDF 的定义 2.1、定理 2.2 和 §4 的能量归一已直接核对。

[replay]: ch39-adjacent-step-weierstrass-triple-bubble.py
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[half-step]: ch39-native-half-step-kummer-serre-witness.md
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-five-step-orbit-serre-index.md
[jet]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-four-jet-weierstrass-cyclic-charge-two.md
[moduli]: https://github.com/the-omega-institute/trureturing-experiments/blob/968d192c833de5189a910c37409c3dd5dbfe2924/experiments/ch39-omega-research/replay/ch39-cyclic-serre-invariant-moduli-dimension.md
[integer-bubble]: https://github.com/the-omega-institute/trureturing-experiments/blob/919d1d912cff0c70cf909897497a3a806d2e40c6/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[old-limit]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[lefschetz]: https://doi.org/10.2307/1970694
[hl]: https://doi.org/10.1017/CBO9780511711985
[btt]: https://arxiv.org/pdf/1612.09451
[short]: ch39-hypercharge-from-native-short-flavor-line.md
[spin-audit]: ch39-native-first-257-spin-gauge-arc-audit.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[ford]: https://doi.org/10.1515/crll.2005.2005.579.145
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
