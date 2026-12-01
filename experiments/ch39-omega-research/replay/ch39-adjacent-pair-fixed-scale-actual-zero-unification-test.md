# 相邻步对 Serre 族在固定能标的一圈交点与实际零点逼近

取原五步环面、五角星主极化、单一自旋 \(0011\)、1 TeV 中心输入和此前发表的 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。用首钟 \(u=x\) 构造轨道 \(Z(u)=\{u(v_i+v_{i+1})\}\)，规范扭转由差钟 \(d=x-y\) 给出。在有限固有时的一圈匹配中，存在 \(u_*\in(0,1/2)\) 使 \((u_*,1/2)\) 的**光滑不可约荷三** \(SU(2)\) 联络同时给出恰好三个同手征零模和三支相等的正逆耦合。交点能量由中心边界和场表精确确定，\(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\)，公共逆耦合在 \((38,39)\)。每个预先固定的正容差都有正下自然密度的实际零点，在这两个固定尺度上保有三重手征核并把三支逆耦合极差压进该容差。\(u_*\) 的数值、精确命中的实际零点编号仍待确定。[已发表的固定 KK 标尺][scale] · [原一圈阈值与单位][window] · [复算][replay]

## 1. 相邻对扩张及其半稳定参数

令 \(X=\mathbb R^4/\mathbb Z^4\)，\(v_1,\ldots,v_4=e_1,\ldots,e_4\)、\(v_5=-\boldsymbol1\)，\(Rv_i=v_{i+1}\)（下标模五）。度量 \(G_0=I-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)。以五角星主极化 \(f=(0,1,-1,0,1,0)\) 的反物理取向自对偶投影定原 Kähler 形式 \(\omega\) 和复结构。记 \(L_0\) 为对称 \(R\)-不变主线丛，\(\Theta_0\) 为唯一除子，\(T=(4,3,2,1)/5\)，\(\Theta_j=\Theta_0+jT\)。源码给出 \(f^2=2\)，非空有效除子面积至少 \(f\cdot\omega\)，等号恰为 theta 平移。这些 theta 曲线都光滑不可约。可用低面积除子分类中的 \(\operatorname{NS}(X)=\mathbb Z P+\mathbb Z f\) 和 Hodge 指标定理重查，\(\operatorname{NS}(X)\) 无非零平方零类，故曲面简单。[斜率、相交与固定点分类][punctual] · [固定极化与辛坐标][phase]

置 \(w_i=v_i+v_{i+1}\)。从 \(w_1\) 到其他四点的差，取符号 \(w_1-w_i\)，依次为 \((1,0,-1,0),(1,1,-1,-1),(2,2,1,0),(1,2,1,1)\)，均为本原整向量。循环作用覆盖其余各对，故对每个实非整数 \(u\) 五点互异，且没有 \(R\)-固定点。局部把实 \(u\) 扩展到复圆盘，用复结构的标量乘法定义五个全纯图。在中心为非整数的足够小圆盘上，五图始终分离。[复算][replay]

令 \(\zeta=e^{2\pi i/5}\)，\(\chi(R)=\zeta\)，用 \(L=L_0\otimes\chi\) 表示同一底层线丛带新线性化。按源码的截面作用 \(g\) 在纤维正向作用、自变量逆向拉回。复切权为 \(1,3\)，\(K_X\) 的权为 \(1\bmod 5\)。\(H^0(L_0^2)\) 的权为 \(0,1,3,4\)，故 \(H^0(K_XL^2)\) 的权为 \(1,2,3,4\)。在每个自由轨道上，\(H^0(K_XL^2|_{Z(u)})\) 是正则表示。因 \(H^1(L^{-2})=0\)，Serre 扩张类是取值对偶的核。右端的全局截面对偶没有不变分量，所以不变核正是自由轨道取值对偶的不变直线，即使普通取值降秩亦然。其非零元在每一点的局部留数均非零，因为五点被循环传递。它生成
\[
 0\longrightarrow L^{-1}\longrightarrow E_u\longrightarrow LI_{Z(u)}\longrightarrow0,
 \qquad\det E_u\simeq\mathcal O_X,\qquad c_2(E_u)=5-2=3 .
\]
自由点的局部 Koszul 判据给局部自由。在复参数小圆盘上，相对有限平坦对偶和不变投影给一条全纯类线，任一局部非零生成元产生解析平坦丛族。生成元单位倍数给同构的扩张底层丛。两端用互逆的线性化，扩张给 \(C_5\)-等变的平凡行列式，唯一提升来自 \(\operatorname{Hom}(LI_Z,L^{-1})=0\)。[等变取值、留数与变基][collision] · [局部自由判据][punctual]

任一非负斜率的饱和秩一子层 \(P\) 是线丛。它到 \(LI_Z\) 的合成非零，因为 \(L^{-1}\) 的斜率为负。该合成给含 \(Z(u)\) 的非空有效除子 \(D\)，其面积为 \((c_1(L)-c_1(P))\cdot\omega\le f\cdot\omega\)。最小面积判据强制等号，\(D\) 为 theta 平移，\(P=L\mathcal O_X(-D)\) 平坦。因此所有纤维均斜率半稳定。若一张 theta 平移含 \(Z\)，两张不同平移的交长为二，故它唯一，必须被 \(R\) 固定。主极化同态与 \(\ker(R-I)=\langle T\rangle\) 给 \(D=\Theta_j\)。反过来，\(\Theta_j\supset Z(u)\) 给平坦线 \(P_j=L\mathcal O_X(-\Theta_j)\) 到 \(LI_Z\) 的非零映射。因 \(H^1(L^{-1}P_j^{-1})=0\)，该映射提升到 \(E_u\)。饱和不会增加除子面积，否则会出现正斜率子线。故得到
\[
 0\longrightarrow P_j\longrightarrow E_u\longrightarrow I_{B_u}P_j^{-1}\longrightarrow0,
 \qquad \operatorname{length}(B_u)=3 .
\]
此处 \(B_u\) 是零维零概形，商的双对偶是 \(P_j^{-1}\)，长度由第二陈数给出。平坦分次双对偶的无序和乐角色为 \(\pm(j/5)\boldsymbol1\)。除上述 theta 相位外，\(E_u\) 稳定。[稳定判据与 theta 交长][punctual] · [标记和乐][spectrum]

每个 theta 命中条件等价于 \(uw_1\in\Theta_j\)，因为 \(\Theta_j\) 不变。沿全纯复参数直线拉回各除子。在 \(u=0\)，\(\Theta_0\) 和 \(\Theta_{\pm1}\) 分别以两条复特征轴之一为切线，\(\Theta_{\pm2}\) 避开 \(0\)。\(w_1=(I+R)v_1\) 在两个复切权上的投影都非零，因 \(v_1\) 的实轨道张成整个切空间且 \(1+\zeta^k\ne0\)（\(k=1,3\)）。故直线在 \(0\) 与前三张横截，邻近非零参数避开五张 theta。每个拉回除子因而离散，实紧区间上的 theta 命中只有有限个。这个证明也给半稳定命中点两侧的穿孔复圆盘稳定性。[五个固定点与切向][punctual] · [复算][replay]

## 2. 两个端点的规范极限

**\(u=0\)。** 将两个特征坐标 \(\xi,\eta\) 分别除以 \(w_1\) 的非零投影，五图在原点附近便精确为 \((u\zeta^k,u\zeta^{3k})\)。于是同单步碰撞的相对代数同构，中心商为
\[
 \mathbb C[\xi,\eta]/(\eta^2,\xi^3,\xi^2\eta),\qquad
 \text{相对自由基 }(1,\xi,\eta,\xi^2,\xi\eta).
\]
三个含参关系 \(\eta^2=u\xi,\ \xi^3=u^2\eta,\ \xi^2\eta=u^3\) 降低单项式次数。五基在穿孔参数上的取值为五阶 Fourier 矩阵的非零列倍数，故是平坦闭包的自由基。在 \(K_XL^2\) 的等变局部框中，五基权为 \(3,2,0,1,4\)。不变留数在相对对偶基中恒为 \([\eta]\)，中心乘法配对 \((a,b)\mapsto[\eta](ab)\) 的根为 \(\langle\xi,\xi^2,\xi\eta\rangle\)。故留数从 \(W=(\xi,\eta^2)\) 的长二商拉回，且在其 socle 非零。\(W\) 正是 \(\Theta_1\cap\Theta_{-1}\)。两曲线的公共切向为 \(\eta\) 轴，交长为二，局部方程的 \(\xi\) 线性项及二阶项给理想 \((\xi,\eta^2)\)。两 theta 截面的 Koszul 序列给 \(W\) 的局部自由扩张 \(P_1\oplus P_{-1}\)。\(W\) 的全局扩张类直线唯一，因为二次极化在原点无基点且 \([\eta]\) 已给非零关系。自然性给 \(\mathcal E_0^{**}=P_1\oplus P_{-1}\)，其商缺陷长三，全在原点。中心层是零斜率平坦丛的余维二修改，因而半稳定。这个移植用到了整个相对留数和剩余概形，单步族的全相位四点满秩结论无须用于相邻对。[单步相对扩张、Koszul 序列与中心层][collision] · [复算][replay]

**\(u=1/2\)。** 用辛基 \((e_1,e_2,e_3,e_3+e_4)\) 的实坐标 \((p,q)\)。\(\Theta_0\) 的 theta 特征位是 \((2\alpha;2\beta)=(1,1;1,0)\)。平移 \((p,q)\) 相当于特征变为 \((\alpha+q,\beta+p)\) 并乘非零因子。此处 \(w_1/2\) 给 \(p=(1/2,1/2),q=0\)，新特征的二倍坐标模二为 \((1,1;0,1)\)，对应奇特征。故轨道的五个非零二阶点全在 \(\Theta_0\)，与原点合为六个奇半周期点。环面全纯一形式限制到 \(\Theta_0\) 是同构，因为正极化保证每个非零一形式的平方范数在曲线上的积分严格正，而且两边维数都为二。反演在这些形式上为 \(-1\)，其商亏格为零，故这六个反演固定点正是 Weierstrass 点。由于五点互异且 theta 的交长为二，此处 \(j=0\) 唯一，分次双对偶为 \(\mathcal O_X^{\oplus2}\)。[辛坐标与特征][phase] · [theta 周期规律](https://dlmf.nist.gov/21.3) · [复算][replay]

半周的三个浓缩位置可分辨。\(H^0(L)\) 的权为 \(2+1=3\)，故让平凡子线带 \(\chi^3\) 时，它到 \(LI_Z\) 的映射及其唯一提升都等变。\(R\) 的固定点 \(0,T,-T\) 都在 \(\Theta_0\)，且不在五点轨道上。\(E_{1/2}\) 在这些点的纤维权为 \(\pm(1+3j^2)\bmod 5\)（\(j=0,1,-1\)），相关权对均为 \(\{1,4\}\)。权为 3 的子线到每个该纤维的映射因而为零。无除子零点的秩二截面的零概形即商理想 \(I_{B_{1/2}}\) 所定者。三处各贡献至少一，合计长度恰三，所以 \(B_{1/2}\) 在三处各长一。规范极限曲率能量集中于 \(0,T,-T\)，每处的丢失拓扑荷为一。[固定纤维权][collision] · [复算][replay]

**半稳定相位的连续性。** Buchdahl–Teleman–Toma 定义 2.1 与定理 2.2 适用于这里的固定 Gauduchon 度量（本例 Kähler）、约化复参数盘、解析平坦的秩二无挠斜率半稳定族，以及固定的行列式和第二陈数。它把中心层的斜率分次双对偶及零维缺陷循环识别为 Donaldson–Uhlenbeck 极限。在任意非零 theta 相位，极限为平坦 \(P_j\oplus P_j^{-1}\) 和 \(B_u\) 的长度循环。在 \(0\)，中心双对偶已经多稳定，缺陷循环为 \(3[0]\)。这些是整个稳定趋近的极限，因为中心层确定每个子序列的极限数据。稳定相位上，固定行列式的 Hermitian–Yang–Mills 连接由 DUY 给出，取无迹端同态的椭圆线性化，由稳定性可逆，故在局部光滑识别下连续。物理取向反转后连接自对偶。[Buchdahl–Teleman–Toma](https://arxiv.org/abs/1612.09451) · [Uhlenbeck–Yau](https://doi.org/10.1002/cpa.3160390714) · [中心循环与稳定区正则性 §§2、4][heat-law]

## 3. 有限物理窗的热迹

令 \(e=(0,0,1,-1)\)，自旋 \(\sigma=(0,0,1/2,1/2)\equiv e/2\)。五荷 \(q=(1,-4,2,-3,6)\) 的总角色为 \(\sigma+qd e\)。由于物理曲率自对偶，负手征平方中的曲率 Clifford 项消失，算子为 \(H_\theta=\nabla_\theta^*\nabla_\theta\)，秩四已经包含两根负手征旋量。每个光滑稳定相位中不可约性排除扭转后的负手征平行截面。平底的 Dirac 指标是 \(\int_{\rm phys}\operatorname{ch}_2(E_u)=3\)，因为 \(\operatorname{ch}_2=-c_2\)、复取向反于物理取向，平坦线不改变这个数。因此基本与对偶味表示的每种扭转都有手征核 \((3,0)\)，正负手征的正平方谱配成 Dirac 层。味基本、对偶使用同一谱，因为 \(SU(2)\) 的行列式交替张量平行。[手征、对偶与谱计数][spectrum]

归一化平方能量为 \(s=m^2/M_{\rm KK}^2=\lambda(H_\theta)/(4\pi^2)\)。这里周期为一，若物理质量写作 \(m=M\sqrt{\lambda(H_\theta)}\)，则 \(M_{\rm KK}=2\pi M\)。置 \(\mu_0=10^3\,\mathrm{GeV}\)，物理固有时以 \(M_{\rm KK}^2\) 无量纲化。\(K_\theta(\tau)=\operatorname{Tr}e^{-\tau H_\theta/(4\pi^2)}\)，全塔单层权及总权为
\[
 a=(M_{\rm KK}/\mu)^2,\quad b=(M_{\rm KK}/\mu_0)^2,\qquad
 W(s)=\frac12\int_a^b e^{-\tau s}\frac{d\tau}{\tau},\qquad
 W_\theta=\frac12\int_a^b K_\theta(\tau)\frac{d\tau}{\tau}.
\]
因此单层零动量的极限权是 \(W(0)=\log(\mu/\mu_0)\)，完整权保留 \(b\) 端低能减项。光滑相位的三个正手征零模已计入低能标准模型场表。下文端点所计的极限零层来自光滑侧的正质量塔。[固有时归一化与场表][window] · [碰撞极限质量单位][spectrum]

在每个半稳定命中点用有限支集 \(B\) 代替源谱证明中的单点。对极限前 \(k\) 个本征截面，在每个泡点取半径 \(r,2r\) 的截断，有限个四维球给 \(\|d\eta_r\|_2=O(r)\)。先取点外光滑收敛，再令 \(r\downarrow0\)，min–max 给第 \(k\) 层上极限。反向用 Kato–Sobolev 控制有界能量截面的 \(L^4\) 范数，小球中 \(L^2\) 质量为 \(O(r^2)\)。在避点域用 Rellich 取得 \(k\) 个保持正交的极限，并用弱下半连续性控制能量。其 \(\|u\,d\eta_r\|_2\le C\|u\|_{L^4(\cup(B_{2r}\setminus B_r))}\to0\)，故可跨有限点延拓到全局能量空间，再用 min–max 得下界。允许角色同时收敛，因为局部选平坦角色提升，其联络系数光滑收敛。源证书亦给归一化奇异值对角色的统一 Lipschitz 界 \(\|\delta\|_{G_0^{-1}}\)。[固定序号谱收敛 §2][spectrum]

Kato 半群支配给任意 \(\tau>0\) 的迹上界 \(K_\theta(\tau)\le4\sum_n e^{-\tau Q[n]}\)，其中 \(Q[n]=|n|^2+(\sum_i n_i)^2\)。给定 \(a>0\)，统一的 \(K(a/4)\) 上界由 \(k e^{-(a/4)s_k}\le K(a/4)\) 给高序号 \(s_k\) 一致趋于无穷。故 \(\tau\ge a\) 时谱尾以 \(K(a/2)e^{-as_k/2}\) 控制。逐层收敛于是给 \([a,b]\) 上热迹的一致收敛和 \(W_\theta\) 的连续延拓，包括平坦端的额外零层。所有 theta 命中的可约极限只用于连续性和符号判定。[半群支配及谱尾][spectrum] · [统一热迹包络][window]

## 4. 固定差钟的消元、符号与交点

当 \(d=1/2\) 时，奇荷 \(Q,L\) 的总角色均为 \(0\)，偶荷 \(U,D,E\) 的总角色均为 \(e/2\)，分别记其总曝光量为 \(W_o,W_e\)。两组一圈系数和为
\[
 B_o=(8/15,8/3,4/3),\qquad B_e=(32/15,0,4/3),\qquad B_o+B_e=(8/3,8/3,8/3).
\]
取 \(A_i=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)、\(b^{\mathrm{SM}}=(41/10,-19/6,-7)\)、\(L_\mu=\log(\mu/\mu_0)\)。中心输入 \(g(\mu_0)=(0.467453,0.63811,1.0583)\)。规范零模与味恒等顶角给第 \(i\) 支
\[
 A_i=A_i^0-\frac{b_i^{\mathrm{SM}}L_\mu+B_{o,i}W_o+B_{e,i}W_e}{2\pi}.
\]
记 \(D_{ij}=A_i-A_j\)，\(b_{ij}=b^{\mathrm{SM}}_i-b^{\mathrm{SM}}_j\)，\(J=b_{23}D_{12}-b_{12}D_{23}\)。两差只依赖 \(W_o-W_e\)，且 \(b_{23}(B_{o,1}-B_{o,2})-b_{12}(B_{o,2}-B_{o,3})=-268/15\)。所以在 \(d=1/2\)，三支相等当且仅当
\[
 W_o-W_e=W_*=-\frac{2\pi J_0}{268/15},\qquad
 L_\mu=L_*=\frac{2\pi D_{23}^0-(4/3)W_*}{b_{23}} .
\]
定义 \(\mu_*=\mu_0 e^{L_*}\) 为这个精确能量。区间得 \(14.27147026<W_*<14.27147028\)，\(669943233730000<\mu_*/\mathrm{GeV}<669943233750000\)。无需以几何或零点标定这个能量。沿用已发表的 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，固有时端点满足 \(800<a<900\)、\(b=4\times10^{26}\)。[原中心输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [场表][window] · [已发表的 KK 标尺][scale] · [复算][replay]

下列统一界保留完整正谱。\(Q[n]\ge|n|^2\) 和 \(n_i^2\ge |n_i|\) 给 \(K(1)\le 4(1+2/(e^1-1))^4<100\)，也可用于平坦谱的任意子塔。若所计谱层均有 \(s\ge g>0\)，则
\[
 \frac12\int_a^b K_{\mathrm{counted}}(\tau)\frac{d\tau}{\tau}
 \le 50\frac{e^{-(a-1)g}}{ag}
 < 50\frac{e^{-799g}}{800g}.
\]
各次上界均对实际有限窗成立，由正性向上延拓到无穷即可界尾。对 \(j=\pm1,\pm2\)，原格谱的五阶平坦线短角色最小平方能量至少 \(3/40\)，两组全塔权各小于 \(10^{-25}\)。这是 \(u=0\) 负端点和每个 \(j\ne0\) theta 相位的界。对 \(j=0\)，平坦两线上各两根负手征旋量，故奇荷有四个零层，偶荷没有零层。偶荷最小平方能量为 \(1/2\)，奇荷非零平面波平方能量至少二，所有重谱权各小于 \(10^{-170}\)。因此 \(W_o-W_e\ge4L_*-10^{-170}>108\)，覆盖 \(u=1/2\) 及所有内部 \(\Theta_0\) 命中。[五阶角色的精确间隙 §4][spectrum] · [统一热迹支配][window] · [复算][replay]

从而 \(W_o-W_e-W_*\) 在闭区间 \([0,1/2]\) 连续，左端严格负，右端严格正。每个内部半稳定命中点的符号由上段严格确定，故零集和这些点不相交。介值定理给至少一个 \(u_*\in(0,1/2)\) 位于稳定区。此处使用极限谱证明符号，交点自身的塔全为光滑荷三联络的正质量谱。[复算][replay]

## 5. 公共逆耦合的正性

偶荷总角色是 \(e/2\)。先把物理自旋并入平坦角色，直接在秩二协变 Laplacian 上比较 \(\theta=e/2\) 与 \(\theta'=(R^2)^*\theta\)。它们分别对应五步角色 \((0,0,1/2,-1/2,0)\)、\((1/2,-1/2,0,0,0)\)。\(\theta'\pm\theta\) 的两条标量线平方隙均为 1，因为前四个步值全为半整数，两组都存在和为零的最短提升。物理自旋标签在这个拉回下可变化，比较只需要两个总角色，以及 \(C_5\) 保连接、保行列式的提升。[旋转总角色与秩二 Gram 界 §§1–3][gram]

设偶荷最低归一化平方能量 \(s\le1/25\)。令 \(\psi\) 为单位低本征截面，\(\psi'\) 为其旋转，令公共 \(L^\infty\) 范数为 \(B\)。对体积概率测度，Kato 热半群估计在时间 \(3\) 给
\[
 B^2\le e^{3s}\sum_{n\in\mathbb Z^4}e^{-3Q[n]}
 \le e^{3/25}\left(1+\frac{2}{e^3-1}\right)^4 <1.7 .
\]
用 \(f_1=\langle\psi,\psi'\rangle\) 和 \(f_2=\psi\wedge\psi'\) 落入上述两标量线。逐点 Gram 恒等式及单位归一给 \(\|f_1\|_2^2+\|f_2\|_2^2\ge B^2(2-B^2)\)。联合导数三角不等式给 \((\|\nabla f_1\|_2^2+\|\nabla f_2\|_2^2)/(4\pi^2)\le4B^2s\)。标量平方隙都为 1，于是 \(1\le4s/(2-B^2)<1\)，矛盾。故稳定区内偶塔平方隙 \(s>1/25=0.04\)，在固定物理窗有 \(0\le W_e<10^{-12}\)。[Gram 恒等式和联合导数估计][gram] · [复算][replay]

交点的公共值等于色支
\[
 A_*=A_3^0+\frac{7L_*-(4/3)W_*-(8/3)W_e}{2\pi}.
\]
连同偶塔全热迹的上界，区间复算给 \(38<A_*<39\)。正的逆耦合使 \(g_i=\sqrt{4\pi/A_i}\) 在交点邻域内连续。[复算][replay]

## 6. 实际零点与量词

按重数编号全部正非平凡黎曼零点纵坐标 \(\gamma_n\)。令 \(\vartheta_D=\arccos(1-D/1734)\)，与原实验相同，
\[
 (x_n,y_n)=\frac{\gamma_n}{2\pi}
 (\vartheta_{724}-\vartheta_{244},\vartheta_{804}-\vartheta_{244})\bmod1,\qquad
 (u_n,d_n)=(x_n,x_n-y_n).
\]
原双钟采用无条件的二维 Haar 等分布。三个 \(e^{i\vartheta_D}\) 的实部分子为 \(745,505,465\)，同分母 \(867\)。它们的有理迹非整数，故各有无限阶，且分属三个不同的虚二次域。若非零整数混合频率消失，则有对应相位乘积关系。对三个不同的二次特征分别作 Galois 加权乘积，每次隔离一项并强制其指数为零，从而排除该关系。对每个非零频率，Landau 公式及 Ford–Zaharescu 的离线零点估计给 Weyl 平均趋零。按前 \(N\) 枚实际编号截断，末端同高度重数的误差为 \(O(\log\gamma_N)\)。整数变换 \((x,y)\mapsto(x,x-y)\) 保 Haar 测度。[固定原双钟的逐字符证明][haar] · [Ford–Zaharescu](https://arxiv.org/abs/math/0405459v2) · [复算][replay]

在 \((u_*,1/2)\) 附近取完全位于稳定区的开矩形。由热迹对联络和角色的联合连续性，对每个预先固定的 \(\varepsilon>0\) 可缩小该矩形，使其中 \(A_i>0\) 且 \(\max_i A_i-\min_i A_i<\varepsilon\)。矩形面积严格正且边界为零测，因此其中实际编号的自然密度等于其面积。满足要求的全部编号至少有这个正下自然密度。每个命中使用同一个 \(M_{\rm KK}\) 和同一个 \(\mu_*\)，并有正手征三模、负手征零模为空。取递减容差可选出严格递增的编号及互异的正纵坐标。这里给存在性和逐容差的正下密度，矩形宽度、首命中编号以及同一算术编号的精确零残差仍待确定。[固定原双钟的逐字符证明][haar]

本例通过改变预先指定的相邻对轨道取得相位交点。固定某个味联络后改变 \(M_{\rm KK}\) 是另一项存在问题，其量词和证据与此处的泡端符号无关。本实验只检验指定连续味背景、规范零模、单一自旋、给定中心输入和一圈有限固有时处方。它同时约束规范交点与连续三代核。原四问的两圈规范与电弱尺度、相互作用格点手征三代、汤川与质子稳定、引力与暗能量仍开放，按同一主联络无事后拟合的验收为 \(0/4\)。两条标量线的 Gram 估计沿用原五循环低谱证书。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 复算

在 replay 目录以 Python 3.12.13 和 python-flint 0.9.0 执行下列命令。脚本检查源文件 SHA-256，复用原碰撞留数及有限格证书，以精确整数或有理数核对相邻轨道、奇半周期与两条标量谱隙，再用单线程 192 位 Arb 向外区间检查固定物理窗、全塔尾界和正性。联络的存在性、连续性和介值结论由书面证明给出。[复算程序][replay]

~~~sh
python3 -B ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py
~~~

实际复算退出 0，标准错误为空。含末行换行的标准输出为 1420 字节，SHA-256 为 `02335ceeebb74a9325ea695e7c558220087abcfcd8c63a6d1e5172c802d34566`。输出确认 \(u=1/2\) 三个长度一的缺陷、偶塔 \(s>1/25\)、交点所需的 \(W_o-W_e\) 区间和公共逆耦合 \((38,39)\)。

[scale]: ch39-fixed-scale-zero-crossing-density.md#固定-kk-标尺下三支一圈交汇的相位弧与实际零点密度
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[punctual]: ch39-cyclic-serre-punctual-charge-two.md
[heat-law]: ch39-actual-zero-heat-spectrum-collision-law.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.py
