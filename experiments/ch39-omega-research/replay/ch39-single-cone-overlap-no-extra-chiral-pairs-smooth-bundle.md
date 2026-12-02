# 单锥五步重叠核在光滑荷三联络上恰有三个同手征零模

**书面证明（固定光滑背景）**。在原五步四环面上，固定相邻步对 Serre 族在稳定交点 \(u_*\) 处的光滑、自对偶、不可约荷三 \(SU(2)\) 联络 \(A\)。连续扭曲 Dirac 核的物理手征维数为 \((3,0)\)。以该同一联络的平行输运定义逐级细化的五步周期格，调节质量取 \(m=1\)。存在 \(N_0(A)\)，使每个整数 \(N\ge N_0(A)\) 的重叠算子均有定义，其普通物理手征核维数恰为 \((3,0)\)。这包括所有实平坦线扭转、16 种自旋结构及味基本、对偶表示，且对这一固定 \(A\) 可共用 \(N_0(A)\)。按原五步证书的 \(\gamma_5\) 及 \(I=-\tfrac12\operatorname{Tr}\operatorname{sign}H\) 约定，普通 \(\gamma_5\) 核维数依次为 \((0,3)\)，故 \(I=-3\)。

证明分别给出相反手征的缩放奇异值正下界和正手征核维数，由低谱的精确 Ginsparg–Wilson 配对得到零模存在性。净指标是推论。无需求解交点的规范势或使用既有分裂阿贝尔磁通的指数公式。源相邻对报告给出同一光滑联络的存在及五荷的连续核，并以荷三、固定两尺度的全塔计算确定交点。此处仅对它的平行输运做单锥离散化。[相邻步对交点证书 §1–4](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) · [原五步质量相图](ch39-native-five-step-species-three-vs-nine.md) · [光滑不可约荷三的另一构造 §4–5](ch39-native-nonabelian-instanton-three-modes.md)

## 1. 同一环面、联络和手征约定

物理环面 \(X=\mathbb R^4/\mathbb Z^4\)，取向 \(dx_1\wedge dx_2\wedge dx_3\wedge dx_4>0\)，度量 \(G=I_4-J_4/5\)（\(J_4\) 为全一矩阵）。取坐标步 \(b_i=e_i\)（\(1\le i\le4\)）、\(b_5=-\sum_{i=1}^4 e_i\)。在正向物理正交标架下 \(v_a=B b_a\)，其中 \(B=G^{1/2}\) 是正定矩阵。设 \(E\) 的五行为 \(b_a^{\mathsf T}\)，则
\[
E^{\mathsf T}E=I_4+J_4=G^{-1},
\quad (v_a\cdot v_b)_{a,b}=EGE^{\mathsf T}=I_5-J_5/5,
\quad \sum_a v_a b_a^{\mathsf T}=B^{-1}.
\]
因此坐标周期始终为一，格距 \(h=1/N\)，物理步长为 \(h\sqrt{4/5}\)。

记 \(\gamma_\alpha\) 为四个厄米欧氏 Clifford 矩阵（\(\{\gamma_\alpha,\gamma_\beta\}=2\delta_{\alpha\beta}\)），\(\gamma(v)=\sum_\alpha v_\alpha\gamma_\alpha\)，\(\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4\)。它和所有局部味、自旋符号线以及平坦扭转的过渡函数通勤。令 \(\mathcal V\) 表示 \(A\) 的秩二味丛张量自旋符号线和平坦酉线，联络仍记作 \(\nabla\)。四分量旋量取同一全局平行 Clifford 标架。若用平坦周角色 \(\theta\in\mathbb R^4/\mathbb Z^4\)，总周期字符为 \(\exp(2\pi i\theta\cdot n)\)。包含自旋的总角色相加，例如源相邻对证书取 \(\sigma=(0,0,1/2,1/2)\)、\(e=(0,0,1,-1)\)，每荷角色为 \(\sigma+qd e\)。在局部可把角色写入联络的闭一形式，也可留在过渡函数中。两种描述通过纤维酉同构给出相同谱。

格上取每个采样点 \(x\in X_h=(h\mathbb Z^4)/\mathbb Z^4\) 的实际纤维 \(\mathbb C^4\otimes\mathcal V_x\)，范数平方为 \(h^4\sum_x|\psi(x)|^2\)，对应连续体积概率测度 \(dx\)。定义 \(T_i\psi(x)\) 为从 \(x+hb_i\) 沿坐标边搬回 \(x\) 的平行输运作用于 \(\psi(x+hb_i)\)。跨周期使用该丛的实际过渡函数。\(T_i\) 是酉算子，其伴随为反向边。按原证书的路径次序取 \(T_5=(T_1T_2T_3T_4)^{-1}\)，使 \(T_1T_2T_3T_4T_5=1\)。在非平坦场中这固定了有序第五链。

设
\[
\begin{split}
 W_h&=\sum_{a=1}^5\left(1-\tfrac12(T_a+T_a^\dagger)\right),\\
 L_h&=\sum_{a=1}^5\gamma(v_a)\tfrac12(T_a-T_a^\dagger),\\
 X_h^{\rm W}&=W_h-1+L_h,\qquad H_h=\Gamma X_h^{\rm W},\\
 D_h&=1+\Gamma\operatorname{sign}(H_h)
     =1+X_h^{\rm W}(H_h^2)^{-1/2}.
\end{split}
\]
这里 \(L_h\) 反厄米，\(W_h\) 厄米，\(\Gamma X_h^{\rm W}\Gamma=(X_h^{\rm W})^\dagger\)，故 \(H_h\) 厄米且 \(H_h^2=(X_h^{\rm W})^\dagger X_h^{\rm W}\)。有 \(0\le W_h\le10\)、\(\|L_h\|\le 5\sqrt{4/5}<5\)，所以 \(\|H_h\|\le14\)。

连续反厄米 Dirac 算子为
\[
 \mathcal K=\sum_a\gamma(v_a)\nabla_{b_a}
            =\sum_i\gamma(B^{-1}e_i)\nabla_i.
\]
物理自对偶曲率的 Clifford 作用在 \(\Gamma=+1\) 上消失，因为
\(\Gamma\gamma_1\gamma_2=-\gamma_3\gamma_4\)，其余两对类同，故自对偶基元 \(\gamma_1\gamma_2+\gamma_3\gamma_4\) 等消去 \(\Gamma=+1\)。物理 \(S^-\) 即 \(\Gamma=+1\)，物理 \(S^+\) 即 \(\Gamma=-1\)。平直 Lichnerowicz–Weitzenböck 公式把 \(S^-\) 的核化为平行截面。不可约 \(SU(2)\) 和乐排除非零平行线，张量平坦角色仍然如此。物理取向下 \(\int\operatorname{ch}_2=3\)，且平坦扭转的陈特征为一，故 Atiyah–Singer 指标给 \(\ker\mathcal K\cap\{\Gamma=-1\}\) 复维三，\(\ker\mathcal K\cap\{\Gamma=+1\}=0\)。自旋结构、平坦扭转和基本表示的对偶保持这些性质。连续 Dirac 算子的物理质量单位可另乘共同正常数，核和手征不受影响。[原相邻对报告 §3](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) · [连续手征及线扭转论证 §4–5](ch39-native-nonabelian-instanton-three-modes.md) · [原自由符号和路径约定](ch39-native-five-step-species-three-vs-nine.md)

## 2. 单锥自由核的全环面下界

在全局平凡的辅助周期格上，设 \(p_i\in\mathbb R/2\pi\mathbb Z\)，\(p_5=-\sum_{i=1}^4p_i\bmod 2\pi\)。自由符号为
\[
 W=\sum_a(1-\cos p_a),\quad s=\sum_av_a\sin p_a,\quad
 R^2=(W-1)^2+|s|^2,\quad
 D_0^\dagger D_0=d^2(p)I,\quad
 d^2(p)=2\left(1+\frac{W-1}{R}\right).
\]
利用五步 Gram，\(|s|^2=\sum_a\sin^2p_a-(\sum_a\sin p_a)^2/5\)。

若 \(W\le3/2\)，取五个主角 \(p_a\in[-\pi,\pi]\)。由 \(1-\cos p_a\ge 2p_a^2/\pi^2\)，若其和为非零的 \(2\pi\) 整倍数，则 Cauchy 不等式给 \(W\ge 8/5\)，矛盾。因此五主角之和为零。每个余弦至少为 \(-1/2\)，正弦与主角同号。除原点外正弦中同时有正有负。若正弦和非负，只取正项估计其平方，正项至多四个。和非正时同理取负项。因此
\[
 \left(\sum_a \sin p_a\right)^2\le4\sum_a\sin^2p_a,\qquad
 |s|^2\ge\frac15\sum_a\sin^2p_a\ge \frac{W}{10}.
\]
在 \(W\le1\) 时余弦均非负，最后一界提高为 \(W/5\)。在 \(1/2\le W\le3/2\) 用上述平方正弦界，在其余区域用 \((W-1)^2\)，得全环面
\[
 R^2\ge 1/20.
\]
若 \(W<1\)，有 \(R^2\le 1+5=6\)，且
\[
 d^2=\frac{2|s|^2}{R(R+1-W)}
 \ge\frac{|s|^2}{R^2}\ge W/30.
\]
若 \(W\ge1\)，\(d^2\ge2\ge W/30\)（\(W\le10\)）。由此得到所需的自由强制估计
\[
 d^2(p)\ge\frac{1}{60}\sum_{i=1}^4|e^{ip_i}-1|^2.
 \tag{1}
\]
原点有 \(d^2=0\)，而其余环面点严格为正。原点附近 \(W=O(|p|^2)\)、\(s=B^{-1}p+O(|p|^3)\)，故 \(d^2(p)=p^{\mathsf T}G^{-1}p+O(|p|^4)\)。离散 Fourier 变换立刻给辅助周期格的
\[
 \|H_0 f\|\ge r\|f\|,\quad r=1/\sqrt{20},\qquad
 \sum_{i=1}^4\|\delta_{i,h} f\|^2\le60h^{-2}\|D_0 f\|^2,\quad
 \delta_{i,h} f(x)=\frac{f(x+he_i)-f(x)}{h}.
 \tag{2}
\]
这些界与格边长无关，覆盖平坦字符移动后的动量网格。它们直接由闭合五步符号得到，余弦根或连续高动量零点无需数值枚举。第一临界质量是 \((25-5\sqrt5)/4>1\)，书中 \(139/40\) 位于其后的三锥窗。[原质量相图及周期](ch39-native-five-step-species-three-vs-nine.md) · [自由锥算术证书](ch39-simplex-overlap.py)

## 3. 任意拓扑丛上的局部比较和统一 Wilson 隙

固定有限个可提升到 \(\mathbb R^4\) 的坐标图 \(U_j\) 及图内光滑酉标架，取实光滑截断 \(\chi_j\) 紧支撑于 \(U_j\)，满足 \(\sum_j\chi_j^2=1\)。可先取有限光滑分割再按平方和开方归一。每个支撑到图边界有正距离。使用图中标架把 \(\chi_j\psi\) 变成辅助平凡周期格上的旋量 \(J_{j,h}\psi\)，图外延零。于是
\[
 \|J_{j,h}\|\le1,\qquad \sum_jJ_{j,h}^\dagger J_{j,h}=1,\qquad
 J_{j,h}\Gamma=\Gamma J_{j,h}.
 \tag{3}
\]
原丛的陈类允许非零。这些映射只在单张图中读取截面。

对足够小的 \(h\)，所有遇到截断支撑的五步路径及其反向路径均在相应图内。光滑联络的局部边矩阵与单位矩阵相差 \(O(h)\)，逆积构成的第五链同样如此。截断在相邻端点的差也为 \(O(h)\)。把 \(H_0J_{j,h}\) 和 \(J_{j,h}H_h\) 的有限位移项逐项相减，系数范数由这两种差控制，位移算子的范数为一。于是
\[
 \|H_0J_{j,h}-J_{j,h}H_h\|\le C_j h.
 \tag{4}
\]
跨原坐标周期缝处用图内统一标架，过渡函数已进到真实平行输运中。图外延零所遇到的位移仍处在图的安全边界内。故此算子范数估计对所有格点向量成立。

把 (2) 对各 \(J_{j,h}\psi\) 使用，再在这些辅助格的 Hilbert 直和取范数。由 (3)–(4)，
\[
 r\|\psi\|\le
 \Big(\sum_j\|H_0J_{j,h}\psi\|^2\Big)^{1/2}
 \le \|H_h\psi\|+\Big(\sum_j C_j^2\Big)^{1/2}h\|\psi\|.
\]
故充分小的 \(h\) 使 \(H_h^2\ge r^2/4\)。这一定量隙与体积无关，只需该有限组图内联络系数 \(C^0\) 有界、截断有固定支撑间隔。非交换的 \(SU(2)\) 链无须同伦到常磁通。也无需求得几何磁隙的尖锐常数。

用共同范数上界 \(M=16\)、隙 \(\delta=r/2\)，对 \(H_h,H_0\) 写
\[
 Z_H=1-H^2/M^2,\quad
 q=1-\delta^2/M^2<1,\quad 0\le Z_H\le q,\qquad
 \operatorname{sign}(H)=\frac H M\sum_{k\ge0}c_k Z_H^k,
 \quad c_k=\frac{\binom{2k}{k}}{4^k}\le1 .
 \tag{5}
\]
级数按算子范数收敛。记 \(J=J_{j,h}\)、\(\epsilon=\|H_0J-JH_h\|\)。平方差的因子分解给 \(\|Z_{H_0}J-JZ_{H_h}\|\le2\epsilon/M\)。幂次望远镜展开给 \(k\ge1\) 时
\[
 \|Z_{H_0}^kJ-JZ_{H_h}^k\|\le 2k q^{k-1}\epsilon/M.
\]
故 sign 的差至多
\[
 \|\operatorname{sign}(H_0)J-J\operatorname{sign}(H_h)\|
 \le \frac{\epsilon}{M}\left(\frac1{1-q}+\frac2{(1-q)^2}\right).
 \tag{6}
\]
结合 (3)–(4)，
\[
 \boxed{\ \|D_0J_{j,h}-J_{j,h}D_h\|\le C'_j h\ }. \tag{7}
\]
这个截断交织估计同时控制了重叠算子的局部化和自由比较，因而无需把整个丛延拓成全局平凡的联络。用 (5)–(6) 对同一 \(H_h\) 两侧的截断乘法算子亦得 \(\|[D_h,\chi]\|=O(h)\)。

若采用图外延拓法，可先在比支撑更大的图内固定局部联络，再乘截断将规范势延到平凡丛。延拓核与自由 \(H_0\) 之差为 \(O(h)\)，因而有统一隙并由 (6) 得到重叠算子的 \(O(h)\) 差。两份核在图内一致的有限程多项式矩阵元也一致，只要从输入、输出所走的路径未离开该区域。式 (5) 的 \(k\) 项的坐标路径长度至多 \(4(2k+1)\) 条坐标边，余项范数至多 \(q^{k+1}/(1-q)\)。对离图边界有固定正距离的输入和输出，取 \(k\) 与 \(N\) 成正比，局部差便指数小于任意 \(h\) 的幂。这与直接的 (7) 是同一范数收敛机制。[原自由有限程近似](ch39-simplex-overlap.py)

## 4. 缩放低能格点截面的强紧性

考虑任意序列 \(h_\ell=1/N_\ell\to0\)，设格上 \(\|\psi_{h_\ell}\|=1\)，并且 \(\|D_{h_\ell}\psi_{h_\ell}\|/h_\ell\) 有界。零模序列满足该条件。由 (7) 及 (2)，
\[
 \sum_i\|\delta_{i,h}J_{j,h}\psi_h\|^2
 \le 60\big(\|D_h\psi_h\|/h+C'_j\big)^2.
 \tag{8}
\]
所以每张图内的截断截面有有界的离散一阶导数和 \(L^2\) 范数。

为解释紧性，记 \(P_h f_h\) 为辅助周期格向量在每个坐标胞 \([x,x+h)^4\) 的分片常数延拓，\(Q_h f_h\) 为同格顶点的分片多线性插值。每个胞内插值是 \(2^4\) 个角值的凸组合。一条角到基点的差可写成至多四个边差的和。对各胞积分、再用每条边只出现有限次，得
\[
 \|Q_hf_h-P_hf_h\|_2
 \le C h\Big(\sum_i\|\delta_{i,h}f_h\|^2\Big)^{1/2},
 \qquad
 \|\partial_i Q_h f_h\|_2\le C\|\delta_{i,h}f_h\|.
\]
第二式由沿第 \(i\) 方向的角边差除以 \(h\) 再作其余三坐标的多线性插值得到。\(P_h\) 精确保范数。Rellich–Kondrachov 紧嵌入 \(H^1(X)\hookrightarrow L^2(X)\) 给出公共子序列，使每个 \(P_hJ_{j,h}\psi_h\) 强收敛到图内的 \(u_j\)。\(u_j\) 属于 \(H^1\)，支集包含于原 \(\chi_j\) 支集。

在重叠的图上，格点值满足 \(\chi_k J_{j,h}\psi_h=\chi_j g_{jk}J_{k,h}\psi_h\)，其中 \(g_{jk}\) 为从第 \(k\) 张图到第 \(j\) 张图的过渡矩阵。乘法系数光滑，分片常数采样一致趋近真实系数，故同样的关系在强 \(L^2\) 极限成立。只在两个截断均非零的区域使用该关系，延零后可在各图中定义
\[
 \psi=\sum_j\chi_j u_j
\]
（各项以真实丛截面解释）。在第 \(k\) 张图中 \(\chi_k\psi=u_k\)，因为 \(\sum_j\chi_j^2=1\)。可从有正余量的支集把各项延零，故 \(\psi\in H^1(X,\mathbb C^4\otimes\mathcal V)\)。由 (3) 和强收敛，
\[
 \|\psi\|_2^2=\sum_j\|u_j\|_2^2
             =\lim_h\sum_j\|J_{j,h}\psi_h\|^2=1.
 \tag{9}
\]
普通 \(\Gamma\) 特征值经过图内截断和强极限保持。对有限组正交单位格点截面同时抽子序列，以同一式计算交叉内积，能保持整个有限组的正交归一。这个紧性步骤排除了格点态在图缝或单个缩小胞上的范数集中。

## 5. 重叠核对光滑测试截面的相容性

记 \(S_h f\) 为光滑丛截面 \(f\) 在 \(X_h\) 的采样。平行输运定义的坐标步有局部协变 Taylor 展开
\[
 T_i S_h f=S_h(f+h\nabla_i f)+O_{L^2_h}(h^2),\qquad
 T_i^\dagger S_h f=S_h(f-h\nabla_i f)+O_{L^2_h}(h^2).
\]
在固定光滑图内，余项由有界二阶协变导数控制。有限图覆盖给全局同阶估计。将四个逆步依次作用，使用各步酉性控制余项，并对已出现的一阶导数截面再展开，得到
\[
 T_5 S_h f=S_h(f-h\textstyle\sum_i\nabla_i f)+O(h^2),\quad
 T_5^\dagger S_h f=S_h(f+h\textstyle\sum_i\nabla_i f)+O(h^2).
\]
有序第五链中非交换的路径修正从二阶开始，其一阶导数正是 \(b_5\) 的协变导数。这也包括所有过渡函数。Wilson 项中正反步的一阶项逐项消去，故 \(W_hS_h f=O(h^2)\)，\(L_hS_h f=h S_h\mathcal K f+O(h^2)\)。所以
\[
 X_h^{\rm W} S_h f=-S_h f+h S_h\mathcal K f+O(h^2),\qquad
 (X_h^{\rm W})^\dagger S_h f=-S_h f-h S_h\mathcal K f+O(h^2).
 \tag{10}
\]
先对 \(f\) 用首式，再以有界的 \((X_h^{\rm W})^\dagger\) 作用于余项并对 \(\mathcal Kf\) 使用次式，得到 \(H_h^2S_h f=S_h f+O(h^2)\)。两个一阶项抵消，采用了 \(H_h^2=(X_h^{\rm W})^\dagger X_h^{\rm W}\)。

由统一谱隙，标量函数 \(t\mapsto(t^{-1/2}-1)/(t-1)\) 在 \([\delta^2,M^2]\) 连续延拓且有界。自伴谱定理给
\[
 \|((H_h^2)^{-1/2}-1)S_h f\|
 \le C_\delta\|(H_h^2-1)S_h f\|=O(h^2).
\]
结合有界的 \(X_h^{\rm W}\) 及 (10)，
\[
 h^{-1}D_h S_h f=S_h\mathcal K f+O(h),\qquad
 h^{-1}D_h^\dagger S_h f=-S_h\mathcal K f+O(h).
 \tag{11}
\]
后一式由 \(\Gamma D_h\Gamma=D_h^\dagger\) 和 \(\Gamma\mathcal K\Gamma=-\mathcal K\) 得出。相容系数为一，取一般正质量 \(m\) 时同一计算的一阶系数为 \(1/m\)。

若 §4 的序列进一步满足 \(\|D_h\psi_h\|/h\to0\)，对任意光滑测试截面 \(f\)，
\[
 0=\lim_h\langle S_h f,h^{-1}D_h\psi_h\rangle_h
  =\lim_h\langle -S_h\mathcal K f,\psi_h\rangle_h
  =\langle-\mathcal Kf,\psi\rangle_{L^2}.
\]
最后一个等号由 (3)、分片常数采样和各图强收敛逐项得到。这正是 \(\mathcal K\psi=0\) 的分布意义。椭圆正则性使 \(\psi\) 光滑。式 (9) 保证它具有原序列的单位范数，且保留普通手征。以上证明将小 Wilson 核奇异值和小重叠核奇异值区别开来。前者已有与 \(h\) 无关的隙，后一类低能态才需要紧性。

## 6. 用低谱配对证明恰为三个

在 §1 的 \(\Gamma=+1\) 连续核为空。因此存在 \(c>0\)、\(N_1\)，使所有 \(N\ge N_1\) 和普通 \(\Gamma=+1\) 截面满足
\[
 \|D_h\psi\|\ge c h\|\psi\|.
 \tag{12}
\]
若否，取 \(N_\ell\to\infty\) 及单位 \(\Gamma=+1\) 截面使 \(\|D_{h_\ell}\psi_{h_\ell}\|/h_\ell\to0\)。§4–5 将给一枚单位连续相反手征零模，矛盾。这已独立排除了相反手征格点零模。常数 \(c\) 的存在性由紧性证明取得。

为计数同手征零模，设 \(V=\Gamma\operatorname{sign}(H_h)\)。它是酉矩阵，\(D_h=1+V\)，所以 \(D_h\) 正常。令 \(Q=D_h^\dagger D_h=D_h+D_h^\dagger\)，\(C=(D_h-D_h^\dagger)/2\)。于是
\[
 [Q,\Gamma]=[Q,C]=0,\qquad \{C,\Gamma\}=0,\qquad
 C^\dagger C=Q-Q^2/4,\qquad 0\le Q\le4.
 \tag{13}
\]
在 \(Q\) 的任一 \(0<\lambda<4\) 特征空间中，\(C/\sqrt{\lambda-\lambda^2/4}\) 是两普通手征之间的等距双射。这就是低谱精确配对，亦可由 Ginsparg–Wilson 关系推出。零本征空间由 \(\Gamma\) 保持，故能用普通手征的正交基。对 \(0<\lambda<c^2 h^2\) 且 \(c^2h^2<4\)，若有本征向量，(13) 给 \(\Gamma=+1\) 的单位向量和 \(\|D_h\psi\|=\sqrt\lambda<c h\)，与 (12) 矛盾。故 \(Q\) 在 \([0,c^2h^2)\) 中只有零本征值（如果该区间有谱）。

取连续三维核的光滑正交基 \(f_1,f_2,f_3\)。采样 Gram 矩阵由 Riemann 和趋于 \(I_3\)，故对充分细格得到三维空间。式 (11) 在此有限维空间上一致给 \(\|D_h f_h\|\le C h^2\|f_h\|\)。对 \(Q\) 用 min–max，至少三个本征值 \(\le C^2h^4\)，并在充分细的格上小于 \(c^2h^2\)，由上段均恰为零。这一步将连续核的近似格点态变为三个严格零模。

若任意细格仍能出现四个同手征零模，取一列这样的格及四个正交归一零模。§4–5 对四个截面同时抽子序列，得到四个正交的 \(\Gamma=-1\) 连续零模，与维数三矛盾。结合 (12) 得最终计数
\[
 (\dim\ker D_h|_{\Gamma=+1},\,\dim\ker D_h|_{\Gamma=-1})=(0,3).
\]
对 \(D_h\) 正常谱的配对，\(Q=4\) 时 \(D_h=2\) 而 \(Q=0\) 时 \(D_h=0\)。利用有限格 \(\operatorname{Tr}\Gamma=0\) 或直接代入定义，
\[
 I=-\tfrac12\operatorname{Tr}\operatorname{sign}(H_h)
   =\operatorname{Tr}\big(\Gamma(1-D_h/2)\big)
   =\operatorname{Tr}_{\ker D_h}\Gamma=-3.
\]
其中 \(0<Q<4\) 的两手征迹成对相消，\(Q=4\) 对 \((1-D_h/2)\) 的贡献为零。这样得到同一光滑非阿贝尔丛的净指数，同时证明没有额外成对零模。换成物理 \(S^+,S^-\) 标签则维数为 \((3,0)\)。

## 7. 参数量词、与第39章的联系

对固定 \(A\)，任意平坦角色可在紧参数立方体 \([0,1]^4\) 中取代表并写成添加的光滑平坦联络（整数差由周期酉规范变换处理），自旋角色并入该参数。对偶丛只多一个有限选择。§3–5 的估计对这些参数一致，若 \(A\) 固定、角色随 \(N\) 改变，可抽出角色收敛子序列，局部联络及其过渡函数在该子序列上光滑收敛。连续极限仍满足 §1 的核维数。于是 (12) 反证、三或四个格点向量的强极限都能在这个极限角色上完成。为使存在三枚严格零模的论证对参数一致，若某子序列不足三枚，就用极限连续联络的三枚核基 \(f_i\) 进行采样。式 (11) 以该子序列联络的 \(\mathcal K_\ell f_i\) 作右端，因为 \(\mathcal K_\ell f_i\to\mathcal K_{\rm lim}f_i=0\)，它们的缩放残量一致趋零，仍足以用 (12)–(13) 和 min–max 得到三个严格零模，矛盾。因此对所有平坦角色有统一 \(N_0(A)\) 和 \(c(A)\)。

同理可对一个紧的光滑联络族取统一门槛。充分条件是丛固定，或族中每个收敛子序列可通过光滑酉同构识别到同一极限丛，在固定有限图中联络光滑收敛，局部导数与截断余量一致受控，且所有极限联络的普通手征核均为 \((0,3)\)。例如相邻步对族中任一紧致的稳定子区间，在源报告给出的 HYM 联络局部光滑依赖前提下满足这些条件。源报告的半稳定命中点及中心碰撞有泡化和额外极限谱，两者超出这个紧光滑族条件。固定 \(u_*\) 的门槛无需等于整个稳定参数集合的门槛。当前证明没有提供 \(N_0(A)\) 的数值，也没有显式构造 \(u_*\) 的光滑规范势。

本结论固定在 \(m=1\)、单位 Wilson 系数、严格有序第五链和原周期度量上。书中 \(139/40\) 的自由零点包括 \(p_i=0\) 以及 \(p_i=\pm 2\pi/5\)（四个角同值）。式 (1) 在后两点右侧严格为正而左侧为零，因此该调节器不能用本文的单一普通 Dirac 紧性证明。在不同锥调幅后的格点态需另做多锥分析，且既有 Abelian 分裂证书的光滑净指标可为 \(-9\)。同一不可约 \(SU(2)\) 联络在三锥窗的零模精确计数仍待单独证明。本文的选择改变自由物种数，与书中原调节质量的格点核属于不同参数窗口。[《Omega 统一》§7.2.2](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#722-五步单纯形重叠核十九点壳升维与有限程味匹配) · [三锥和单锥质量相图](ch39-native-five-step-species-three-vs-nine.md)

此证明给出固定光滑背景下三家族核的充分细格精确读数。荷三、给定联络及其平坦扭转来自既定连续构造；此结果未推导主联络为何动力学选出它。相互作用外尔测度还需要规范不变性、反常抵消后的全局可积性、局域性与连续极限，固定联络低谱紧性只处理其中一个谱问题。也未对全部粗糙格点规范场给出统一无镜像定理，未把连续阈值的一圈交点移植成格点全塔交点。原第39章四问仍开放，按原书从同一主联络无事后拟合完整推出的计数仍是 \(0/4\)。[第39章 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一》第十五章第二问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 8. 复算

本次按任务指定的源版本标记 ab213f6a2 工作。复算程序固定实际读取的五个公开证书的 SHA-256，含两份命名源报告、原自由符号与光滑连续核参考。以下链接给同目录输入，其中自由锥证书的原公开版本亦见固定提交 ba0ac9539cdb641744054bf3a0398494f4cba1c8。[五步物种报告](ch39-native-five-step-species-three-vs-nine.md) · [物种算术脚本](ch39-native-five-step-species-three-vs-nine.py) · [固定自由符号](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-simplex-overlap.py) · [相邻对交点](ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) · [连续核参考](ch39-native-nonabelian-instanton-three-modes.md)

在 replay 目录执行下列命令。使用已安装的 NumPy。程序扫描 37,523 个自由标量符号（含自旋半周期和非整平坦角色），检查 (1)、自由隙和两个五次单位根对应的额外锥。另取平凡辅助丛上四个常数、不交换的反厄米 \(SU(2)\) 规范势及扭转单个 Bloch 模，直接求 \(8\times8\) Wilson 矩阵的符号，检查第五链逆积、二阶余项和 (13)。该辅助场用于相容性和矩阵代数复核，荷三非平凡丛的结论由 §1–7 的解析证明取得。所有矩阵至多八阶。浮点测试为代表性数值检查，全动量严格界由 §2 的不等式给出。[复算脚本](ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.py
~~~

两次实际复算均退出 \(0\)，标准错误为空，第二次复算逐字节符合以下记录。标准输出为 569 字节（含末行换行），SHA-256 为 e9c719304d4bad9407697a80984654a155ed8b92b71200834cea9b2512d30e02。程序输出为

~~~text
source SHA-256: all five match
free samples=37523, min R^2=1, min D^*D/coordinate difference=0.25334139
m=1 origin zero; two fifth-root points zero only in the compared three-cone window
N= 128  ||X+1-hK||/h^2=194.3397  ||H^2-1||/h^2=4.078406  ||D/h-K||=1.527067
N= 256  ||X+1-hK||/h^2=194.3918  ||H^2-1||/h^2=3.010672  ||D/h-K||=0.7614139
N= 512  ||X+1-hK||/h^2=194.4012  ||H^2-1||/h^2=2.745128  ||D/h-K||=0.3804321
N=1024  ||X+1-hK||/h^2=194.4018  ||H^2-1||/h^2=2.678642  ||D/h-K||=0.1901798
Clifford orientation, ordered fifth link and GW pairing identities checked
~~~

从 \(N=128\) 到 \(N=1024\)，两个二阶归一余项保持有界，缩放重叠算子的误差每次约减半。这与 (10)–(11) 的局部 Taylor 展开一致。
