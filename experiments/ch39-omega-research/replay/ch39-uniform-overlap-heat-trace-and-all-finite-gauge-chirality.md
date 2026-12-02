# 同一有限五步格上的手征零模与全塔热权匹配

在原相邻步对 Serre 族中，令 \(U_\eta=\{u\bmod1:\operatorname{dist}(u,\tfrac12\mathbb Z)\ge\eta\}\)，其中 \(0<\eta<1/4\)。取 \(m=1\) 的五步重叠核、原五座费米塔和原七行周期复标量场表。存在整数 \(L_\eta\)，使对每个 \(L\ge L_\eta\)、每个 \(u\in U_\eta\)、每个 \(10^9|d|\in[93.34,93.49]\) 及每个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，同一格上的五个费米表示各有恰三个物理 \(S^+\) 零模和零个 \(S^-\) 零模，且按第 4 节的有限物质热权处方，在同一预定能标 \(\mu_{\rm box}=10^3e^{26.90320645}\,\mathrm{GeV}\) 处三支逆耦合为正，绝对极差 \(\Delta<0.000465\)。场表、能标和低能输入均先于离散化固定。有限格门槛由紧性给出。第 6 节的数值复算验证原连续窗及有限格误差容限，门槛 \(L_\eta\) 尚无数值。 [单锥源证明][overlap] · [原连续全顶带闭段][box] · [复算][replay]

## 1. 同一背景和统一谱计数

取单位坐标周期的 \(X=\mathbb R^4/\mathbb Z^4\) 与度量 \(G=I_4-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)，坐标步 \(b_i=e_i\) 及 \(b_5=-\sum_{i=1}^4e_i\)。设 \(h=1/L\)，格范数为 \(h^4\sum_x|\psi(x)|^2\)。保留实际丛纤维、各坐标边的平行输运和有序第五链 \(T_5=(T_1T_2T_3T_4)^{-1}\)。按原文定义 \(H_h\) 为 \(m=1\) 的 Wilson 厄米核，\(D_h=1+\Gamma\operatorname{sign}(H_h)\)。记连续反自伴 Dirac 为 \(\mathcal K\)，并设
\[
 T_h=\Gamma D_h/h,\qquad T=\Gamma\mathcal K,\qquad
 T_h^2=D_h^\dagger D_h/h^2,\quad T^2=\mathcal K^\dagger\mathcal K .
\]
两者均自伴，平方均与普通 \(\Gamma\) 对易。物理取向下 \(S^-=\{\Gamma=+1\}\)，\(S^+=\{\Gamma=-1\}\)。 [单锥源证明 §§1–2、6][overlap]

使用有限个提升到 \(\mathbb R^4\) 的坐标图，取固定实截断 \(\chi_j\) 紧支撑于图内，\(\sum_j\chi_j^2=1\)。在图内酉标架中把 \(\chi_j\psi\) 读作辅助平凡周期格向量 \(J_{j,h}\psi\)，延零至图外。保范和手征交换精确成立
\[
 \sum_j\|J_{j,h}\psi\|_h^2=\|\psi\|_h^2,\qquad
 J_{j,h}\Gamma=\Gamma J_{j,h}.
\]
原式 (1) 的全环面符号界为 \(D_0^\dagger D_0\ge\frac1{60}\sum_{i=1}^4|e^{ip_i}-1|^2\) 乘纤维恒等，原式 (7) 给 \(\|D_0J_{j,h}-J_{j,h}D_h\|\le C'_j h\)。后者由有限程 Wilson 核逐位移比较得 \(\|H_0J_{j,h}-J_{j,h}H_h\|=O(h)\)，平方分割把自由 Wilson 隙转成 \(H_h\) 的统一隙，再由原式 (5)–(6) 的收敛 sign 级数得到。把 (1)、(7) 合起来就是原式 (8)
\[
 \sum_j\|\nabla_hJ_{j,h}\psi\|_h^2
 \le 60\sum_j\bigl(\|D_h\psi\|_h/h+C'_j\|\psi\|_h\bigr)^2
 \le C(1+\Lambda)^2\|\psi\|_h^2
\]
对每个 \(\psi\in\operatorname{Ran}\mathbf1_{[-\Lambda,\Lambda]}(T_h)\) 成立。可取 \(C=60\sum_j(1+C'_j)^2\)，其中 \(\nabla_h\) 为四个坐标前向差分的直和。 [单锥源证明式 (1)、(3)–(8)][overlap]

在辅助格选 Fourier 主值 \(k_i\in[-L/2,L/2)\cap\mathbb Z\)。第 \(i\) 个差分的乘子模为 \(2L|\sin(\pi k_i/L)|\ge4|k_i|\)，来自 \([0,\pi/2]\) 上正弦的凹性。令 \(R=\lfloor\sqrt C(1+\Lambda)/4\rfloor\)。如果每个 \(J_{j,h}\psi\) 的 \(|k|_\infty\le R\) 投影都为零，则由 Parseval 和平方分割，左端至少是 \(16(R+1)^2\|\psi\|_h^2\)，与上界矛盾，除非 \(\psi=0\)。当投影覆盖全格时，平方分割同样直接给出单射。每图每模有 \(4\) 个旋量分量乘 \(2\) 个味分量。设图数为 \(J\)，按复数重数计的有界谱满足
\[
 N_h(\Lambda)\le8J\min(L,2R+1)^4\le C_1(1+\Lambda)^4 .
\]
此计数适用于全有界谱子空间，因而可控制所有高谱热尾。 [自由强制估计与共同图][overlap]

紧的光滑背景族满足同一估计。相邻步对扩张在每个稳定参数邻域内是光滑丛族，可沿参数用酉同构识别底层丛。固定行列式的 HYM 方程对无迹厄米度量变分的椭圆线性化可逆，核会给平行无迹端同态，稳定性排除它。局部隐函数定理加椭圆正则性给出识别后 \(C^k\) 连续性（任意固定 \(k\)）。对 \(U_\eta\) 取有限参数邻域，再配同一组底空间坐标图与截断，可统一局部联络系数、所需的导数上界及图边界余量。任意平坦角色从 \([0,1]^4\) 取提升并加入 \(2\pi i\,\theta\cdot dx\)，整数差给酉等价。自旋符号并入角色，味对偶只多一个有限选择。因此所有计数常数与充分细格的 Wilson 隙可对上述紧族及全平坦角色共用。此论证使用光滑稳定端的 HYM 局部依赖，整周碰撞及严格半稳定半周有曲率集中，光滑紧性在两处失效。 [稳定域][stable] · [Serre 族和 HYM 依赖 §§1–2][adjacent] · [紧族量词 §7][overlap]

## 2. 孤立谱簇与手征投影

允许 \(h_\ell\to0\) 时背景也变动，并抽子序列在光滑酉识别后趋于 \((A,\theta)\)。将每个图上的格函数分片常数延拓，记 \(I_h\psi=(P_hJ_{j,h}\psi)_j\)；连续嵌入为 \(I f=(J_j f)_j\)。两者进同一辅助 \(L^2\) 直和，均保内积、交换 \(\Gamma\)。原式 (8) 和分片多线性插值使任何单位有界能量序列的 \(I_h\psi_h\) 沿子序列强收敛至 \(I\psi\)。具体地，插值与分片常数的 \(L^2\) 差由 \(O(h)\|\nabla_hJ_{j,h}\psi_h\|\) 控制，插值的 \(H^1\) 范数有界。Rellich 定理给出每图的强极限，图间过渡关系经强收敛保留，平方分割将极限拼成范数为一的全局截面。有限组正交归一向量可共用子序列。 [原紧性及拼接 §§3–4][overlap]

写 \(S_h f\) 为光滑截面采样。由原式 (11)，对固定光滑 \(f\) 有 \(I_hS_h f\to I f\) 和 \(I_h T_hS_h f\to I T f\)。后一式使用 \(m=1\) 的相容系数一，以及沿背景序列 \(\mathcal K_\ell f\to\mathcal K f\)。若 \(T_h\psi_h=\lambda_h\psi_h\)、\(\lambda_h\to\lambda\) 有界，则对每个 \(f\) 用自伴性取极限给
\[
 \langle Tf,\psi\rangle=\lambda\langle f,\psi\rangle.
\]
椭圆正则性给光滑单位本征截面。这排除了有界谱的污染。 [原采样相容性式 (11)][overlap]

取任意端点避开连续谱的有界窗。对其中的每个连续本征值 \(\lambda\)，取小开区间，内只含该连续本征值。采样它的 \(r\) 维正交本征基，Gram 矩阵趋于 \(I_r\)。采样子空间上的 \((T_h-\lambda)\) 残量在单位球上一致趋零。由谱定理，投影到该小区间的正交补的范数至多为残量除以 \(\lambda\) 到区间外的距离，故区间内至少有 \(r\) 个格本征值。若某子序列有 \(r+1\) 个，取 \(r+1\) 个正交格本征向量，同时抽子序列。测试等式迫使极限全在同一个连续本征空间，强收敛保持 \(r+1\) 重正交，矛盾。区间外的有界部分若有多余本征值，同样违反无污染。于是每个孤立簇保重，簇内本征值趋于其中心。

取 \(E_h=\mathbf1_{[-\Lambda,\Lambda]}(T_h)\)，其中 \(\pm\Lambda\) 避开连续谱。由上述论证，沿任意子序列均可再取子序列，使嵌入后的正交基强收敛到对应连续谱窗的正交基。因此 \(I_h E_h I_h^\dagger \to I E I^\dagger\) 在辅助直和中甚至按算子范数成立，因有限秩投影是这些单位向量的秩一投影之和。含热权的有限窗算子同理，每项的系数为 \(e^{-a\lambda_{h,j}^2/(4\pi^2)}\)，在任一紧的正 \(a\) 窗上一致趋于对应连续系数。虽然 \(T_h\) 的单一有号谱态未必有确定的普通手征，对称谱窗与 \(T_h^2\) 及 \(\Gamma\) 通勤。取 \(P_+=(1+\Gamma)/2\)，有限窗的手征迹可逐项用 \(\|P_+I_h\psi_{h,j}\|^2\) 取极限。配对简并和同一绝对值的正负簇都由这个矩阵元处理。

连续 \(\Gamma=+1\) 核为空，\(\Gamma=-1\) 核恰为三。第一点来自自对偶曲率在 \(S^-\) 上的 Clifford 项为零、不可约 \(SU(2)\) 和乐排除扭转后的平行截面。第二点由物理取向下荷三的 Dirac 指标给出。选光滑极限背景的一个对称小窗，连续秩为三，且 \(P_+E=0\)。格窗对充分细的格也有秩三，且 \(P_+E_h=0\)，因为嵌入投影的范数趋零而任一非零正交投影的范数是一。设 \(Q_h=D_h^\dagger D_h\) 与 \(C_h=(D_h-D_h^\dagger)/2\)。按原式 (13) 有 \(C_h^\dagger C_h=Q_h-Q_h^2/4\)，\(C_h\Gamma=-\Gamma C_h\)，且 \([Q_h,C_h]=0\)。在 \(0<Q_h<4\) 的任一特征空间，两手征必等维。因此小窗中三个格态只能是 \(\Gamma=-1\) 的严格零模，窗外也无零模。紧参数反证给统一格门槛。极端层 \(Q_h=4\) 上正、负 \(\Gamma\) 的重数差恰为三，因为全格两手征等维、零层的差是负三、中间层相消。极端层每态的热权为 \(e^{-aL^2/\pi^2}\)。 [手征与指标][adjacent] · [格配对式 (13)][overlap]

## 3. 全热迹和物理归一

对任一 \(a_0>0\)，令 \(b_0=a_0/(4\pi^2)\)。第 1 节给出格上 \(|T_h|>\Lambda\) 的热尾上界
\[
 \sum_{n\ge\lfloor\Lambda\rfloor} C_1(n+2)^4 e^{-b_0n^2}.
\]
该级数尾随 \(\Lambda\to\infty\) 一致趋零。连续侧用负物理手征的 Kato 热核支配 \(K(a)\le4\sum_{n\in\mathbb Z^4}e^{-aQ[n]}\)，其中 \(K\) 是 \(S^-\) 迹，\(Q[n]=n^{\mathsf T}G^{-1}n\)。用 \(a_0/2\) 的统一迹界乘 \(e^{-a_0\Lambda^2/(8\pi^2)}\) 即可界连续 \(S^-\) 热尾。先固定避谱窗、再放大窗，得到
\[
 K_L(a;A,\theta)=\operatorname{Tr}_{\Gamma=+}
        e^{-aD_h^\dagger D_h/(2\pi h)^2}
 \ \longrightarrow\
 K(a;A,\theta)=\operatorname{Tr}_{S^-}e^{-a\mathcal K^\dagger\mathcal K/(4\pi^2)} .
\]
在共同 \(a\in[a_0,b]\) 与全部紧背景、平坦角色上一致。若一致收敛失败，选反例参数列，平坦角色和光滑背景抽子序列趋于极限。上述有限窗论证给格迹趋于极限背景的连续迹。变动连续背景的迹也趋于同一极限。可在连续侧复用孤立簇论证，用椭圆一阶估计和连续 Rellich 代替格紧性，再用同一 Kato 尾界。于是反例差值趋零。 [原热迹支配及单位 §3][adjacent]

原五塔的总角色逐塔是 \(\sigma+qde\)，\(\sigma=(0,0,1/2,1/2)\)、\(e=(0,0,1,-1)\)、\(q=(1,-4,2,-3,6)\)。光滑荷三自对偶背景上 \(\mathcal K^\dagger\mathcal K|_{S^-}=\nabla_\theta^*\nabla_\theta\)，所以这里的极限是 32a07d22 采用的五座正质量塔。每个 \(S^-\) 正谱态配对成一层四维 Dirac，内迹的秩四已经含两个普通负手征旋量分量和秩二味纤维。颜色、弱同位旋的旁观者维数在群指标中。五个表示各自的三个 \(\Gamma=-1\) 零模构成 SM 三个 Weyl 家族，原 \(b^{\mathrm{SM}}\) 和两圈矩阵已计入它们。采用 \(q=6Y\)、\(T_1=q^2\dim r_2\dim r_3/60\) 时，五座逐层 Dirac 的 \(b\) 列和是 \((8/3,8/3,8/3)\)。单位坐标环面的自由 \(\mathcal K^\dagger\mathcal K\) 是 \(4\pi^2 Q[n+\theta]\)；\(D_0^\dagger D_0=p^{\mathsf T}G^{-1}p+O(|p|^4)\)、\(p=2\pi h(n+\theta)\)。所以分母为 \((2\pi h)^2\)，物理平方质量由对应无量纲能量乘 \(M_{\rm KK}^2\)。 [原 Dirac 层与群迹][gap] · [原场表及两圈运行][actual] · [归一原式][adjacent]

周期标量取同一个 \(L\)，用五步协变标量差分。令 \(\delta=qde\)、\(x_i=n_i+\delta_i\)（\(1\le i\le4\)）、\(x_5=-\sum_{i=1}^4x_i\)。在四维残类中各取 \(x_i\in[-L/2,L/2)\) 的代表，能量为
\[
 \epsilon_L(x)=(L/\pi)^2\sum_{a=1}^5\sin^2(\pi x_a/L)
       \longrightarrow \sum_{a=1}^5 x_a^2=Q[n+\delta].
\]
第五项提供 \((\sum_i x_i)^2\)。对固定 \(n\) 的收敛在紧角色提升上统一。前四项给 \(\epsilon_L(x)\ge4|n+\delta|^2/\pi^2\)。于是对于 \(a\ge a_0>0\)，非零壳由可求和的统一高斯支配，例如 \(|n+\delta|^2\ge|n|^2/2-\sup|\delta|^2\)，随 \(L\) 缺席的残类项取零。纳入固定体质量的因子 \(e^{-a(m_r/M_{\rm KK})^2}\) 后，各行全迹同样一致收敛。每个标量表示的份数与旁观者重数都在群系数中，每份内热迹逐动量计一次。 [连续标量质量及场表][actual]

## 4. 有限物质热权与两圈联合界

取 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、\(\mu_0=1\,\mathrm{TeV}\)、\(a(t)=(M_{\rm KK}/\mu_0)^2e^{-2t}\)。设 \(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\) 为原半周一圈证书的能标。本节用共同闭窗 \([(M_{\rm KK}/\mu_*)^2,(M_{\rm KK}/\mu_0)^2]\)，它覆盖实际使用的 \(0\le t\le t_{\rm box}=26.90320645\)，因为 \(\mu_{\rm box}<\mu_*\)。由全窗一致收敛，五个费米权和七个标量权 \(k_{r,L}(t)\) 都一致趋于连续相应的 \(k_r(t)\)。固有时曝光也一致收敛
\[
 \left|\frac12\int_a^b (K_L-K)(s)\,\frac{ds}{s}\right|
 \le \tfrac12\log(b/a)\sup_{[a,b]}|K_L-K|.
\]
同一积分随 \(t\) 的导数是 \(K_L(a(t))\)，所以原处方的微分方程用瞬时热迹，保留同一低能边界。 [原半周能标及固有时窗][adjacent] · [两圈连续窗][box]

有限处方采用原热插值方程，只把十二行物质热权取成上述有限全迹。同一个 \(k_{r,L}\) 乘表示 \(r\) 的一圈 \(b_{r,i}\) 和两圈 \(B_{r,ij}\)。取 \(A_i=4\pi/g_i^2\)、\(z=\log y_t^2\)，方程为
\[
 \begin{aligned}
 A_i'&=-\frac{b_i^{\rm SM}+\sum_r k_{r,L}b_{r,i}}{2\pi}
       -\frac{\sum_j(B_{ij}^{\rm SM}+\sum_r k_{r,L}B_{r,ij})/A_j}{8\pi^2}
       +\frac{c_i e^z}{32\pi^3},\\
 z'&=\frac{(9/2)e^z-\sum_j d_j\,4\pi/A_j}{8\pi^2}.
 \end{aligned}
\]
取原 \(g(\mu_0)=(0.467453,0.63811,1.0583)\) 和零标量 VEV。原公开连续区间证书覆盖两反射带的 20 个正绝对角闭格及整个顶初值带，时间管满足 \(A_i>10,z<0\)，末态 \(A_i>27.65\)。三段 \([93.34,93.38]\)、\([93.38,93.45]\)、\([93.45,93.49]\) 的严格极差上界依次为 \(0.000462851490,0.000193,0.000464422686\)。这给统一严格余量 \(0.000465-0.000464422686=5.77314\times10^{-7}\)。 [原流与尾界][actual] · [连续闭段复算][box]

连续依赖可直接量化。以原复算中只留标量零动量层的向量场 \(F_0\) 比较，在凸域 \(A_i>9,z<1\) 上 \(F_0\) 的行和 Lipschitz 常数小于 \(1/2\)，每行十二个热权的系数绝对值和小于 \(1000\)。两类连续省略热尾分别小于 \(4\times10^{-737},3.3\times10^{-89}\)，故完整连续向量场与 \(F_0\) 相差小于 \(10^{-80}\)。给定 \(\sup_{r,t}|k_{r,L}-k_r|\le10^{-17}\)，两条轨线同初值时，Gronwall 界为
\[
 \|X_L(t)-X(t)\|_\infty
 \le 2(1000\cdot10^{-17}+2\cdot10^{-80})(e^{t/2}-1)<2\times10^{-8}
 \quad(0\le t\le t_{\rm box}).
\]
先在该凸域内使用界，连续轨线的时间管拥有到域边界至少一的余量，故有限轨线在整个时间窗留在域内。极差作为三支逆耦合的函数在无穷范数下是 \(2\)-Lipschitz，增加量小于 \(4\times10^{-8}\)，严格小于连续余量。第 3 节的统一收敛使所需热误差对所有充分细格成立，与第 2 节的零模门槛合并即为 \(L_\eta\)。这里的 \(\mu_*\) 只拓宽固有时窗，联合容差的检查固定在 \(\mu_{\rm box}\)。 [原时间管与 ODE][actual] · [区间复算][replay]

## 5. 实际零点与剩余物理条件

差钟两带记为 \(I=[93.34,93.49]10^{-9}\cup[-93.49,-93.34]10^{-9}\)。用原相位 \(\vartheta_s=\arccos(1-s/1734)\)，沿用 \(u=\{(\vartheta_{724}-\vartheta_{244})\gamma/(2\pi)\}\) 及 \(d=k-(\vartheta_{804}-\vartheta_{724})\gamma/(2\pi)\)，其中 \(k\) 为最近整周。冻结 RH 声明 \(\texttt{riemannHypothesis}\) 使全部非平凡零点满足 \(\rho=1/2+i\gamma\)。双钟无非平凡零频率。经典兰道公式对每个固定非零频率给高度指数和 \(O(T)\)，含可能的素数幂主项。除以 \(N(T)\sim T\log T/(2\pi)\)，再用 Weyl 判据，得到按解析重数的相位 Haar 分布。前缀若截在同高度重数块内，计数偏差 \(O(\log T)\) 不影响极限。 [OMEGA MATH][omega] · [冻结 RH][rh] · [双钟字符][clock] · [兰道公式][landau]

\(U_\eta\times I\) 的边界为 Haar 零测，故该认证编号集合的精确自然密度为 \((1-4\eta)\,3\times10^{-10}\)。固定 \(\eta=1/50\)，同一个存在性门槛适用于密度 \(2.76\times10^{-10}\) 的集合。两枚实际编号 \(1665780304\)、\(2852211511\) 的严格首钟稳定距离下界分别为 \(0.0278\)、\(0.1608\)，差钟分别约为 \(-9.33795355398\times10^{-8}\)、\(9.34152325955\times10^{-8}\) 周，均在认证集合内。这两枚的编号来自全临界带计数差一与临界线 Hardy \(Z\) 变号，复算再次隔离实际零点。原十三项味证书仍适用于这些连续模型输入的角域 \(|d|\le10^{-7}\)。有限格味读数需要独立证明。 [实际编号证书][actual] · [六边味读数][flavor]

联合谱结论固定在给定光滑背景与有限热权 RG 处方上。同一个微观四维格点作用还需给出规范顶点、真实的两圈阈值与减除、相互作用 Weyl 测度，以及所选的 HYM 背景、标量 VEV、Wilson 角和径向真空。原连续相对一圈势在相同联络的零角更低，且原固定切片的全圆非零绕行一圈物质势没有有限半径局部极小。两个独立的精确等耦合条件和电弱尺度的动态生成仍待建立。本文的格门槛逐 \(U_\eta\) 存在，向半稳定端点扩展需要新的统一估计。 [原势差][actual] · [全圆径向证书][radial] · [第 39 章统一问题][book]

## 6. 复算

在固定公开输入 [7f4c9b98 的复算目录][inputs] 放入本节[复算脚本][replay]，用 Python 3.12 和 python-flint 0.9.0 运行。

~~~sh
python3 -B -O ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.py
~~~

复算核对辅助格 Fourier 模数、自由扭转的两种平方能量单位、三代一圈和两圈群系数、两个实际零点计数与差钟、认证密度、20 个闭格的连续流，以及给定热权误差后的联合容差。格上荷三谱及 \(L_\eta\) 的存在由第 1–4 节的书面推导给出。

[replay]: ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.py
[inputs]: https://github.com/the-omega-institute/trureturing-experiments/tree/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay
[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.md
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[box]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[clock]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[landau]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
