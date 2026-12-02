# 荷三味丛的平坦自扭曲与局域汤川系数的协变变动下界

在四环面上，任一光滑秩二 \(SU(2)\) 联络的第二陈数若为奇数，任何非零平行映射 \(\mathcal E\to\mathcal E\otimes F_\beta\) 都要求 \(\beta=0\)，此时映射是恒等的常数倍。在第 39 章指定的一圈完整塔模型中，这使任意矩阵值的三支非零平行汤川顶角继承原来的轻 Higgs 障碍。几何质量 \(h\le130\,\mathrm{GeV}\) 时，三支逆耦合极差严格大于 \(1.5775\)，正交点要求 \(h>2310\,\mathrm{GeV}\)。

容许非平行顶角时，任一轻 Higgs 正交点要求三支和乐失配的 \(2:1:1\) 加权平均超过 \(2180.5271005\,\mathrm{GeV}\)。对味普适标量系数，同一界直接约束其归一化协变导数。对固定 KK 标尺的周期 Higgs 半转反模型，可另外对任意矩阵系数给出显式界，每一非零二阶扭转的粗拉普拉斯第一归一化平方本征值严格大于 \(49/100\)。[原平坦和乐障碍与半转反模型][general] · [碰撞谱收敛][collision]

## 1. 双线性顶角与奇陈数

采用周期坐标 \(X=\mathbb R^4/\mathbb Z^4\)，令 \(F_\theta\) 沿 \(n\in\mathbb Z^4\) 的和乐为 \(e^{2\pi i\theta\cdot n}\)。场 \(Q,L\) 带味基本表示 \(\mathcal E\)，左手共轭场 \(U=u^c,D=d^c,E=e^c\) 带复线性对偶 \(\mathcal E^\vee\)。各场的 \(\theta_r\) 含有效自旋符号，旋量收缩仍定义于共同参考 Spin(4) 丛。上型用 \(H\)，下型及带电轻子用它的 Hermitian 对偶，和乐为 \(-\theta_H\)。三支超荷和为 \(1-4+3=1+2-3=-3+6-3=0\)，其平坦乘积角色依次为
\[
 \beta_u=\theta_Q+\theta_U+\theta_H,\qquad
 \beta_d=\theta_Q+\theta_D-\theta_H,\qquad
 \beta_e=\theta_L+\theta_E-\theta_H .
\]
若 \(\lambda\) 是对偶味矢量、\(v\) 是基本味矢量，任意复双线性味顶角可写作 \(\lambda(Tv)\)，其中
\[
 T\in\Gamma(\operatorname{End}\mathcal E\otimes F_{-\beta}),
 \qquad T:\mathcal E\longrightarrow\mathcal E\otimes F_{-\beta}.
\]
平行 Hermitian 伴随再张量 \(F_\beta\)，即可改写为目标带 \(F_\beta\) 的平行映射。平行交错式 \(\epsilon(v,w)=\det(v,w)\) 给 \(\mathcal E\) 与 \(\mathcal E^\vee\) 的复线性识别。另一个平行识别 \(J(v_1,v_2)=(-\overline v_2,\overline v_1)\) 是反酉，满足 \(J^2=-1\)。它把味空间的复共轭与基本表示识别，连同平坦线共轭给 \(\theta\) 与 \(-\theta\) 的谱等价。两种识别保留各自的线性类型。[原 Weyl 场表与相位约定 §§1–2][general]

**任意奇陈数的情形。** 取定向使荷三丛的第二陈数为 \(+3\)。相邻步对族用复取向作此评价，物理自对偶的取向与之相反。一般论证只用陈数的奇偶性。在格对偶基上，任一 \(x=\sum_{i<j}x_{ij}\,dx_i\wedge dx_j\in H^2(X;\mathbb Z)\) 满足
\[
 \langle x^2,[X]\rangle=2(x_{12}x_{34}-x_{13}x_{24}+x_{14}x_{23}).
\]
若联络可约，平行复线 \(L\) 及其 Hermitian 正交补给 \(\mathcal E=L\oplus L^{-1}\)，于是 \(c_2(\mathcal E)=-c_1(L)^2\) 的评价为偶数。因此任一上述奇陈数光滑联络均不可约。若平行 \(T\ne0\)，其秩处处相同，核平行，故 \(T\) 逐纤维可逆。\(T^\dagger T\) 平行且正定，两个不同本征值会给平行分裂，故 \(T\) 为常数倍的酉同构。其行列式是 \(F_{-2\beta}\) 的处处非零平行截面，所以 \(2\beta=0\)。这一步需要平坦线的平行平凡性。[已有二重覆盖论证 §4][general]

若 \(\beta\ne0\)，写 \(\beta=b/2\)，其中 \(b\in\{0,1\}^4\setminus\{0\}\)。二重覆盖的周期格为 \(\Lambda_b=\ker(b\cdot:\mathbb Z^4\to\mathbb Z/2)\)。取 \(b_k=1\)，用 \(2e_k\) 与 \(e_i-b_i e_k\)（\(i\ne k\)）作格基，保留原列顺序时行列式为 \(2\)。覆盖 \(p:Y=\mathbb R^4/\Lambda_b\to X\) 连通，甲板变换为平移 \(e_k\)，它与恒等映射同伦。覆盖上选 \(p^*F_{-\beta}\) 的平行单位框，非平凡甲板变换使该框变号，拉回的 \(T\) 写成普通平行端同态 \(B\)。底空间的 \(\operatorname{tr}T\) 是非平凡符号线的平行截面，故为零。于是 \(\operatorname{tr}B=0\)，\(B^2=-(\det B)I\) 为非零常数，两个不同的本征值互为负数。甲板变换交换两条本征线 \(L_+,L_-\)，从而 \(c_1(L_+)=c_1(L_-)\)。平凡行列式又给两类之和为零，而 \(H^2(Y;\mathbb Z)\cong\bigwedge^2\Lambda_b^\vee\) 无挠，故两类都为零。由分裂公式 \(c_2(p^*\mathcal E)=0\)。但陈类自然性与覆盖次数给 \(\langle c_2(p^*\mathcal E),[Y]\rangle=2\langle c_2(\mathcal E),[X]\rangle=6\)（荷三时）。矛盾排除非平凡符号。剩下 \(\beta=0\)，不可约联络的平行端同态由 Schur 引理为常数乘恒等。上型、下型和带电轻子的三个常数可以独立选择。[原兼容性论证 §4][general] · [格基与外积复算][replay]

## 2. 一圈投影与标量协变导数

以下采用源文的五步度量 \(G_0=I-\boldsymbol1\boldsymbol1^{\mathsf T}/5\)，倒格范数 \(\|p\|_*^2=|p|^2+(\sum_i p_i)^2\)，对偶环面距离 \(d_*(\theta,\eta)=\min_n\|\theta-\eta+n\|_*\)。记 \(M=M_{\rm KK}\)，\(h=M d_*(\theta_H,0)\)。沿用同一光滑自对偶荷三背景、五个全 Dirac 塔、一个味单态复 Higgs 双重态全塔替换、未破缺背景的一圈规范阈值、\(\mu_0=1\,\mathrm{TeV}\) 和 \(\mu\in[10^{13},10^{17}]\,\mathrm{GeV}\)。1 TeV 耦合独立取盒 \((0.467453,0.63811,1.0583)\pm(0.000027,0.00003,0.0030)\)。\(Q\) 的两弱分量仍在同一多重态，共同承担两支夸克的配对。源文令 \(A_i=4\pi/g_i^2\)，\(g_1=\sqrt{5/3}\,g_Y\)。单层的有限固有时权为 \(W_\mu(m)=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-s m^2}\,ds/s\)。用 \(W_r,W_H\) 记各塔总权，令 \(\Delta=W_H-\log(\mu/\mu_0)\)。[全塔、能窗和输入 §§2–3][general] · [全热迹证书][heat]

取 \(P=(2/3,-6/5,8/15)\)、\(V=P\cdot A\)。标准模型斜率向量 \(b^{\rm SM}=(41/10,-19/6,-7)\) 给 \(P\cdot b^{\rm SM}=14/5\)。按 \(Q,U,D,L,E\) 顺序，\(15P\cdot b^r=(-24,16,8,-8,8)\)，而 \(P\cdot b^H=-2/15\)。因此
\[
 2\pi(V-V_{\rm SM})=
 \tfrac2{15}\Delta+\tfrac{16}{15}(W_Q-W_U)
             +\tfrac8{15}(W_Q-W_D)+\tfrac8{15}(W_L-W_E).
\]
\(A_1>0\) 时源热迹界给 \(M>0.3968\mu\)，八角点及斜率给 \(V_{\rm SM}<-2.92990\)。在 \(h\le2310\,\mathrm{GeV}\) 下，\(\Delta<43.54\)。源证明用有序质量的 min–max、平坦扭转的谱反号、Kato 热迹尾控制，得到整塔估计 \(|W(\theta)-W(\eta)|\le L_W M d_*(\theta,\eta)\)，其中 \(L_W=0.002557/\mathrm{GeV}\)。[全塔 Lipschitz 常数与输入极值 §3][general]

设 \(\delta_f=M d_*(\beta_f,0)\) 及 \(\bar\delta=(2\delta_u+\delta_d+\delta_e)/4\)。反号等谱后，三组费米子塔的角色距离乘 \(M\) 各至多 \(h+\delta_f\)，由平坦角色加法及三角不等式即得。于是
\[
 V<-2.92990+\frac{(2/15)43.54+(32/15)L_W(h+\bar\delta)}{2\pi}.
 \tag{1}
\]
三支非零平行顶角使 \(\bar\delta=0\)。代 \(h\le130\,\mathrm{GeV}\) 得 \(V<-(6/5)1.5775\)，而 \(P\) 的正权之和为 \(6/5\)，故极差 \(>1.5775\)。代 \(h\le2310\,\mathrm{GeV}\) 得 \(V<-0.00045\)，排除 \(V=0\)。这些推论覆盖互相独立的各场平坦总字符和全部 Higgs 二阶符号。[源投影 §3][general] · [有理阈值复算][replay]

任一 \(h\le130\,\mathrm{GeV}\) 的正交点有 \(V=0\)。由 (1) 得
\[
 \max_f\delta_f\ \ge\ \bar\delta\
 >\frac{2\pi(2.92990)-(2/15)43.54}{(32/15)L_W}-h
 >2180.5271005\,\mathrm{GeV}.
 \tag{2}
\]
用未取整的括号计算，\(h=130\,\mathrm{GeV}\) 时该下界常数介于 \(2180.5271005\) 与 \(2180.5271006\,\mathrm{GeV}\)。三个权值为 \(1/2,1/4,1/4\)，直接来自同一个零和投影。这个失配界只用二次塔谱。它适用于三支外加顶角在未破缺背景中保持源一圈二次算子的处方。[群迹和有理复算][replay]

对任意非零截面 \(S_f\) 定义其物理单位的均方根协变变动
\[
 \rho(S_f)=\frac{M}{2\pi}\frac{\|\nabla S_f\|_2}{\|S_f\|_2}.
\]
这里导数用 \(G_0\)，\(L^2\) 取平坦体积的概率归一化。若 \(S_f\) 是味恒等乘 \(F_{-\beta_f}\) 的任意标量系数，标量 Fourier 谱给物理归一化的 \(D^*D=(M/2\pi)^2\nabla^*\nabla\ge \delta_f^2\)，故 \(\rho(S_f)\ge\delta_f\)。于是 (2) 的严格下界也适用于 \((2\rho(S_u)+\rho(S_d)+\rho(S_e))/4\) 和最大一支。各支系数可以任取复数振幅和空间剖面，归一化消掉整体乘数。对于一般矩阵 \(T\)，平行正交分解为 \((\operatorname{tr}T)I/2\) 和无迹部分，标量 Fourier 界直接控制迹分量，另外两节控制整个矩阵。[平坦谱归一化 §1][general] · [格谱和单位 §3][collision]

## 3. 相邻步对族的矩阵一致正隙

令 \(u\in[0,1/2]\) 参数化固定相邻步对 Serre 族的紧化。稳定相位上有光滑 \(SU(2)\) 荷三酉联络。有限个例外相位有理想极限，双对偶为 \(P_j\oplus P_j^{-1}\)，\(P_j\) 的和乐向量为 \(p_j=(j/5)\boldsymbol1\)，包括 \(j=0\) 的平凡双线。泡点有限，极限的光滑部分是平坦联络。对固定非平凡二阶 \(\beta\)，考察
\[
 H_{u,\beta}=\frac1{4\pi^2}\nabla^*\nabla
   \quad\text{于}\quad \operatorname{End}\mathcal E_u\otimes F_{-\beta}.
\]
稳定相位上的第一本征值严格正，由第 1 节排除平行核。[相邻步对族的例外参数和极限 §§1–3][adjacent]

在点外 Uhlenbeck 酉规范中，诱导的端同态联络同样在紧子集光滑收敛。固定极限的前 \(k\) 个本征截面可在泡点附近用半径 \(r,2r\) 的截断运回原丛。四维中截断的导数 \(L^2\) 范数为 \(O(r)\)，min–max 给本征值的上极限。对反向不等式，Kato 与固定四环面的 Sobolev 不等式给单位有界能量截面的 \(L^4\) 范数一致有界，泡球中的 \(L^2\) 质量为 \(O(r^2)\)。点外 Rellich 紧性因而保全前 \(k\) 个截面的正交归一性，弱下半连续性控制极限能量。极限截面可穿过泡点成为全局 \(H^1\) 截面，因为截断导数的 \(L^4\) 范数一致有界，而极限截面的 \(L^4\) 范数在收缩环带上趋零。于是每个有限序号本征值收敛。Kato 热迹支配仍为 \(4\Theta(\tau)\)，其中 \(\Theta(\tau)=\sum_n e^{-\tau\|n\|_*^2}\)，系数 \(4\) 是端同态丛的复秩。高能尾由 \(4e^{-\tau B/2}\Theta(\tau/2)\) 控制，所以正时间紧窗内热迹也收敛。[源截断、紧性和热迹证明 §§2、6][collision]

极限端同态丛的四条平坦角色为 \(0,0,2p_j,-2p_j\)。再加 \(-\beta\) 后均非零，因为 \(p_j\) 的阶整除 \(5\)，而 \(\beta\) 的阶为 \(2\)。下表是极限 \(H_{u,\beta}\) 的第一本征值，对每种非零符号按半整数坐标数 \(k\) 分类。

| \(k\) | \(j=0\) | \(j=\pm1\) | \(j=\pm2\) |
| ---: | ---: | ---: | ---: |
| 1 或 2 | \(1/2\) | \(1/2\) | \(3/10\) |
| 3 或 4 | \(1\) | \(1/5\) | \(4/5\) |

复算将角色乘 \(10\) 成为整数，把各坐标中心化到 \([-5,5)\)。零动量给平方试探值至多 \(500\)，而任一坐标动量移位整数的绝对值若至少为 \(3\)，该坐标平方已至少为 \(625\)。故 \([-2,2]^4\) 的枚举给精确极限。稳定开集内本征值连续，有限例外点由上述收敛连续延拓，极限至少为 \(1/5\)。因此在紧化上对 \(u\) 及全部十五种非平凡二阶符号取最小值得 \(c>0\)，光滑相位的任一非零矩阵系数满足 \(\rho(T)\ge M\sqrt c\)。表中的 \(1/5\) 只评价平坦极限，全族的 \(c\) 仍待数值定界。[相邻步对族的平坦极限][adjacent] · [全符号极限谱复算][replay]

## 4. 固定周期 Higgs 半转交点的显式矩阵下界

取 \(d=1/2\)、自旋 \(0011\)、\(M=2\times10^{16}\,\mathrm{GeV}\)，令 \(t=(0,0,1/2,-1/2)\bmod\mathbb Z^4\)。源反模型的 \(\theta_Q=\theta_L=0\)，\(\theta_U=\theta_D=\theta_E=t\)，\(\theta_H=0\)，故 \(\beta_u=\beta_d=\beta_e=t\)。用 \(W_o,W_e\) 分别记角色 \(0,t\) 的费米子曝光量。对整个 1 TeV 输入盒，周期 Higgs 的几何零模模型与加固定 \(+(125\,\mathrm{GeV})^2\) 二次项的变体，都在同一个平坦标量投影方程的唯一能量根满足
\[
 800<a=(M/\mu)^2<990,\qquad W_o-W_e>14.08
\]
（后一式是交点条件）。半转投影 \(R=(5,3,-8)\) 消去两列费米子权，其标准模型斜率为 \(67\)，标量系数为 \(1\)。弱色差斜率 \(23/6\) 给 \(W_o-W_e=X_0-(11/134)\Delta\)，复算用这些方程与源区间。弱色差和 \(R\cdot A\) 共同固定零残差。[周期塔交点、场表及完整输入盒 §5][general] · [半转消元与旋转 Gram 界 §§4–5][adjacent]

**交点迫使未扭转味能量很小。** 令 \(s\) 为秩二未扭转味粗拉普拉斯除以 \(4\pi^2\) 的第一本征值。自对偶性与两重平坦负手征自旋使它也是奇荷塔的最低归一化平方质量。Kato 给奇塔热迹 \(K_o(10)\le4\Theta(10)<4.01\)。若 \(s\ge10^{-6}\)，则对 \(\tau\ge a>800\) 有
\[
 K_o(\tau)\le 4.01\,e^{-(\tau-10)10^{-6}},
 \qquad
 W_o<\frac{4.01}{2}e^{10^{-5}}E_1(1/1250)<13.58 .
\]
最后一步取 \(1-e^{-y}\ge y-y^2/2\) 于 \(0\le y\le1\)，把 \(E_1(x)\) 在 \(1\) 处分开，得 \(E_1(x)\le\log(1/x)-3/4+x-x^2/4+e^{-1}\)。这与 \(W_o\ge W_o-W_e>14.08\) 矛盾。因而 \(s<10^{-6}\)。[热迹支配和手征计数][collision] · [精确有理估计][replay]

**用一对低能截面控制全部矩阵分量。** 下述估计只需要同一度量、平行 \(SU(2)\) 结构和未扭转的 \(s<10^{-6}\)。设某非平凡二阶 \(\beta\) 上的端同态算子第一本征值 \(\lambda\le49/100\)，取单位的矩阵本征截面 \(T\) 和未扭转味本征截面 \(\psi\)。所有能量用 \(D=\nabla/(2\pi)\)。Kato 半群支配给单位本征截面 \(v\) 的点态界
\[
 \|v\|_\infty^2\le e^{\tau\lambda_v}\Theta(\tau),
 \qquad
 \Theta(\tau)\le\left(1+\frac{2}{e^\tau-1}\right)^4.
\]
第一式用热半群时间 \(\tau/2\)，由标量卷积核的 \(L^2\) 范数平方等于满时刻的对角热核。第二式由 \(\|n\|_*^2\ge\sum_i|n_i|\) 给出。对 \(\psi\) 用 \(\tau=15\)，得 \(|\psi|^2<A=50001/50000\)。对 \(T\) 用 \(\tau=3\)，得 \(|T|_{\rm HS}^2<9\)。[源 Kato 估计与旋转 Gram 方法][adjacent] · [幅度常数复算][replay]

令 \(S=(\psi,J\psi):\mathbb C^2\to\mathcal E\)。两列等长、逐点正交，因而 \(S^*S=|\psi|^2 I\)，\(SS^*=|\psi|^2 I\)，且任一实正交方向的 \(\|D_i S\|_{\rm op}=|D_i\psi|\)。四个矩阵条目 \(F=S^*TS\) 都是同一符号线 \(F_{-\beta}\) 的截面。写 \(a_\psi=|\psi|^2\)、\(b_T=|T|_{\rm HS}^2\)。两者积分均为 \(1\)，且
\[
 \|F\|_2^2=\int a_\psi^2 b_T
 \ge 1-18\int (1-a_\psi)_+
 \ge 1-18(A-1).
\]
最后一步使用 \(\int(1-a_\psi)_+=\int(a_\psi-1)_+\le A-1\)。对 \(S^*TS\) 用 Leibniz 公式及矩阵的算子范数和 Hilbert–Schmidt 范数，得
\[
 \|DF\|_2\le A\sqrt{\lambda}+6\sqrt A\sqrt{s}
 \le A(0.700+0.006).
\]
而任一非平凡二阶标量线的最低归一化平方动量至少为 \(1/2\)，所以 \(\|DF\|_2^2\ge(\tfrac12)\|F\|_2^2\)。精确有理比较给 \([A(0.706)]^2<\tfrac12[1-18(A-1)]\)，矛盾。这给
\[
 \lambda_1(H_{u,\beta})>49/100.
\]
因此固定半转反模型的每支非零矩阵顶角都满足 \(\rho(T)>0.70M=1.4\times10^{16}\,\mathrm{GeV}\)。该步借用源旋转 Gram 对标量线谱隙的思路，采用未扭转低模及其反酉伙伴组成的两列，故对矩阵值顶角的四个条目同时成立。较强界的适用条件是上面的未扭转小本征值，对于全相邻族使用第 3 节的紧性结论。[原半转角色与 Gram 估计][adjacent] · [能量不等式复算][replay]

## 5. 复算与原四问

在本 replay 目录，用 Python 3 和 python-flint 0.9.0 运行下列命令。

~~~sh
python3 -B ch39-charge-three-flat-self-twists-and-yukawa-spurion-gap.py
~~~

脚本以 SHA-256 固定直接来源，执行原投影、完整塔和周期 Higgs 证书，再用整数及有理数检查十五个符号覆盖、外积配对、端点格谱、投影斜率、失配阈值及矩阵能量不等式。覆盖的陈类论证、连续参数紧性和矩阵乘积估计由上面的书面推导给出。实际退出码为 \(0\)，标准错误 \(0\) 字节，标准输出含末行换行为 \(6061\) 字节，SHA-256 为 **4355eb60371cf4905392bfe6143f02da17103242c7ff10165b97db07829e2046**。[新复算][replay] · [任务给定来源 7146c471][pin-general] · [7a09d7d46][pin-budget] · [ab213f6a2][pin-spectrum]

本模型以外给的 1 TeV 耦合、一圈有限固有时处方、连续味联络和给定标尺为输入。\(h\) 是几何最低质量，固定正二次项属于另一条指定输入。两种变体均在 \(H=0\) 背景读二次塔谱，电弱真空、物理 Higgs 极点与实测汤川矩阵仍需独立的动力学。原书按同一主联络、无事后拟合地导出规范与电弱标定、相互作用的格点手征三代、味与质子选择律、洛伦兹引力与真空尺度，四问仍开放（\(0/4\)）。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

[general]: ch39-general-flat-twists-yukawa-compatible-light-higgs-obstruction.md
[collision]: ch39-instantonic-collision-twist-spectrum.md
[adjacent]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[heat]: ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.md
[replay]: ch39-charge-three-flat-self-twists-and-yukawa-spurion-gap.py
[pin-general]: https://github.com/the-omega-institute/trureturing-experiments/commit/7146c471cd5a264cfed19e81069f42b73139ebc9
[pin-budget]: https://github.com/the-omega-institute/trureturing-experiments/commit/7a09d7d46f49a319378f27a5b498c11fb7bd0f89
[pin-spectrum]: https://github.com/the-omega-institute/trureturing-experiments/commit/ab213f6a2
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
