# 平凡平坦边界下五座费米子塔的一圈物理交点

假设替代的光滑荷三 \(SU(2)\) 味联络族 \(A_t\) 在 \(t\downarrow0\) 时具有 Uhlenbeck 极限
\[
 (\mathcal O\oplus\mathcal O,\ [p_0]+[p_1]+[p_{-1}]),
\]
其中两个味分量沿四个标记周期的和乐均为单位元。光滑纤维在原度量上物理自对偶，并有覆盖原生 \(C_5\) 的保联络提升。取自旋 \(\sigma=(0,0,1/2,1/2)\)、短线超荷角 \(d=1/2\)、已发表的 1 TeV 中心输入和原五座费米子塔。则每个充分小的正 \(t\) 都可选一个共同 \(M_{\rm KK}\)，使三支一圈逆耦合在 \(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\) 精确相等。尖阈值和有限固有时都成立，各自可选标尺。共同逆耦合在 \((38.528,38.529)\) 内。相邻步轨道在半周期处给出所需的平滑化。[相邻轨道的三点起泡](ch39-adjacent-step-weierstrass-triple-bubble.md) 以下也适用于满足该几何假设的其他族，并取 \(A_t\) 在正 \(t\) 处局部随参数光滑。已发表的原五点轨道 \(Z_t=\{tv_i\}\) 的整数端点为两条互逆的非平凡五阶平坦线，泡循环为 \(3[p_0]\)。[原轨道双对偶与和乐][old] · [原轨道全标尺排除][window]

## 谱、多重性与物理质量

固定周期一的四环面 \(X=\mathbb R^4/\mathbb Z^4\)。取度量 \(G_0=I-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\)，记
\[
 \mathcal Q(z)=\sum_i z_i^2+\left(\sum_i z_i\right)^2 .
\]
固定点沿用源中的 \(p_j=j(1,2,3,4)/5\bmod\mathbb Z^4\)。令 \(e=(0,0,1,-1)\)，在表示 \(r\) 上将旋量自旋与超荷角色合成 \(\theta_r=\sigma+q_r d e\bmod\mathbb Z^4\)，其中 \(q=6Y\)。负手征旋量按周期自旋平凡化后，两个常旋量分量携带同一角色。平坦度量和自对偶曲率使 Lichnerowicz 公式简化为
\[
 H_{t,\theta}=D^+D^-=\mathbf 1_2\otimes\nabla_{t,\theta}^*\nabla_{t,\theta}.
\]
协变 Laplace 算子作用于 \(E_t\otimes F_\theta\)，其中 \(F_\theta\) 是平坦酉线。\(SU(2)\) 的平行交替张量给保持联络的复线性 \(E_t\simeq E_t^\vee\)。荷三自对偶联络在此度量下不可约，因为每个整的自对偶二形式为零，可约自对偶联络必平坦。任何平坦标量扭转后的负手征平行截面仍会给味和乐不变线，因此光滑内点的 \(\ker D^-\) 为空。指标为三，\(\ker D^+\) 贡献已经计入基线的三代 Weyl 场。每个负手征正本征模经 \(\lambda^{-1/2}D^-\) 得一个正手征伙伴，形成一个四维 Dirac 多重态。置 \(s_k=\lambda_k/(4\pi^2)\)，则 \(m_k=M_{\rm KK}\sqrt{s_k}\)，周期一的内部 Dirac 质量标尺为 \(M_{\rm KK}/(2\pi)\)。[手征约定、点容量与质量单位][spectrum] · [整自对偶类消失](ch39-cyclic-bubble-charge-boundary.md#5-固定点数据与荷二证书的比较)

在 \(d=1/2\) 处，\(q_Q=1,q_L=-3\) 给 \(\theta_Q=\theta_L=0\)，而 \(q_U=-4,q_D=2,q_E=6\) 给 \(\theta_U=\theta_D=\theta_E=\sigma\)。下列各层按复重数计。帽记号表示平坦体块的极限。对于两条单位和乐线，\(\widehat s_k\) 来自 \(\mathcal Q(n+\theta)\)，每个动量计两个味分量和两个旋量分量。平凡角色有四个零模，其后第一层为 \(2\)，重数 \(80\)。整数非零动量的平方范数至少为 \(2\)，达等动量为 \(\pm e_i\) 及 \(e_i-e_j\ (i\ne j)\)，这里 \(e_i\) 为坐标基向量。角色 \(\sigma\) 的最低层为 \(1/2\)，由末两坐标分别为 \(1/2,-1/2\) 或 \(-1/2,1/2\)、前两坐标为零取得，重数 \(8\)。[倒格与原场的计数规则][spectrum]

点容量的 min–max 证明适用于上述三个泡点。对每条收敛序列，在半径 \(r\) 的各小球截去极限的前 \(k\) 个本征截面。截断导数的 \(L^2\) 范数为 \(O(r)\)，固定截断后用点外光滑收敛，再令 \(r\downarrow0\)，得第 \(k\) 个本征值的上界。为证下界，从光滑纤维的前 \(k\) 个本征截面出发。Kato 不等式和固定度量的 Sobolev 界给能量有界截面一致的 \(L^4\) 界，所以泡球内的 \(L^2\) 质量为 \(O(r^2)\)。点外 Rellich 紧性保全极限正交性，弱下半连续给能量界。对极限截面 \(u\) 截断时，\(\|u\,d\eta_r\|_2\le C\|u\|_{L^4(\cup(B_{2r}\setminus B_r))}\to0\)，故极限截面属于整个环面的 \(H^1\)。再次用 min–max 得下界。如果采用 Uhlenbeck 紧化的子列定义，只要每条趋向端点的序列都有同一指定极限的收敛子列，反证即给全族有限序号收敛。[固定谱证书 §2][spectrum]

因此取 \(t\) 充分小，平凡角色恰有四个本征值趋于零，余下平凡谱和全部 \(\sigma\) 谱的 \(s_k\) 可同时取下界 \(1/4\)。在平凡角色中，秩二 \(SU(2)\) 味丛的平行反线性算子 \(j\) 满足 \(j^2=-1\)，故味 Laplace 的每个复本征空间维数为偶数。再乘负手征的两重常旋量，每个 \(H_{t,0}\) 的复重数为四的倍数。四个隔离的低本征值遂构成同一严格正的四重层 \(s_1(t,0)\)。此处重数来自平行 \(j\) 和常旋量。每座 \(Q,L\) 塔各有四个 Dirac 多重态，共四个 \(Q\) 和四个 \(L\)，且八者质量相同。色弱分量已经进入下节的群迹。[自旋分解](ch39-equivariant-low-spectrum-spin-gauge-obstruction.md#1-几何自旋与协变平方) · [正谱配对与群迹][spectrum]

## 一圈方程与两个投影

规范外腿取四维零模，顶角在 KK 味谱上是恒等。费米子谱取整个标记环面上的本征空间。轻场取指定的 SM 一圈基线。依次用 GUT 归一的超荷、弱、色三支，\(g_1=\sqrt{5/3}\,g_Y\)，\(A_i=\alpha_i^{-1}=4\pi/g_i^2\)，\(b=(41/10,-19/6,-7)\)。取 \(\mu_0=10^3\,\mathrm{GeV}\)、\(g(\mu_0)=(0.467453,0.63811,1.0583)\)。设 \(\ell=\ln(\mu/\mu_0)\)。每个 Dirac 多重态的 \(B_r=(4/3)T(r)\)，其中 \(T_1=(3/5)Y^2d_3d_2\)，两个非阿贝尔基本表示指标为 \(1/2\) 并乘旁观群维数。[出版输入表 2][input] · [原匹配约定][resonance] · [完整场表][window]

| 表示 | \(q\) | \(T(r)\) | \(B_r\) | \(d=1/2\) 总角色 |
| --- | ---: | --- | --- | --- |
| \(Q=(3,2)_{1/6}\) | 1 | \((1/10,3/2,1)\) | \((2/15,2,4/3)\) | \(0\) |
| \(U=(\bar3,1)_{-2/3}\) | −4 | \((4/5,0,1/2)\) | \((16/15,0,2/3)\) | \(\sigma\) |
| \(D=(\bar3,1)_{1/3}\) | 2 | \((1/5,0,1/2)\) | \((4/15,0,2/3)\) | \(\sigma\) |
| \(L=(1,2)_{-1/2}\) | −3 | \((3/10,1/2,0)\) | \((2/5,2/3,0)\) | \(0\) |
| \(E=(1,1)_{1}\) | 6 | \((3/5,0,0)\) | \((4/5,0,0)\) | \(\sigma\) |

令 \(W_r=\sum_k w(\mu,\mu_0,m_{r,k})\)。两种处方分别用
\[
 w_{\rm pt}=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-u m^2}\,\frac{du}{u},
 \qquad
 w_{\rm sh}=[\ln(\mu/m)]_+-[\ln(\mu_0/m)]_+ .
\]
对 \(m>0\)，复算用 \(w_{\rm pt}=[E_1((m/\mu)^2)-E_1((m/\mu_0)^2)]/2\)，其中 \(E_1(x)=\int_x^\infty e^{-u}\,du/u\)。两种处方均在 \(\mu_0\) 给零增量，无质量层均有 \(w=\ell\)。一般 \(A=A^0-[b\ell+\sum_r B_r W_r]/(2\pi)\)。设 \(B=B_Q+B_L=(8/15,8/3,4/3)\)，则在 \(d=1/2\) 的精确分组给
\[
 A=A^0-\frac{b\ell+B(W_Q-W_U)+(8/3)\boldsymbol 1_3 W_U}{2\pi}.
\]
其中 \(W_Q=W_L,\ W_U=W_D=W_E\)。取 \(P=(5,3,-8)\) 与 \(j=(23/6,-111/10,109/15)\)，二者都消去共同平移，且线性独立。\(P\cdot B=0,\ P\cdot b=67,\ j\cdot b=0,\ j\cdot B=-268/15\)。因此两项投影同时为零等价于
\[
 \ell=\ell_*=\frac{2\pi\,P\cdot A^0}{67},\qquad
 W_Q-W_U=W_*=-\frac{2\pi\,j\cdot A^0}{268/15}.
\]
区间复算给 \(\log_{10}(\mu_*/\mathrm{GeV})=14.8260380052\ldots\)、\(W_*=14.2714702736\ldots\)。这个能标在精确 \(d=1/2\) 上由场权唯一固定，对所有 \(t\) 与两个阈值处方成立。将普适的 \(W_U\) 留在绝对耦合中，有
\[
 A_1=A_2=A_3=38.5285196973\ldots-\frac{8/3}{2\pi}W_U
\]
于任何该角交点。[一圈投影与符号的原证书][window] · [区间复算][replay]

## 完整塔解耦、正内点及质量带

对每个 \(t\) 以 \(m=M_{\rm KK}\sqrt{s_1(t,0)}\) 作标尺坐标。给定 \(m>0\) 时，\(t\downarrow0\) 使 \(M_{\rm KK}\to\infty\)。设 \(s\ge1/4\) 为重谱的归一化平方能量，\(\tau=uM_{\rm KK}^2\)。Kato 型热核支配给秩四粗 Laplace 的全迹 \(K(1)\le4\sum_n e^{-\mathcal Q(n)}<324\)。后一界可由 \(\mathcal Q(n)\ge\sum_i n_i^2\) 及 \(\sum_{n\ge1}e^{-n^2}\le1/(e-1)\) 得到。故
\[
 K_{\rm heavy}(\tau)\le324 e^{-(\tau-1)/4}\quad(\tau\ge1),\qquad
 W_{\rm heavy}\le\frac{162}{a/4}e^{-(a-1)/4},\quad a=(M_{\rm KK}/\mu)^2\ge1 .
\]
第二式由把积分上端放宽到无穷大并以 \(1/a\) 界 \(1/\tau\) 得到。它对原始单支绝对曝光量成立。任意固定紧物理能窗及任意 \(m\) 的正紧区间内，重塔曝光量一致趋零。尖阈值下，当 \(M_{\rm KK}/2\) 大于窗的上端，重塔曝光量恒为零。[热核支配][kato] · [固定谱证书 §6][spectrum]

极限的剩余方程为 \(4w(\mu_*,\mu_0,m)=W_*\)。有限固有时的左端连续严格下降，从 \(4\ell_*>W_*\) 降到零。尖阈值在 \([\mu_0,\mu_*]\) 内严格下降并具有相同的两端值。两者各有唯一极限根。为把根转移至光滑内点，取闭矩形的横坐标 \(\ell\in[\ell_*-10^{-6},\ell_*+10^{-6}]\)，纵坐标为下表的闭质量区间。令 \(s_1(t,0)<3\times10^{-6}\)，并取上述重谱隙。两个矩形内均有 \(a>128\)，因此每塔 \(W_{\rm heavy}<10^{-12}\)。在精确角上 \(W_Q-W_U=4w+W_{Q,\mathrm{heavy}}-W_{U,\mathrm{heavy}}\)。下表的面界以整条能标边上的单调界计算，已包含重谱误差。 [区间复算][replay]

| 阈值处方 | 矩形质量端点 GeV | 下质量面 \(W_Q-W_U-W_*\) | 上质量面 \(W_Q-W_U-W_*\) | 极限质量 GeV |
| --- | --- | ---: | ---: | --- |
| 有限固有时 | \(14167000000000,\ 14167500000000\) | \(>9.93\times10^{-5}\) | \(<-3.37\times10^{-5}\) | \((14167366094059,14167366094060)\) |
| 尖阈值 | \(18903000000000,\ 18903200000000\) | \(>1.50\times10^{-5}\) | \(<-1.92\times10^{-5}\) | \((18903090261803,18903090261804)\) |

固定 \(\ell=\ell_*\)，对 \(m\) 应用介值定理，每个充分小的正 \(t\) 在开质量区间内都有一个实根。所选根随 \(t\downarrow0\) 趋到相应的唯一极限质量，因为任一聚点都满足一致极限方程。尖阈值在此光滑区间的质量精确等于 \(\mu_*\exp(-W_*/4)\)，因为重谱已全部越过窗口。有限固有时的光滑内点质量由矩形及解析余项夹住。\(M_{\rm KK}=m/\sqrt{s_1(t,0)}\) 是逐背景调出的共同标尺。给定一个预设的标尺上限时，需要另有 \(s_1(t,0)\) 的定量信息。[区间复算][replay]

整个矩形内，精确角的三支逆耦合均在 \((38.528,38.529)\) 内。由同一标尺从 \(\mu_0\) 跑到矩形上端，超荷 \(A_1\) 单调下降，仍大于 \(38.528\)。弱支 \(A_2\) 由其边界值减去整个矩形内最大物质曝光量给下界。色支 \(A_3\) 增加，因为其有效系数至多 \(-7+4(4/3)+(8/3)\,324e^{-127/4}<0\)。这里 \(\partial_\ell w_{\rm pt}=e^{-m^2/\mu^2}\)，尖阈值在折点两侧取相应的零或一。三支全程均大于 \(11.2\)。以 \(g_i^2/(16\pi^2)=1/(4\pi A_i)\) 乘新增 Dirac 系数的有效总和为规范物质圈量，其全程上界 \(0.04\)，交点上界 \(0.023\)。纯规范伴随因子 \(C_A/(4\pi A_i)\) 全程小于 \(0.022\)。这些界检验所用的一圈规范跑动。高圈精确交点、希格斯与汤川匹配及 KK 标尺的动力学来源留待另证。[区间复算][replay]

## 扭转邻域与实际双钟

固定一个满足以上谱条件的 \(t_0>0\)。在同一个闭矩形上保留坐标 \(m=M_{\rm KK}\sqrt{s_1(t_0,0)}\)，扰动 \(d\) 时仍按此式定义标尺。两个连续残差取
\[
 F_1=-P\cdot A=\frac{67}{2\pi}(\ell-\ell_*)\quad(d=1/2),\qquad
 F_2=\frac{2\pi}{268/15}\,j\cdot A=W_Q-W_U-W_*\quad(d=1/2).
\]
在 \(\ell\) 的两面 \(F_1<0,>0\)，在质量的两面 \(F_2>0,<0\)。角色的变化给 \(D^-\) 加有界零阶 Clifford 乘子，所以各有限序号奇异值连续。若一并扰动光滑内点参数 \(t_0\)，在局部光滑丛识别下，联络系数的变化也是有界零阶乘子。正的标尺下界、有限能窗、热支配给固有时塔和的一致高能尾。尖阈值由同一热迹上界给统一的有限计数，且单层阈值在折点处连续。因此全塔残差和绝对逆耦合在闭矩形及其邻近参数上连续，即使 \(Q,L\) 不再同谱或其最低层分裂。四个面上的严格符号及矩形内的正性在某个开 \((t,d)\) 邻域保留。对 \((F_1,-F_2)\) 用 Poincaré–Miranda 定理，给每个邻域参数至少一个矩形内部的共同零点。固定 \(t_0\) 即得到开 \(d\) 邻域。矩形的整个能标区间位于 \(10^{13}\) 至 \(10^{17}\) GeV 之内。 [扭转连续性与高能尾][spectrum] · [原矩形交点方法][resonance]

沿用原双钟 \((x,y)=(s_x\gamma_n,s_y\gamma_n)\bmod1\)，其中 \(s_x=(\theta_{724}-\theta_{244})/(2\pi),\ s_y=(\theta_{804}-\theta_{244})/(2\pi)\)，\(\theta_D=\arccos(1-D/1734)\)。保留短线角 \(d=x-y\)。在替代模型中局部选择 \(t=x\)，例如在 \(x=t_0\) 的不跨接缝小弧上，以 \(y=t_0-1/2\bmod1\) 为第二钟中心。变换 \((x,y)\mapsto(x,x-y)\) 是环面自同构，所证开 \((t,d)\) 邻域的原像含正面积闭矩形。原双钟正零点等分布使其含无穷多个实际编号，且该闭矩形的自然频率等于面积。每个命中编号都可各选共同标尺。这里的开集由存在性论证给出，尚无指定命中编号或显式面积。钟的局部识别是替代族的建模选择。原五点 Serre 族的谱界和其端点保持原有结论。[原短线拉回][short] · [原双钟的逐字符等分布][haar] · [原族端点与排除][old] · [全标尺证书][window]

此处“物理”表示在固定的 GeV 能窗用实际质量进入同一个解耦处方，绝对耦合沿用给定低能匹配。结果以平凡平坦端点的等变平滑族、自旋选择、上述规范零模与 SM 场表，以及可调共同标尺为条件。规范及希格斯阈值的第一性原理闭合、相互作用格点手征三代、汤川混合及质子选择定则、洛伦兹引力与暗能量四问仍开放，按原书同一主联络且无事后拟合的要求为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 复算

在本 replay 目录执行

~~~sh
python3 -B ch39-trivial-flat-boundary-physical-gauge-intersection.py
~~~

程序用有理数枚举端点谱的首层和群迹权重，核对本地源摘要，使用 python-flint 的 Arb 以 192 位精度给数值区间。它检查投影、两种处方的质量夹逼和矩形面符号、解析重谱上界及耦合正性。光滑化假设、谱收敛和开集转移由书面论证给出。Python 3.12.13、python-flint 0.9.0 实跑退出码为 0，标准错误为空。含末尾换行的标准输出为 965 字节，SHA-256 为 `06373e4598a3851416f8093fe70edc1e7f94a75288a5bbad261449367441256f`。Python 源码 SHA-256 为 `2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95`。[复算源][replay]

[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[resonance]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[input]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[kato]: https://doi.org/10.4310/jdg/1214435380
[short]: https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[replay]: ch39-trivial-flat-boundary-physical-gauge-intersection.py
