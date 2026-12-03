# 四环面上的任意对偶规范曲率与八维 Einstein 引力

在光滑闭四环面上取任意 Riemannian 内度规。若八维经典 Einstein 方程的唯一物质源是光滑、纯内部、非零的紧群 Yang–Mills 曲率，外部四维 Einstein 度规的 Ricci 系数必为负，八维宇宙常数也必为负。任意自对偶、反自对偶和混合曲率都在范围内。原秩五动能 $B[\mathcal A]=17I+C[\mathcal A]^2$ 用十条固定标记方格定义时，同样结论成立，并有一个以 $17$ 为能量下界系数的 Chern–Weil 曲率界。这里是书面证明，附有精确有限代数复算。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [固定实验树][tree]

## 作用及其两项迹变分

令 $G=e^{2A(y)}g_4+h$，$\operatorname{Ric}(g_4)=\lambda_4g_4$，$X\cong T^4$ 光滑、定向、闭且连通，$A$ 光滑。最大对称时 $\lambda_4=3K_4$。曲率符号取圆球为正，$\Delta=\operatorname{div}_h\nabla_h$，$\kappa_8=8\pi G_8>0$，$g_8^2>0$，$\Lambda_8$ 为常数。规范曲率 $F\not\equiv0$ 且 $F_{\mu\nu}=F_{\mu m}=0$。可用 $X$ 上光滑联络 $\mathcal A$ 的拉回表示。局部外向平行规范中，混合曲率为零使 $\mathcal A$ 独立于外坐标。固定正定规范内积，取 $|F|_h^2=\frac12\langle F_{mn},F^{mn}\rangle$。标准迹下 $F$ 为反厄米矩阵，$\langle U,V\rangle=-\operatorname{tr}(UV)$。

引力作用为 $\int (R(G)-2\Lambda_8)dV_G/(2\kappa_8)$。普通规范作用为 $-\int\langle F_{MN},F^{MN}\rangle dV_G/(2g_8^2)$，在纯内背景即 $-\int\rho\,dV_G$，其中 $\rho=|F|_h^2/g_8^2$。取 $T_{MN}=-2\,\delta S_{\rm matter}/(\sqrt{|G|}\delta G^{MN})$。普通 Yang–Mills 的外块为 $-\rho G_{\mu\nu}$。内块用内度规取迹为零，因为曲率收缩的贡献和体积的四维贡献相等。这一抵消允许任意内无迹应力。

秩五作用在反厄米约定下用
$$
 \frac1{2g_8^2}\int G^{MP}G^{NQ}\operatorname{Re}\operatorname{tr}
  \big(B[\mathcal A]F_{MN}^{\dagger}F_{PQ}\big)\,dV_G
$$
的负值作为 Lorentz 规范作用。在每个外部点，内环面的固定标记向量为 $d_1,\ldots,d_4$，$d_5=-\sum_{i=1}^4d_i$。十条以 $y$ 为基点的曲线沿 $d_i/13,d_j/13,-d_i/13,-d_j/13$ 依次走。令 $W_{ij}$ 为这些曲线上的酉平行输运，$D(W)=\tfrac1{169}\sum_{r=0}^{168}W^r$，$C=\sum_{i<j}D(W_{ij})^\dagger D(W_{ij})$。曲线、内部标记、纤维厄米结构及联络在度规变分中固定，平行输运的微分方程只用这些曲线与联络。因此 $\delta_G W=\delta_G B=0$，包括任意局域外翘曲与内 Weyl 变分。每项 $D^\dagger D$ 在 $0$ 与 $I$ 之间，故 $0\le C\le10I$，$17I\le B\le117I$。[原秩五定义][rank] · [固定路径的度规变分与八维延伸][paths] · [非交换范数与能量归一][budget]

取 $\rho=\sum_{a<b}\operatorname{tr}(BF_{ab}^\dagger F_{ab})/g_8^2$，其中 $a,b$ 为实 $h$-正交标架指标。任意局部 $F_{ab}$ 都满足 $\operatorname{tr}(BF_{ab}^\dagger F_{ab})=17\|F_{ab}\|_{\mathrm{HS}}^2+\|F_{ab}C\|_{\mathrm{HS}}^2$，无需交换性。外块任意变分只改变体积，故 $T_{\mu\nu}=-\rho G_{\mu\nu}$。在 $h\mapsto e^{2\sigma(y)}h$ 下，$\rho$ 乘 $e^{-4\sigma}$，内体积乘 $e^{4\sigma}$。任取 $\sigma$ 得逐点 $h^{mn}T_{mn}=0$。两种作用的 $\rho$ 均光滑非负，且在 $F$ 非零的任一点为正。若某个几何处方使路径、过滤器或其他输入随度规变化，该处方的 $\delta_G B$ 贡献须先由其自身作用算出。以下结论使用上述两项迹，且要求完整方程解满足 Einstein 的全部分块及联络方程。

## 局部及加权迹

八维 Einstein 方程的迹反转为
$$
 \operatorname{Ric}(G)_{MN}
 =\frac{\Lambda_8}{3}G_{MN}
 +\kappa_8\left(T_{MN}-\frac{T^P{}_P}{6}G_{MN}\right),
 \qquad T^P{}_P=-4\rho .
$$
翘曲公式给出外块系数 $e^{-2A}\lambda_4-\Delta A-4|dA|^2$，内块为 $\operatorname{Ric}(h)-4(\nabla^2A+dA\otimes dA)$。例如混合 Christoffel 符号为 $\Gamma^\mu_{\nu m}=\delta^\mu_\nu\partial_m A$、$\Gamma^m_{\mu\nu}=-G_{\mu\nu}\partial^m A$。外缩并按 $G^{\mu\nu}$，内缩并按 $h^{mn}$，得到
$$
\begin{aligned}
 e^{-2A}\lambda_4-\Delta A-4|dA|^2&=(\Lambda_8-\kappa_8\rho)/3,\\
 R_h-4\Delta A-4|dA|^2&=\tfrac43\Lambda_8+\tfrac83\kappa_8\rho.
\end{aligned}
\tag{1}
$$
相关的一般公式见 Leblond、Myers 与 Winters 式 (2)–(13)。取其 $D=8,\ p=\alpha=3$，并将宇宙项含入两块总应力，得到下述同一外加权关系。[一般翘曲迹与积分关系](https://arxiv.org/abs/hep-th/0106140v2)

记 $V_j=\int_X e^{jA}\,dV_h$、$V=V_0$。外式乘 $e^{4A}$ 后，$(\Delta A+4|dA|^2)e^{4A}=\frac14\Delta(e^{4A})$。无边界积分给
$$
 3\lambda_4 V_2=\Lambda_8 V_4-\kappa_8\int_X e^{4A}\rho\,dV_h .
 \tag{2}
$$
单独式 (2) 已在 $\Lambda_8\le0$ 时给出 $\lambda_4<0$，不取决于内空间拓扑。四环面的作用是排除其余 $\Lambda_8$ 值。

## 共形标量曲率与四环面

取 $h'=e^{4A/3}h$。四维共形公式为 $R_{e^{2u}h}=e^{-2u}(R_h-6\Delta u-6|du|^2)$。代入 $u=2A/3$，再用式 (1) 的内式，得到
$$
 e^{4A/3}R_{h'}=\tfrac43\left(\Lambda_8+2\kappa_8\rho+|dA|^2\right).
 \tag{3}
$$
若 $\Lambda_8\ge0$，右边处处非负，且在 $F\ne0$ 处严格为正。此时 $L=-6\Delta_{h'}+R_{h'}$ 的第一特征值严格为正。其 Rayleigh 分子是 $\int(6|du|^2+R_{h'}u^2)\,dV_{h'}$，若最低值为零，闭流形上的极小本征函数须为常数且同时在 $R_{h'}>0$ 处为零。取正的第一本征函数 $u$，度规 $u^2h'$ 的标量曲率为 $u^{-3}Lu>0$。

闭四环面不存在处处正标量曲率度规。直接证明可复用原四环面 Einstein–Maxwell 报告的小曲率扭曲。在 $\mathbb R^4/(N\mathbb Z)^4$ 上拉回假定正标量曲率的度规，标量下界固定为 $r>0$。取酉线丛曲率 $-2\pi i N^{-2}(dx^{12}+dx^{34})$，其一阶陈类在这两个坐标二维环面上的周期都为一。切丛平凡，扭曲 Dirac 的指标 $\int c_1^2/2=1$。度规与坐标平坦度规的可比常数与 $N$ 无关，Lichnerowicz 公式的扭曲零阶项范数至多为 $O(N^{-2})$。当 $N$ 足够大时，其平方算子由 $r/4$ 减去该误差严格下界，两个手征核均空，与指标矛盾。因此 $\Lambda_8<0$，再由式 (2) 得 $\lambda_4<0$。对 Einstein 外部，此处的负号是 Ricci 系数的负号。最大对称时才将该曲率直接称为 AdS 截面曲率。[Gromov–Lawson](https://www.numdam.org/item/PMIHES_1983__58__83_0/) · [四环面扭曲指标的既有应用][maxwell]

## 物理 Einstein 框架的曲率界

沿未翘曲 $g_4$ 读出的四维 Einstein–Hilbert 项为 $V_2\int R(g_4)dV_{g_4}/(2\kappa_8)$。取体积规范 $g_E=(V_2/V)g_4$，于是 $\operatorname{Ric}(g_E)=\lambda_Eg_E$、$\lambda_E=\lambda_4 V/V_2$，约化普朗克质量平方为 $M_{4,E}^2=V/\kappa_8$。在 $A\mapsto A+c,\ g_4\mapsto e^{-2c}g_4$ 下，$G$、$g_E$ 及 $\lambda_E/M_{4,E}^2=\kappa_8\lambda_4/V_2$ 全部不变。最大对称时 $\lambda_E=3K_E$，有效宇宙常数为 $\Lambda_{\mathrm{eff},4}=\lambda_E$。若以 $\ell_P^2=G_{4,E}$ 定义普朗克长度，$\Lambda_{\mathrm{eff},4}\ell_P^2=(\lambda_E/M_{4,E}^2)/(8\pi)$。

取基本表示标准迹，$k=\int_X\operatorname{ch}_2(E)=-\int_X\operatorname{tr}(F\wedge F)/(8\pi^2)$。四维点态恒等式为 $-\operatorname{tr}(F\wedge F)=(|F^+|_h^2-|F^-|_h^2)\,dV_h$，故 $\int_X |F|_h^2\,dV_h\ge8\pi^2|k|$。用 $b=1$ 表示标准迹普通 Yang–Mills，$b=17$ 表示原秩五作用。式 (2) 得到
$$
\begin{aligned}
 -\frac{\lambda_E}{M_{4,E}^2}
 &=\frac{\kappa_8}{3V_2^2}
   \left(|\Lambda_8|V_4+\kappa_8\int_X e^{4A}\rho\,dV_h\right)\\
 &\ge\frac{\kappa_8}{3V_2^2}
   \left(|\Lambda_8|V_4+\frac{8\pi^2\kappa_8 b}{g_8^2}e^{4\min A}|k|\right)\\
 &\ge\frac{\kappa_8|\Lambda_8|}{3V}
    +\frac{8\pi^2\kappa_8^2 b}{3g_8^2V^2}|k|
      \left(\frac{e^{2\min A}}{V_2/V}\right)^2 .
\end{aligned}
\tag{4}
$$
第二个不等式用 $V_2^2\le V V_4$。所有项在常数翘曲重参数化下不变。量纲为 $[\kappa_8]=L^6,\ [g_8^2]=L^4,\ [V_j]=L^4,\ [\rho]=L^{-8}$。对任意紧群固定正内积，式 (1)–(3) 独立成立。式 (4) 的量化荷系数依赖该迹规范，其他表示或配对须用自己相应的 Chern–Weil 数和常数。

对非零曲率，$k=0$ 使第一条下界严格。若 $k\ne0$，第一条下界取等要求 $F$ 取 $k$ 所定的单一 Hodge 对偶性，且在非零集合上 $A=\min A$。秩五情形还要求 $F_{ab}C=0$ 逐点成立。第二条下界取等要求常翘曲，因为 $|\Lambda_8|>0$。旧普通荷三自对偶见证在 $h=L^2(H\oplus H)$、$H=\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$ 上满足 $V=3L^4$ 并达到全部等号。其 $\rho=8\pi^2/(g_8^2 L^4)$、$K_E=-\kappa_8\rho/3$、$\Lambda_8=-2\kappa_8\rho$ 与旧报告一致。固定标记秩五分裂参考的曲率同时含两种对偶性，且 $F_{ab}C$ 有非零分量，所以它的拓扑下界严格。[旧自对偶解的系数与等号见证][selfdual]

## 原分裂与 Serre 联络

若全内应力逐点为零，则还有一个只用完整 Einstein 方程的刚性检验。其协变散度给 $0=\nabla_M T^M{}_n=4\rho\,\partial_n A$。在 $\rho>0$ 的每个连通分支上 $A$ 为常数，外方程使 $\rho$ 为常数。正密度分支的闭包仍在 $\{\rho>0\}$ 内，故由连通性该分支即整个 $X$。因此 $A,\rho$ 都恒定，内度规为 Einstein。四维 Gauss–Bonnet 在 Einstein 度规下给 $32\pi^2\chi(X)=\int|\operatorname{Rm}(h)|^2\,dV_h$，所以内度规平坦。式 (1) 复得 $\lambda_E=-\kappa_8\rho$、$\Lambda_8=-2\kappa_8\rho$。这个论证也适用于纯自对偶或纯反自对偶的加权曲率，因为正定的规范双线性型只配对规范指标，同一对偶性二形式的内应力抵消保持成立。这里得到的是完整 Einstein 方程的必要条件。原加权联络变分包括 $\delta_{\mathcal A}B$，应独立判定。

固定 $h=L^2G_0$、$G_0=I_4-J_4/5$。原三代五线参考 $u,v,-u-v,u,-u$ 的标准迹荷为 $+3$。无权周曲率范数和为 $42$，带权和为 $1290$，原 $C$ 的读数为 $(7,3,0,7,7)$。该常曲率参考在原作用下全内应力为零。因而若以它作为唯一源，$\rho_B=(2\pi)^2\,1290/(g_8^2L^4)$，$V=L^4/\sqrt5$，并须取上面的 $\lambda_E,\Lambda_8$。原固定路径作用的驻点证明给这组常翘曲参照场一个经典 AdS 乘积解，条件是外几何和八维常数取上述值。在相同原度规上换用普通标准迹时，内应力等于短形式 Maxwell 张量的 $-6$ 倍，乘上共同依归一化的正系数。普通标准迹的密度恒定。式 (2) 已给负 $\lambda_4$，下段的常标量曲率检验迫使翘曲为常数，平坦内度规于是无法承载非零内无迹应力。

还可对任意内常标量曲率作同样的翘曲检验，密度允许先随 $y$ 变。消去式 (1) 中的 $\rho$，有
$$
 \Delta(e^{3A})=2\lambda_4 e^A+(R_h/4-\Lambda_8)e^{3A}.
$$
若 $R_h$ 恒定，积分且 $\lambda_4<0$ 得 $R_h/4-\Lambda_8>0$，在 $e^{3A}$ 的极大极小处分别得到 $e^{2A_{\max}}\le -2\lambda_4/(R_h/4-\Lambda_8)\le e^{2A_{\min}}$。因此翘曲与密度均恒定。[原秩五参考与联络首变分][rank] · [归一化复算][budget]

原相邻步对 Serre 族的光滑稳定 $SU(2)$ 联络在物理取向下有自对偶荷 $+3$。对实际零点编号 $1665780304$ 与 $2852211511$ 所选联络，平坦自旋或超荷扭转不改带荷曲率。普通标准迹的正密度常数要求与原平坦四环面上已证的 $SU(2)$ 刚性冲突。故这些自对偶 Serre 联络在原度规或其同尺度放缩下不能作为普通作用的唯一源给出耦合解。若直和三维平坦块嵌入秩五固定标记作用，基本表示迹保持荷三。加权耦合解的存在性和联络驻点仍待检验，任何完整解仍受负号、式 (4) 和常加权密度条件约束。一般实际零点选出的光滑纯内非零曲率，只要采用这里的作用，就有同样的必要负号。荷三下界只用于已有连续 Chern–Weil 荷证书的场。实际零点、谱隙或格点指标本身不提供该证书。[实际零点与同一 Serre 联络][zeros] · [常密度 $SU(2)$ 刚性][su2]

## 文献比对和四问范围

普通 $\Lambda_8\le0$ 分支的外部加权排除属于一般翘曲迹理论。Maldacena–Núñez 的标准排除有其物质和符号假设。直接的八维 Einstein–Yang–Mills 模型也出现在球面瞬子紧化中，球面允许式 (3) 所需的正标量曲率。项目内此前的四环面欧氏 Maxwell 结果用四维迹 $R=4\Lambda$。八维自对偶报告和标量–dilaton 报告分别使用了全内应力抵消及独立的标量应力。本文组合任意对偶性的四维内迹变分、四环面的共形标量曲率排除与固定 Wilson 核，得到全 $\Lambda_8$ 符号结论和荷–体积下界。查对固定研究树的相关报告、GitHub 议题以及 INSPIRE 的 Yang–Mills 紧化和 Wilson 紧化题名后，未找到把任意内部曲率、任意内度规和本固定非局域 $B$ 一起处理的先前证明。文献查找的范围有限。[Maldacena–Núñez](https://arxiv.org/abs/hep-th/0007018) · [八维球面瞬子模型](https://arxiv.org/abs/0912.3349) · [四环面欧氏 Maxwell][maxwell] · [原自对偶报告][selfdual] · [标量–dilaton 报告][dilaton]

第二问得到手征背景作为经典引力源的必要相容条件。第四问要求正且极小的观测宇宙常数，而这里的两导数纯规范紧化只允许负的外部 Einstein 系数。作用已包含 Einstein 项和 $\kappa_8$，所以式 (4) 给定该系数后的经典约化，离散产生自旋二和绝对牛顿标定仍待证明。额外物质、量子反作用和另定度规依赖的 Wilson 路径需要各自的应力推导。第一、三问的耦合、味谱和衰变未由这些迹决定，原同一作用无后验拟合的四问仍为 $0/4$。

## 精确复算

在复算目录以 Python 3 和 SymPy 运行下列命令。程序从坐标 Christoffel 符号重算任意翘曲一、二阶梯度系数和四维共形公式，解两条 Einstein 迹方程，核对 Weyl 缩放与 Einstein 框架读数，并用原标记整数曲率核对荷、Wilson 权重、应力和常翘曲荷三等号例。全局标量曲率排除由上文书面论证给出。[复算程序](ch39-torus-warp-yang-mills-traces.py) · [精确结果](ch39-torus-warp-yang-mills-traces.json)

~~~sh
python3 -B ch39-torus-warp-yang-mills-traces.py
~~~

Python 3.12.13、SymPy 1.14.0 下正常与优化运行均退出 0，输出一致。含终止换行的 JSON 的 SHA-256 为 0debc73a07cf144609476b7786752cea7e0fda11d314d9e82a82a0904e4ea21a。

[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research
[rank]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围
[paths]: https://github.com/the-omega-institute/trureturing-experiments/blob/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research/replay/ch39-rank-five-dynamical-wilson-boson.md
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md
[selfdual]: https://github.com/the-omega-institute/trureturing-experiments/blob/13b4271371fe0aa4b484b5c4ea31c4736893947d/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md
[maxwell]: https://github.com/the-omega-institute/trureturing-experiments/blob/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md
[dilaton]: https://github.com/the-omega-institute/trureturing-experiments/blob/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research/replay/ch39-dilaton-selfdual-native-flat-gravity.md
[su2]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f52e2f977bccc112acb6c185948eb182/experiments/ch39-omega-research/replay/ch39-constant-density-su2-instanton-rigidity.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/e7e840a458bc45f623e00fd390da27d260dbdb61/experiments/ch39-omega-research/replay/ch39-fixed-grid-three-chiral-modes-and-joint-zero-density.md
