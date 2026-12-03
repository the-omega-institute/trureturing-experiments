# 秩五径向稳定条件与交汇耦合的归一化

在原秩五联络上，三代零模的共同味角色是第三条线的字符或其逆。把原 Wilson 动能限制到全部四个平行 Cartan 矢量，并对该角色取逆动能，得到有效权重 \(347/12\)。费米塔单独补偿经典磁能所需的该角色树级耦合平方超过 \(141096.56\)。若将其与公开 SM 一圈交汇的正则耦合比较，所需的平方超过交汇值的 433966 倍。交汇由独立 SM 边界输入算出，味动能与该边界之间的匹配仍需同一微观作用给出。以下是书面推导和有理数复算。 [秩五交汇][cross] · [已有径向证明][radial] · [味角色][anomaly]

## 同一通量和两个迹约定

取周期一坐标、周期自旋、\(G_R=R^2(I-J/5)\)。内部体积是 \(\mathcal V=R^4/\sqrt5\)，几何质量单位是 \(1/R\)，周期一的平方 Dirac 算子除以 \(4\pi^2\) 后给出此单位的无量纲谱。固定标记路径、源的双钟和六阶扭转。五条线依次是 \((u,v,w,u,-u)\)，其中 \(u=e^{12}\)、\(v=\sqrt5\star_{G_0}u\)、\(w=-u-v\)。Hermitian 曲率是 \(2\pi\) 乘整数二形式。原带权动能矩阵是 \(W=\mathrm{diag}(66,26,17,66,66)\)，同一五线的二形式范数平方依次是 \((3,15,18,3,3)\)，其带权和为 \(1290\)。 [完整谱][heat] · [固定路径和原带权通量][hodge]

采用混合零应力来源的洛伦兹作用 \(-\operatorname{tr}(W F_{MN}F^{MN})/(2g_{8,H}^2)\)，其中 \(\operatorname{tr}\) 是五维基本迹，两个指标全缩并。经典 Jordan 势为

\[
 F=\mathcal V\,\rho_B=\frac{5160\pi^2}{\sqrt5\,g_{8,H}^2},
 \qquad \rho_B=\frac{5160\pi^2}{g_{8,H}^2R^4}.
\]

另一份已有径向证明用 \(1/(4g_{8,F}^2)\) 乘同一带权全缩并。两个作用一致时 \(g_{8,H}^2=2g_{8,F}^2\)。所有下文的四维正则电荷耦合都与这个换记无关。滚动来源提供 Einstein 动能和 Weyl 换算。它所列的经典通量见证仅用于该来源自己的检验。 [混合零应力][hodge] · [另一迹约定][radial] · [呼吸模动能][rolling]

## 驻点恒等式与减除范围

记 \(x=R/R_0\)、\(y=x^4\)、\(\sigma=\log x\)。在八维 Einstein–Hilbert 两导数截断，\(g_E=x^4g_J\)，且正则径向场为 \(\phi=\sqrt{12}M_4\sigma\)。令 \(B_f=15\cdot29/(320\sqrt5\pi^4)>0\)。每个标准模型分量的单内手征热迹给出 \(\zeta_P(-2)=-29/(20\sqrt5\pi^2)\)，每个正质量 Dirac 对只计一次。继续使用已匹配的 Jordan 减除单位，几何质量对数对 \(\log y\) 的导数为 \(-1/2\)。在同一 Einstein 作用中，\(\beta=B_f/(2R_0^4)>0\)，完整指定势为

\[
 V=\frac{Ay^2+Fy+C-\beta\log y}{y^3}.
\]

\(A\) 来自八维体积项，\(C\) 含固定和乐的有限行列式、有限 \(F^4\) 匹配及参考尺度。若用一个固定的 Einstein 减除点直接表示行列式，质量对数给 \(-3B_f/(2R_0^4)\) 乘 \(\log y\)。换算原匹配点 \(x^{-2}\mu_J\) 后，有限匹配同时贡献 \(+B_f/R_0^4\) 乘 \(\log y\)。改减除点时必须一同运行匹配系数。 [原热迹和换算][heat] · [完整径向推导及边界][radial]

以 \(D=\partial_\sigma\)。\((D+4)(D+12)/16\) 消去 \(A,C\)，在任一驻点给出

\[
 \frac34 M_4^2m_{\rm rad}^2+3V=\frac{2\beta-Fy}{y^3}.
\]

令 \(V_{\rm YM}=F/y^2\)、\(\mathcal B=2\beta/y^3\)。正能驻点用 \(H^2=V/(3M_4^2)\)，故 \(m_{\rm rad}^2/H^2=-12+4(\mathcal B-V_{\rm YM})/V\)。若 \(\mathcal B\le V_{\rm YM}\)，正能驻点的比值至多为 \(-12\)，包括恰等的情况。无对数时严格小于 \(-12\)。若两项差为正，局部径向正质量还要求 \(0<V<(\mathcal B-V_{\rm YM})/3\)。已有证明给出可独立选 \(A,C\) 时的形式极小，也给出固定 \(A,C\) 的存在判据和零质量驻点边界。\(V=0\) 时质量恒等式仍适用。 [已有径向判据][radial]

\(A,C\) 的消元适用于这两个指定半径幂次的任意有限重配。若新增独立的 Einstein 常数能量 \(\delta\)，该算子作用其上给 \(3\delta\)，且它改变绝对外曲率。对任意额外的、在同一动能近似下可写成 \(\Delta V(\sigma)\) 的势，补足量可精确记为

\[
 \left.\frac{(D+4)(D+12)}{16}\Delta V\right|_*
 =V_{\rm YM}-\mathcal B+3V_*+\tfrac34 M_4^2m_{\rm rad}^2 .
\]

这里 \(V_*\) 是完整新增后驻点的势。与加权 Hodge 检验相同，八维体积项无混合零向应力。若保持平坦、无翘曲的标记度量并满足完整静态 Einstein 方程，其余应力在每个内部单位方向都必须额外抵消 \(\rho_B\) 并给出 \(-3H_J^2/\kappa_8\) 的总混合零收缩，其中 \(H_J=x^2H\)。一个径向等式只检验均匀体积变分。 [静态混合零应力恒等式][hodge]

## 三代零模读到的正则电荷

在原交汇族，两条曲率相同的线由六阶相对和乐分开，平行稳定子是 \(T_F\simeq U(1)^4\)。原三代都来自 \(w\) 线，其味字符为 \(\pm\chi\)，其中 \(\chi(t)=t_3\) 是无迹对角李代数上的线性形式。让原味联络按源作用动力学化，且只取其经典二次作用。以 \(D_\mu=\partial_\mu-iA_\mu\) 约定曲率，并在固定 \(R\) 恢复 Einstein 外部度量。四维 Maxwell 项对常 Weyl 变换不变，四个矢量的动能型是

\[
 \frac{2\mathcal V}{g_{8,H}^2}\sum_{i=1}^5 W_{ii}t_i^2,
 \qquad \sum_i t_i=0,
\]

此处动能型即 \(-F_{\mu\nu}^2/4\) 的矩阵系数。三代读到的树级交换强度 \(g_\chi^2\) 是角色对该动能的逆型。等价地，在 \(t_3=1\) 上最小化 \(\sum W_{ii}t_i^2\)。Cauchy–Schwarz 给出其余四线的最小值 \(1/(3/66+1/26)=143/12\)。唯一的极小方向满足 \(t_j=-W_{jj}^{-1}/\sum_{i\ne3} W_{ii}^{-1}\)（\(j\ne3\)）。正则化后，只有这一方向与该角色耦合，余下三向在 \(\ker\chi\) 内。故

\[
 W_\chi=17+143/12=347/12,
 \qquad g_\chi^2=\frac{\sqrt5\,g_{8,H}^2}{2W_\chi R^4}.
\]

这个实李代数方向用于求正则场的耦合，所有电荷及周期仍由原整角色格给出。对任一基本线角色 \(t_i\)，将 \(W_\chi^{-1}\) 换为 \(W_{ii}^{-1}-(W_{ii}^{-1})^2/\sum_j W_{jj}^{-1}\) 即得同一动能下的逆型。权重 17 的线在五个基本线角色中读到最大值。把经典能和费米对数代入曲率恒等式，得

\[
 \frac{\mathcal B}{V_{\rm YM}}=\frac{29}{110080\pi^6}\frac{g_{8,H}^2}{R^4}
 =\frac{g_\chi^2}{g_{\chi,\mathrm{crit}}^2},
 \qquad g_{\chi,\mathrm{crit}}^2=\frac{55040\sqrt5\pi^6}{29W_\chi}.
\]

\(g_{\chi,\mathrm{crit}}^2\in(141096.56,141096.57)\)，相应 \(g_{\chi,\mathrm{crit}}^2/(16\pi^2)\in(893.50,893.51)\)。这排除通常弱耦合范围内由该费米对数单独实现的正能径向稳定。树级角色系数在实正则基下对整个动能求逆。原径向证明用单个权重 83 的单位荷方向，提供较低的充分强耦合诊断。 [原单方向比较][radial] · [原平行子群和荷][anomaly]

## 与同一批相位的 SM 交汇比较

两种阈值处方各有 \(\alpha_*^{-1}\in(38.65,38.68)\) 的交点，故 \(g_*^2=4\pi/\alpha_*^{-1}\in(0.32488031,0.32513249)\)。径向条件要求 \(g_\chi^2/g_*^2 > g_{\chi,\mathrm{crit}}^2/g_*^2\)，其门槛在 \((433966.36,434303.21)\)。源谱匹配只以 SM 规范零模对内部味模作恒等作用并从独立的 1 TeV 边界跑动。它没有把动力学味耦合加入这个交汇定义。固定它的 SM 输入和整个费米质量表时，改变正的 \(g_{8,H}^2\) 不改变树级味驻点或所给的一圈 SM 计算。 [原边界、谱和交汇][cross]

作一个额外的同系数检验。若使用基本迹的 \(SU(2)_L\) 生成元 \(\operatorname{tr}(T^2)=1/2\)，其八维 \(-\operatorname{tr}(F^2)/(2g_{8,2}^2)\) 在同一体积给出树级 \(g_2^2=g_{8,2}^2/\mathcal V\)。将已跑动的交汇值表达为参照 \(g_{8,*}^2=\mathcal Vg_*^2\)。这个定义不预设真实八维 SM 匹配。若公共作用确实给 \(g_{8,H}^2=g_{8,*}^2\)，则 \(\mathcal B/V_{\rm YM}\in(3.98133,3.98443)\times10^{-8}\)。任一正能驻点即有 \(m_{\rm rad}^2/H^2<-12\)。一般地，若要使费米对数大于磁能，必须有 \(g_{8,H}^2/g_{8,*}^2\) 超过 \((25097721.48,25117202.26)\) 内的门槛。该比较保留同一迹前因子、同一物理半径及源相位盒，适用于盒中已有存在性证书的全部实际零点。数值不依赖选定某个零点编号。 [原交汇适用域][cross] · [数值包围][certificate]

## 原四问的范围

Q1 得到条件性的相对匹配界，绝对规范和电弱标尺仍待从共同作用推导。Q2 中固定背景仍有三重手征核。若在四维量子化完整 \(T_F\)，已有轻谱给出非零混合弱反常 \(12\chi\)，因此上述树级读数须与具体的反常抵消或味群破缺机制一起解释。该机制可能改变动能和场表。Q3 的汤川与质子问题在此保持开放。Q4 在指定呼吸模作用上有径向必要条件。原乘积味作用还已有至少 36 个实 Cartan 负质量标量的证书，未重求和的高斯势因而有虚部。该结果与径向正质量可以并存。其他规范、物质和引力塔的实势、对数、有限匹配、动能修正与完整形状和联络方程尚待计算。原四问仍为 \(0/4\)。 [味反常][anomaly] · [已知玻色负模][gaussian] · [原四问][questions]

## 复算

在公开复算目录，用标准库 Python 运行以下命令。脚本检查固定树中七份依据的 SHA-256，在整 Cartan 基底独立求逆，并以精确有理数和 Machin 公式核对各包围及半径消元的系数。发行 ZIP 可直接通过 \(\texttt{PYTHONPATH}\) 与 \(\texttt{-m ch39-rank-five-radion-crossing-normalization}\) 运行。交汇和实际零点的存在性来自固定源证书。 [程序][script] · [结果][certificate] · [发行 ZIP](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-rank-five-radion-crossing-normalization.py | diff -u ch39-rank-five-radion-crossing-normalization.json -
~~~

[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-rank-five-radion-scale-anomaly.md
[rolling]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-radion-rolling-bounds.md
[hodge]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-weighted-hodge-torus-nec.md
[cross]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-one-loop-radial-curvature.md
[anomaly]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-rank-five-baryon-flavor-anomaly.md
[gaussian]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab9ce1fb5ab1465922bf905e537b5f092c0acb4e/experiments/ch39-omega-research/replay/ch39-filtered-cartan-gaussian.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[script]: ch39-rank-five-radion-crossing-normalization.py
[certificate]: ch39-rank-five-radion-crossing-normalization.json
