# 单轨道手征接触的秩界与实际零点磁输运

在固定提交 \(\texttt{7badc8183762}\) 的三次锁定 Higgs 构型中，取轨道 \(O=\{6,7,8\}\) 上的一次手征接触。对每个固定的物理颜色和电荷配对分量，任意分别保持几何 \(C_3\) 的两腿传播都给出秩至多一的轻场交叉块。这个界在有限高斯作用的精确重模消元下成立，只要全部左右交叉块经过该单一通道，且联合重块在所取谱参数处可逆。首枚实际正零点的原单位幅磁跳跃产生跨谱带条目，同时达到秩一。以下用书面线性代数、精确代数及 Arb 外向区间区分三项证据。[固定构型及前作](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md) · [程序](ch39-single-orbit-chiral-rank.py) · [证书](ch39-single-orbit-chiral-rank.json)

## 真空、对偶与一次接触

使用前作的接地站号、\(R e_{(x,y,z)}=e_{(y,z,x)}\)、\(\omega=e^{2\pi i/3}\) 和 \(C_q=\frac13\sum_{k=0}^2\omega^{-qk}R^k\)。固定轻空间 \(V_\ell=\operatorname{span}_{\mathbb C}(f_{11,1},f_{17,1},f_{19,1})\)，三条线都带几何特征标 \(\chi_1(R)=\omega\)。令 \(x=f_{19,1}\)、\(y=f_{19,0}\)。真空取 \(X(s)=v\,x_sP_C\)、\(Y(s)=v\,y_sQ_C\)，并取假定的非零弱凝聚 \(h(s)\propto\bar x_s e_5\)。在 \(O\) 上 \(x=(1,\omega^2,\omega)\)、\(y=-5\)，且 \(x\) 在 \(O\) 外为零。前两条轻线在 \(O\) 上均为零。

按前作的高能规范完成，固定分量上的上型 \(Q u^c\) 接触含站点因子 \(\bar x_s y_s\bar x_s\)，下型 \(Q d^c\) 和带电轻子 \(e e^c\) 接触含 \(y_s x_s\)。因为 \(\bar x_s^2=x_s\) 在 \(O\) 上成立，两式都是 \(w_s=-5x_s\)。凝聚尺度、规范和旋量收缩及整体顶角系数可作为固定分量的共同因子 \(\lambda\) 提出。弱破缺后的残余 \(F_{\rm em}\) 指数在 \(u,u^c\) 上为 \((1,2)\)，在 \(d,d^c\) 上为 \((2,1)\)，在 \(e,e^c\) 上为 \((1,2)\)。各对的总指数为零。这里的 \(\chi_1\) 是共用的几何指数，\(F_{\rm em}\) 还含规范作用。[谱线、局部顶角和残余群](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md)

两个场是左手 Weyl 场。扣除旋量收缩后，世代矩阵来自复双线性形式 \(B_w(u,v)=\sum_s w_s u_s v_s\)。对应映射的靶是第一条腿的复线性对偶 \(V_L^\vee\)，定义为 \((R\lambda)(u)=\lambda(R^{-1}u)\)。几何特征标在对偶上为 \(\chi_2\)。在固定轮廓前，站点求和是 \(V_L\otimes V_R\otimes\chi_1\to\mathbb C\) 的不变三线性收缩，也可写为 \(V_R\otimes\chi_1\to V_L^\vee\)。三项指数为 \(1+1+1\equiv0\)，后一个映射的源、靶同为 \(\chi_2\)。因此站点和中两条费米子轮廓都取原值。若改用四分量场记号，电荷共轭须同时改写右手腿的表示。传播矩阵按该腿实际进入双线性形式的表示取值。

设 \(T_L,T_R\) 为各自的复线性传播，满足 \(RT_X=T_XR\)，允许在完整壳空间内混合所有同特征标的线。限制映射 \(r_O\) 与 \(R\) 交换。轨道上的三站置换表示中，\(\chi_1\) 恰有一条线，且由 \(x|_O\) 张成，所以存在复线性泛函 \(\ell_X\) 使 \(r_OT_Xu=x|_O\,\ell_X(u)\)。于是
\[
 B_{\mathrm{eff}}(u,v)=\lambda\sum_{s\in O}(-5x_s)x_s^2\,\ell_L(u)\ell_R(v)
                      =-15\lambda\,\ell_L(u)\ell_R(v).
\]
两腿各取恒等时，未归一矩阵为 \(\lambda\operatorname{diag}(0,0,-15)\)，因此界可达到。另一种证明是直接把双线性形式分解过轨道上的两条一维限制像。这个证明同样覆盖任意仅作用于这两个限制像的轨道内线性核。三条外部轻线可以有不同系数，且传播无需保持中性的三个素数带。

## 有限高斯作用的精确消元

固定谱参数 \(z\)。在一个配对分量的高斯核中用 \(L,R\) 标记两个传播块，每块进一步分成保留的轻坐标 \(\ell\) 和待消的重坐标 \(h\)。兼容手征或 Nambu 写法下，将交叉块写成
\[
 K=\begin{pmatrix} A&g u v\\ t w \xi&B\end{pmatrix}.
\]
这里 \(A,B\) 是两条裸腿，\(u,w\) 为列，\(v,\xi\) 为行。反向块可由物理作用的共轭关系确定，证明容许任意给定的这一个反向因子。要求**整块** \(K_{LR}\) 与 \(K_{RL}\) 都满足所列分解，包含与待消重坐标的耦合。若重费米子本身提供另一条连接两裸腿的交叉项，它必须计入这个前提。前作的满秩重质量本身不能用作该前提的证据。

先设裸重块 \(A_h=A_{hh}\)、\(B_h=B_{hh}\) 可逆。以重行和重列对轻行和轻列做消元，Schur 补保持不变。两裸腿的轻重项由此归零，向前交叉项的两个轻因子变为
\[
 \widehat u=u_\ell-A_{\ell h}A_h^{-1}u_h,\qquad
 \widehat v=v_\ell-v_h B_h^{-1}B_{h\ell}.
\]
重因子保持原值。令 \(\alpha=\xi_h A_h^{-1}u_h\)、\(\beta=v_h B_h^{-1}w_h\)。联合重块 \(D=\begin{pmatrix}A_h&g u_h v_h\\ t w_h \xi_h&B_h\end{pmatrix}\) 的行列式为 \(\det A_h\det B_h(1-gt\alpha\beta)\)，来自一次秩一行列式引理。求 \(D\binom{X}{Y}=\binom{u_h}{0}\) 得 \(Y=-t B_h^{-1}w_h \xi_h X\) 和 \((1-gt\alpha\beta)\xi_h X=\alpha\)。因此 \({v_h(D^{-1})_{RL}u_h=-t\alpha\beta/(1-gt\alpha\beta)}\)，向前交叉 Schur 块精确为
\[
 (K_{\mathrm{eff}})_{LR}=
 \left(g+\frac{g^2t\alpha\beta}{1-gt\alpha\beta}\right)\widehat u\,\widehat v
 =\frac{g}{1-gt\alpha\beta}\widehat u\,\widehat v.
\]
反向块交换两腿后同理。公式把经过同一接触的任意次数往返合入标量，且不要求级数收敛。裸重块奇异而 \(D\) 可逆时，给 \(A_h,B_h\) 加趋零的 \(\varepsilon I\)，避开使裸块奇异的有限集合。\(D\) 的可逆性在邻域中保持，所有二阶子式由连续性仍为零。联合重块奇异处须使用全核或另一个合法的消元划分。若某个子块有有限解析延拓，消失的子式同样延拓到该点。

秩界描述每个有限 \(z\) 的交叉矩阵。全谱极点由完整传播子的逆决定。联合重块可逆的区域有 \(\det K(z)=\det D(z)\det K_{\mathrm{eff}}(z)\)，其中保留的同侧块也参与极点方程。一个代数例子取 \(K(z)=zI_4-\begin{pmatrix}D_0&J\\J&D_0\end{pmatrix}\)，\(D_0=\operatorname{diag}(0,4)\)，\(J\) 为二阶全一矩阵。连通的交叉块秩一，完整谱仍有 \(3\pm\sqrt5,1\pm\sqrt5\) 四个不同的非零极点，由两个交换奇偶块 \(D_0\pm J\) 给出。此例是有限谱核，物理质量需要相应作用的色散关系、留数和态的识别。若另有常数 Dirac 质量及可逆正定动能的标准形式，正则归一保持该质量的秩，一条通道最多给一个非零 Dirac 奇异值。

## 其他接触、求和与环

- 同一 \(O\) 上任意多个局部轮廓，若共用每个端点的传播和进入该轨道的一维像，合计仍经过同一对泛函。只依赖这个真空的同站带荷权若仍支撑在 \(O\)，也适用此界。
- 若不同接触到达可区分的端点泛函，例如采用其他轨道或独立传播，\(m\) 条可用通道给出 \(M=U C V\)，其中 \(U\) 有 \(m\) 列、\(V\) 有 \(m\) 行，故秩至多 \(m\)。三乘三满秩至少需要三条独立通道。恰有三条时，两端的泛函各须张成三维且 \(C\) 可逆。三条就够的几何例子是在现有权外加入 \(\bar f_{11,1}^{\,2}\) 与 \(\bar f_{17,1}^{\,2}\)。两者均带 \(\chi_1\)，在恒等腿上分别给相应谱带的未归一条目 \(6\)，三轮廓合计为 \(\operatorname{diag}(6,6,-15)\)。这两项的规范完成和动力学系数仍需从作用推出。每个权单独作用在互不相交的轻支撑上，故这个例子只解决满秩的代数下限。
- 精确高斯消元涵盖共享同一通道的往返传播。含相互作用的环图或对背景的积分需核对其外部因子是否全程共线。对内部频率、站点或通道指标求和能累加不同的外积。一般的 \(C_3\) Ward 恒等式允许在同一特征标的三重外部空间内任意混合。若主张相互作用后或真空平均后仍有该界，需要证明整个交叉自能在固定外部谱参数下仍通过一条线。

## 首枚实际正零点的跨带条目

按原有向单位幅图，令 \(H_{ji}=U^aV^b(u+iv\sqrt3)/\sqrt{u^2+3v^2}\)，其中 \((a,b,(u,v))\) 是 \(i\to j\) 的原边数据。这里的 \(v\) 是 Berry 整数。删去极点后，\(H\) 仍与 \(R\) 交换。用零初相和 \(\theta_d=\arccos(1-d/1734)\)，取 \(U=e^{i(\theta_{724}-\theta_{244})\gamma_1}\)、\(V=e^{i(\theta_{804}-\theta_{244})\gamma_1}\)。选行腿 \(T_L=H\)、列腿 \(T_R=I\)。这是指定的单跳传播检验，无拟合参数。证书核对所有有向边的旋转协变性并重算 \(f_{p,1}\)。对跨带 \(11,19\) 条目有精确式
\[
 (H f_{11,1})_6=i\left(\frac{29 U}{\sqrt{301}}
                        -\frac{67 V}{\sqrt{1591}}-\frac{2}{\sqrt{17329}}\right),
 \qquad Y_{11,19}=-15(H f_{11,1})_6.
\]
Arb 在 \(14,15\) 分别计得零点数 \(0,1\)，并包围 \(\gamma_1\) 及整个接触和。省去 \(\lambda\) 的未归一条目满足
\[
 \Re Y_{11,19}\in[-19.226045976463,-19.226045976462],\qquad
 \Im Y_{11,19}\in[1.586709346144,1.586709346145].
\]
其余两列精确为零，故这个见证的矩阵秩恰为一。它也补充了前作的磁泄漏证人，直接给出进入另一条轻线所参与顶角的跨带项。存在跨带条目仍允许静态秩一在每个质量平方部门留下二维简并核。完整 CKM 矩阵中的简并基选择没有唯一性，三代 Jarlskog 质量交换子行列式为零，因为两个秩一矩阵的交换子秩至多二。此处仅核对一个明定的传播选择。[单位幅图与 Berry 约定](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.md) · [原两钟矩阵源码](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [实际零点钟](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md)

## 对原第二问与第三问的范围

第二问的三条几何轻线沿用固定自由 Wilson–overlap 输入。一次接触的秩界适用于这个指定轻空间及上述裸腿时的交叉核。相互作用域上的 Weyl 测度、三代选择和完整轻极点仍待同一作用推出。第三问得到两项结论，原单接触可以在允许的磁输运下出现跨带矩阵元，且单通道高斯作用的静态轻味块不能提供三项非零质量奇异值。仍须由同一微观作用确定其足够多的独立交叉通道或其他有效机制、固定物理极点和味参数，并验证物理量子真空的重子选择定则。第一问与第四问在此构造中的共同导出仍开放。[原四问研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/README.md#统一问题研究图谱)

## 复算

在此复算目录或复算包解压根目录运行。执行使用 Python 3.12.13、SymPy 1.14.0 和 python-flint 0.9.0，Arb 精度为 192 位。脚本校验固定图源码的 SHA-256，独立生成坐标作用和轮廓，先精确计算原顶角与三条通道的检查例，再对实际零点向外取界，并用有理数核对联合重块可逆的两种高斯例子，其中一种的两裸重块均奇异。

~~~sh
python3 -B ch39-single-orbit-chiral-rank.py | diff -u ch39-single-orbit-chiral-rank.json -
~~~
