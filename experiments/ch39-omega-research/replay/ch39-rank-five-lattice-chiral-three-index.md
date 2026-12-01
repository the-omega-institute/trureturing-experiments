# 秩五双钟联络在十三格上给出三个净手征指标单位

在每轴十三站的周期格 $(\mathbb Z/13\mathbb Z)^4$ 上采样固定秩五味联络。选定物质表示 $R=\overline{\mathbf 5}_F\otimes\det W$，其中 $W$ 是 $S(U(3)\times U(2))$ 的弱基本表示，$\det W$ 是 $q=6Y=6$ 的 $e^c$ 表示。取四轴 Wilson 参考核、Wilson 参数 $r=1$、无量纲裸质量 $-1$。以标记四环面的正取向和下文的 $\Gamma$ 计，五块 overlap 指标为 $(0,0,+3,0,0)$，总指标为 $+3$，覆盖整个双钟角环面和全部十六种自旋结构。复算另在两枚指定的实际黎曼零点上排除了四条零指标线的零模。[秩五联络的固定输入 b4268ae](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [四轴十三格的固定输入 c93ba23](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-thirteen-grid-four-axis-native-flavor-index.md)

## 联络及周期链

在原周期余切基 $e^i$ 上，五条味线为 $L_u,L_v,L_w,M,M^*$，其第一陈形式依次是 $u,v,w,u,-u$，其中
$$
u=e^{12},\qquad v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34},\qquad w=-u-v.
$$
原三线的平坦项以周为单位是 $\eta_u=xe^3+ye^4$、$\eta_v=x(e^1-3e^3)+ye^3$、$\eta_w=-\eta_u-\eta_v$。新增两条的平坦项是 $\pm(\eta_u+\kappa)$，$\kappa=e^3/6+e^4/3$。双钟角由零点纵坐标 $\gamma$ 经 $(x,y)=\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\bmod\mathbb Z^2$ 给出，$\theta_D=\arccos(1-D/1734)$。超荷线的平坦项为 $\chi=(x-y)(e^3-e^4)$，在 $R$ 中乘六。味对偶同时反转每线的磁通和味平坦项，超荷项在五块上取同一个符号。[原双钟和乐](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转) · [超荷群表示](ch39-hypercharge-from-native-short-flavor-line.md) · [b4268ae 的五线输入复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py)

取保向的整周期坐标
$$
(dz_1,dz_2,dz_3,dz_4)=(e^1+e^2,e^2,e^3-e^4,e^4).
$$
其对偶切向基 $(b_i)$ 是 $(E_1,E_2-E_1,E_3,E_3+E_4)$。Wilson 核采用 $z_i$ 的坐标欧氏度量。将旧上三角磁势写进新坐标时，第 $j$ 条原点基本周期还读出半整项 $\tfrac12\sum_{i<k}(c_{\rm old})_{ik}(b_j)_i(b_j)_k$。它来自沿旧势的直边积分。保持曲率及四个原点周期和乐就确定同一个带联络线丛。六阶扭转成为 $(0,0,1/6,1/2)$，超荷成为 $(x-y)dz_3$。表中 $c_{ij}$ 和 $f$ 已含 $R$ 的味对偶及超荷，行名沿用对偶前的味线。加入自旋时将四轴的半整周数加到每行 $f$。[坐标变换、半整项和周期约定](ch39-thirteen-grid-four-axis-native-flavor-index.md#余切重标记与十三格链)

| 线 | $c_{12},c_{13},c_{14},c_{23},c_{24},c_{34}$ | $f=(f_1,f_2,f_3,f_4)$ | $\mathrm{Pf}(c)$ |
| --- | --- | --- | ---: |
| $u$ | $(-1,0,0,0,0,0)$ | $(0,1/2,5x-6y,-x-y)$ | $0$ |
| $v$ | $(0,-1,0,0,0,-3)$ | $(-x,x,9x-7y,3x-y-3/2)$ | $0$ |
| $w$ | $(1,1,0,0,0,3)$ | $(x,-x-1/2,4x-5y,-2x+2y+3/2)$ | $+3$ |
| $M$ | $(-1,0,0,0,0,0)$ | $(0,1/2,5x-6y-1/6,-x-y-1/2)$ | $0$ |
| $M^*$ | $(1,0,0,0,0,0)$ | $(0,-1/2,7x-6y+1/6,x+y+1/2)$ | $0$ |

令 $L=13$，在 $z=n/L$ 取边链，$0\le n_i<L$。曲率为 $F=-2\pi i c$。规范势写成 $\nabla=d-2\pi i(\sum_{i<j}c_{ij}z_i\,dz_j+\sum_i f_i\,dz_i)$。正向物理输运 $W_i(n)$ 的周数是
$$
t_i(n)=\frac{\sum_{j<i}c_{ji}n_j}{L^2}+\frac{f_i}{L}
-\mathbf 1_{n_i=L-1}\frac{\sum_{j>i}c_{ij}n_j}{L}.
$$
最后一项使用周期过渡函数把终点纤维送回基本盒。按 $+i,+j,-i,-j$ 绕行的任一小面给 $e^{2\pi i c_{ij}/169}$，包括跨接缝小面。平坦周数在面上精确相消。每个坐标二环面有 $169$ 个小面，主周数之和为 $c_{ij}$。取 $x=y=0$ 时，表中的六阶扭转和坐标修正照常计入，指标同样适用。

## Wilson 核的可容许性

向前协变移位为 $T_i\psi(n)=W_i(n)^{-1}\psi(n+\hat i)$。用 Pauli 矩阵取 $(\gamma_1,\gamma_2,\gamma_3,\gamma_4)=(X\otimes X,X\otimes Y,X\otimes Z,Y\otimes I)$ 及 $\Gamma=Z\otimes I=-\gamma_1\gamma_2\gamma_3\gamma_4$。令
$$
A_i=I-(T_i+T_i^*)/2,\qquad S_i=(T_i-T_i^*)/(2i),\qquad
B=-I+\sum_i A_i+i\sum_i\gamma_i S_i,\qquad H=\Gamma B.
$$
每面缺陷 $e_{ij}=\lVert[T_i,T_j]\rVert$ 等于 $\max_\ell 2|\sin(\pi c_{ij,\ell}/169)|$，其中 $\ell$ 遍历五线。不同轴的正逆移位各组合也满足同一界。利用 $A_i^2+S_i^2=2A_i$，展开 $H^2=B^*B$，同轴项与质量交项相消。对每一对轴，设 $F_i=I-T_i$，则
$$
A_iA_j=F_i^* A_j F_i/2+F_i^*[F_i,A_j]/2.
$$
第一项半正定，第二项范数至多 $e_{ij}$。加上伴随项，损失至多 $2e_{ij}$。剩余三个异轴交换子项各耗至多 $e_{ij}$，合得 $H^2\ge(1-5\sum_{i<j}e_{ij})I$。[书中四轴参考核与谱隙估计](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L522)

六面最大通量绝对值依次为 $(1,1,0,0,0,3)$，由同一条 $w$ 线达到。因此最大单面缺陷小于 $0.111479$，六面之和满足
$$
\sum_{i<j}e_{ij}\le \frac{10\pi}{169}<\frac{220}{1183}<\frac15,\qquad
H^2\succ\frac{83}{1183}I.
$$
逐面用正弦值给 $1-5\sum e_{ij}>0.070845154429$。该常数独立于双钟角和自旋。自由核的四个正弦同为零时，Wilson 标量是 $-1+2k$，其中 $k$ 为动量的 $\pi$ 分量数。故自由 overlap 只有原点一支轻锥。

## 从固定十三格得到精确整数

取 $D_{\rm ov}=I+\Gamma\operatorname{sgn}H$。对每线，设 $N=L^4$、$r_+=\dim\operatorname{Ran}\boldsymbol 1_{(0,\infty)}(H)$。令 $V=\Gamma\operatorname{sgn}H$，则 $V$ 酉且 $\Gamma V\Gamma=V^*$。非实特征值的共轭配对空间对 $\Gamma$ 和 $\operatorname{sgn}H$ 都没有迹贡献。$V=\pm I$ 的特征空间上有 $\operatorname{sgn}H=\pm\Gamma$。利用全旋量空间 $\operatorname{Tr}\Gamma=0$ 得
$$
\operatorname{ind}D_{\rm ov}
=\operatorname{Tr}(\Gamma|_{\ker D_{\rm ov}})
=-\tfrac12\operatorname{Tr}\operatorname{sgn}H=2N-r_+ .
$$

沿一轴 $i$ 二分网格时，先复制横移位 $T_j$ 到两层，再把轴 $i$ 的移位在 $0\le t\le\pi/2$ 内沿
$$
U_i(t)=
\begin{pmatrix}\cos(t)T_i&\sin(t)I\\\sin(t)T_i&-\cos(t)I\end{pmatrix}
$$
旋转。矩阵是正交层混合乘上 $\operatorname{diag}(T_i,I)$，所以与横轴移位的交换子范数保持原值。起点的第二层第 $i$ 移位为 $-I$，使该层的 $\mathrm{Re}\,B\ge I$。沿 $B$ 到 $I$ 的线段保持正实部和 $\Gamma$ 厄米性，所以这层的正谱秩等于 $\Gamma$ 的 $2N$。新增站点的秩基准刚好抵消该层的贡献。终点轴移位为 $J=\left(\begin{smallmatrix}0&I\\T_i&0\end{smallmatrix}\right)$。

记粗格关系 $T_iT_j=e^{i\theta_{ij}}T_jT_i$，则 $\theta_{ij}=-2\pi c_{ij}h_i h_j$，其中 $h_i,h_j$ 是当前轴间距，$c_{ji}=-c_{ij}$。将奇层横移位从 $T_j$ 滑移到 $e^{i\theta_{ij}/2}T_j$。途中相位取 $e^{is\theta_{ij}}$，$0\le s\le 1/2$。与 $J$ 的交换子范数是 $|e^{is\theta_{ij}}-1|$ 及 $|e^{is\theta_{ij}}-e^{i\theta_{ij}}|$ 的最大值，两者都至多为旧缺陷，因为 $|\theta_{ij}|<\pi$。横轴之间的缺陷保持原值。用半条轴边把奇层纤维识别到前一偶层时，奇层横移位相对于偶层恰乘半宽小矩形的逆输运 $e^{i\theta_{ij}/2}$。这条恒等式也适用于跨接缝矩形，故终点是同一光滑丛联络的真实边采样。反复在四轴各二分一次，得到间距 $1/(13\cdot 2^k)$ 的嵌套采样，每步保持 $2N-r_+$。[固定十三格的细分证书](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-thirteen-grid-four-axis-native-flavor-index.md#从十三格转移到同一联络的细网格)

细格端采用 David H. Adams 的 *On the continuum limit of fermionic topological charge in lattice gauge theory*。式 (2) 给 $Q=-\int\operatorname{tr}(F\wedge F)/(8\pi^2)$，式 (5) 取光滑 $SU(n)$ 联络的边平行输运，式 (15)–(16) 给 Wilson 核及同一带负号的半迹指标。正文定理和式 (17)–(18) 适用于固定有向欧氏四环面、嵌套整数周期的等距格，以及固定 $m_0\notin\{0,2,4,6,8\}$。在 $0<m_0<2$ 时其系数为 $+1$。定理的充分细阈值可依赖联络，十三格的整数由保隙细分恒等式带回。[Adams，arXiv:hep-lat/0009026v2](https://arxiv.org/pdf/hep-lat/0009026v2)

应用前可把某条线的 $f$ 连续缩到零，包括自旋的半整周数，六面界保持，故可使用周期自旋。把剩下的磁线与其对偶配对为 $L_c\oplus L_c^*$ 的 $SU(2)$ 联络。周期过渡和边输运逐项互为逆，满足定理的结构群条件。两线的 Wilson 核由反酉 $\gamma_2\gamma_4 K$ 互换，其中 $K$ 为复共轭。该反酉固定全部 $\gamma_i$ 与 $\Gamma$，送 $T_i$ 到共轭链的移位，并保持实本征值。因此两块指标相等，可把 $SU(2)$ 的结果除以二。取两个正磁场分别在 $12,34$ 平面校准手征号。磁基态在两块 $i\gamma_i\gamma_j$ 上皆取 $-1$，两者之积是 $\Gamma$，对应正手征。于是每线指标为
$$
\frac12\int c\wedge c=c_{12}c_{34}-c_{13}c_{24}+c_{14}c_{23}.
$$
味对偶改变 $c$ 的符号并保留这个二次式。原 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$ 与坐标欧氏度量在同一有向环面上给同一个拓扑指标。[连续手征的磁动能校准](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

实际有限网格有每线 $28\,561$ 站。五块 $r_+$ 依次是 $(57122,57122,57119,57122,57122)$，总计 $285607$。沿 $H(m)=\Gamma(B+(1-m)I)$ 从 $m<0$ 到 $m=1$ 时，$-H(m)$ 从负到正穿零减从正到负穿零的净数为 $+3$。正物理质量端的内矩阵实部严格为正，故每线 $r_+=2N$。各次穿越的质量和总次数仍待确定。

## 两枚实际零点与镜像界

若第 $i$ 轴的全部 $c_{ij}=0$，沿该轴 Fourier 分块，$T_i=e^{ip}$，其中 $p=2\pi(k-f_i^{\rm tot})/13$，$f_i^{\rm tot}$ 包含自旋。设 $B_0=B-i\gamma_i\sin p$ 及 $K_i=\gamma_i B_0=K_i^*$。由极分解
$$
\gamma_i D_{\rm ov}
=\gamma_i+(K_i+i\sin p)(K_i^2+\sin^2p)^{-1/2}.
$$
对单位向量取期望值，虚部的绝对值至少为 $|\sin p|/\lVert B\rVert$。因 $B=3I-\sum_j(P_j^-T_j+P_j^+T_j^*)$，$P_j^\pm=(I\pm\gamma_j)/2$，每个括号都是酉算子，$\lVert B\rVert\le7$。若 $p=\pi$，则 $\mathrm{Re}\,B\ge I$，直接保证 $D_{\rm ov}=(B+|B|)|B|^{-1}$ 可逆。故对任一给定自旋，单个自由轴 $f_i^{\rm tot}\notin\mathbb Z$ 已排除零模。由 13 为奇数，所有动量到 $\pi\mathbb Z$ 的最小距离为 $\pi d/13$，其中 $d=\operatorname{dist}(2f_i,\mathbb Z)$ 与半整自旋无关。因此若 $d>0$，$\sigma_{\min}(D_{\rm ov})\ge\sin(\pi d/13)/7$。[四轴证书的自由轴论证](ch39-thirteen-grid-four-axis-native-flavor-index.md#自由坐标方向排除两条秩二线的零模)

三条短磁线 $u,M,M^*$ 的轴 $3,4$ 均自由。表中这两个和乐对 $x,y$ 的线性部分绝对行列式分别为 $11,11,13$。其余项含自旋在内都是有理数。任意正高度至少有一个无理钟角，故两轴的周期周数不能同时为整数。这三条线在所有正高度和十六种自旋上均无 overlap 零模。对 $v$ 线，本标记有自由轴 $2$，可检验 $f_2=x$。在下列两枚实际零点，复算从两端零点计数和 Hardy $Z$ 异号重新核对高度护栏，然后逐线夹住 $d$。表内各值是无量纲 $\sigma_{\min}(D_{\rm ov})$ 的下界乘 $10^{12}$，覆盖全部十六种自旋。[正高度双钟非同时有理的证明](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

| 零点编号 | $u$，轴 3 | $v$，轴 2 | $M$，轴 3 | $M^*$，轴 3 |
| ---: | ---: | ---: | ---: | ---: |
| $99\,596$ | 14737873564 | 17016864673 | 8246598470 | 2848024287 |
| $4\,194\,321$ | 14828818350 | 17140203820 | 8155313571 | 3507363134 |

在这两枚零点上，所有有限格零模都来自 $w$ 块，手征重数为 $(3+k,k)$，其中 $k\ge0$ 待定。Wilson 核的谱隙使 overlap 的符号函数有定义。确定 $w$ 块的成对零模数还需检验 $D_{\rm ov}$ 本身。

## 对第 39 章第二问的范围

这个见证使用固定磁背景和四轴欧氏参考调节器。通量和双钟平坦项是输入。原五步调节器在 $m=139/40$ 的三物种窗中有自己的光滑通量指标公式，对同一秩五通量的 $\sum\mathrm{Pf}(c)=3$ 给出净值 $-9$，其手征号采用该证书的约定。第二问还要求在原圆弧复形与时序步进上给出完整手征规范物质的非微扰实现。完整物质的反常消去、规范协变的费米子测度、镜像消除及相互作用连续极限仍需各自的证据。原四问均开放。[五步物种窗与光滑有限盒指标](ch39-native-five-step-species-three-vs-nine.md) · [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在本目录使用 Python 和 python-flint 0.9.0 运行下列命令。程序核对两个固定输入的报告及程序摘要，复用其通量和双钟证书，并以整数覆盖五线、六面、每面 $28\,561$ 个基点，共 $856\,830$ 条小面读数。单线程 192 位 Arb 给出谱隙和相位的有向区间。JSON 中的秩由有隙几何细分与 Adams 定理确定。成功退出为 0，输入变化或任何断言失败会使复算失败。[复算程序](ch39-rank-five-lattice-chiral-three-index.py)

~~~sh
python3 -B ch39-rank-five-lattice-chiral-three-index.py
~~~
