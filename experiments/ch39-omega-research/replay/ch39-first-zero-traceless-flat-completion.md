# 第一枚黎曼零点上的秩五无迹平坦补全

在指定的连续五步环面模型中，第一枚正非平凡零点给出两个等质量的额外矢量型轻子双重态，并保留七个带荷权各三个正手征零模。固定整数绕数 $(a,b)=(-905759,726773)$，用原几何周期自旋和 1 TeV 三支耦合中心值。两种一圈处方分别选取一个共同几何标尺，均在约 $5.00178632\times10^{13}\,\mathrm{GeV}$ 给出三支正逆耦合的交点。

| 处方 | 交点的 $M_{\rm KK}$（GeV） | 每个新增轻双重态的质量（TeV） |
| --- | --- | --- |
| 尖阈值 | $(1.936,1.937)\times10^{16}$ | $(18.24861,18.24862)$ |
| 有限固有时，计入全部重 Dirac 谱 | $(1.450,1.451)\times10^{16}$ | $(13.673,13.675)$ |

这里沿用题定的秩五扩展与公开实验基准。以下逐文件引用本地公开证书，复算以 SHA-256 固定读入的文件。两个题定修订标识对应本次取材的来源范围。[秩五扩展 $b4268aef$](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [公开实验基准 $c93ba236$](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research) · [本地秩五谱与边界](ch39-three-chiral-vectorlike-resonance-extension.md)

## 零点编号和有限整数搜索

令 $J_\gamma=315214903837090054196991144341761833617343424$。以精确二进有理数 $h_- = J_\gamma/2^{144}$、$h_+ = (J_\gamma+1)/2^{144}$ 作高度护栏。单线程 256 位 Arb 给出全临界带按重数计的 $N(h_-)=0$、$N(h_+)=1$。同一护栏两端的 Hardy $Z$ 分别介于 $(-3.397,-3.395)\times10^{-45}$ 和 $(3.216,3.218)\times10^{-44}$。故盒内恰有一个简单非平凡零点，且由临界线实函数的异号得到其在临界线上。护栏同时包含 Arb 的编号接口返回的 $\operatorname{Im}\rho_1$。这个有限编号证明用到全带计数和符号，适用于第一枚正零点本身。[Hardy $Z$ 源实现](ch39-four-high-magnetic-targets.py) · [FLINT 全带计数接口](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros)

用原半径平方 $867$ 壳的三条弦，不改变频率、角分支或标记。写 $\theta_d=\arccos(1-d/1734)$，以周计，取

$$
 (x,y)=\frac{\gamma_1}{2\pi}(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})
 \pmod{\mathbb Z^2},\qquad 0\le x,y<1 .
$$

两个提升的整数部分为 $(0,1)$，因此 $x\approx0.92708282782569018223$、$y\approx0.05233355538602743124$。将这整个高度护栏传过两次 $\arccos$ 之差来选整数。令 $S=10^{18}$，把 $Sx,Sy$ 各舍入到最近的整数 $X,Y$。对行基 $(1,0,X),(0,1,Y),(0,0,S)$ 做 LLL 化简，并检查三个约化行及其反号的前两坐标。该有限搜索给出固定见证

$$
 (a,b)=(-905759,726773),\qquad k=-801679,\qquad
 5.16251166498\times10^{-13}< \eta=ax+by-k <5.16251166500\times10^{-13}.
$$

最后的夹逼直接对原 Arb 相位盒计算，因而舍入近似及格约化只参与选词。$k$ 也由原相位盒验证。整系数各小于 $10^6$。这个绕数是根据轻质量目标选出的高绕数见证，没有唯一性或最小性结论，原作用也没有给出该绕数的选择律。固定绕数后，$\eta$ 是源钟联络的实际和乐，额外连续角自由度为零。[原始频率、角提升与味线联络](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

## 联络、行列式与作用

取原有向整环面 $T=\mathbb R^4/\Lambda$、周期向量 $E_i$、余标架 $e^i$ 与 $G_0=I-\mathbf1\mathbf1^{\mathsf T}/5$。令
$u=e^{12}$、$v=\sqrt5\,\star_{G_0}u=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}$、$w=-u-v$。
用 $L_K^0$ 表示严格上三角磁势规范中的曲率 $F=-2\pi iK$ 的线，平坦一形式取零。原三味线在该规范中加 $-2\pi i\eta_K$，其中
$\eta_u=xe^3+ye^4$、$\eta_v=x(e^1-3e^3)+ye^3$、$\eta_w=-\eta_u-\eta_v$。
标准模型仍由标记中指定的原短线读取 $\chi=(x-y)\ell$，其中 $d=E_3-E_4$、$\ell=e^3-e^4$。新增短线后，原线的身份随标记给定。[原短线导出的超荷联络及商群表示](ch39-hypercharge-from-native-short-flavor-line.md)

令 $\sigma=e^3+e^4$、$p=aE_3+bE_4$。整线性映射

$$
 P=3d\otimes\ell+p\otimes\sigma
$$

将 $\Lambda$ 送入自身，且像在 $\ker u$ 中。因此 $P$ 定义整环面自同态，$P^*u=0$。$\ker u$ 上任何基点处，原 $u$ 线在周期 $n\in\langle E_3,E_4\rangle$ 上的和乐为 $\exp(2\pi i\eta_u(n))$。用柱面连接两个基点时，曲率面元含切向 $n$，积分为零。拉回联络在周期 $h\in\Lambda$ 上的和乐就是原线在 $Ph$ 上的和乐。因此 $P^*L_u$ 带平坦联络，角色为

$$
  f_1e^3+f_2e^4=3(x-y)\ell+(ax+by)\sigma\pmod{\Lambda^*}.
$$

这给出所需 $f=3Dz+(\eta,\eta)$，其中 $z=(x,y)^{\mathsf T}$、$D=\bigl(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\bigr)$，并把同一份带联络平坦线 $\mathcal F_f=P^*L_u$ 送给两条新增线

$$
 M_+=L_u^0\otimes\mathcal F_f,\qquad M_-=L_{-u}^0\otimes\mathcal F_f .
$$

因 $2f$ 非零模整数，这两条线在本见证中并非带联络对偶。源扩展的新增对原来具有总平坦角色零。替换后总增量为 $2\widehat f$，其中 $\widehat f=f_1e^3+f_2e^4$ 是同一实提升。把原 $w$ 线的平坦项改为 $\eta_w-2\widehat f$。五条线的磁势和周期过渡函数在行列式上分别相加、相乘，净曲率形式与净平坦一形式均准确为零。角提升改变时，各线的变化为整角色，其规范变换乘积为一。于是行列式具有平凡联络。用 $c_1(L_K)=K$ 的约定，$c_1(E')=0$，且
$\operatorname{ch}_2(E')=\frac12\sum_K K\wedge K=3e^{1234}$，故 $c_2(E')=-3e^{1234}=c_2(E)$。[原通量与整形基](ch39-native-three-flavor-flux-orbits-kinetic-gap.md)

满秩磁线的平坦平移等谱性适用于任意平坦角色。对常曲率 $-2\pi iK$ 的带联络线 $\mathcal L$，设 $t_h$ 为按 $h\in\mathbb R^4$ 的平移。将 $t_h^*\mathcal L$ 与 $\mathcal L$ 比较，沿周期 $n$ 的和乐比为 $\exp(2\pi iK(h,n))$。这由两条平行回路间的平行四边形及曲率积分得到。满秩时 $h\mapsto K(h,\cdot)$ 是实线性同构，故任一平坦角色都可通过此法得到。平移是原度量的定向等距，提升到固定的任一种自旋结构时保持其周期角色及手征分解。拉回结合带联络同构给出两个手征块的酉等价，保留全部质量、重数、两手征核和指标。将 $K$ 取为 $\epsilon w$ 即同时覆盖味基本和对偶，还覆盖作用在该线上的平坦超荷角色。

味动能沿用 $17I+C^2$。十个原标记可缩 Wilson 方格只读曲率。五条线读数 $C=(7,3,0,7,7)$ 给权重 $(66,26,17,66,66)$。$T(-u)=T(u)$、$T(v)=-5T(u)$、$T(w)=-4T(u)$，故 $3\cdot66-5\cdot26-4\cdot17=0$，应力逐点为零。固定路径的首变分也沿用原证明。过滤器在单位根处的一阶角导数为零，滤波变分的对角读数消失，非对角变分与背景对角曲率的迹为零。其余曲率变分经分部积分消失，因为 $(17I+C^2)\star\mathcal F$ 协变闭。中心超荷联络平坦，按曲率二次的规范作用给零首变分和零应力。[秩五动能与经典驻点](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [任意规范联络方向的原变分](ch39-native-plaquette-finite-wilson-flavor-kinetic.md#任意规范联络方向的首变分)

## 磁边界、手征和全谱隙

在覆盖空间用 $A_K/(2\pi)=\sum_{i<j}K_{ij}X_i\,dX_j+\widehat\eta$、$\nabla=d-iA_K$。沿 $n$ 平移，截面过渡因子为 $\exp(2\pi i\sum_{i<j}K_{ij}n_i X_j)$，再乘固定自旋角色 $\exp(2\pi i s(n))$。当 $n\in\ker K$ 时，从路径积分减去磁过渡相位，磁项剩 $\frac12\sum_{i<j}K_{ij}n_in_j$ 周。对 $+u,-u$ 两种曲率，$E_3,E_4$ 周期上的磁项均为零。对 $v$ 的饱和基 $(E_1-E_2,3E_1+E_3+E_4)$，两磁项为 $(0,3/2)$， 第二周期的磁符号为 $-1$，在味对偶上仍为 $-1$。$\ell$ 在这两周期上为零。交点计算采用原证书的周期自旋 $s(E_i)=0$。这里的 $-1$ 来自磁过渡相位。短、长磁零格均有整单模补基，分别用 $(E_1,E_2)$、$(E_1,E_3)$，横向磁通为 $\pm1$，每个磁基态 Fourier 扇区贡献一个 Dirac 层。[原复算的磁零格与自旋角色](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

对表示 $Q,U,D,L,E,N$ 写 $(q,\epsilon)=(6Y,\text{味符号})$，依次为 $(1,+1),(-4,-1),(2,-1),(-3,+1),(6,-1),(0,-1)$，其中 $N$ 可选。用 $\delta=x-y$。在周期自旋下，原短线角为 $(\epsilon x+q\delta,\epsilon y-q\delta)$，原长线角为 $\epsilon(x,y+1/2)$。两条新增线的角分别从 $\epsilon u,\epsilon(-u)$ 的实际过渡函数计算，结果同为

$$
 ( (3\epsilon+q)\delta+\epsilon\eta,\;-(3\epsilon+q)\delta+\epsilon\eta ).
$$

味对偶反转平坦角色的符号。曲率 $-u$ 自身不反转该角色，因为 $M_-$ 也张量了 $\mathcal F_f$。对 $L$ 有 $r=\epsilon q=-3$，反对角项逐线抵消，留下 $(\eta,\eta)$。原短线的倒 Gram 为 $G_u=\frac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)$，故每条新增线在中心动量的 $E=m^2/M_{\rm KK}^2=(10/3)\eta^2>0$。相反磁场交换横向磁基态的自旋极化，平方谱相同。正谱的两个内手征块配对，因此每条线给一个完整四维 Dirac 双重态，每个双重态的两个弱权仍按原表示迹计数。[原表示、谱与 Dirac 重数](ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱)

在第一零点的整个护栏上，Arb 验证三类秩二线的每组相位至少有一坐标非半整数，故加上任一原自旋半整角色仍不能使两个动量同时为零。满秩 $w$ 线的两个同号磁强度绝对值为 $\sqrt3,\sqrt{15}$，同时反号也给相同的手征指标。反手征块有 $D_{\rm int}^2\ge4\pi\sqrt3$，由指标 $3$ 得核 $(3,0)$。因此在此编号上七权各有 $(3,0)$，这个核结论覆盖全部 16 种自旋。下列轻质量和谱隙仅采用原周期自旋。由于新增 $L$ 的有效角沿对角线，只凭原双钟非扭点性不能把新增 $L$ 的非零质量推广到全部正高度。[满秩线的指标与手征块](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数)

定义 $M_{\rm KK}=2\pi M$，$E=D_{\rm int}^2/(4\pi^2)$。下表是在相位加整数动量之后，Landau 磁基态分支的最小 $E$ 的近似读数。对于新增 $L$ 一栏，已经剔除各自的最轻动量。长线倒格为 $G_v=\bigl(\begin{smallmatrix}2&-1\\-1&2/3\end{smallmatrix}\bigr)$。两套倒格均 $\succeq I/8$，故将角取中心提升后，$[-4,4]^2$ 外的每个整数动量均给 $E>81/32$。表中各最小值由 81 个点的向外区间给出，正磁激发满足 $E\ge\sqrt3/\pi>1/2$。全带荷正谱去掉两轻模后统一满足 $E>3/100$，所以交点处这部分谱的质量超过 $2.5\times10^{15}\,\mathrm{GeV}$。可选中性 $N$ 的重谱满足 $E>0.008$，其三个 Dynkin 指标均为零。[原倒 Gram 与磁升降步长](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

| 表示 | 原 $u$ | 原 $v$ | 新增 $+u$、$-u$ 各线 |
| --- | ---: | ---: | ---: |
| $Q$ | 0.07094792 | 0.07895218 | 0.49799619 |
| $U$ | 0.38119364 | 0.07895218 | 0.03037861 |
| $D$ | 0.07094792 | 0.07895218 | 0.03137549 |
| $L$ | 0.19644988 | 0.07895218 | 1.33333333 |
| $E$ | 0.19394562 | 0.07895218 | 0.28237941 |
| $N$ | 0.00819694 | 0.07895218 | 0.28237941 |

## 一圈两方程与有限固有时余量

固定 $\mu_0=10^3\,\mathrm{GeV}$，以 $g=(0.467453,0.63811,1.0583)$ 取 $A_i^0=4\pi/g_i^2$。$g_1$ 为 GUT 归一化。用 $t=\log(\mu/\mu_0)$、$b=(41/10,-19/6,-7)$，新增每个轻 Dirac 双重态的 $b^L=(2/5,2/3,0)$。记 $D_{ij}=A_i-A_j$、$b_{ij}=b_i-b_j$，并以 $W$ 表示两轻模的阈值权重之和。单模选用 $W_{\rm sh}=[\log(\mu/m)]_+$ 或

$$
 W_{\rm pt}=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-sm^2}\frac{ds}{s}
 =\frac12\bigl(E_1(m^2/\mu^2)-E_1(m^2/\mu_0^2)\bigr).
$$

这里 $E_1(z)=\int_z^\infty e^{-r}\,dr/r$。令 $H_i$ 为除两轻模和已计入基线的三代手征零模外的完整重谱余量。于是实际两支差为

$$
\begin{aligned}
 D_{12}&=D_{12}^0-\frac{b_{12}}{2\pi}t+\frac{2}{15\pi}W+H_1-H_2,\\
 D_{23}&=D_{23}^0-\frac{b_{23}}{2\pi}t-\frac{1}{3\pi}W+H_2-H_3.
\end{aligned}
$$

记 $J=b_{23}D_{12}-b_{12}D_{23}$ 及 $F=D_{23}+(5/44)J$。线性变换可逆，因为 $b_{23}=23/6\ne0$。在 $J$ 中，轻模贡献为 $44W/(15\pi)$。在 $F$ 中轻模逐个抵消。取 $W_*=-15\pi J_0/44\approx43.46311401531$、$t_*=(2\pi D_{23}^0-2W_*/3)/b_{23}\approx24.63564604294947$。这使 $F=-b_{23}(t-t_*)/(2\pi)$ 加重谱余量。尖阈方案在表列矩形内 $H_i=0$，直接代入 $m=\mu_0\exp(t_*-W_*/2)$、$M_{\rm KK}=m/(\sqrt{10/3}\eta)$ 同时使两方程为零。[1 TeV 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [有限窗的边界与表示归一化](ch39-global-finite-energy-dirac-threshold-window.md#有限一圈方案和共同低能匹配)

有限固有时中令 $\tau=sM_{\rm KK}^2$、$A=(M_{\rm KK}/\mu)^2$。在两个表列 $M_{\rm KK}$ 窗的闭包及 $|t-t_*|\le10^{-8}$ 上，$A>10^4$。先控制每个表示在 $\tau=1$ 的单手征热迹。四条秩二线各有二维动量和，因 $G_u,G_v\succeq I/8$，移位角取中心提升后，非零整数索引满足 $|n+\alpha|\ge |n|/2$。每个一维格和至多 $1+\sqrt{32\pi}<12$，由单调高斯积分界得到。横向磁因子由基态一份和每级至多两份给出 $1+2/(e^{1/2}-1)<5$。满秩线至多有三份轨道基态、四重自旋和两组步长 $>1/2$ 的磁振子，迹小于 $12/(1-e^{-1/2})^2<80$。因此去掉手征零模和两轻模后，每个带荷表示的热迹在 $\tau=1$ 小于 $4\cdot144\cdot5+80<3000$。

由于被保留的每个重谱 $E>3/100$，在 $\tau\ge1$ 的重谱迹小于 $3000e^{-3(\tau-1)/100}$。每支的五表示 Dynkin 指标之和为 2。用 $1/\tau\le1/A$ 并向上积分到无穷，得到一致绝对界

$$
 |H_i|\le \frac{2\cdot 3000}{3\pi(3/100)A}\exp[-(3/100)(A-1)]
 < 1.13\times10^{-130}.
$$

同一可积包络保证完整重谱跑动在所用闭矩形上连续。复算用这个上界夹住 $J$ 和 $F$ 的重谱余量。$F$ 在两张 $t$ 面分别为正、负。对固有时处方，$J$ 在低 $M_{\rm KK}$ 面大于 $9\times10^{-4}$，在高面小于 $-3\times10^{-4}$。尖阈处方对应为 $J>10^{-4}$ 和 $J<-8\times10^{-4}$。面上数值利用单模 $W$ 随 $\mu$ 增、随 $m$ 减作有向区间。Poincaré–Miranda 定理给固有时的内点共同零。具体可用 Brouwer 不动点定理，将 $(t,M_{m KK})+(F,J)$ 按坐标投影回矩形。每一面的符号迫使不动点在内部，进而有 $F=J=0$。由 $F=J=0$ 得两个原方程同时成立。由 $F$ 的重谱界，在此矩形内任何固有时交点均满足 $|t-t_*|<10^{-127}$。用 $J=0$ 和 $W$ 的单调性夹逼公共轻质量，得到表中区间。三支共同逆耦合由 $A_3=A_3^0+7t/(2\pi)+H_3$ 给出，落在 $(38.66617877,38.66617881)$。[原完整热谱窗](ch39-global-finite-energy-dirac-threshold-window.md)

## 范围和重放

结论采用未破缺标准模型的一圈费米塔，保留源处方的 1 TeV 固定匹配、原五步标记和最小 Dirac 耦合。实空间几何尺度仍由交点条件选定，两种处方的选定值各自有效。四维 Yukawa 分裂、量子物质对背景的回馈、不同的低能重新匹配或额外反项及更高圈跑动仍待计算。原 §33.9 的同一主联络阈值闭合、四维格点外尔谱与三代、汤川及重子算符、洛伦兹引力与绝对尺度四问仍开放。[原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [格点外尔谱的独立条件](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45)

在本目录用 Python 和 python-flint 0.9.0 运行，保持断言启用。脚本重放编号、整词、磁性符号、谱隙、两方程的符号界和正逆耦合界。联络同构、手征配对、热迹包络和共同零点存在性由上文证明。[复算程序](ch39-first-zero-traceless-flat-completion.py)

~~~sh
python3 -B ch39-first-zero-traceless-flat-completion.py
~~~
