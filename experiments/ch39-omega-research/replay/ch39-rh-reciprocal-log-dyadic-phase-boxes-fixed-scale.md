# RH 下每个倍高窗的倒对数双钟盒与固定尺度规范精度

假设经典黎曼假设（RH）。存在 \(C,c,T_0>0\)，使对每个实数 \(T\ge T_0\)、任意中心 \(p\)（允许依赖 \(T\)），在 \((x,y)\) 或 \((u,d)=(x,x-y)\) 的弧度坐标中，\((T,2T]\) 内至少有 \(cT/\log T\) 枚实际非平凡黎曼零点的纵坐标落入中心为 \(p\)、两坐标半宽均为 \(C/\log T\) 的开盒。计入解析重数，允许盒跨周期接缝。两种坐标系共用同一组算术常数。

在相邻步对 Serre 族中，取中心 \(p_*=(2\pi u_*,\pi)\)。每个充分高的倍高窗因而至少有 \(cT/\log T\) 枚计重实际零点，在固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 \(\mu_*=6.6994323374\ldots\times10^{14}\,\mathrm{GeV}\) 处保有每种表示恰好三个同手征零模、三支正逆耦合，并使逆耦合极差为 \(O(1/\log T)\)。原倍高窗证书的 \(O(1/\sqrt{\log T})\) 角尺度由此收紧，匹配的命中数下界由 \(T\) 量级变为 \(T/\log T\) 量级。算术半宽常数独立于几何交点及谱的 Lipschitz 常数。精确相位 \(u_*\)、算术估计的数值起算高度和严格等耦合的命中编号仍待确定。[原倍高窗证明][dyadic] · [固定尺度交点][crossing]

## 1. 两坐标系的频带

沿用 \(\theta_D=\arccos(1-D/1734)\)，令

$$
\nu=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244}),
\qquad
\nu'=(\nu_1,\nu_1-\nu_2).
$$

在两种坐标系中分别写 \(\phi(\gamma)=\gamma v\bmod 2\pi\)，其中 \(v=\nu\) 或 \(\nu'\)。相位 \(\phi/(2\pi)\) 就是原证书用周数表示的 \((x,y)\) 或 \((u,d)\)。对整数向量 \(k\ne0\)，记 \(H=\|k\|_\infty\)、\(\lambda=|k\cdot v|\)。这里 \(\lambda\) 是实频率的绝对值，指数和读取 \(e^{i\gamma k\cdot v}\)。

复述原频率分离的算术理由。三个 \(z_D=e^{i\theta_D}=(a_D+\sqrt{-r_D})/867\)，其中 \(a=(745,505,465)\) 且 \(r=(196664,496664,535464)\)，根取正虚部。三个有理迹 \(2a_D/867\) 都非整数，故三个相位都有无限阶。各 \(r_D\) 及其两两乘积均非平方，所以在复合域 \(F\) 上三个二次 Galois 特征非平凡且两两不同。若 \(\eta=\prod_D z_D^{b_D}=1\)，对所有 \(F/\mathbb Q\) 共轭，按第 \(D\) 个二次特征的符号取幂后再取乘积。特征正交性给出 \(z_D^{[F:\mathbb Q]b_D}=1\)，迫使每个 \(b_D=0\)。

在原坐标中，\(b=(-k_1-k_2,k_1,k_2)\)。在相邻步对坐标中，\(b=(-k_1,k_1+k_2,-k_2)\)。两种情况的 \(m=\sum_D|b_D|\le4H\)，且 \(b\ne0\)。由于 \(867 z_D^{\pm1}\) 都是代数整数，\(\alpha=867^m(\eta-1)\) 是非零代数整数。又 \([F:\mathbb Q]=f\le8\)，每个共轭的 \(\eta\) 都在单位圆上，故

$$
1\le|N_{F/\mathbb Q}\alpha|
\le 867^{mf}2^{f-1}|\eta-1|,
\qquad |\eta-1|\le|k\cdot v|.
$$

取稍宽的共同下界，且利用两个速度的 \(1\)-范数均小于 \(2\pi\)，得到

$$
\frac{1}{128\,1734^{32H}}\le\lambda<2\pi H.
\tag{1}
$$

两种速度的第一坐标同为 \(s=\theta_{724}-\theta_{244}>0\)。这个非零常数还用于下文对每一行字符求和。[原频带证明][dyadic] · [书中频率分离][frequency]

令 \(L=\log T\)，取常数 \(0<\kappa\le(128\log1734)^{-1}\)（稍后再收紧），\(K=\lfloor\kappa L\rfloor\)。对 \(0<H\le K\) 和 \(x=e^\lambda\)，(1) 给出

$$
1<x\le T^{1/4},\qquad
\lambda^{-1}\le128T^{1/4}.
\tag{2}
$$

这里 \(32\kappa\log1734\le1/4\) 且 \(2\pi\kappa<1/4\)，故这两个界同时成立。用弧度表示相位时，\(k\) 是整数 Fourier 模，\(\kappa\) 调整的是无量纲截断 \(K\)，没有额外的 \(2\pi\) 放进 \(x=e^\lambda\)。

## 2. 保留 Landau–Gonek 近幂项的频率衰减

使用 Gonek 的一致显式公式（定理 1；亦见 Milinovich 引理 4.1）。对实数 \(x,U>1\)，令 \(\langle x\rangle\) 为 \(x\) 到最近且异于自身的素数幂的距离，\(\Lambda(x)\) 在整数素数幂 \(p^j\) 上为 \(\log p\)，其余为零。计重和满足

$$
\begin{aligned}
\sum_{0<\gamma\le U}x^\rho
={}&-\frac{U}{2\pi}\Lambda(x)
+O\!\left(x\log(2xU)\log\log(3x)\right)\\
&+O\!\left(\log x\,\min(U,x/\langle x\rangle)\right)
+O\!\left(\log(2U)\min(U,1/\log x)\right).
\end{aligned}
\tag{3}
$$

各隐含常数绝对。近素数幂项只乘 \(\log x\)，这是后续求和所需的精细依赖。即使 \(x\) 本身是素数幂，也保留主项并采用排除自身的距离定义。接近 \(1\) 时仍有 \(\log\log(3x)>0\)。[Gonek，定理 1][gonek] · [Milinovich，引理 4.1][milinovich] · [Ford–Zaharescu，引理 1][ford]

在 RH 下，除以 \(x^{1/2}\) 后，左边成为真正纵坐标上的 \(\sum e^{i\lambda\gamma}\)。固定 \(U=T,2T\)，利用 \(\Lambda(x)\le\log x=\lambda\) 及近幂项中的最小值至多 \(U\)，得到

$$
\left|\sum_{0<\gamma\le U}e^{i\lambda\gamma}\right|
\le C_1 U\,\lambda e^{-\lambda/2}
+O(T^{1/8}L^2+T^{1/4}L).
\tag{4}
$$

第一项保留主项和近幂误差共同的 \(\lambda e^{-\lambda/2}\) 因子。其余两项分别用 \(x^{1/2}\le T^{1/8}\)、\(\log(2xU)\log\log(3x)=O(L^2)\)，以及 \((\log x)^{-1}\le128T^{1/4}\)、\(x^{-1/2}\le1\)。因此所有频带中的常数相同，包括频率趋近零或 \(e^\lambda\) 极靠近素数幂的情况。负频率取共轭。若采用显式公式的单侧端点表述，可从右侧非零点高度逼近固定上端，得到含上端全部重数的和。

取两个前缀和之差，正好覆盖 \((T,2T]\)。由 Riemann–von Mangoldt 公式，

$$
M(T)=N(2T)-N(T)=\frac{TL}{2\pi}+O(T)\ge\frac{TL}{4\pi}
$$

在充分大的 \(T\) 成立。定义环面经验概率测度
\(\mu_T=M(T)^{-1}\sum_{T<\gamma\le2T}\delta_{\phi(\gamma)}\)，以 \(m_k=\int e^{ik\cdot\phi}\,d\mu_T\) 记字符矩。由 (4) 存在绝对常数 \(B\ge1\)，使一致地对 \(0<H\le K\) 有

$$
|m_k|\le\frac{B}{L}\lambda e^{-\lambda/2}+R_T,
\qquad
R_T=O(T^{-7/8}L+T^{-3/4})=o(L^{-3}).
\tag{5}
$$

取 \(R_T\ge0\) 作为共同误差上界。此估计仍允许非零字符对应的真实 \(x\) 是素数幂，因此无须额外估算它距素数幂的下界。固定比例窗长度和 \(M(T)\asymp TL\) 用在 (4) 到 (5) 的归一化中。[原实纵坐标与计重约定][dyadic] · [固定频率兰道主项][landau]

## 3. 固定第二坐标后的行和

令 \(g(t)=t e^{-t/2}\)（\(t\ge0\)），有 \(g(t)\le (4/e)e^{-t/4}\)，因为 \(t e^{-t/4}\le4/e\)。对任意实数偏移 \(b\)，把 \(b\) 模 \(s\) 化为 \(r\in[0,s)\)。由两条几何级数得

$$
\begin{aligned}
\sum_{j\in\mathbb Z}g(|sj+b|)
&\le\frac4e\sum_{j\in\mathbb Z}e^{-|sj+r|/4}\\
&=\frac4e\,\frac{e^{-r/4}+e^{-(s-r)/4}}{1-e^{-s/4}}
\le D,\qquad
D=\frac{8}{e(1-e^{-s/4})}.
\end{aligned}
\tag{6}
$$

于是对每个固定 \(k_2\)，令 \(b=k_2v_2\)，截断到 \(|k_1|\le K\) 的行和仍至多 \(D\)。再沿 \(|k_2|\le K\) 求和得到

$$
\sum_{0<\|k\|_\infty\le K}g(|k\cdot v|)
\le(2K+1)D\le3DK
\quad(K\ge1).
\tag{7}
$$

两套坐标共用 \(s\) 与 \(D\)。即使非常接近垂直于 \(v\) 的整格字符很多，每行的权重和仍有统一上界。此处是 \(O(K)\) 的绝对值和，没有 \(\log K\) 或 \((\log K)^2\) 的调和因子。

## 4. Vaaler–Selberg 区间多项式与二维盒下逼近

以下给出所用一维多项式的精确构造。令 \(e(t)=e^{2\pi it}\)，\(\psi(t)=t-\lfloor t\rfloor-\tfrac12\) 于非整数，整数处取 \(\psi(t)=0\)。Vaaler 的周期锯齿逼近（*Some extremal functions in Fourier analysis*, Theorem 18, Bull. Amer. Math. Soc. (N.S.) 12 (1985), 183–216）给出

$$
\begin{aligned}
\psi_K(t)
&=-\sum_{1\le|h|\le K}\frac{W(h/(K+1))}{2\pi i h}\,e(ht),\\
W(z)&=\pi z(1-|z|)\cot(\pi z)+|z|\quad(0<|z|<1),\\
|\psi(t)-\psi_K(t)|&\le\Delta_K(t),\\
\Delta_K(t)
&=\frac1{2(K+1)}
\sum_{|h|\le K}\left(1-\frac{|h|}{K+1}\right)e(ht)
=\frac1{2(K+1)^2}\left|\sum_{j=0}^K e(jt)\right|^2 .
\end{aligned}
\tag{8}
$$

\(\Delta_K\ge0\) 为归一化 Fejér 核乘 \(1/(2(K+1))\)，均值为 \(1/(2(K+1))\)。锯齿多项式为实值且均值为零。[Vaaler，定理 18][vaaler]

在周数环面 \(\mathbb R/\mathbb Z\) 上，取实提升 \(a<b<a+1\) 的弧，长度 \(\ell=b-a\)。以 \(I(t)\) 表示弧内取 \(1\)、弧外取 \(0\)、两端取 \(1/2\) 的周期函数。直接按三个位置代入锯齿函数得

$$
I(t)=\ell+\psi(a-t)+\psi(t-b).
$$

设 \(J(t)=\ell+\psi_K(a-t)+\psi_K(t-b)\)，\(E(t)=\Delta_K(a-t)+\Delta_K(t-b)\)。由 (8)，

$$
m(t)=J(t)-E(t)\le I(t)\le M(t)=J(t)+E(t),\qquad
M\ge0,\quad M-m=2E\ge0.
$$

它们都是次数至多 \(K\) 的实三角多项式。对 Haar 概率测度，记 \(\epsilon=1/(K+1)\)，则

$$
\widehat M(0)=\ell+\epsilon,\quad
\widehat m(0)=\ell-\epsilon,\quad
\widehat{M-m}(0)=2\epsilon .
\tag{9}
$$

对目标开盒取弧度半宽 \(\delta=A/K\)，固定 \(A=8\pi\)，充分大的 \(K>8\) 使 \(\delta<\pi\)。每个坐标使用与目标同中心、弧度半宽仅 \(\delta/2\) 的内弧。转为周数后，内弧长度为 \(\ell=\delta/(2\pi)=4/K\)。内弧的两个半值端点都严格位于目标弧内。设 \(I_i,m_i,M_i\) 是两坐标的函数，\(D_i=M_i-m_i\)。在二维环面构造

$$
P=m_1 M_2+M_1 m_2-M_1 M_2
=M_1M_2-D_1M_2-M_1D_2 .
\tag{10}
$$

所有乘积均跨坐标。逐点有

$$
I_1I_2-P=
(I_1-m_1)M_2+(I_2-m_2)M_1+(M_1-I_1)(M_2-I_2)\ge0 .
$$

所以 \(P\le I_1 I_2\le \mathbf 1_{Q(p,\delta)}\)。开盒的严格边界、两个周期接缝和任意中心都由内弧安排统一覆盖。其 Fourier 支持在 \(\|k\|_\infty\le K\)，从 (9) 得到均值

$$
\widehat P(0)
=(\ell+\epsilon)^2-4\epsilon(\ell+\epsilon)
=\ell^2-2\ell\epsilon-3\epsilon^2
\ge \frac{5}{K^2}.
\tag{11}
$$

这里 \(\epsilon\le1/K=\ell/4\)。内弧造成常数比例面积损失，均值的主尺度仍为 \((\delta/\pi)^2\)。一般内弧长度固定为目标弧长度的一半时，显式误差为 \(2\ell/(K+1)+3/(K+1)^2=O(\delta/K+1/K^2)\)。

对任意频率，非负 \(M_i,D_i\) 的 Fourier 系数模分别至多其均值 \(\ell+\epsilon,2\epsilon\)。由 (10) 的跨坐标乘积，

$$
|\widehat P(k)|\le(\ell+\epsilon)^2+4\epsilon(\ell+\epsilon)
\le\frac{45}{K^2}.
\tag{12}
$$

平移仅改变系数的单位模相位。此处的全带系数统一界与均值同为 \(K^{-2}\) 量级。使用有限 Fourier 支持后，截断外没有 Fourier 尾项。

## 5. 同时选择频带与正均值

现选择

$$
0<\kappa\le\min\left\{\frac1{128\log1734},\frac1{108BD}\right\}.
\tag{13}
$$

这只取决于共同的钟速 \(s\)、频率分离以及显式公式的绝对常数。由 (5)、(7)、(11)、(12)，对任意中心，

$$
\begin{aligned}
\mu_T(Q(p,\delta))
&\ge \int P\,d\mu_T\\
&\ge \frac5{K^2}-
\frac{45}{K^2}\left(\frac{B}{L}\,3DK+\big((2K+1)^2-1\big)R_T\right)\\
&\ge\frac5{K^2}-\frac{135BD\kappa}{K^2}-405R_T.
\end{aligned}
\tag{14}
$$

第二项至多 \(5/(4K^2)\)。又 \(K\asymp L\)、\(R_T=o(L^{-3})\)，充分大 \(T\) 时 \(405R_T\le5/(4K^2)\)。故 \(\mu_T(Q(p,\delta))\ge5/(2K^2)\)。将 (14) 乘以 \(M(T)\ge TL/(4\pi)\)，

$$
\#_{\rm mult}\{\rho:T<\gamma\le2T,\ \phi(\gamma)\in Q(p,\delta)\}
\ge\frac{5TL}{8\pi K^2}
\ge\frac{5}{8\pi\kappa^2}\frac{T}{L}.
\tag{15}
$$

取 \(C=16\pi/\kappa\) 和 \(c=5/(8\pi\kappa^2)\)。当 \(L\ge2/\kappa\) 时 \(K\ge\kappa L/2\)，故 \(\delta=8\pi/K\le C/L\)。再取足够大的 \(T_0\) 使 \(K>8\) 且以上归一化及误差条件成立，就得到开盒半宽 \(C/L\) 的全部量词。区间 \((T,2T]\) 含全部共高重数。证明对实高度和随高度变化的中心一致，每种坐标系的盒独立使用同一常数。

此界的正比例常数 \(c\) 对固定 \(\kappa\) 是定值。给定两支相邻窗共享端点的情况，端点重数归属由半开窗确定。对固定长度短窗，(4) 的前缀误差可能超过窗内计数，本证明的计数分母及误差预算仅适用于倍高窗。

## 6. 固定交点的三模、正性与误差传递

复用相邻步对 Serre 交点证书给定的稳定 \(u_*\in(0,1/2)\)。固定单一自旋 \(0011\)、荷三的不可约味背景、规范零模、五个有规范迹的质量塔、1 TeV 中心输入以及一圈有限固有时处方。中心 \(p_*=(2\pi u_*,\pi)\) 的三支公共逆耦合 \(A_*\in(38,39)\)，两个物理尺度固定为本报告开头的数值。小闭盒完全位于稳定参数区，连续自对偶不可约联络与负手征消失、指标三保证每个表示的手征核为 \((3,0)\)，包括邻近差钟引入的平坦扭转。[交点构造与指数][crossing]

沿原解析稳定丛族，局部光滑识别底层丛并固定行列式度量。Hermitian–Yang–Mills 度量方程在无迹 Hermitian 端同态上的线性化是椭圆联络 Laplacian 的常数倍。不可约性消除无迹平行核，椭圆隐函数定理与正则性给出对局部实相位的 \(C^1\) 联络，并在闭小盒中使 \(C^0\) 导数有界。利用度量的正平方根光滑酉识别共同 Hilbert 空间。差钟平坦角色在小盒内有实提升。令 \(h=\|\phi-p_*\|_\infty\) 为局部弧度距离，归一化协变导数与中心之差为 \(L^2\) 至 \(L^2\) 一形式空间的有界零阶算子，范数至多 \(D_{\rm geom}h\)。

对各负手征质量塔按重数排序归一化平方能量 \(s_j(\phi)\)。共同形式域上，由协变导数三角不等式和 min–max，

$$
|\sqrt{s_j(\phi)}-\sqrt{s_j(p_*)}|\le D_{\rm geom}h .
$$

因而在足够小的盒中存在固定 \(D'>0\)，使
\(|s_j(\phi)-s_j(p_*)|\le D'h(1+s_j(p_*))\)，
\(\min(s_j(\phi),s_j(p_*))\ge s_j(p_*)/2-1/2\)。
两尺度固定时固有时端点 \(0<a<b<\infty\) 固定。在 \(\tau\in[a,b]\) 上，

$$
|e^{-\tau s_j(\phi)}-e^{-\tau s_j(p_*)}|
\le bD'e^{b/2}h(1+s_j(p_*))e^{-a s_j(p_*)/2}.
$$

右端的谱和有限，由中心在正固有时 \(a/4\) 的热迹界控制。逐塔积分 \(\tfrac12\int_a^b d\tau/\tau\) 并取一圈系数的有限线性组合，给出 \(|A_i(\phi)-A_*|\le D_A h\)。这一步只引入固定的局部几何常数 \(D_A\)。对 (15) 的命中取 \(h<C/L\)，再增大起算高度使目标盒位于稳定小盒且 \(D_A C/L<A_*\)。于是全部三支保持正性，

$$
\max_i A_i(\phi)-\min_i A_i(\phi)\le\frac{2D_A C}{\log T}.
$$

每个命中都保持同样的两个物理能标。此为条件性的模型内近交汇结果。两个固定尺度的精确等耦合、两圈规范与电弱尺度、相互作用格点的手征三代、汤川与质子稳定、引力与暗能量仍为开放问题。按原书要求从同一主联络无事后拟合的完整四问验收仍为 \(0/4\)。[局部谱连续与原倒平方根对数界][dyadic] · [原四问][book] · [四问验收][omega]

## 7. 有限复算与适用域

从 replay 目录以 Python 3、python-flint 0.9.0、192 位 Arb、单线程运行。

~~~sh
python3 -B ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.py
~~~

本次复算退出码 0，标准错误为空。含末行换行的标准输出为 970 字节，SHA-256 为 498ce94223a489c2e89388ab8db91648cd8f2634b901c77772c6d07b995c94f0。程序固定五份实际输入文件的 SHA-256，复用原交点的无限阶与虚二次域检查，以及原倍高窗的频率界、端点计数与圆周距离检查。给定历史源版本标识为 7a09d7d46 和 1747fe319，本次固定的是工作树中的实际文件字节摘要，历史提交与当前文件的同一性留待发布时核对。[原倍高窗版本][source] · [给定交点版本][crossing-source] · [复算程序][replay]

有限 Fourier 检查使用 \(K=12,24,48\)，分别构造 (8)–(10) 的实 Fourier 系数。中心弧的系数为

$$
\widehat J(h)=W(h/(K+1))\,\frac{\sin(\pi h\ell)}{\pi h},
\qquad
\widehat E(h)=\frac{1-h/(K+1)}{K+1}\cos(\pi h\ell)
\quad(1\le h\le K).
$$

验证每次的 \(K^2\widehat P(0)>5\)、全部系数模 \(<45/K^2\)，并对两轴共 \(47^2=2209\) 组点（每次）检查开盒下逼近，包括内弧端点、目标端点和周期接缝。Fejér 核用正弦商公式独立核对。一般点态下逼近由 (8)–(10) 的书面论证保证。

两种坐标分别通过 \(25,49,97\) 行带权和检查，总共 342 行，且共同的 \(D<64\)。复算两个坐标系合计 1248 个非零字符的频率分离。在 \(L=4096,16384,65536\) 以最大算术 \(\kappa_0=(128\log1734)^{-1}\) 取 \(K=4,17,68\)，复核 (2) 的两端及 (5) 两个指数衰减量（未含绝对隐含常数）小于 \(L^{-3}\)。实际使用的 \(\kappa\) 还须满足 (13)。

另以同样的两坐标速度在小高度窗口选两个固定弧度中心 \((0,\pi),(\pi/2,\pi)\)，半宽 \(2/\log T\)。五个高度边界两侧各 \(2^{-40}\) 处的计数一致。各零点球在对应窗内，逐编号圆周距离区间严格与盒边界分离。得到四窗共 110 枚零点的如下读数。

| 高度窗 | 计重数 | \((x,y)\) 第一中心 | \((x,y)\) 第二中心 | \((u,d)\) 第一中心 | \((u,d)\) 第二中心 |
| --- | ---: | --- | --- | --- | --- |
| \((16,32]\) | 3 | 无 | 无 | 无 | 无 |
| \((32,64]\) | 10 | 14 | 5 | 14 | 10 |
| \((64,128]\) | 28 | 无 | 无 | 无 | 无 |
| \((128,256]\) | 69 | 62, 70 | 49, 107 | 62 | 无 |

小高度的系数 2 是有限实例的选择，明显小于证明中的 \(C\)。有限读数中存在空盒。渐近保证依赖 RH、完整的一致显式公式和 Vaaler 定理，隐含绝对常数尚未数值化，故实际的 \(T_0\) 仍未知。[复算程序][replay] · [Arb 零点计数][flint-count] · [逐号零点定位][flint-zero]

[dyadic]: ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy.md
[crossing]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research/replay/ch39-rh-dyadic-zero-box-logarithmic-gauge-accuracy.md
[crossing-source]: https://github.com/the-omega-institute/trureturing-experiments/tree/1747fe319/experiments/ch39-omega-research/replay
[landau]: ch39-landau-ordinate-density-correction.md
[frequency]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch07-chiral-three-generations.md#thm-ou-ch07-two-clock-frequency-separation
[gonek]: https://doi.org/10.1090/conm/143/1210528
[milinovich]: https://arxiv.org/pdf/0806.0786
[ford]: https://arxiv.org/pdf/math/0405459v2
[vaaler]: https://doi.org/10.1090/S0273-0979-1985-15349-2
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[flint-count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[flint-zero]: https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.zeta_zero
[replay]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.py
