# 原生五点 Serre 轨道在原点损失三单位荷

固定原生五步度量 \(G_0\)、五角星主极化及对称 theta 线丛。在指定原生轨道 \(Z(t)=\{tR^jv_1\}_{j=0}^4\) 上，稳定秩二 Serre 丛的 Hermitian–Einstein 联络有唯一的 Donaldson–Uhlenbeck 极限
\[
\bigl(A_{\rm flat}(P_1\oplus P_1^{-1}),\ 3[0]\bigr).
\]
在原整基的每个周期上，\(P_1\) 的酉和乐为 \(\zeta=e^{2\pi i/5}\)。极限余荷为 \(0\)，原点集中荷为 \(3\)，原点纤维权为 \((0,0)\)。荷二构造中确有符合单单位原点损失所需固定点角色的稳定丛。这个原生族的相对 Serre 扩张和实际度量上的斜率半稳定性决定其极限。本文研究这个指定族的紧化点，原书四问按无事后拟合的共同主联络标准仍为 \(0/4\)。[原生度量与物理取向][source] · [原数据复算][source-py] · [固定实验树的连续荷三输入][earlier] · [原书 §33.9][book] · [《Omega 统一》第十五章][omega]

## 1. 原生族和等变约定

取 \(A=\mathbb R^4/\mathbb Z^4\)，\(v_i=e_i\)（\(1\le i\le4\)），\(v_5=-\sum_i e_i\)，\(R v_i=v_{i+1}\)。取 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 及 \(f=(0,1,-1,0,1,0)\)，以 \(f\) 在反物理取向的自对偶部分归一得到 Kähler 形式 \(\omega\)。在此复取向中 \(f^2=2\)。以下 \(c_2\) 按复取向积分，等于指定物理取向的自对偶荷。用 \(\chi(R)=\zeta\) 记字符，编记 \(w\) 表示 \(\chi^w\)。截面约定为 \((R\sigma)(z)=\Phi_R\sigma(R^{-1}z)\)，切权为 \(1,3\)，函数权分别为 \(4,2\)，自然 \(K_A\) 权为 \(1\)。[原生 Serre 轨道 §1–5][orbit] · [968d192c8，§2][moduli]

令 \(p=(-4,-3,-2,-1)/5\)，\(p_j=jp\bmod\mathbb Z^4\)（\(j\bmod5\)）。\(L_0\) 是 \(f\) 类唯一循环不变的对称线丛，初始提升在原点权为零。其在 \(p_j\) 的权是 \(w_j=3j^2\bmod5\)，且 \(H^0(L_0^2)\) 恰含 \(0,1,3,4\) 四权。自由轨道的五点取值为正则表示，故用自然 \(K_A\) 的 Serre 对偶时，原提升下的 Ext 线权为 \(-(2+1)=2\bmod5\)。设 \(L=L_0\otimes\chi\)，从而 \(0\to L^{-1}\to E_t\to LI_{Z(t)}\to0\) 的类不变。两端的提升互逆，行列式平凡。\(E_t\) 在每个 \(p_j\) 的纤维权为 \(\pm(1+w_j)\)。[纤维与取值字符][characters] · [968d192c8，§2 和 §4][moduli]

相位证书 ff182336f 给出实区间 \(0<t<1\) 上任四点取值同构，且没有 theta 平移包含全轨道。局部计算使用 \(v_1\) 方向的全纯参数圆盘 \(\Delta\)。旧证书中的四点行列式与五张不变 theta 的取值沿该参数全纯，且在实开区间非零。缩小圆盘后，这些量在整个 \(\Delta^*=\Delta\setminus\{0\}\) 非零。旧证书的稳定性判据遂在 \(\Delta^*\) 适用。\(E_t\) 在该圆盘内的穿孔纤维上均局部自由、对实际 \(\omega\) 斜率稳定、荷为 \(3\)。因此结论适用于任一趋于零的非零实相位序列，也适用于这个局部全纯延拓中的趋零序列。周期另一端 \(t\to1\) 写作 \(t-1\to0\) 给出同一极限。[ff182336f，§1、§3–5][phase] · [固定轨道扩张与稳定性][orbit]

## 2. 五点的平坦极限

在原点取线性复坐标 \((X,Y)\)，使 \(R(X,Y)=(\zeta X,\zeta^3Y)\)，轨道点为 \((ta\zeta^j,tb\zeta^{3j})\)。两个系数均非零，因为 \(v_1\) 的五个循环像张成四维实空间，任何一个复特征平面的投影若为零即与此矛盾。令 \(x=X/a,\ y=Y/b\)。在整条碰撞轴上取
\[
  I=(g_1,g_2,g_3)=(y^2-tx,\ x^3-t^2y,\ x^2y-t^3).
\]
三条关系都在五点成立。用关系从左到右替换会降低 \(x,y\) 的总次数，得到 \(\mathbb C[t]\) 上的五个生成元 \(1,x,y,x^2,xy\)。对每个 \(t\ne0\)，其在五点的取值是五条不同的 Fourier 列，分别乘 \(1,t,t,t^2,t^2\)。因此这五个生成元在 \(\mathbb C[t]\) 上线性无关，商是自由模。此多项式族在原点附近解析化并沿 \(A\times\Delta\) 的补集取单位理想，得到有限平坦的 \(\mathcal Z\)。它在穿孔圆盘上的纤维由给定的五个异点构成。中心纤维满足
\[
 I_0=(y^2,x^3,x^2y),\qquad
 \operatorname{Soc}(\mathcal O_{Z_0})=\langle x^2,xy\rangle.
\]
商的长度为五，函数权依次为 \(0,4,2,3,1\)。二重 socle 排除局部完全交。

## 3. 相对 Ext 与中心层的双对偶

以下局部环先取 \(S=\mathbb C\{t,x,y\}\)。\(I\) 的余维为二，三生成元是矩阵
\[
 B=
 \begin{pmatrix}
 t^2&x^2\\
 y&t\\
 -x&-y
 \end{pmatrix}
\]
的带符号极大余子式（差一个共同负号）。Hilbert–Burch 给出 \(0\to S^2\xrightarrow{B}S^3\to I\to0\)。记列基的对偶为 \(d_1,d_2\)。以 \(L^{-2}\) 的等变局部框计，\(\mathcal Ext^1(I_{\mathcal Z},L^{-2})\) 在碰撞图上是
\[
 \langle d_1,d_2\rangle_S/
 (\,t^2d_1+x^2d_2,\ y d_1+t d_2,\ x d_1+y d_2\,).
\]
两列原权分别为 \(4,2\)，故 \(d_1,d_2\) 的权为 \(4,1\)。余子式消去该余核，系数可在 \(\mathcal O_{\mathcal Z}\) 中化简。由五元基读出全部不变项由 \(xy d_1\) 与 \(x d_2\) 在 \(\mathcal O_\Delta\) 上张成，而 \(xy d_1=-t x d_2\)。在 \(t\ne0\) 的每个轨道点，\(x\ne0\) 且 \(B^{\mathsf T}\) 的像为一条含第一坐标非零向量的直线，故 \(x d_2\) 在各点非零。这证明不变模自由，生成元为 \(x d_2\)。中心的 \(x d_2\) 亦非零，例如在 \(t=0\) 的一次项中，生成关系只有 \(y d_1\) 与 \(x d_1+y d_2\)。

全局提升可在 \(A\times\Delta\) 上完成。因为 \(I_{\mathcal Z}\) 在余维二以外为结构层，\(\mathcal Hom(I_{\mathcal Z},L^{-2})=L^{-2}\)。取局部至全局 Ext 的低阶正合列，再取 \(C_5\) 不变部。圆盘为 Stein，\(H^1(A,L^{-2})=0\)，且 \(H^2(A,L^{-2})^{C_5}=0\)，后者的对偶 \(H^0(A,K_A L^2)\) 只有 \(1,2,3,4\) 四权。于是局部不变生成元 \(x d_2\) 唯一升到全局不变类。有限群的平均投影正合，不变 Ext 类给保两端提升的等变扩张。乘回 \(L\) 得
\[
 0\longrightarrow L^{-1}\longrightarrow\mathcal E
 \longrightarrow L I_{\mathcal Z}\longrightarrow0 .
\]
由 \(\mathcal O_{\mathcal Z}\) 的平坦性，\(I_{\mathcal Z}\) 平坦。两端平坦故 \(\mathcal E\) 平坦并且取纤维后列仍正合。穿孔圆盘上的类非零，复现指定的一维 Serre 扩张。所有纤维无挠，行列式通过两端在余维二外相消得到等变平凡行列式。\(c_2(E_t)=\operatorname{length} Z_t-2=3\)，包括中心纤维。[旧族的对偶 Ext 与等变提升计算][moduli] · [Hilbert–Burch 定理，Eisenbud，《Commutative Algebra》，Thm. 20.15](https://doi.org/10.1007/978-1-4612-5350-1)

记 \(S_0=\mathbb C\{x,y\}\)，\(\mathfrak m=(x,y)\)。对 \(x d_2\) 作推出，中心 \(E_0\) 有子线生成元 \(s\) 和商的三个提升 \(u,v,w\)，权为 \(4,0,3,1\)。呈示关系为
\[
 yv-xw=0,\qquad x^2u-yw=xs.
\]
映到自由模 \(S_0u\oplus S_0 k\) 的具体公式是
\[
  u\mapsto u,\qquad v\mapsto x^2k,\qquad
  w\mapsto xyk,\qquad s\mapsto xu-y^2k.
\]
其像为 \(S_0u\oplus\mathfrak m^2k\)。要检验核，令 \(a s+b v+c w+d u\) 映为零，得 \(d=-ax\) 及 \(x^2b+xyc=y^2a\)。先得 \(a=xh\)，继而 \(b=y\ell\)，\(c=yh-x\ell\)。代入后是两条声明关系的线性组合。于是
\[
 F=E_0^{**},\quad
 F_0=S_0u\oplus S_0 k\ \text{（原点的茎）},\quad
 (F/E_0)_0=(S_0/\mathfrak m^2)k .
\]
这里 \(k\) 权为 \(3-\operatorname{wt}(x^2)=0\)，所以 \(F\) 在原点的纤维权是 \((0,0)\)，双对偶商的截面权为 \(0,4,2\)，长度为三。在 Serre 对偶描述下，原点的不变 Ext 泛函正比于取 \(y\) 的系数，因为 \(K_A L^2\) 的框权为 \(3\)。它消去两个 socle 方向，这与中心扩张的局部非自由相符。

## 4. 双对偶分裂与分析极限

原商映射延拓成 \(F\to L\)，在原点由 \(u\mapsto y^2,\ k\mapsto x\) 给出，在原点外满射。局部核由 \(xu-y^2k\) 生成。故有第二条 Serre 列
\[
 0\longrightarrow L^{-1}\longrightarrow F
 \longrightarrow LI_W\longrightarrow0,\qquad I_{W,0}=(x,y^2).
\]
\(\Theta_0\) 记 \(L_0\) 的 theta 除子，\(\Theta_{\pm1}=\Theta_0\pm p\)。在原点通过的这两张平移，其局部方程模 \(\mathfrak m I_{W,0}\) 分别与 \(x-\beta y^2,\ x+\beta y^2\) 成比例，\(\beta\ne0\)。此处使用荷二证书 §2 的切向和二阶系数。也可由两曲线均光滑、在原点与 \(y\) 轴相切且相交长度恰为二推出两条二阶系数不同，再用反演得到相反符号。因而 \(W\) 是两者的方案交，并且两方程在 \(I_{W,0}/\mathfrak m I_{W,0}\) 独立。[61933acbd 的固定点与 theta 展开][punctual]

写 \(M_\pm=L\otimes\mathcal O(-\Theta_{\pm1})\)。主极化同态给 \(P_j=t_{jp}^*L_0\otimes L_0^{-1}\)，其中 \(t_{jp}\) 表示平移。在底线丛上 \(\mathcal O(\Theta_{\pm1})=t_{\mp p}^*L_0\)，所以 \(M_\pm\simeq P_{\pm1}\)，两者互逆。各映射 \(M_\pm\to LI_W\) 唯一提升到 \(F\)，因为 \(H^1(L^{-1}M_\pm^{-1})=H^0(L^{-1}M_\pm^{-1})=0\)。对 \(M_\pm\) 采用由不变除子诱导的提升，唯一性使提升映射等变。在原点，\(F\) 的纤维经 \((u,k)\mapsto(y^2,x)\) 与 \(LI_W/\mathfrak m(LI_W)\) 同构，故两条提升在原点线性独立。其楔积是平凡线 \(\det F\otimes(M_+M_-)^{-1}\) 的全局截面并在原点非零，于是全域分裂 \(F\simeq P_1\oplus P_1^{-1}\)。由 \(f(p,\cdot)=(1,1,-4,1)/5\) 可取 \(P_1\) 在各基向量上的和乐为 \(\zeta\)（反号约定交换两个分量）。这是两条不同的五阶平坦线，其提升在原点均权零。故 \(F\) 在原度量上多稳定，\(E_0\subset F\) 同斜率且商仅支撑于原点，所以 \(E_0\) 斜率半稳定。[主极化平移、固定平坦线和和乐][characters]

Buchdahl–Teleman–Toma 定义 2.1 和定理 2.2 对固定 Gauduchon 度量上一族平坦、固定行列式和 \(c_2\) 的无挠秩二层，在斜率半稳定处给连续的 Donaldson–Uhlenbeck 比较映射。原 \(G_0\) 是 Kähler，因而为 Gauduchon。\(\Delta\) 是约化复空间，\(\mathcal E\) 平坦，所有纤维满足上述假设。对于 \(E_0\)，双对偶已经分裂成同斜率的局部自由线丛，故定义 2.1 中双对偶可以取商线理想空集的分裂滤过。冒泡不变量仅来自 \(F/E_0\)，为 \(3[0]\)。连续性给出每条 \(t\to0\) 序列的极限是该平坦联络和此零循环。这里用的是 \(G_0\) 自身，并且用支持与长度得到原点的冒泡重数。Uhlenbeck 零循环只记录位置和总重数，尺度上的冒泡剖面需另外研究。[Buchdahl–Teleman–Toma，§2，Def. 2.1、Thm. 2.2](https://arxiv.org/pdf/1612.09451)

## 5. 固定点数据与荷二证书的比较

固定平坦线 \(P_1\) 在 \(p_j\) 的权为 \(w_{j+1}-w_1-w_j=j\bmod5\)。因此下表也是极限联络的 \(C_5\) 纤维权。解析上，光滑收敛的规范可在原点外的 \(R\)-不变紧集上使用。将原族提升搬入这些规范，得到 \(R\) 拉回联络与原联络之间的平行酉同构。酉性及平行方程给子列收敛到极限联络的平行提升，承袭其余四个固定点的权。提升跨原点延拓，因为两边极限联络均光滑，在小球的平行框内其矩阵在穿孔球上为常数。两条互异平坦线各自 \(R\)-不变，保平坦联络的提升只能在这两条线上加互逆的常字符。\(p_{\pm1}\) 的纤维权同时要求这个字符平移为零，因此解析提升的极限与上述层提升一致。

| 固定点 | 光滑荷三 | 本族平坦极限 | 若原点只损失一单位荷，所需余荷二类型 |
| --- | --- | --- | --- |
| \(0\) | \(1,4\) | \(0,0\) | \(2,3\) |
| \(p_{\pm1}\) | \(1,4\) | \(1,4\) | \(1,4\) |
| \(p_{\pm2}\) | \(2,3\) | \(2,3\) | \(2,3\) |

最后一列可由全纯 Lefschetz 与 Riemann–Roch 推出。用 \(z\) 表示 \(\chi\)，\(D=(1-z^4)(1-z^2)\)。原点外的固定点纤维不变时，对非单位元，余丛减光滑丛的等变 Euler 特征等于原点纤维差除以 \(D\)。令余丛的原点权为 \(\pm r\)，其中 \(r=0,1,2\)。在 \(\mathbb Z[z]/(z^5-1)\) 中，
\[
\begin{aligned}
 2-z-z^4 &=D(1+z^4+z^2),\\
 (z+z^4)-(z+z^4)&=0,\\
 z^2+z^3-z-z^4&=Dz^2 .
\end{aligned}
\]
非单位元上的值只确定表示到正则表示的整数倍，所以三个分支的单位元维数分别余 \(3,0,1\bmod5\)。Riemann–Roch 给单位元差等于失荷，故失荷一强制 \(r=2\) 且等变指标差为 \(\chi^2\)。对荷二证书，可在有权 \(2\) 的原点余丛上取这个一维等变商，得到相同的局部等变 \(K\) 类差。[全纯 Lefschetz 公式](https://doi.org/10.2307/1970694)

复算把最后一列和 61933acbd §3–5 的全部稳定长度四 Serre 参数层比较。恰有两类零概形给出这组五点纤维权。

- 原点的 \(X_4(c)=(Y-cX^3,X^4)\)，在旧证书的仿射坐标中 \(c\ne\alpha\)，其中 \(\alpha\) 是 \(\Theta_0\) 的三次系数。提升扭转为 \(1\)，在原点两个理想生成元带 \(L\) 的权分别为 \(3,2\)。直 Lie 线 \(c=0\) 是已发表的见证。参数层 \(c=-2\alpha\) 及其余 \(c\notin\{0,\alpha,-2\alpha\}\) 也匹配。[61933acbd，§2–5][punctual] · [直 Lie 线的荷二见证](ch39-four-jet-weierstrass-cyclic-charge-two.md)
- \(p_{+2},p_{-2}\) 各沿 \(X\) 轴的一个双点 \(X_2=(Y,X^2)\)。这两处的 socle 权均为 \(3\)，提升扭转为 \(3\)。带线框后，两个支点处纤维权为 \(2,3\)，原点亦为 \(2,3\)，而 \(p_{\pm1}\) 为 \(1,4\)。[61933acbd 的双点分拆][punctual]

单点方形 \(Q\) 在 \(p_{\pm1}\) 的见证把该处的 \((1,4)\) 换为 \((2,3)\)，因此与只在原点冒泡的类型不同。上述匹配比较的是旧证书中带 Serre 截面的稳定对，以及它们在五个固定点的表示。固定点检验允许余荷二，§2–4 证明指定轨道取平坦余丛。[61933acbd 的见证与局部权][punctual]

原生 \(G_0\) 上任何整自对偶二形式都为零。在物理取向上，\(\sqrt5\,*_{\rm phys}\) 在有理二形式格中有整数矩阵，而其正自对偶特征值 \(\sqrt5\) 无非零有理特征向量。可约 \(SU(2)\) 自对偶联络的酉线曲率调和，表示整类的实倍数，因而只能平坦。不可约的荷一情形由环面 Nahm 变换排除，亦见荷二证书 §6 的 Fourier–Mukai 证明。在先验有正失荷的情况下，故只有余荷 \(2\) 或 \(0\) 两种。指定族的相对末纤维与连续性定理同时确定余荷、和乐、位置和重数。[原度量 Hodge 星计算][orbit] · [周期 Nahm 变换](https://doi.org/10.1007/BF01257416) · [荷一排除的 Fourier–Mukai 证明][punctual]

## 6. 精确复算

在 replay 目录执行。脚本核对指定源文件的 SHA-256，复用已有的原生格与荷二参数层枚举，并用整算术复查 Fourier 列标号、有限商乘法。 它核对 Hilbert–Burch 关系、极大余子式、Ext 权、中心呈示映射、固定点权及三种等变指标差。全局分裂与 Uhlenbeck 收敛由上面的书面论证和所引连续性定理给出。[复算程序](ch39-cyclic-bubble-charge-boundary.py)

~~~sh
python3 -B ch39-cyclic-bubble-charge-boundary.py
~~~

Python 3.12.13 实跑退出 \(0\)，标准错误为空。标准输出含末尾换行共 702 字节，SHA-256 为 `48662d87dc8bcc693c921ea7025d221675a8e24f6aca7b8198681ee8b6c7c4f0`。

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[orbit]: ch39-cyclic-five-step-orbit-serre-index.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff182336f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-phase-exception-set.md
[moduli]: https://github.com/the-omega-institute/trureturing-experiments/blob/968d192c8/experiments/ch39-omega-research/replay/ch39-cyclic-serre-invariant-moduli-dimension.md
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/7aff911026e0e166b42fb40425eb4f3a5f622bec/experiments/ch39-omega-research/replay/ch39-cyclic-serre-family-characters-and-ckm.md
[punctual]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd/experiments/ch39-omega-research/replay/ch39-cyclic-serre-punctual-charge-two.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
