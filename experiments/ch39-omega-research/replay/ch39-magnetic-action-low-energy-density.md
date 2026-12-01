# 原五步 Wilson 方环作用的低能零点密度

固定原 \(13^4\) 周期纹理、闭合的第五步、单位荷和 Wilson 质量 \(139/40\)。以周数 \(x\in(\mathbb R/\mathbb Z)^2\) 表示原一次双钟，令 \(u=2\pi x\)。每个站点的十类无向方环各计一次。对面地址 \(a\in\mathbb Z^2\) 取等权作用
\[
 S(x)=\sum_{\rm faces}(1-\cos(a^{\mathsf T}u)).
\]
这取的是总和，每类含 \(13^4\) 个面。选取 \(S\) 用到的全部输入是磁端的格和原边字符。三组见证的规范交汇能量只用于比较。整个环面上 \(x=0\) 唯一取到零。实际正零点编号上的下确界同为零且不取到。所有 \(S\le 1/5\) 的目标都给出可逆的单位荷 Wilson 核，净指数为零。[公开面地址与四阶谱矩（ad8e5224）](https://github.com/the-omega-institute/trureturing-experiments/blob/ad8e5224/experiments/ch39-omega-research/replay/ch39-prime-response-magnetic-fourth-moment.md) · [原四阶证书](ch39-prime-response-magnetic-fourth-moment.py)

## 全角最小值与三组真实零点

设 \(L_i(r)\) 为站点 \(r\) 沿第 \(i\) 步的整数边地址。边缺省为零，面地址是 \(L_i(r)+L_j(r+s_i)-L_i(r+s_j)-L_j(r)\)。复用公开的枚举，合并反向地址后，轴单位地址 \((\pm1,0)\)、\((0,\pm1)\) 分别出现 \(185\)、\(119\) 次。每项非负。这两个单位字符都必须为一才能使 \(S=0\)，故 \(x=0\) 为唯一零点。四阶矩中的每个无回退闭路是一个方环。其八条有根有向走法贡献 \(8(-29/100)\cos(a^{\mathsf T}u)\)。其余闭词的相位消去。因此原核 \(H\) 的普通迹满足
\[
 \operatorname{Tr}H(x)^4-\operatorname{Tr}H(0)^4=\frac{58}{25} S(x).
\]
[闭词、八个走法与 Clifford 迹](ch39-prime-response-magnetic-fourth-moment.md)

令 \(\theta_d=\arccos(1-d/1734)\)，\(\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\)。实际第 \(n\) 枚的磁角是 \(x_n=\omega\gamma_n/(2\pi)\bmod 1\)。\(\gamma_n>0\) 按全部正非平凡零点的纵坐标及解析重数排序。两条斜率为正。公开代数证书写出 \(z_d=e^{i\theta_d}=(b_d+\sqrt{-D_d})/867\)，其中 \(b=(745,505,465)\)、\(D=(196664,496664,535464)\)。两两 \(D_dD_e\) 都不是平方，故三个虚二次域不同。每个 \(z_d+z_d^{-1}=2b_d/867\) 是非整数有理数，故 \(z_d\) 不是单位根。在三域复合域中，三个对应的二次字符两两不同。若 \(\prod z_d^{v_d}=1\)，对其 Galois 共轭按第 \(e\) 个字符取幂相乘，字符正交性给出 \(z_e^{|G|v_e}=1\)，故所有 \(v_e=0\)。于是任一非零整数对 \(h\) 都有 \(h\cdot\omega\ne0\)，因为零频会给出指数 \((-h_1-h_2,h_1,h_2)\) 的乘积关系。若某个正高度的两钟同时为整数周，两个非零圈数之比会等于 \(\omega_2/\omega_1\)，与此无理性矛盾。[公开双钟算术证书](ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件) · [复合域证明](ch39-dilated-zero-phase-independence.md#双钟字符频率)

真实零点上的双钟已无条件证明按编号 Haar 等分布。其逐字符证明使用固定非零频率 \(h\cdot\omega\) 的 Landau 和，并以零点密度及 \(\beta\leftrightarrow 1-\beta\) 控制临界线外的误差。每个 \(\epsilon>0\) 的严格次水平集含原点的开邻域，故有任意高的编号满足 \(0<S(x_n)<\epsilon\)。这给出真实序列的下确界及不取到。[逐字符零点平均](ch39-six-magnetic-box-frequency.md#逐字符的零点平均)

## \(S\le 1/5\) 时的净指数

对 \(u\) 取各坐标在 \([-\pi,\pi]\) 的提升。单位轴字符给出
\[
 185u_1^2+119u_2^2\le \frac{\pi^2}{2}S(x),
\]
其中用到 \(1-\cos t\ge 2t^2/\pi^2\)（\(|t|\le\pi\)）。逐面枚举得到 \(\max_{a=(p,q)}(p^2/185+q^2/119)=1811/22015\)。因此 \(S\le1\) 时所有 \(|a^{\mathsf T}u|^2\le 5(1811/22015)S<1\)。用 \(1-\cos t\ge t^2/2-t^4/24\) 得
\[
 M=\sum_{\rm faces}aa^{\mathsf T}
   =\begin{pmatrix}4254&18\\18&2248\end{pmatrix},\qquad
 S(x)\ge\frac{11}{24}u^{\mathsf T}Mu .
\]
\(M\) 是以弧度为坐标的 Hessian。以周数为坐标时乘 \((2\pi)^2\)。

对每个站点 \(r\)，令 \(P_r,Q_r\) 分别是入射边地址第一、第二分量绝对值之和，每条边在两端各计一次。边 \(\ell\) 的相位变化满足 \(|e^{i\ell^{\mathsf T}u}-1|\le |\ell^{\mathsf T}u|\)。一站的这些绝对值之和可写成 \(\max_{\sigma_\ell=\pm1}(\sum_\ell\sigma_\ell\ell)^{\mathsf T}u\)。对 \(M\) 和 \(M^{-1}\) 使用 Cauchy–Schwarz。因 \(M^{-1}\) 的非对角元为负，合成向量的 \(M^{-1}\) 平方范数至多为
\[
 (P_r,-Q_r)M^{-1}(P_r,-Q_r)^{\mathsf T}
 =\frac{2248P_r^2+36P_rQ_r+4254Q_r^2}{9562668}.
\]
原 \(425\) 条非零地址边的最大站点界为 \(241613/4781334\)，在 \((P_r,Q_r)=(11,7)\) 取得。每个正向跃迁的自旋块范数为 \((1+2/\sqrt5)/2<19/20\)，反向块取伴随。块行和界给出
\[
 \|H(x)-H(0)\|_2^2
 \le \left(\frac{19}{20}\right)^2\frac{24}{11}\frac{241613}{4781334}\,S(x).
\]
这里块范数矩阵对称，最大行和也控制谱范数。原自由核的每个 \(4\times4\) Fourier 纤维无迹，其平方是标量。程序用原十三次单位根的实代数隔离证书遍历 \(13^4\) 个纤维，验证这个标量严格大于 \((71/500)^2\)。各纤维因此有两个正根和两个负根。当 \(S\le1/5\) 时，扰动上界小于 \(71/500-1/2000\)。由 Hermitian 本征值扰动界，整个核的绝对谱隙大于 \(1/2000\)，且惯性与自由核相同。故 \(I=-\tfrac12\operatorname{Tr}\operatorname{sgn}H=0\)。[原自由纤维公式](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书) · [原自旋块](ch39-fifth-root-index-torus.py)

## 小作用的自然密度

令 \(d(\epsilon)=\lim_{N\to\infty}N^{-1}\#\{1\le n\le N:S(x_n)\le\epsilon\}\)。对固定 \(0<\epsilon\le1\)，其边界是下述平滑曲线，Haar 面积为零，故已证的等分布给出这个极限，等于次水平集的归一面积。其展开带显式余项
\[
 \begin{aligned}
 c_1 &= \frac{1}{2\pi\sqrt{9562668}},\qquad
 L=\frac{6381}{1593778},\\
 \left|d(\epsilon)-c_1\left(\epsilon+
       \frac{3605173637}{15240769879704}\epsilon^2\right)\right|
 &\le c_1\frac{19}{45}L^2\epsilon^3,\qquad 0<\epsilon\le1 .
 \end{aligned}
\]
一阶系数约 \(5.14672060318\times10^{-5}\)，二阶系数约 \(1.21744646642\times10^{-8}\)。阈值 \(\epsilon\) 先固定取编号极限，然后才在该极限上作小 \(\epsilon\) 展开。该展开也给出 \(0<\epsilon\le1/5\) 时落入可逆净零低作用区的编号密度。

令 \(u=M^{-1/2}r v\)，其中 \(v\) 是单位方向，\(w=r^2/2\)，并写 \(b_a=a^{\mathsf T}M^{-1/2}v\)。有 \(\sum b_a^2=1\) 及 \(b_a^2\le L=\max_a a^{\mathsf T}M^{-1}a\)。由上节，\(S\le\epsilon\le1\) 的点满足 \(w\le12\epsilon/11\)。反过来，在 \(w\le2\epsilon\) 中，坐标均在主值区间内，因为 \(M\ge\operatorname{diag}(185,119)\)。所有 \(|r b_a|\le\sqrt{4L}<1\)。沿每个方向，\(S\) 从原点严格递增，因为对 \(r>0\)，\(\partial_r S=\sum b_a\sin(r b_a)>0\)。在 \(w=2\epsilon\) 处有 \(S\ge 11w/12>\epsilon\)，故每条射线恰有一个边界点 \(w_\epsilon(v)\)。径向导数为正使它随方向光滑变化。

设 \(B(v)=\sum b_a^4\le L\)。Taylor 展开给出
\[
 S=w-\frac{B(v)}6w^2+R,\qquad |R|\le \frac{L^2}{90}w^3 .
\]
这里 \(\sum |b_a|^6\le L^2\)。在边界上，又有 \(0\le w_\epsilon-\epsilon\le (B/6)w_\epsilon^2\le(2/3)L\epsilon^2\)，分别来自 \(1-\cos t\le t^2/2\) 和四次下界。因此
\[
 \left|w_\epsilon-\epsilon-\frac{B(v)}6\epsilon^2\right|
 \le\frac{L}{6}(3\epsilon)\frac{2L}{3}\epsilon^2
      +\frac{L^2}{90}(2\epsilon)^3
 =\frac{19}{45}L^2\epsilon^3.
\]
面积元为 \(dw\,d\varphi/((2\pi)^2\sqrt{\det M})\)，其中 \(\varphi\) 是 \(v\) 的方向角。圆平均的 \(b_a^4\) 等于 \((3/8)(a^{\mathsf T}M^{-1}a)^2\)。据此，二阶系数除以 \(c_1\) 等于 \(\tfrac1{16}\sum_a(a^{\mathsf T}M^{-1}a)^2\)。用面地址计重，\(\sum p^4,\sum p^3q,\sum p^2q^2,\sum pq^3,\sum q^4\) 依次是 \(30666,90,966,162,9544\)，代入即得上述分数。\(\det M=9562668\)。

## 二次规范钟的三个见证

三个见证的规范端同用二次钟，磁端同用原一次钟。复用相邻 \(2^{-24}\) 高度端点的计数和 Hardy \(Z\) 异号证书，在整个有理高度区间代入等权 \(S\)。右列抄自既有完整反馈证书，计算磁作用时无需读取右列。三枚的单位荷磁净指数均为 \(+3\)。[真实高度与原磁惯性](ch39-one-doubled-replica-full-feedback.md) · [完整反馈的规范交汇](ch39-uniform-square-three-meeting-energies.md)

| 目标编号 | 原一次磁钟的 \(S\) | 二次规范钟的交汇能量 \(Q/(10^{15}\,\mathrm{GeV})\) |
| ---: | ---: | ---: |
| 78596 | \((2057.03045,2057.03050)\) | \([1.9924,2.1552]\) |
| 91038 | \((2105.41557,2105.41561)\) | \([2.2313,2.3838]\) |
| 99596 | \((2055.53301,2055.53305)\) | \([2.7387,2.8678]\) |

三枚的磁作用都超过 \(2000\)，且最小者是第 \(99596\) 枚，对应这三枚中最高的规范交汇能区。对全部真实编号，\(S\) 的任意趋下确界序列最终只读到磁净零。主联络是否选用本实验的等权方环作用决定背景仍开放。[《量子计算的几何直觉》§33.9](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Ω 统一论》第 15 章四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#151-四问全景总账四项模型内见证与零项无拟合推导)

## 重放

在公开复算目录以 Python、NumPy 和 python-flint 运行。程序以单线程、192 位 Arb 输出一行 JSON，复算面地址、自旋迹、自由谱隙、密度系数及三枚的磁作用区间。磁作用区间端点字段为实际端点乘 \(10^5\) 的整数。[复算脚本](ch39-magnetic-action-low-energy-density.py)

~~~sh
python3 -B ch39-magnetic-action-low-energy-density.py
~~~
