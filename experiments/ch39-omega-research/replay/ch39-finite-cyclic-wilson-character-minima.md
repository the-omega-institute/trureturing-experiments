# 有限循环素数相位读出的零温 Wilson 角

固定原五步四环面、自旋 \(0011\)、五座 Dirac 味塔、两档体质量的 168 个周期复标量分量、零标量 VEV 和 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。取 \(e=(0,0,1,-1)\)，\(d\in[-1/2,1/2]\) 为短线角的最短周数代表。保持稳定味联络 \(A\) 固定，定义
\[
F_A(d)=\frac{V_A(de)-V_A(0)}{M^4},
\qquad
G_z(d)=F_A(d)+\lambda\operatorname{Re}\bigl(z(1-e^{2\pi i d})\bigr),
\qquad
H_K(d)=\min_{z\in\mu_K}G_z(d),
\quad \lambda=\frac1{20\,000\,000}.
\]
对 \(K=1,2\)，唯一的极小角为零。对每个整数 \(K\ge3\)，正负两侧都有全局极小点，且每个全局极小点都满足 \(8.0283<10^9|d|<73.805\)。在原共同热权规范流、全物理能标窗和整个顶输入带上，非零极小点均有 \(\Delta>0.0035\)。零角沿用原低角证书的 \(\Delta>0.00118\)。[两档场表和全圆二次界][matter] · [曲率界][curvature] · [原低角证书][low]

## 预设素数相位扇区

以 \(z_j=e^{2\pi i j/K}\) 为扇区中心，按预先固定的最近角规则将 \(2^{i\gamma_n}\) 量化为 \(z_j\)。例如取区间 \([(j-\tfrac12)/K,(j+\tfrac12)/K)\) 模一。按高度计重编号的实际正 ζ 零点，在两钟 \((u_n,d_n)\) 和相位 \(2^{i\gamma_n}\) 上有乘积 Haar 极限。量化边界是有限点集，Haar 测度为零。对任意固定的非空首钟、差钟开弧 \(U,D\)，第 \(j\) 个扇区内同时命中两弧的计重编号自然密度为 \(|U||D|/K\)。因此每个扇区与每对开弧都有任意高的实际编号。这里 \(|U|,|D|\) 为归一 Haar 弧长。冻结 RH 使 Landau 和的临界线项可写成真实高度的相位，联合 Haar 由公开的逐字符估计给出。[联合 Haar 推导][haar] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 所有有限 \(K\) 的变分

原势 \(F_A\) 为偶的 \(C^2\) 函数，\(F_A(0)=F'_A(0)=0\)。全圆有 \(F_A(d)\ge c d^2\)，其中 \(c=0.0081858\)。\(K=1\) 的附加项非负。\(K=2\) 时两支的下包络是 \(-\lambda(1-\cos(2\pi d))\)，故 \(H_2(d)\ge(c-2\pi^2\lambda)d^2\)，括号严格为正。[原势][matter] · [偶性与二阶收敛][curvature]

当 \(K=3\) 取 \(j=2\)，\(K=4\) 取 \(j=3\)，\(K=5\) 取 \(j=4\)。这些顶点的相位到 \(3\pi/2\) 的距离分别是 \(\pi/6,0,\pi/10\)。\(K\ge6\) 的最近顶点距离至多 \(\pi/K\le\pi/6\)。因而总有一根 \(z_0=e^{i\phi_0}\) 满足 \(\sin\phi_0\le-\sqrt3/2\)，其分支在零角的导数 \(2\pi\lambda\sin\phi_0<0\)。全局极小存在，且全都低于零角值。\(G_{\bar z}(-d)=G_z(d)\)，所以正负两侧都达到全局极小。

设 \(t>0\) 是一个全局极小角，取任意在 \(t\) 活跃的 \(z=e^{i\phi}\)。对每个 \(s\)，有 \(G_z(s)\ge H_K(s)\ge H_K(t)=G_z(t)\)，所以可在活跃分支上用 \(G_z'(t)=0\)。这一步同样覆盖活跃分支并列的情形。由
\[
0>H_K(t)\ge c t^2-2\lambda\sin(\pi t)\ge c t^2-2\pi\lambda t
\]
先得 \(t<4\times10^{-5}\)。公开余项在 \(r=93.49\times10^{-9}\) 上给 \(|F_A''(s)-F_A''(0)|<2.46\times10^{-8}\)。其近壳项正比于 \(s^2\)，远壳项与 \(s\) 无关。将两项的和放宽为 \(2.46\times10^{-8}(4\times10^{-5}/r)^2<0.00451\)，再用零角曲率下界 \(4.2566196\)，得整个粗区间 \(F_A''>4\)。故由 \(G_z'(t)=0\) 有 \(4t<F'_A(t)\le2\pi\lambda\)，从而 \(t<r\)。[夹逼及两项余项][curvature] · [有理复算][replay]

在这个细区间，设 \(\ell=4.2566196\)、\(h=33.888472\)，则 \(\ell t<F'_A(t)<ht\)。用恒等式
\[
\operatorname{Re}\bigl(z(1-e^{2\pi i t})\bigr)=2\sin(\pi t)\sin(\phi+\pi t)
\]
可见活跃根使 \(\sin(\phi+\pi t)\) 最小。用刚才的 \(z_0\) 作比较，两次使用正弦的 Lipschitz 常数一，得到
\[
\sin(\phi+2\pi t)\le\sin(\phi+\pi t)+\pi t
 \le \sin(\phi_0+\pi t)+\pi t
 \le-\sqrt3/2+2\pi t.
\]
代入驻点式 \(F'_A(t)=-2\pi\lambda\sin(\phi+2\pi t)\)，结合 \(-\sin\le1\) 得
\[
\frac{\pi\lambda\sqrt3}{h+4\pi^2\lambda}<t<\frac{2\pi\lambda}{\ell}.
\]
用 Machin 公式和有理数逐端外舍入，得到所报严格区间。负侧取共轭。这一推导覆盖所有整数 \(K\)，也覆盖任意固定的适用 \(A\)。[有理复算][replay]

## 新增闭盒与全尺度拼合

以同一 1 TeV 规范输入 \(g=(0.467453,0.63811,1.0583)\)，对每个适用的稳定联络、整个顶初值闭带 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 和每个 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 复算。39ca25cd 原方法在 \([8.0283,9.27]\times10^{-9}\) 认证六个首尾相接的闭角盒。曲率和热迹余项独立外向校核。对两种有号角，逐塔热权尾上界为 \(1.1\times10^{-20}\)（Dirac）和 \(8.4\times10^{-172}\)（标量）。完整流逐行误差小于 \(10^{-18}\)，按零层 Lipschitz 上界 \(1/4\)，在每个长度为 \(h_{\rm step}\) 的验证步加入 \(10^{-18}h_{\rm step}e^{h_{\rm step}/4}\)。每个角盒在全顶参数带检查全时间管，并用严格下降的 \(D_{12}=A_1-A_2\)、\(D_{23}=A_2-A_3\) 在切时前后夹住 \(\Delta=\max_i A_i-\min_i A_i\)。[原时间管与误差推导][band] · [原场表与规范流][flow]

六个新增闭盒的最小认证下界约为 \(0.0047269831739718549\)，严格超过 \(0.0047\)。旧 \([9.27,73.82]\times10^{-9}\) 的 27 个盒已有严格下界 \(0.0035\)。两段在 \(9.27\times10^{-9}\) 闭合，合并后给 \(\Delta>0.0035\) 和所有 \(A_i>11.09\)。由于活跃角全在合并带内，排除同时涵盖任意 \(K\ge3\) 自己选取的最优能标和顶输入。合并带两侧的 Haar 测度为 \(1.315834\times10^{-7}\)，是整条角带的实际编号渐近频率。指定有限高度的编号仍需单独隔离。[原闭带证书][band] · [新增闭带复算][replay] · [实际编号的例子][flow]

## 应用范围与重放

算术密度给各个固定扇区和角窗中的实际编号，也让固定 \(A\) 的连续能量下确界可被这些离散读数任意逼近。要把结论应用到按 \(u_n\) 变化的联络，需在所用稳定域上提供 \(A(u)\) 所诱导的能量连续性。跨背景排序还需共同减除下的零角基线。精确极小角的实际编号、由完整作用产生量化耦合的机制、半径稳定和相互作用阈值各需进一步输入。原非零绕行物质势的径向分类适用于其固定切片。这里的规范排除使用原塔谱和原跑动方程，适用条件是新增项只进入 Wilson 势。[全圆径向证书][radial] · [联合开窗与基线条件][haar]

从本目录用 Python 3.12.13 和 python-flint 0.9.0 执行。入口核对两个固定复算源的 SHA-256，重算有理曲率和新增闭带，并核对新旧角带的端点。

~~~sh
python3 -B -O ch39-finite-cyclic-wilson-character-minima.py
~~~

普通模式和优化模式均退出 0，标准错误为空，标准输出逐字节相同。源码 SHA-256 为 `3da2b1d974031451104307036a5aaf6e91e286d0cabdae3982ee0a0b193248db`，标准输出 SHA-256 为 `1b2cb7c02f36fc9db38b6eb41a7c95db4c220a297e20c70a4ca6d5b4779c5c53`。原 27 个盒亦分别重放，标准输出摘要与原记录一致。[原闭盒复算][band]

[replay]: ch39-finite-cyclic-wilson-character-minima.py
[matter]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-all-scale-low-angle.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
