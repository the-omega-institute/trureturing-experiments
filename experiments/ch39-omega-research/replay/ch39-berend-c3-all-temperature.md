# 十九点贝伦德壳的 \(C_3\) 取迹与全温 Wilson 角

固定原五塔、自旋 \(0011\)、七行两档周期复标量、零标量 VEV 和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。在一个固定味联络上，令 \(t=|d|\in[0,1/2]\) 为短线 Wilson 绝对角，单位为周。十九点壳的循环置换给出一个可独立最低化素数相位、对壳态取迹的模型。取 \(\lambda=5\times10^{-8}\) 及温比 \(T=\tau/\lambda^2\)。对每个 \(T>0\)，唯一的全圆极小绝对角 \(t_*(T)\) 连续且严格下降，有号极小为 \(\pm t_*(T)\)。在整周首钟壁的指定平坦底及充分靠近该壁的稳定首钟上，预先选 \(T\in[1.377061,1.383547]\) 即可使原两圈全塔规范流对整个顶输入带通过 \(0.001\) 容差。每个顶输入有自己的最优能标。[十九点原壳][shell] · [壁极限][wall] · [原规范流][flow] · [Arb 复算][replay]

## 十九点置换和素数相位极小

取 \(X=\{(x,y,z)\in\mathbb Z_{\ge0}^3:x^2+y^2+z^2=867\}\)，用 \(P\) 表示正交基 \(\{|v\rangle:v\in X\}\) 上的 \(v\mapsto(y,z,x)\)。唯一不动点是 \((17,17,17)\)，其余十八点分成六个三循环。故 \(P\) 的 \(1,\omega,\bar\omega\) 特征值重数依次是 \(7,6,6\)，其中 \(\omega=e^{2\pi i/3}\)。[原壳分类][shell] · [整数复算][replay]

固定一组互异素数和正权 \(w_p\)，预选 \(\sum_p w_p=\lambda\)。模型给每个素数钟两条等权反号 Wilson 臂，并在同一置换 \(P\) 上叠加。写 \(|z_p|=1\)、
\[
W=(1-e^{2\pi i d})\sum_p w_p z_p,\qquad
K(d,\mathbf z)=\tfrac12(WP+\bar W P^\dagger),\qquad
a(t)=2\lambda\sin(\pi t).
\]
模型允许独立改变各 \(z_p\)，所以 \(|W|\le a(t)\)，且当 \(d\ne0\bmod 1\) 时 \(W=-a(t)\) 的唯一实现是
\[
z_p=-\frac{|1-e^{2\pi i d}|}{1-e^{2\pi i d}}\qquad\text{对每个 }p.
\]
此时壳的最低能量为 \(-a(t)\)，其余十二态能量为 \(a(t)/2\)。当 \(d=0\) 时，所有素数相位等能。[两臂作用的来源][arms]

同一相位选择在每个正 \(\tau\) 上使壳配分函数最大。给定 \(k=|W|/\tau>0\)、\(\psi=\arg(-W)\)，三种壳特征值的指数权之和为
\[
\operatorname{tr}e^{-K/\tau}
=19I_0(k)+2\sum_{n\ge1} c_n I_n(k)\cos(n\psi),\qquad
c_n=\begin{cases}19&3\mid n,\\1&3\nmid n.\end{cases}
\]
这来自 \(e^{k\cos\psi}\) 的 Fourier 级数和 \(7+6\omega^n+6\bar\omega^n\)。各 \(I_n(k)>0\)，所以最大值要求 \(\psi=0\bmod 2\pi\)（取 \(n=1\)）。该最大值 \(7e^k+12e^{-k/2}\) 在 \(k\ge0\) 严格增加。于是 \(W=-a(t)\) 对每个 \(t>0\) 唯一。对壳态取迹按 19 归一，使自由能在零角为零。记 \(F(t)=[V_A(de)-V_A(0)]/M_{\rm KK}^4\)，则相位最低化后的自由能为
\[
H_\tau(t)=F(t)-\tau\log\!\left(\frac{7e^{a(t)/\tau}+12e^{-a(t)/(2\tau)}}{19}\right).
\]

## 全温唯一性

置 \(s=a(t)/\tau\)、\(b=a'=2\pi\lambda\cos(\pi t)\)，以及
\[
R(s)=\frac{7e^{3s/2}-6}{7e^{3s/2}+12},\qquad
H_\tau'=F'-bR(s).
\]
令 \(p=7e^{3s/2}/(7e^{3s/2}+12)\)。则 \(R=(3p-1)/2\)、\(R'=(9/4)p(1-p)>0\)，且 \(R''=(27/8)p(1-p)(1-2p)\)。记 \(D=R-sR'\)。因 \(D'=-sR''\)，它在 \(s_0=(2/3)\log(12/7)\) 取得全域最小。此处 \(R=1/4\)、\(R'=9/16\)，所以
\[
D(s)\ge\tfrac14-\tfrac38\log(12/7)>0.047\qquad (s\ge0).
\]

在 \(0<t\le r_0=93.49\times10^{-9}\) 写 \(g_\tau=H_\tau'/t\)。逐项求导给
\[
t g_\tau'
= F''-F'/t + \frac{b}{t}\left[D(s)+(1-bt/a)sR'(s)\right]+\pi^2aR(s).
\]
这里 \(bt/a=\pi t\cot(\pi t)<1\)。用公开的绝对误差 \(|F''-F'/t|<1.66\times10^{-8}\) 和 \(b/t\ge b(r_0)/r_0\)，Arb 给出 \(t g_\tau'>0.157\)，对所有正 \(\tau\) 同时成立。又 \(F'(0)=0\)，而 \(R(0)=1/19\)，故 \(g_\tau(t)\) 在 \(t\downarrow0\) 趋于负无穷。在 \(r_0\)，\(F'(r_0)>4.2566196r_0>2\pi\lambda\)。所以区间内恰有一个根，根处 \(H_\tau''>0.157\)，且 \(H_\tau(t_*)<H_\tau(0)=0\)。即使在高温端极限，唯一不动点仍给出 \(R(0)=1/19\) 的非零力，正半角的原点仍向下降能。[近区误差与原恢复力][variation] · [复算][replay]

在 \([r_0,r_1]\)、\(r_1=4\times10^{-5}\) 上，原近远壳界给 \(F''>4\)，故 \(F'>2\pi\lambda\) 且 \(H_\tau'>0\)。在 \([r_1,1/2]\)，归一壳权之和至多为 \(e^{a/\tau}\)，因此
\[
H_\tau(t)\ge F(t)-a(t)\ge0.0081858\,t^2-2\pi\lambda\,t>0.
\]
这覆盖全圆。证明对具有原恢复界的每个固定稳定联络成立，也适用于由 \(C^2\) 接续得到的指定平坦壁底。[全圆能量下界][variation] · [壁 \(C^2\) 接续][wall]

在正根上，\(\partial_T g_\tau=(b/t)sR'(s)/T>0\)。隐函数定理给 \(t_*(T)\) 连续可微且严格下降。冷、热极限分别是唯一的 \(F'(t)=b(t)\) 与 \(F'(t)=b(t)/19\) 的小角解。对固定正 \(t\)，\(R\) 在两端分别趋于 \(1\) 和 \(1/19\)。两个常数响应仍有相同的正 \(t g'\) 下界，可在各极限根两侧用斜率异号夹住 \(t_*(T)\)。[复算][replay]

## 平坦壁底与规范通过窗

整数首钟的 Uhlenbeck 极限在泡点外是 \(P_+\oplus P_-\)。标记基的极化角色为 \((-1,-1,4,-1)/5\)，同余于四个 \(-1/5\)，两条线的和乐互逆。自旋 \(0011\) 的绕行因子是 \((-1)^{w_3+w_4}\)。复用公开 Ewald 证书，对指定平坦底重放得
\[
18.2125926048<F_{\rm flat}''(0)<18.2125926051.
\]
它蕴含较宽的 \(J=140\) 包围 \(18.2104727495<F_{\rm flat}''(0)<18.214992597\)。取公开短线 \(C^2\) 接续给出的去心首钟邻域，使 \(\|F_u''-F_{\rm flat}''\|_\infty<10^{-6}\)。此邻域的宽度尚未量化。以下所有角盒和温比盒同时覆盖指定平坦底与该邻域内的稳定首钟。[平坦和乐及 \(C^2\) 证明][wall] · [全顶流中的平坦谱隙][flow] · [复算][replay]

| 温比 | \(10^9t_*\) 的严格区间 |
| --- | --- |
| \(T\downarrow0\) | \((17.24955,17.24958)\) |
| \(1\) | \((14.77252,14.77254)\) |
| \(1.378\) | \((6.87335,6.87338)\) |
| \(1.383\) | \((6.73319,6.73322)\) |
| \(T\uparrow\infty\) | \((0.90786,0.90789)\) |

要反求角 \(t\) 对应的温比，在 \(r=F'(t)/b(t)\in(1/19,1)\) 上用
\[
s=\tfrac23\log\!\frac{6+12r}{7(1-r)},\qquad
T(t)=\frac{a(t)}{\lambda^2s}.
\]
程序用平坦原点曲率盒、\(10^{-6}\) 的邻域误差和 \(2.46\times10^{-8}\) 的近壳曲率变差包围 \(F'/t\)。所有表端点按严格的区间不等式外向舍入。[近远壳误差][variation] · [复算][replay]

| \(10^9t\) | \(T(t)\) 的严格区间 |
| --- | --- |
| \(9.27\) | \((1.297582,1.297585)\) |
| \(6.90\) | \((1.377059,1.377061)\) |
| \(6.718\) | \((1.383547,1.383550)\) |
| \(6.716\) | \((1.383619,1.383622)\) |
| \(6.7075\) | \((1.383926,1.383929)\) |
| \(6.706\) | \((1.383981,1.383983)\) |
| \(6.59\) | \((1.388216,1.388219)\) |

对 1 TeV 的固定规范中心 \(g=(0.467453,0.63811,1.0583)\)、\(y_t\in[0.8573,0.8659]\) 及物理能窗 \(10^{13}\le\mu/\mathrm{GeV}\le10^{15}\)，把已证闭角带用严格单调的 \(t_*(T)\) 拉回。表中的通过表示最优极差 \(\Delta_*<0.001\)，失败表示 \(\Delta_*>0.001\)。[全顶带与逐顶流证书][flow] · [冷端恢复带排除][restoring]

| 认证温比区间 | 原规范流的判定 |
| --- | --- |
| \(0<T\le1.297582\) | 全顶带失败。\(9.27<10^9t_*<17.24958\)，整个物理能窗有 \(\Delta>0.0035\)。 |
| \([1.377061,1.383547]\) | 全顶带通过。\(10^9t_*\in[6.718,6.90]\)。 |
| \([1.383622,1.383926]\) | \(y_t=0.8573\) 失败，\(y_t=0.8659\) 通过。 |
| \([1.383983,1.388216]\) | 全顶带失败。\(10^9t_*\in[6.59,6.706]\)。 |

冷端带的平坦底扩展使用 \(\min Q[n+h\pm (1,1,1,1)/5]=0.30\) 和原热核支配。最大角色位移 \(6\sqrt2(73.82\times10^{-9})\) 后的平方谱隙仍大于 \(0.11999\)，故沿用同一逐塔余项。特别地 \(T=1\) 在冷侧失败。\(9.27\) 纳周是已证宽恢复排除带的下端。各相邻温比窗之间仍有规范判定空档，表中通过窗是认证的共同子区间。[平坦整数格检查][flow] · [原宽带余项][restoring] · [复算][replay]

## 算术与物理输入

《OMEGA MATH》引用的冻结经典 RH 给出传统 \(\zeta\) 非平凡零点的临界线位置。公开双钟及有限素数钟的乘积 Haar 等分布使任一预先固定的正体积首钟、差钟、素数相位联合盒有实际编号逼近。原无旋转双钟在任意非零角上排除两个不同正权素数同时精确达到连续相位极小。单素数的精确相位命中、独立的连续角根能否与实际编号相合，以及正容差盒的有效起算高度仍待决定。有限算术证据可另由全临界带计数和 Hardy \(Z\) 异号取得，已有两枚固定质量的实际编号属于不同角带。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [有限素数联合 Haar][prime] · [实际编号证书][zeros] · [精确取等排除及高度 1000 的证书](ch39-c3-actual-zero-prime-phase-exclusion.md)

作用选择包括同一 \(C_3\) 算子、两臂振幅总和、对壳态的正温迹和连续独立素数相位。可事先固定 \(\lambda\)、素数权及通过窗中的 \(T\)，壳几何仍未导出温比。沿用原场表、热权及规范流要求新增壳作用对阈值的反馈可忽略或另行控制。有限容差允许每个顶初值在原能窗内各自优化。跨联络真空基线、径向及混合稳定性、同一作用导出温比和阈值，以及严格规范相等仍属统一问题。原物质势的全圆径向排除继续适用其固定谱假设。新增项若随半径变化，完整径向力还需该项的标架和尺度依赖。[原全圆径向证书][radial] · [书中统一问题][book]

## 重放

在本提交的 `experiments/ch39-omega-research/replay` 目录用 Python 3.12.13、python-flint 0.9.0。角证书在运行前核对三个依赖源码的 SHA-256，直接复用公开的壳枚举、近区误差和 Ewald 曲率程序。规范结论采用独立公开复算，保留原输入和拆分的完整能标／顶带检查。

~~~sh
python3 -B ch39-berend-c3-all-temperature.py
python3 -B -O ch39-berend-c3-all-temperature.py
python3 -B -O ch39-c5-wall-angle-all-scale.py
python3 -B -O ch39-two-fixed-mass-restoring-band-all-scale.py
python3 -B -O ch39-periodic-scalars-all-angle-radial.py
~~~

五条命令均退出 0，标准错误为空。角证书在普通与优化模式下的标准输出逐字节相同。标准输出的 SHA-256 如下。

| 复算 | SHA-256 |
| --- | --- |
| 全温角证书 | `d904d38a2b2cd6becb0d24df0822df7628cdcf3a14a719b956ae74ca9e5348fa` |
| C5 全顶规范流 | `213135a66004ef5ffca8483654f82f6facddce99f7c545fb534497a6c300cb40` |
| 宽恢复带规范排除 | `bdf3ef8c4bea54af173f6da280d0ed78236e6f0b98a15dd61c4f100cde2d4ab6` |
| 全圆径向证书 | `f39ae2c889899b6f7cf703529f6f8dde59a46dc0e73ff2f5c72284257b673da3` |

[replay]: ch39-berend-c3-all-temperature.py
[shell]: ch39-nineteen-lattice-shells.py
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1794f72a2080083b469bb4b1f63bfb5e5/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[arms]: ch39-two-fixed-mass-prime-clock-cross-action.md
[variation]: https://github.com/the-omega-institute/trureturing-experiments/blob/b3844e90a7f2d5ba24aef5c1bb9126ffc20bec45/experiments/ch39-omega-research/replay/ch39-two-arm-finite-haar-wilson.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[restoring]: https://github.com/the-omega-institute/trureturing-experiments/blob/39ca25cd6c502d4e156cbe7e31329e2cdab91486/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-restoring-band-all-scale.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[prime]: ch39-two-clocks-prime-phases.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
