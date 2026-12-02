# 两档体质量场表在短线匹配带上的 Wilson 恢复力

在五步四环面上，固定光滑、荷三、保联络 \(C_5\) 等变的自对偶 \(SU(2)\) 味联络 \(A\)，自旋结构 \(0011\)，以及 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。沿 \(b=d e\)、\(e=(0,0,1,-1)\) 独立变动平坦超荷角 \(d\)，以周为单位。保留原五座 Dirac 塔、两档普通周期味单态复标量及零标量 VEV。令 \(F(d)=[V_A(de)-V_A(0)]/M^4\) 为全固有时一圈实物质势的相对值。则 \(F''(0)\ge0.0163716\)。在 \(|d|\le93.49\times10^{-9}\) 内，\(F''(d)>0.0163715754425\)。在实际匹配的正负两带 \(93.34\le10^9|d|\le93.49\) 上，有 \(\operatorname{sgn}(d)F'(d)>1.52812\times10^{-9}\)。物理力 \(-M^4F'(d)\) 指向零角。两枚已有精确编号的有限容差候选都位于这两带内。[两档场表与二次势界][mass] · [正负匹配闭段][band] · [有限零点隔离][zeros]

## 势的归一化与偶性

在周期一坐标上，内度量是 \((2\pi/M)^2G_0\)，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。记 \(q_*(w)=w^{\mathsf T}G_0w\)，\(\ell=w_3-w_4\)，\(\tau=M^2 t\) 为无量纲固有时。四维外动量的高斯积分给 \((4\pi t)^{-2}\)，除去 \(M^4\) 后，一个复标量的固有时因子是 \(-1/(16\pi^2)\)。一个 Dirac 层的因子是 \(+2/(16\pi^2)\)。费米热迹按负手征平方计数，每个正本征态配成一个 Dirac 层。自对偶性消去该手征的曲率项，得到两份秩二味协变标量核。指标给出的三枚 Weyl 零模的质量与平坦角色无关，零绕行和角无关的局部项也在同一联络的势差中相消。[费米计数与势差][fermion] · [标量行列式与度量][radial]

自由标量的 Poisson 系数是
\[
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}\exp[-\pi^2q_*(w)/\tau].
\]
费米覆盖热核的绕行系数 \(a_w(\tau)\) 由覆盖核端点用甲板作用识别再取迹积分。平行四元数反酉与覆盖核及甲板作用对易，故 \(a_w(\tau)\) 为实数。自伴性使 \(a_{-w}=\overline{a_w}=a_w\)。覆盖核支配给 \(|a_w|\le4k_w\)。共同自旋角色 \((0,0,1/2,1/2)\) 乘入 \((-1)^\ell\)。将全部有向绕行 \(w\) 与 \(-w\) 配对，带六倍超荷 \(q_r\) 的费米势差因子成为 \((-1)^\ell a_w(\cos(2\pi q_r\ell d)-1)\)。周期标量的对应因子是 \(e^{-\tau(m/M)^2}k_w(\cos(2\pi q_r\ell d)-1)\)。两类级数均为偶函数。求和遍历全部 \(w\ne0\)，配对后仍按有向绕行计数。[覆盖核实性与支配][fermion] · [逐次微分的原费米论证][hessian]

对每个非零 \(w\)，换元 \(v=\pi^2q_*/\tau\) 得
\[
 \frac{1}{16\pi^2}\int_0^\infty \tau^{-3}k_w(\tau)\,d\tau
 =C q_*^{-4},\qquad C=\frac{6}{16\sqrt5\,\pi^8}.
\]
体质量的指数权至多为一。设 \(D_r=\dim r_2\dim r_3\)，\(N_{r,0}\) 和 \(N_{r,1}\) 是零质量与 \(10^9\,\mathrm{GeV}\) 档的复标量重数，后一档计入九份完整家族。将 \(F\) 写成 \(\sum_{r,w\ne0}B_{rw}(\cos(2\pi q_r\ell d)-1)\)，则
\[
 |B_{rw}|\le C D_r(8+N_{r,0}+N_{r,1})q_*^{-4}.
\]
这里的 8 来自 Dirac 行列式的 2 与负手征覆盖核的秩 4。按 \(Q,U,D,L,E\) 排列，\(q=(1,-4,2,-3,6)\)，\(D=(6,3,3,2,1)\)，两档重数分别为 \((2,1,0,0,0)\) 和 \((10,9,9,15,9)\)。因此 \(W_k=\sum_r D_r(8+N_{r,0}+N_{r,1})q_r^k\) 给 \(W_2=2214,\ W_4=40518\)。[场表与源势界][mass]

将 \((w_1,w_2,w_3,w_4,0)\) 模共同平移的代表取最小坐标为零，记其直径为 \(j\)。该直径恰有 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 项。五个坐标相对其均值的平方偏差和等于 \(q_*\)，仅取最大和最小两个坐标即给 \(q_*\ge j^2/2\)。同时 \(|\ell|\le j\)。于是 \(\sum_{w\ne0}|\ell|^k q_*^{-4}<\infty\) 对 \(k=0,1,2\) 成立，最慢的二阶壳项衰减为 \(O(j^{-3})\)。这同时给出固有时与绕行的绝对积分和，及其至多二阶导数的全圆一致收敛。因此 \(F\in C^2\)，可以逐次微分，且 \(F'(0)=0\)。由源二次下界 \(F(d)\ge0.0081858d^2\) 及 \(\lim_{d\to0}2F(d)/d^2=F''(0)\) 得 \(F''(0)\ge0.0163716\)。[直径壳与余项][radial] · [源二次下界][mass]

## 近壳与远壳

二阶求导带来 \((2\pi q_r\ell)^2\)。计算 \(F''(d)-F''(0)\) 再带来 \(1-\cos(2\pi q_r\ell d)\)。取 \(J=10^6\)，近壳用 \(1-\cos y\le y^2/2\)，以及
\[
 \sum_{1\le j\le J}(20j^3+10j)j^{-4}
 \le 20(1+\log J)+10\zeta(3).
\]
在 \(|d|\le93.49\times10^{-9}\) 下得到近壳曲率变差绝对值上界
\[
 C(2\pi)^4 d^2 W_4\,8[20(1+\log J)+10\zeta(3)]<2.406313\times10^{-8}.
\]
远壳用 \(1-\cos y\le2\)，并以积分控制 \(j^{-3},j^{-5}\) 的尾，给对应上界
\[
 C(2\pi)^2 W_2\,32[10/J^2+2.5/J^4]<4.94351\times10^{-10}.
\]
近壳的四次角色矩只用于有限 \(J\)。把它直接用到无限尾会引入调和级数。脚本在舍入前相减，得到全区间严格曲率下界 \(0.0163715754425\)。从零点积分该下界，对任意 \(0<|d|\le93.49\times10^{-9}\) 有
\[
 \operatorname{sgn}(d)F'(d)>0.0163715754425\,|d|.
\]
在匹配带上乘以最小绝对角 \(93.34\times10^{-9}\)，即得开头的常数恢复力界。[有理复算][replay]

## 实际零点与剩余势的必要条件

冻结的经典 RH 声明提供全局临界线结论。对于此处两枚编号，公开的有限证书独立使用全临界带端点计数差一及 Hardy \(Z\) 异号，隔离了两枚简单临界线零点。复算沿用已认证的有号角端点，并检查带内归属。每枚零点使用自己由稳定首钟选定的联络 \(A\)，再固定它计算 \(d\) 的变分。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限零点证书][zeros]

| 正零点编号 | \(10^9 d\) 的严格包围 | 势的有号斜率 |
| ---: | ---: | --- |
| 1665780304 | \((-93.3795355399,-93.3795355397)\) | \(F'(d)<-1.52812\times10^{-9}\) |
| 2852211511 | \((93.4152325953,93.4152325955)\) | \(F'(d)>1.52812\times10^{-9}\) |

若额外的归一化势为 \(W(d)=\sum_{n\ge1}a_n(1-\cos(2\pi n d))\)，其中 \(a_n\) 为实数且 \(\sum n^2|a_n|<\infty\)，则 \(|\sin(2\pi n d)|\le 2\pi n|d|\) 给 \(|W'(d)|\le(2\pi)^2|d|\sum n^2|a_n|\)。若 \(F+W\) 在该区间内非零角驻定，则 \(W'(d)=-F'(d)\)，故
\[
 \sum_{n\ge1}n^2|a_n|>
 \frac{0.0163715754425}{(2\pi)^2}>0.00041469685.
\]
这一门槛按 \(M^4\) 归一化，并使用周作角单位。它是允许 \(d\) 独立变分时的必要条件。完整真空还须由共同作用给出剩余角力的符号与大小、角与径向及味联络联合稳定性、两档质量和零标量 VEV。精确规范交汇与第 39 章的统一问题仍开放。[全圆径向结果][radial] · [固定尺度有限匹配][band]

## 复算

在本目录用 Python 3 标准库运行。程序用 Machin 公式的交错级数夹住 \(\pi\)，用整数平方根给 \(\sqrt5\) 下界，用 \(\log(10)=2\,\operatorname{atanh}(9/11)\) 的几何尾给 \(\log J\) 上界，并用积分尾给 \(\zeta(3)\) 上界。所有阈值由有理数严格比较。热核支配、源势下界及零点隔离取自上述固定公开证据。脚本复算曲率、恢复力、Fourier 门槛和已认证角窗的归属。[复算脚本][replay]

~~~sh
python3 -B ch39-two-fixed-mass-short-line-restoring-force.py
python3 -B -O ch39-two-fixed-mass-short-line-restoring-force.py
~~~

[replay]: ch39-two-fixed-mass-short-line-restoring-force.py
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[band]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
