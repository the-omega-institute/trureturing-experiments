# 三代味线涡旋的八维 Einstein–Maxwell–Higgs 障碍

取标记四环面 \(X\)，固定 \(c_1(B)=e_{12}+3e_{34}\) 与荷三线丛 \(L=B^3\)。在光滑翘曲度规 \(G=e^{2A}g_4+h\) 上，这个最小两导数作用的 Einstein 方程要求 \(V+\Lambda_8/\kappa_8\) 在某点严格为负。这个结论允许任意内度规、任意内部 Maxwell 对偶分解和变模 Higgs 场。若进一步要求原公开的平坦 Kähler 涡旋解作为无翘曲直积的物质源，外部 Einstein 方程已经给出矛盾，对任意常数 \(\Lambda_8\) 都成立。原涡旋确实解出固定度规的物质方程。这里检验它能否同时解出引力方程。[固定三分量涡旋][vortex] · [Q4 原问题][q4]

## 作用、应力和两条迹

令 \(X\cong T^4\) 光滑、连通、闭且定向，\(h\) 正定，\(A\in C^\infty(X)\)，\(g_4\) 为四维 Lorentz 度规。采用圆球正曲率的符号，\(\Delta_h=\operatorname{div}_h\nabla_h\)。实联络记为 \(a\)，\(D=d-ia\)，曲率为 \(F\)，故 \([F/(2\pi)]=c_1(L)\)。若用 \(B\) 上的联络 \(a_B\)，则 \(a=3a_B\)，相同 Maxwell 项写成 \(e=3e_B\)。场 \(a,s=(s_1,s_2,s_3)\) 均从 \(X\) 拉回，\(n=\sum_j|s_j|^2\)。使用自然单位与参数 \(\kappa_8=8\pi G_8>0\)、\(e^2>0\) 和常数 \(\Lambda_8\)。作用为
\[
S=\int dV_G\left[\frac{R(G)-2\Lambda_8}{2\kappa_8}
          -\frac{F_{MN}F^{MN}}{4e^2}
          -\sum_j G^{MN}\operatorname{Re}\langle D_Ms_j,D_Ns_j\rangle
          -V(n)\right].
\]
第一部分允许任意光滑 \(V\)。第二部分取原临界势 \(V(n)=e^2(\tau-n)^2/2\)。记 \(\rho=|F|_h^2/(2e^2)=F_{mn}F^{mn}/(4e^2)\)，\(H_{mn}=\operatorname{Re}\sum_j\langle D_ms_j,D_ns_j\rangle\)，\(H=h^{mn}H_{mn}\ge0\)。度规变分给出
\[
T_{\mu m}=0,\qquad
T_{\mu\nu}=-(\rho+H+V)G_{\mu\nu},\qquad
T_{mn}=\frac1{e^2}F_{mp}F_n{}^p+2H_{mn}-(\rho+H+V)h_{mn}.
\]
内迹是 \(-2H-4V\)，因为 \(F_{mp}F^{mp}/e^2=4\rho\)。八维迹是 \(-4\rho-6H-8V\)。以内部 Weyl 变分独立核对，Maxwell、Higgs 动能与势乘以体积元后分别具有权重 \(0,2,4\)。外部 Weyl 变分给三项同一个权重 \(4\)。

Einstein 方程取 \(\mathcal G(G)+\Lambda_8 G=\kappa_8 T\)。迹反转得到 \(\operatorname{Ric}(G)=\Lambda_8 G/3+\kappa_8(T-T^P{}_P G/6)\)。因此加在物质势上的等效常量为 \(\Lambda_8/\kappa_8\)。令 \(U=V+\Lambda_8/\kappa_8\)。翘曲 Ricci 张量的外块为 \(\operatorname{Ric}(g_4)-(\Delta_h A+4|dA|_h^2)G_{\rm ext}\)，内块为 \(\operatorname{Ric}(h)-4(\nabla_h^2 A+dA\otimes dA)\)。例如混合 Christoffel 符号是 \(\Gamma^\mu{}_{\nu m}=\delta^\mu_\nu\partial_m A\)、\(\Gamma^m{}_{\mu\nu}=-G_{\mu\nu}\partial^m A\)。由于外块右端只给出乘在 \(g_4\) 上的内部函数，任何解都满足 \(\operatorname{Ric}(g_4)=\lambda_4g_4\)，其中 \(\lambda_4\) 是常量。无需预先限制外部曲率符号或假定最大对称性。两式是
\[
\begin{aligned}
e^{-2A}\lambda_4-\Delta_h A-4|dA|_h^2 &= \tfrac{\kappa_8}{3}(U-\rho),\\
R_h-4\Delta_h A-4|dA|_h^2 &= \tfrac{4\kappa_8}{3}(U+2\rho)+2\kappa_8 H .
\end{aligned}
\tag{1}
\]
外部迹反转抵消了 \(H\)。内部 Maxwell 应力只在内迹抵消，剩余的正系数 \(8\kappa_8\rho/3\) 来自八维迹。外式乘 \(e^{4A}\) 积分给出
\[
3\lambda_4\int_X e^{2A}dV_h=\kappa_8\int_X e^{4A}(U-\rho)dV_h .
\tag{2}
\]
这一等式在 \(U\le0\) 处处成立时给出 \(\lambda_4<0\)，因为指定通量使 \(\rho\) 不恒为零。若 \(U\) 变号，外部系数的符号由右端的加权差决定。

## 任意翘曲的内标量曲率

四维共形度规 \(\widetilde h=e^{4A/3}h\) 给出
\[
e^{4A/3}R_{\widetilde h}
=R_h-4\Delta_h A-\tfrac83|dA|_h^2
=\tfrac43\left[\Lambda_8+\kappa_8(V+2\rho+\tfrac32 H)+|dA|_h^2\right].
\tag{3}
\]
这里 \([V]=[\rho]=[H]=L^{-8}\)、\([\kappa_8]=L^6\) 且 \([\Lambda_8]=[|dA|_h^2]=L^{-2}\)。若括号处处非负且至少一点为正，则 \(-6\Delta_{\widetilde h}+R_{\widetilde h}\) 的第一特征值严格为正。其 Rayleigh 分子由非负两项组成。零本征值会迫使本征函数恒定并在正曲率区消失。取正第一本征函数 \(u\)，\(u^2\widetilde h\) 就具有处处正的标量曲率。

环面排除这样的度规。假设 \(h_+\) 的标量曲率下界为 \(r>0\)。在有限的 \(N^4\) 重覆盖 \(X_N=\mathbb R^4/(N\mathbb Z)^4\) 上拉回 \(h_+\)，保留同一标量下界。取线丛 \(Q_N\) 带曲率
\[
\mathcal F_N=-\frac{2\pi i}{N^2}(dx_1\wedge dx_2+3dx_3\wedge dx_4).
\]
在覆盖自身的单位周期基 \(u_j=x_j/N\) 中，这个丛的类是 \(du_1\wedge du_2+3du_3\wedge du_4\)。它可以由实联络势 \(2\pi(x_1dx_2+3x_3dx_4)/N^2\) 及格平移的酉转换函数得到。沿第一、三坐标移动 \(N\) 时，势分别加上 \(d(2\pi x_2/N)\) 与 \(d(6\pi x_4/N)\)。整周期保证转换函数相容。物理味线拉回后的类随 \(N\) 放大，扭曲丛 \(Q_N\) 则在每个覆盖上取上述固定周期。环面的切丛平凡且有自旋结构，Atiyah–Singer 公式给
\[
\operatorname{ind}D^+_{Q_N}=\int_{X_N}\widehat A\,\operatorname{ch}(Q_N)
=\tfrac12\int_{X_N}c_1(Q_N)^2=3 .
\]
若 \(h_+\ge m\sum_jdx_j^2\)，可取 \(m>0\) 与 \(N\) 无关。Clifford 曲率项在正交标架的范数至多为 \(\sqrt6|\mathcal F_N|_{h_+}\le 2\pi\sqrt{60}/(mN^2)\)。当 \(N^2>8\pi\sqrt{60}/(mr)\)，扭曲 Lichnerowicz 恒等式 \(D_{Q_N}^2=\nabla^*\nabla+R/4+c(\mathcal F_N)\) 令两手征的核都为零，与指标 \(3\) 冲突。[既有四环面小曲率扭曲][maxwell] · [纯规范八维共形证明][ym] · [Gromov–Lawson](https://www.numdam.org/item/PMIHES_1983__58__83_0/)

因此耦合解的括号必须在某点为负，或处处为零。特别地，必要条件为
\[
\frac{\Lambda_8}{\kappa_8}\le -\min_X\left(V+2\rho+\tfrac32 H+\frac{|dA|_h^2}{\kappa_8}\right),
\tag{4}
\]
取等要求括号在全空间逐点为零。由于 \(\int_X F\wedge F=(2\pi)^2\,54>0\)，若 \(U\ge0\) 处处成立，则 (3) 在 \(F\ne0\) 处严格为正，从而排除耦合解。临界势非负，所以此模型要求 \(\Lambda_8<0\)。式 (4) 是针对实际场与度规的必要条件。仅有负的裸常数时，式 (2) 的加权势仍可有正贡献。变号 \(U\) 的一般翘曲存在性和外曲率符号仍待判定。

在纯规范极限 \(H=V=0\)，若把本作用的 \(\rho\) 与旧报告的规范能量密度相认，(1)–(3) 恢复任意对偶性纯 Yang–Mills 报告的迹和共形公式。旧纯规范模型由 \(\Lambda_8<0\) 直接推出外 Ricci 系数为负。旧自对偶结果还使用纯规范方程和逐点零内部应力，令翘曲恒定、内部平坦、\(\Lambda_8=-2\kappa_8\rho\)，最大对称时 \(K=-\kappa_8\rho/3\)。这里的 Maxwell 方程含有 Higgs 电流，标量也提供内部应力。早期四维欧氏 Einstein–Maxwell 结果使用 \(R_h=4\Lambda\)，与这里的八维迹反转具有不同假设。既有加权一形式的零能量条件结果给正外曲率另一种必要条件。本文只使用本作用的逐点应力且接受任意对偶性，外部曲率未预设。[任意对偶性纯 Yang–Mills][ym] · [纯自对偶报告][selfdual] · [四维欧氏 Maxwell][maxwell] · [加权零能量条件][nec]

## 固定平坦 Kähler 度规上的实际涡旋

令 \(A\) 恒定并吸收到物理外度规，取原乘积复结构上的任一固定平坦 Kähler 度规 \((h,\omega)\)，\(dV_h=\omega^2/2\)，\(F_0=2\pi(3dx_1\wedge dx_2+9dx_3\wedge dx_4)\) 为该类的正平移不变形式。原涡旋满足
\[
 F^{0,2}=0,\qquad \bar\partial_a s_j=0,\qquad
 t=\Lambda_\omega F=e^2(\tau-n),\qquad n\not\equiv0 .
\]
这包括指定三个无公共零点的涡旋，也允许有限分量有公共零点的非零 BPS 解。设 \(q(y)=F\wedge F/dV_h\)。在酉标架写实 \((1,1)\) 曲率的两个特征值为 \(f_1,f_2\)，则 \(t=f_1+f_2\)、\(|F|_h^2=f_1^2+f_2^2\)、\(q=2f_1f_2\)。因此
\[
 V-\rho=\frac{t^2-|F|_h^2}{2e^2}=\frac{q}{2e^2},\qquad
 \lambda_{\mathrm{phys}}=\frac{\Lambda_8}{3}+\frac{\kappa_8}{6e^2}q(y) .
\tag{5}
\]
这里 \(\lambda_{\mathrm{phys}}\) 是物理外度规的 Ricci 系数。任何常数裸项都只能平移这个系数。直积要求 \(q\) 恒定。其必取正值 \((2\pi)^2\,54/\operatorname{Vol}_h(X)\)，并有 \(F^2=F_0^2\)，因为 \(F_0^2/dV_h\) 恒定且两者的积分相同。

在这一假设下 \(F\) 每点的两特征值同号，符号在连通环面上保持一致。由 \(\int_X F\wedge\omega=\int_X F_0\wedge\omega>0\)，可知 \(F>0\) 且是 Kähler 形式。在固定类与体积形式下的 Monge–Ampère 唯一性可直接检验。相对于 \(F_0\) 的两个正特征值 \(a_1,a_2\) 满足 \(a_1a_2=1\)，所以 \(F\wedge F_0=\tfrac12(a_1+a_2)F_0^2\ge F_0^2\)。积分由同调取等，故处处取等而 \(a_1=a_2=1\)。由此 \(F=F_0\)。

第三个涡旋方程于是迫使 \(n\) 为正常数。固定第二因子的坐标，沿第一因子的小圆盘选全纯标架，令 \(z=x_1+ix_2\) 为局部坐标。Chern 曲率 \(F_0\) 允许把标架的模长平方写为 \(\exp(-c|z|^2)\)，其中 \(c=3\pi>0\)。因为 \(F_0=i(-\partial\bar\partial\log|\mathrm{frame}|^2)\)，可能的额外实调和项可以由改变全纯标架吸收。若全纯系数为 \(g_j(z)\)，就应有 \(\sum_j|g_j(z)|^2=n\exp(c|z|^2)\)。取 \(z^r\bar z^s\) 的系数矩阵，\(r,s=0,\ldots,m\)，其中 \(m\) 为分量数。左端由 \(m\) 个全纯 Taylor 系数列的外积组成，秩至多为 \(m\)。右端的对角元为 \(nc^r/r!>0\)，秩为 \(m+1\)。这个矛盾对三分量只需核对四阶方阵。故任一非零 BPS 涡旋的 \(q\) 必有空间变化，固定平坦 Kähler 直积的外方程无法成立。这里用的是原物质解的 BPS 方程，变翘曲的耦合问题只使用 (1)–(4)。[原涡旋的临界势和存在范围][vortex] · [原定模有限阶秩证明][jets]

零凝聚的 BPS 临界点给出取等见证。若 \(s=0\)，(5) 及上述唯一性仍要求 \(F=F_0\)，临界关系为 \(e^2\tau=\Lambda_\omega F_0\)。此时 \(V=\rho+q/(2e^2)\)。平坦内块的无迹部分要求两个 Maxwell 特征值的绝对值相等。对正 \(F_0\)，这意味着它自对偶，等价于 \(\omega\) 正比于 \(F_0\)。原乘积族中两个因子的面积比须为 \(1:3\)。此时 \(q=2e^2\rho\)，\(V=\rho\)，所以
\[
\rho=\frac{108\pi^2}{e^2\operatorname{Vol}_h(X)},\qquad
\Lambda_8=-3\kappa_8\rho,\qquad
\lambda_{\mathrm{phys}}=-\kappa_8\rho .
\]
取这些常数，平行曲率解出无源 Maxwell 方程，零标量解出标量方程，两个 Einstein 分块都成立，且 (3) 逐点取零。最大对称外部时可取 \(K=-\kappa_8\rho/3\)。该端点的 Higgs 稳定子是整个 \(U(1)\)。保持逐点 \(\mathbb Z_3\) 的非零凝聚仍受上面的直积障碍约束。

## 复算与范围

在公开的 replay 目录或从复算包取出的脚本旁运行
~~~sh
python3 -IB ch39-three-condensate-vortex-gravity.py | diff - ch39-three-condensate-vortex-gravity.json
~~~
程序用 Weyl 权重独立重算应力迹及迹反转，从 Christoffel 符号核对 121 组正交坐标点的二阶度规数据，并精确核对二形式二次系数、覆盖周期、指标、临界点密度和三分量秩矛盾的系数。JSON 的 SHA-256 为 \(\mathtt{40fead4e82a04136c9e9d8d7e009d086fb5b53c2be3c359f6a336dbb284145ca}\)。全局标量曲率排除与复 Monge–Ampère 唯一性由上面的书面证明给出。结论的适用范围是以上光滑闭环面、纯内场、指定最小耦合与正的两导数动能。额外源项、量子校正、本征 Newton 常数与完整 Q4 仍各需独立的模型与方程。[复算程序](ch39-three-condensate-vortex-gravity.py) · [精确结果](ch39-three-condensate-vortex-gravity.json)

[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[jets]: https://github.com/the-omega-institute/trureturing-experiments/blob/1eb066040ce67cb02c7472e186880c8dcae9bb30/experiments/ch39-omega-research/replay/ch39-five-current-free-condensates.md
[ym]: https://github.com/the-omega-institute/trureturing-experiments/blob/6372c66d6f0d91fdb258c479a1e2291673478e33/experiments/ch39-omega-research/replay/ch39-torus-warp-yang-mills-traces.md
[selfdual]: https://github.com/the-omega-institute/trureturing-experiments/blob/13b4271371fe0aa4b484b5c4ea31c4736893947d/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md
[maxwell]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e7e20df83720c5f8e30d754e6b6146a87576f0c/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md
[nec]: https://github.com/the-omega-institute/trureturing-experiments/blob/23f8b99d0056b3db23062ddc73b1b7119879749e/experiments/ch39-omega-research/replay/ch39-weighted-hodge-torus-nec.md
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
