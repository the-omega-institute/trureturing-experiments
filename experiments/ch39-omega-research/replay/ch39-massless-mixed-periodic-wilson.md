# 四个无质量多重态达到零角最佳规范斜率

在原五座 Dirac 塔、自旋 \(0011\)、1 TeV 中心输入和九份 \(10^9\) GeV 的周期复标量家族上，加 \(Q_S,Q_S,U_S,L_D\) 四个零体质量味单态。新增 Dirac 场 \(L_D\) 须带独立的半周期补偿角色。对每个允许的味联络，零 Wilson 角是四维环面的一圈物质势唯一极小。完整有限窗的最佳尺度约为 \(3.03936104837482\times10^{14}\) GeV，三支逆耦合均大于 \(25.3897\)，极差约为 \(0.00397838747883450\)。四场已是下界，达到相同斜率的四场表有两张，按一个 Dirac 计两个四维 Weyl 时最低为五个计数单位。[原调谐构造 15f70e86a][tuned] · [零质量标量格 65c5b5596][grid] · [原费米子相对势 dd3e074][old-energy] · [书稿 #5520][book]

## 1. 场表和最少数

仍取 \(M_{\rm KK}=2\times10^{16}\) GeV、原五步平坦度量、规范零模、原未破缺 SM 的一圈系数和零标量 VEV。原味背景是光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 联络 \(A\)。取 \(b\in\mathbb R^4/\mathbb Z^4\)、\(e=(0,0,1,-1)\)、\(h=e/2\)，原五塔总角色为 \(h+q_rb\)。新增复标量总角色为 \(q_rb\)。新增场为味单态，使用同一平坦动量型 \(Q[n]=|n|^2+(\sum_i n_i)^2\)。对新增 Dirac 场，保留共同自旋 \(\sigma=(0,0,1/2,1/2)\)，另指定固定的平坦线角色 \(-\sigma\)，使总角色为 \(q_rb\)。对 \(L_D\) 即 \(-3b\)。共轭线携带相反角色，半周期点的相反角色模整数相同。两种自旋权重均采用完整的自由塔，每一层分别是一个四维复标量或一个四维矢量型 Dirac。矢量型对在四维包含 \(R\) 和 \(\bar R\) 的两个 Weyl。高斯行列式使用指定的二次算子和零 VEV。零体质量、场表和 Dirac 补偿线均由比较模型指定。[原场表及归一化][tuned]

对色弱重数乘积 \(m_r\) 和 \(q=6Y\)，有 \(T_1=q^2m_r/60\)。令场表的斜率增量为 \((30(\Delta\beta_1-\Delta\beta_2),6(\Delta\beta_2-\Delta\beta_3))\)。复标量系数为 \(T/3\)，矢量 Dirac 系数为 \(4T/3\)。

| 表示 | \(q\) | \(m_r\) | 复标量斜率增量 |
| --- | ---: | ---: | --- |
| \(Q\) | 1 | 6 | \((-14,1)\) |
| \(U\) | −4 | 3 | \((8,-1)\) |
| \(D\) | 2 | 3 | \((2,-1)\) |
| \(L\) | −3 | 2 | \((-2,1)\) |
| \(E\) | 6 | 1 | \((6,0)\) |

从 SM 的 \((218,23)\) 到 \((190,28)\) 需要 \((-28,5)\)。Dirac 把表中增量乘四。共轭保留群指标和 \(m_r\)。程序逐场枚举 20 个表示、自旋、共轭标记组成的无序可重复场表。场数为 \(0,1,2,3,4\) 的枚举量分别为 \(1,20,210,1540,8855\)。按 Dirac 双计时，另枚举五场表中的五个纯标量，覆盖所有成本至多五的谱。穷举结果如下。

| 达到目标斜率的四场表 | 区分共轭标记的表数 | 复标量加 Dirac 计数 | 复标量加 Weyl 计数 | \(\Delta\beta\) |
| --- | ---: | ---: | ---: | --- |
| \(Q_S,Q_S,U_S,L_D\) | 12 | 4 | 5 | \((22,50,25)/30\) |
| \(L_S,E_S,Q_D,E_D\) | 16 | 4 | 6 | \((37,65,40)/30\) |

第一行的 12 种标记来自两份相同 \(Q_S\) 的三种无序共轭选择，再乘 \(U_S,L_D\) 各两种。若将一个矢量型 Dirac 的 \(R\) 与 \(\bar R\) 视为同一物理场，第一行只有六种标量标记，第二行有四种。对角势和规范系数，共轭标记完全等价。四场最少性同时适用于达到斜率及达到斜率并具有统一真空保证，因为第一行实现两个要求。按 Weyl 计数，第一行在成本五唯一，取共轭等价。

纯标量最小实现 \(2Q_S+3L_S+E_S\) 的 \(\Delta\beta=(17,45,20)/30\)。第一行每支增加 \(1/6\)，第二行每支增加 \(2/3\)。一个零质量周期 Dirac 的规范贡献恰为四个同型复标量的贡献，包含相同的完整非零 KK 曝光。这把任意这里允许的混合谱映入已公开的纯标量斜率问题。因而在 \([10^{13},10^{15}]\) GeV，原有的唯一极小斜率 \((190,28)\) 仍是此混合类的锐下界。[整数格与精确阈值的公开复算][grid] · [本次穷举脚本][replay]

## 2. 四维 Wilson 势

用 \(w\in\mathbb Z^4\setminus\{0\}\)、\(x=2\pi w\cdot b\)、\(f_j(x)=1-\cos(jx)\)。令 \(\rho(w)=|w|^2-(\sum_i w_i)^2/5\)，自由绕行因子为 \(k_w(\tau)=\pi^2 e^{-\pi^2\rho(w)/\tau}/(\sqrt5\,\tau^2)\)。在以 \(M_{\rm KK}^4\) 归一的相对势中，一份复标量分量乘 \(+k_w f_{|q|}/(16\pi^2)\)，Dirac 分量乘同项的 \(-2\)。上述项以 \(\tau^{-3}d\tau\) 积分。原五塔使用 \(|a_w(\tau)|\le4k_w(\tau)\) 的实绕行系数及二阶自旋。旧五塔与九份有质量家族的合计，对任意 \(A\) 和最近整格代表 \(b\ne0\) 已严格大于 \(0.0040929|b|^2\)。[原热核支配][old-energy] · [九份家族的全环面势界 §2][tuned]

第一行谱的新增多项式为
\[
 P_1(x)=12 f_1+3f_4-4f_3=8(1-c)(3c^3+c^2-2c+1),\qquad c=\cos x.
\]
在 \(c\in[-1,0]\)，括号等于 \(1+c(c+1)(3c-2)\ge1\)。在 \(c\in[0,1]\)，括号等于 \(3c^3+(1-c)^2\)。当 \(c\le1/2\) 时平方项至少 \(1/4\)，当 \(c\ge1/2\) 时三次项至少 \(3/8\)。所以 \(P_1\ge2f_1\)。取 \(w=\pm e_i\) 的八个绕行，依次使用 \(\rho(w)=4/5\)、\(f_1(2\pi b_i)\ge8b_i^2\) 和
\[
 \int_0^\infty k_w(\tau)\tau^{-3}\,d\tau=\frac{6}{\sqrt5\,\pi^6\rho(w)^4}.
\]
新增贡献至少为 \(12|b|^2/(\sqrt5\pi^8(4/5)^4)\)。加上旧界，得到
\[
 \frac{V_A(b)-V_A(0)}{M_{\rm KK}^4}>0.0054737\,|b|^2
 \qquad(b\ne0).
\]
绝对收敛来自直径 \(j\) 壳的 \(20j^3+10j\) 个整数绕行及 \(\rho\ge j^2/2\)。二阶微分至多增加一幂 \(\rho\)，所以在零角也得到 \(D_b^2 V_A(0)\succeq2(0.0054737)M_{\rm KK}^4 I\)。若另指定一个取得最小值的味方向基线 \(B(A)\)，把本相对势加到基线上得到联合极小点集 \(\arg\min B\times\{0\}\)。[质量损失与整格求和][tuned] · [精确多项式及区间检查][replay]

第二行的新增多项式是 \(P_2=-12f_1+2f_3-f_6\)。将 \(-P_2/(1-c)=12+2(1+2c)^2(4c^3-3c)\) 在 \([-1,0]\)、\([0,1/2]\)、\([1/2,1]\) 分别写成五阶 Bernstein 基底，三段最小系数依次为 \(10,4,9/5\)，故 \(P_2\le-(9/5)f_1\)。在 \(x=\pi\) 有 \(P_2(\pi)=-20\)。即使把九份重家族暂取零质量，它与最坏费米子支配界合计的逐绕行下界 \(F+P_2\) 在 \(x=\pi\) 为 \(-4\)，其中 \(F=\sum_r m_r f_{|q_r|}\)。第二行能否在同一味联络类上保住零角，尚需控制原五塔的带符号绕行项。[旧五塔最坏绕行界][old-energy] · [多项式符号复算][replay]

完整家族还给出一个可严格降能的通用谱反例。在原五塔和九份重标量家族的基线上加九份零体质量、同补偿角色的完整味单态 Dirac 家族。新增规范系数为每支 24。用 36 份零体质量的完整周期复标量家族替换它们，会给出相同的三支一圈规范阈值，且增加角势。Dirac 的角势逐绕行为 \(-18F\)，旧费米子贡献至多 \(8F\)，九份重标量至多 \(9F\)。合计至多 \(-F\)。任意 \(b\ne0\) 至少有一个坐标绕行使 \(f_1>0\)，因此在每个允许的 \(A\) 上都降低相对势。取 \(b=h\) 时 \(F(\pi)=16\)，仅 \(w=\pm e_3,\pm e_4\) 已给相对势上界 \(-24/(\sqrt5\pi^8(4/5)^4)\)。这一半周降能在加入第一行的四场之后仍成立，因为在该角 \(P_1=F\) 逐绕行相等，且重标量质量使其贡献在 \(F>0\) 的绕行上严格小于 \(9F\)。这项反例考察相同的规范阈值能否固定势能符号。加 24 的公共系数会在 \(\mu_*\) 耗尽三支原有的正逆耦合。[归一化及原谱][tuned] · [复算][replay]

## 3. 正耦合和实际零点

令 \(\ell=\log(\mu/(1\,{\rm TeV}))\)，\(a=(M_{\rm KK}/\mu)^2\)，\(c_{\rm UV}=4\times10^{26}\)，\(A^0_i=4\pi/(g_i^0)^2\)，\(g^0=(0.467453,0.63811,1.0583)\)。原五塔和九份重家族在 \(b=0\) 给公共阈值。记周期零质量曝光为 \(W_0=\ell+\delta\)，\(\delta\) 为全部非零 KK 项，整个窗 \(0<\delta<10^{-170}\)。两张四场表均使
\[
 2\pi(A_1-A_3)=2\pi(A^0_1-A^0_3)-11\ell+\delta/10 .
\]
两条相邻差在闭窗均严格下降，共同的唯一极差极小点为 \(A_1=A_3<A_2\)。保留全部有限窗时，
\[
 303936104837480 <\mu_*/{\rm GeV}<303936104837485,\qquad
 0.00397838747883<\Delta_*<0.00397838747884 .
\]
第一行的逆耦合约为 \((25.38977083443,25.39374922191,25.38977083443)\)，第二行约为 \((23.28573585518,23.28971424266,23.28573585518)\)。计算保留重家族匹配窗的指数积分减项及原半角色谱隙给出的统一曝光界。因新场和重标量的周期热迹均大于等于其移角热迹，在 \(|d|\le 10^{-3},\, b=de\) 的同一尺度，第一行的三支仍大于 \(25.3897\)。这里用原五塔逐塔曝光小于 \(10^{-200}\) 覆盖其低角变化。[中心值与匹配归一化][tuned] · [低角谱隙][gap] · [区间复算][replay]

取 \(b=de\)、\(d\) 为距整数最近的周数。固定 \(\mu_*\)，Poisson 二阶矩给 \(\sum_w(w\cdot e)^2 k_w(\tau)\le \tau\Theta_0(\tau)/\pi^2\)。因此在每个固定 \(A\) 上，三对逆耦合差的角偏差逐对至多 \(1.4\times10^{28}d^2\)。该常数用新增规范系数、重家族积分上界 \(M_{\rm KK}^2/m^2\) 和原五塔、无质量新增场的窗长上界 \(c_{\rm UV}\) 求得。势能上界则用 \(1-\cos z\le z^2/2\)、\((w\cdot e)^2\le 2\rho(w)\)、绝对绕行荷平方权重 2136 及 \(\sum_{w\ne0}\rho(w)^{-3}\le8(20\zeta(3)+10\zeta(5))\)。于是
\[
 \left|\Delta(A,de)-\Delta_*\right|\le 1.4\times10^{28}d^2,\qquad
 0.0109474d^2\le \frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}\le 411d^2
 \quad (|d|\le10^{-3}).
\]
[原零角热迹矩][tuned] · [二阶常数复算][replay]

复用公开的 \(2^{-96}\) 二进有理高度隔离、Hardy \(Z\) 符号和稳定首钟 theta 证书，在固定 \(\mu_*\) 重算四枚实际零点。对每个平坦场保留质量平方 \(m^2/M_{\rm KK}^2+2q^2d^2\) 的 \(n=0\) 指数积分。对 \(n\ne0\)，范数三角不等式给 \(Q[n+qde]\ge0.98Q[n]\) 于整条 \(|d|\le10^{-3}\) 带，且匹配曝光尾小于 \(10^{-170}\)。原五塔按逐塔统一界计入。下表的极差按九位小数舍入，势差上界向上取整。

| 正零点编号 | \(d\)（周，近似） | 固定尺度逆耦合极差 | 无量纲角势差上界 |
| ---: | ---: | ---: | ---: |
| 237 | \(+0.0000217733990\) | 2.572113341 | \(1.946\times10^{-7}\) |
| 315 | \(+0.000853581435\) | 3.064172705 | \(2.990\times10^{-4}\) |
| 483 | \(-0.000877282154\) | 3.068101481 | \(3.158\times10^{-4}\) |
| 754 | \(+0.000746019698\) | 3.045052173 | \(2.284\times10^{-4}\) |

四枚的三支均为正。用经典 RH 输入和公开的双钟盒定理，在稳定首钟开区间取内部中心 \(u_0\)，以 \((u_0,0)\) 为中心，每个充分高的倍高窗有至少 \(c_0T/\log T\) 枚计重实际零点，其差钟距离整数为 \(O(1/\log T)\)。在这些零点各自稳定的味联络上，固定谱和尺度给出 \(\Delta_*+O((\log T)^{-2})\)，以及各自相对零角的势差 \(O((\log T)^{-2})\)。仍需量化盒定理的起算高度以保证指定容差的首个编号。精确零角编号未知。Omega Math 所引经典 RH 有冻结声明及公理记录。本报告的双钟应用、场计数与角势属于公开推导及区间复算。由一个统一作用量导出补偿线、零质量谱、味方向基线和匹配输入仍是独立问题。[已有低角实际编号及稳定性][ordinals] · [高度隔离与 theta 实现][ordinal-code] · [双钟盒计数][boxes] · [Omega Math 第十五章][omega] · [冻结 RH][frozen]

## 4. 复算

用 Python 3.12.13 和 python-flint 0.9.0，在此目录或下载包解压目录运行。程序核验固定源文件摘要，复用已发布的规范格和九家族界，输出独立场表穷举、全谱区间、四枚实际零点数值和势差界。

~~~sh
python3 -B ch39-massless-mixed-periodic-wilson.py
python3 -B -O ch39-massless-mixed-periodic-wilson.py
~~~

[tuned]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/65c5b559641513fefaf8831703133c662b1f4f1f/experiments/ch39-omega-research/replay/ch39-massless-periodic-scalar-gauge-minimax.md
[old-energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/1c11383be8ba9feb07d17f0279d163b035825bb7/experiments/ch39-omega-research/replay/ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[ordinal-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/fe6c558c9bd889a66b7b9a2ac740f0ed381efc3c/experiments/ch39-omega-research/replay/ch39-periodic-scalars-actual-zero-angle-tolerance.py
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-massless-mixed-periodic-wilson.py
