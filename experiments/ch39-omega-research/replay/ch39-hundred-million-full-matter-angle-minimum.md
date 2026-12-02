# 一亿高度以内全物质角激发能的唯一最低编号

固定原五步四环面、五座 Dirac 味塔、自旋 \(0011\)、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和两档共 168 个普通周期味单态复标量分量，标量背景取零。取 \(0<\gamma_n\le10^8\) 的实际 ζ 零点，按全临界带及重数编号。对首钟落在原相邻步 Serre 稳定域内的每枚零点，取它自己的味联络 \(A(u_n)\)，并在同一联络上定义
\[
 E_n=F_{A(u_n)}(d_n),\qquad
 F_A(d)=\frac{V_A(de)-V_A(0)}{M^4},\qquad e=(0,0,1,-1).
\]
这里 \(V_A\) 取全固有时的一圈实物质势，\(d_n\) 以周计。在上述整个稳定编号集合内，**第 138053051 枚唯一最小，每个其他编号的 \(E_n\) 都严格超过它的 \(1.04603\) 倍**。这把已证的纯标量排序增强到含五座费米塔、允许各编号使用不同味联络的角激发能排序。[场表和全环面界][table] · [纯标量结果与规范流][scalar] · [复算][replay]

## 实际编号和首钟

令 \(\theta_s=\arccos(1-s/1734)\)，取 \(u_n=\{(\theta_{724}-\theta_{244})\gamma_n/(2\pi)\}\)，以及 \(d_n=k_n-(\theta_{804}-\theta_{724})\gamma_n/(2\pi)\)，其中 \(k_n\) 为最近整周。即使出现最近整周平局，两代表的势值也由周期性给出同一读数。固定修订 7fe79f9f 覆盖 886,121 个闭窗，在全前缀的 248,008,025 枚计重零点中，恰隔离 \(|d|\le5.78\times10^{-8}\) 的 17 枚。它们的首钟都严格避开半整格，角距严格有序。其余编号的首钟若落在整数处，支点碰撞，若落在非整数半周，则丛严格半稳定。是否有窗外的实际首钟精确命中这些点仍未验证。排序只量化原稳定族内可用的首钟，窗外无需判定每枚的稳定性。[有限闭窗普查][prefix] · [首钟稳定域][stable]

| 编号 \(n\) | \(k_n\) | 有号角 \(d_n\) 的外向有理闭盒（周） |
| ---: | ---: | --- |
| 138053051 | 511300 | \([-1.8733403566,-1.8733403563]\times10^{-9}\) |
| 72129444 | 278400 | \([-5.408307328,-5.408307327]\times10^{-9}\) |
| 41548776 | 166307 | \([1.0366777570,1.0366777571]\times10^{-8}\) |

脚本对 17 个公开高度护栏逐一重算全带端点计数和 Hardy \(Z\) 异号，并从整个高度盒计算两钟及其提升。由表中第一、第二盒与穷尽排序可取 \(|d_{138053051}|<1.874\times10^{-9}\)，其他编号均有 \(|d_n|>5.408\times10^{-9}\)。穷尽性沿用 7fe79f9f 的直接 ζ 包围、Taylor 排除和端点计数。直接 ζ 排除使用《OMEGA MATH》所引的经典 RH 冻结声明把全部零点定位到临界线。这里逐盒见证的实际编号由计数与变号直接推出，物质能量比较是下述模型内的书面证明。[闭窗复算][prefix] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 对所有稳定联络一致的二阶界

记 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)、\(q_*(w)=w^{\mathsf T}G_0w\)、\(\ell=w_3-w_4\)。内度量是 \((2\pi/M)^2G_0\)。按 \((q=6Y,\dim r_3\dim r_2,\text{零质量份数},10^9\,\mathrm{GeV}\text{ 档份数})\) 写场表的五行
\[
 (1,6,2,10),\quad(-4,3,1,9),\quad(2,3,0,9),\quad(-3,2,0,15),\quad(6,1,0,9).
\]
四维外动量积分与行列式符号给每复标量分量的系数 \(-1/(16\pi^2)\)，每 Dirac 层为 \(+2/(16\pi^2)\)。自由 Poisson 绕行核是 \(k_w(\tau)=\pi^2 e^{-\pi^2q_*/\tau}/(\sqrt5\,\tau^2)\)。对稳定联络，负手征平方为两份秩二味协变 Laplace 算子，覆盖热迹系数 \(a_w\) 由四元数结构和自伴性给 \(a_{-w}=a_w\in\mathbb R\)，且 \(|a_w|\le4k_w\)。固定 \(A\) 相减消去零绕行及角无关局部项。三枚手征零模的数目对平坦角色不变。自旋角色是二阶点，乘入 \((-1)^\ell\)。因此绕行傅里叶差都由 \(\cos(2\pi q\ell d)-1\) 给出，遍历全部有向 \(w\ne0\)。[原费米子相对势][fermion] · [归一与逐项微分][force]

\(\int_0^\infty\tau^{-5}e^{-L/\tau}\,d\tau=6L^{-4}\)，其中 \(L=\pi^2q_*(w)\)。两次角导数给每单位荷平方的系数 \(k\ell^2q_*^{-4}\)，其中 \(k=3/(2\sqrt5\,\pi^6)\)。零质量、重质量标量的荷二矩分别为 60、1194，费米绝对界的荷二矩为 \(2\cdot4\cdot120=960\)。直径 \(j\) 的绕行有 \(20j^3+10j\) 项，\(q_*\ge j^2/2\)，\(|\ell|\le j\)。这些界保证二阶导数及低阶级数绝对一致收敛，故 \(F_A\) 是偶的 \(C^2\) 函数，且 \(F_A(0)=F'_A(0)=0\)。[直径枚举与壳层界][radial]

取直径 \(J=12\)，对 \((w,0)\) 模共同平移枚举所有非零代表。任一五坐标置换再把末位移回零，都保持直径及 \(q_*\)。十个坐标对的差平方和是 \(5q_*\)，故固定这一壳中 \(\ell^2\) 的平均为 \(q_*/2\)。这里的 \(1/2\) 仅来自置换平均，正反绕行已经同时计入。有限和与尾为
\[
 S_J=\sum_{0<j\le J}\ell^2q_*^{-4}=\tfrac12\sum_{0<j\le J}q_*^{-3},
 \qquad 0<S_\infty-S_J< T_J=\frac{40}{J^2}+\frac{10}{J^4}.
\]
尾界逐直径用同一个置换平均，再对 \(80j^{-3}+40j^{-5}\) 作积分比较。脚本枚举 122,460 个有向代表，得到 215 个 \(5q_*\) 箱，核对每箱的置换平均并取最大 \(q_*=864/5\)。于是 \(21.65824063642<S_J<21.65824063643\)。重质量档的 \(s=(10^9/M)^2\)，用 \(e^{-s\tau}\ge 1-s\tau\) 得盒内积分相对无质量值至少乘 \(1-sL/3>1-2\times10^{-12}\)。[有限和与质量界复算][replay]

零角标量曲率逐项非负，故可丢掉盒外标量贡献，费米负贡献仍须把全尾扣掉。对任意允许的 \(A\)，
\[
 \begin{aligned}
 F_A''(0)&\ge k\left[(60+1194(1-2\times10^{-12})-960)S_J-960T_J\right],\\
 |F_A''(d)|&\le k\,2214(S_J+T_J)\qquad(d\in\mathbb R).
 \end{aligned}
\]
为在 \(D=93.49\times10^{-9}\) 周的闭段内给出下界，二阶差额带因子 \(1-\cos(2\pi q\ell d)\)。对 \(j\le B=10^6\) 用 \(1-\cos x\le x^2/2\)，荷四矩是 40518。直径壳计数给近壳上界 \(48D^2\cdot40518[20(1+\log B)+10\zeta(3)]/(\sqrt5\,\pi^4)\)。对 \(j>B\) 用 \(1-\cos x\le2\)，给远壳上界 \(2k\,2214 T_B\)。用有限指数级数证明 \(\log B<14\)，并用 \(j\le128\) 的和与积分尾包围 \(\zeta(3)\)。两项之和严格小于 \(2.5\times10^{-8}\)。Machin 公式夹住 \(\pi\)，整数平方根夹住根式。全程用分数比较，由此得到
\[
 F_A''(d)>l=4.25661\quad(|d|\le D), \qquad
 |F_A''(d)|<h=33.88854\quad(d\in\mathbb R).
\]
每个 \(A\) 的曲率可以不同，这两个界对它们同时成立。[曲率变差方法][force] · [分数复算][replay]

## 跨联络的全前缀比较

记最小角编号为 \(n_*=138053051\)。沿各编号自己的联络从零角积分两次，得到 \((l/2)d^2<F_A(d)<(h/2)d^2\) 对 \(0<|d|\le D\) 成立。因此 \(0<E_{n_*}<U=(h/2)(1.874\times10^{-9})^2<5.951\times10^{-17}\)。

- 若另一稳定编号满足 \(|d_n|\le D\)，其 \(E_n/U>(l/h)(5.408/1.874)^2>1.04603\)。这包含角距第二的第 72129444 枚。
- 若 \(D\le|d_n|\le1/2\)，采用 655776a7 第 36 行的全四环面下界。它适用于光滑、自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味联络、同一二阶自旋角色和九份 \(10^9\,\mathrm{GeV}\) 普通周期复标量家族，故逐个覆盖此处的稳定联络。用最近整格立方的代表 \(b=de\)，有 \(|b|^2=2d^2\)，半周端点的代表范数也相同。其余标量绕行贡献逐项非负。于是 \(E_n>0.0081858d_n^2\)，从而 \(E_n/U>0.0081858D^2/U>1.20234\)。[全环面下界][table]

为重放外段常数，将九份重家族先取无质量。八份逐绕行覆盖费米可能降幅，余下一份只取 \(Q\) 的六个分量与 \(w=\pm e_i\) 的八项。因 \(q_*(\pm e_i)=4/5\) 且 \(1-\cos(2\pi b_i)\ge8b_i^2\) 适用于 \(|b_i|\le1/2\)，得系数 \(36/[\sqrt5\,\pi^8(4/5)^4]\)。恢复质量，用 \(1-e^{-s\tau}\le\sqrt{s\tau}\)、\((w\cdot b)^2\le5q_*(w)|b|^2\)。积分给系数损失至多 \(9\cdot120\cdot75\sqrt{s}\sum_{w\ne0}q_*^{-5/2}/(64\sqrt5\,\pi^{9/2})\)。用同一有限盒加直径积分尾验证 \(\sum q_*^{-5/2}<302\)，有理比较给净系数 \(>0.0040929\)。这个比较无需对大角用近零曲率。[原九家族推导][torus] · [分数复算][replay]

在固定规范尺度 \(\mu_*=10^3e^{26.90320645}\,\mathrm{GeV}\) 及整个顶输入带上，第 138053051 枚仍有逆耦合极差 \(\Delta>0.46569\)。在同一尺度覆盖全顶带的第 1665780304、2852211511 枚位于前缀外。脚本以计数和变号复核它们各自的角盒 \([-9.33795355399,-9.33795355397]\times10^{-8}\) 和 \([9.34152325953,9.34152325955]\times10^{-8}\)。两角都在近段，各自的 \(F_A(d)\) 严格大于第 138053051 枚的 310 倍。[固定尺度规范判定][scalar] · [外侧两个实际编号][matches]

恢复量纲后的物质能量为 \(M^4F_{A(u_n)}(d_n)+V_{A(u_n)}(0)\)。绝对真空排序需要在同一减除方案下比较这些零角基线。由同一作用选取物质谱、首钟联络、非零角及联合真空仍是第 39 章的物理问题。[径向变分与完整作用][radial]

## 复算

在本目录用 Python 3.12。曲率、全环面下界和两段比较只用标准库，`--rational-only` 可单独重放。默认还用 python-flint 0.9.0 核对计数、闭盒、首钟稳定性及角距排序。全前缀闭窗覆盖的穷尽证书有单独的固定入口。[复算脚本][replay] · [完整闭窗入口][prefix]

~~~sh
python3 -B ch39-hundred-million-full-matter-angle-minimum.py --rational-only
python3 -B ch39-hundred-million-full-matter-angle-minimum.py
python3 -B -O ch39-hundred-million-full-matter-angle-minimum.py
~~~

[replay]: ch39-hundred-million-full-matter-angle-minimum.py
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-periodic-scalars-hundred-million-nearest.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/7fe79f9f661c9a912b0e4032456c2ff514ee2810/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/17f1d31acc8adbf52fac280f093ffbbd1561e7e5/experiments/ch39-omega-research/replay/ch39-actual-prefix-scalar-vacuum-fails-gauge-match.md
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md#L36
[torus]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md#L18
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[matches]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
