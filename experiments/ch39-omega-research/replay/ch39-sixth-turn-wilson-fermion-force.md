# 六分之一周附近的原五塔费米子势有严格斜率

固定原五步四环面上一条光滑、保联络 \(C_5\) 等变、自对偶、荷三的 \(SU(2)\) 味联络 \(A\)。保留原五座 Dirac 质量塔与共同自旋 \(0011\)。沿原短线 \(e=(0,0,1,-1)\) 改变平坦超荷角 \(d\)，以一周为单位。记 \(F_A(d)=V_F(A,de)/M_{\rm KK}^4\)，势的加法常数由任一固定角扣除。令 \(s_0\) 为周期味协变平方的最低本征值，以 \(M_{\rm KK}^2\) 为单位。若 \(s_0\le10^{-12}\)，则

\[
\begin{aligned}
F_A'(d)&<-0.01116 && (|d-1/6|\le10^{-9}),\\
F_A'(d)&>\phantom{-}0.01116 && (|d-5/6|\le10^{-9}).
\end{aligned}
\]

因此在同一味联络上，第一条带内向较大的 \(d\) 移动，第二条带内向较小的 \(d\) 移动，允许任意充分小的正位移就会严格降能。保留这项变分自由时，即使三支规范耦合相等，该点也不能是原五塔费米子一圈势的驻点。对于合入 #5520 所用的中心边界与固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，第 4 节直接从匹配方程推出带内任一假定交点满足 \(s_0<1.087\times10^{-14}\)。[合入 #5520][book] · [原相邻步匹配模型][fixed] · [区间复算][replay]

这里的证据是书面推导和有向区间复算。此前的相对势比较计算 \(d=1/2\) 与 \(d=0\) 的能量差，四维 Hessian 给出半周点的局部鞍性。低差钟的全能标排除处理 \(d\) 靠近整周时的规范交汇。有限子群比较在半周交点的同一联络上给出了两个六阶竞争角的有限能差。这次另加周期小谱条件，考察六阶角附近的一阶费米子势。[相对势 dd3e074][winding] · [半周 Hessian][hessian] · [低差钟排除 9ccb78954][low] · [闭子群能量比较][groups]

## 1. 相对势的归一化与一次导数

设 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。对 \(n,w\in\mathbb Z^4\)，记 \(Q[n]=|n|^2+(\sum n_i)^2\)、\(q_*(w)=|w|^2-(\sum w_i)^2/5\)，并写 \(k=w\cdot e=w_3-w_4\)。物理自旋角色模整数等于 \(e/2\)。场按 \(Q,U,D,L,E\) 排列，整数超荷为 \(q=(1,-4,2,-3,6)\)，色与弱的重数为 \(m=(6,3,3,2,1)\)。塔 \(r\) 的总角色为 \(\theta_r=(1/2+q_rd)e\)。

负手征曲率项因自对偶性消失，所以每座塔的热迹 \(K_\theta(\tau)\) 已含两份秩二味协变标量热迹。正谱的每个负手征态恰与一个正手征态配为一层四维 Dirac 场。负手征零模必须平行，平行截面会使无迹反厄米味曲率处处为零，与荷三不容。指标给出的三个同手征零模在各角的四维质量相同，扣除参考角时相消。Dirac 实欧氏行列式的 \(-2\log\) 与固有时对数的负号相乘为正。外部四维高斯积分和 \(\tau=M_{\rm KK}^2t\) 给

\[
 F_A(d)-F_A(d_{\rm ref})=
 \frac{2}{(4\pi)^2}\int_0^\infty \tau^{-3}
 \sum_r m_r\bigl(K_{\theta_r(d)}-K_{\theta_r(d_{\rm ref})}\bigr)\,d\tau .
\]

在覆盖上，热核端点经原丛甲板作用识别。平行四元数反酉与这些作用对易，使绕行系数 \(a_w(\tau)\) 为实。因此热迹可写为这些系数乘角色的余弦之和。由半群支配与 \(\det G_0=1/5\)，

\[
 k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2q_*(w)/\tau},\qquad
 |a_w|\le4k_w,\qquad 0\le\delta_w:=4k_w-a_w\le8k_w .
\]

\(w=0\) 在势差中逐项抵消。对 \(w\ne0\)，\(\int_0^\infty\tau^{-3}k_w\,d\tau=6/(\sqrt5\,\pi^6q_*(w)^4)\)。第 2 节的壳估计保证零至二阶各自的支配和绝对收敛，因此可交换积分、求和与求导。对
\(T_d(k)=\sum_r m_rq_r\sin(2\pi k(1/2+q_rd))\)，有

\[
 F_A'(d)=-\frac{1}{8\pi^2}\int_0^\infty
 \tau^{-3}\sum_{w\ne0}2\pi k\,T_d(k)\,a_w(\tau)\,d\tau .
\]

负号来自余弦求导。在 \(d=1/6\)，依 \(k\bmod6=0,1,2,3,4,5\)，\(T_d\) 以 \(\sqrt3/2\) 为单位的值恰为 \(0,0,12,0,-12,0\)。故偶 \(k\) 得 \(12\sin(\pi k/3)\)，奇 \(k\) 为零。\(F_A(1-d)=F_A(d)\) 由整数荷、半角色和余弦偶性逐项给出，这使两条带的斜率反号。[原相对势 §§1–2][winding] · [半群支配][kato]

## 2. 平坦参照与全角二阶界

以 \(4k_w\) 替换 \(a_w\) 定义平坦参照，积分后得

\[
 F_{\rm flat}'(1/6)=-C\sum_{w\ne0}2\pi k\,T_{1/6}(k) q_*(w)^{-4},
 \qquad C=\frac{3}{\sqrt5\,\pi^8}.
\]

用五元组 \((w_1,w_2,w_3,w_4,0)\) 的直径 \(j\) 分壳。将每组平移至最小值为零，可逆地得到五个值落在 \([0,j]\) 且同时含 \(0,j\) 的元组。于是第 \(j\) 壳恰有
\((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 项，且 \(|k|\le j\)。\(q_*\) 是五个值减去均值后的平方和，仅取两个极值的平方项已至少为 \(j^2/2\)。

\(j\le12\) 的有限有号和在 \((-0.01206189128,-0.01206189126)\)。脚本先以整数保留正弦符号及 \(5q_*(w)\) 的分母，再用 Arb 乘公共系数。对 \(j>12\)，记 \(N=12\)，用 \(\sum_{j>N}j^{-p}<N^{1-p}/(p-1)\) 得到尾的绝对值界

\[
 2\pi C\cdot12\cdot\frac{\sqrt3}{2}\cdot16
 \left(\frac{20}{3N^3}+\frac{10}{5N^5}\right)
 <0.00057111 .
\]

若只以 \(1\) 界正弦，同一尾界为 \(0.00065946\)。同一壳计数给出
\(\sum_{w\ne0}|k|q_*(w)^{-4}\le320\zeta(4)+160\zeta(6)<550\)，以及
\(\sum_{w\ne0}k^2 q_*(w)^{-4}\le320\zeta(3)+160\zeta(5)<640\)。
实际曲背景二阶用 \(|a_w|\le4k_w\)，乘 \((2\pi)^2\sum m_rq_r^2=(2\pi)^2\cdot120\)。故 \(|F_A''|\le C(2\pi)^2\cdot120\cdot640<429\)。沿短线移动 \(10^{-9}\) 周使导数变化小于 \(5\times10^{-7}\)，这里的导数始终按周而非弧度计。[复算][replay]

## 3. 曲背景斜率误差

在 \(d=1/6\)，有贡献的 \(k\) 满足 \(|k|\ge2\)，由 \(q_*(w)\ge j^2/2\) 得 \(q_*(w)\ge2\)。对 \(A_w=\pi^2q_*(w)\)，将 \(0<\tau\le1/2\) 的 \(\tau^{-5}e^{-A_w/\tau}\) 积分除以全积分，得到
\(e^{-x}(1+x+x^2/2+x^3/6)\)，其中 \(x=2A_w\ge4\pi^2\)。该比例单调下降，其最大值低于 \(8\times10^{-14}\)。使用 \(\delta_w\le 8k_w\)，保留 \(2C\cdot2\pi\cdot12\) 与第一绕行矩的因子，此段斜率误差严格小于 \(9\times10^{-13}\)。

记 \(\Theta(\tau)=\sum_n e^{-\tau Q[n]}=\sum_w k_w(\tau)\)。在周期秩二味丛取单位最低截面 \(\psi\)，其四元数伙伴 \(J\psi\) 点态正交且等范数。两者分别乘全部平面波所得框架的算子为 \(|\psi|^2 I\)，由 Parseval 恒等式可见。每对扭动试探截面的平均协变平方能量为 \(s_0+Q[n]\)。平面波与协变导数的交叉项在 \(J\) 共轭下反号。谱测度 Jensen 不等式及框架上界 \(B^2=\|\psi\|_\infty^2\) 给 \(K_0(\tau)\ge4e^{-s_0\tau}\Theta(\tau)/B^2\)。在时间 \(10\) 对 \(\psi\) 用周期标量半群支配及 Cauchy–Schwarz，得 \(B^2\le e^{20s_0}\Theta(20)\)。令 \(\varepsilon=e^{20s_0}\Theta(20)-1\)，于是

\[
 D_0(\tau):=\sum_w\delta_w=4\Theta(\tau)-K_0(\tau)
 \le4\Theta(\tau)(\varepsilon+s_0\tau).
\]

复算 \(\Theta(1/2)\) 与 \(\Theta(20)\) 时，枚举原动量立方壳 \(\|n\|_\infty\le8\)。遗漏的第 \(j\ge9\) 壳至多有 \(80j^3\) 项，每项 \(Q[n]\ge j^2\)。从 \(80\cdot9^3e^{-81\tau}\) 起，后续壳上界的比至多 \((10/9)^3e^{-19\tau}\)。有限和加几何尾得到 \(\Theta(1/2)<18\) 和 \(\varepsilon<2.1\times10^{-11}\)。[原周期截面框架 §3][winding] · [原动量壳与正尾][shells] · [复算][replay]

对自由 Poisson 式沿角色 \(ze\) 在 \(z=0\) 求二阶导数。绕行侧得 \(-4\pi^2\sum_w k^2 k_w\)。动量侧为 \(-2\tau Q[e]\Theta(\tau)\) 加非负和，且 \(Q[e]=2\)。由此及 Cauchy–Schwarz，

\[
 \sum_w k^2 k_w\le \frac{\tau\Theta(\tau)}{\pi^2},\qquad
 \sum_w |k|\delta_w\le
 \sqrt{D_0(\tau)\cdot8\sum_w k^2 k_w}.
\]

在 \(\tau\ge1/2\) 用 \(\Theta(\tau)\le\Theta(1/2)<18\)。取 \(|T_{1/6}|\le12\)，保留导数系数 \(2\pi/(8\pi^2)\) 后，长时斜率误差由下式控制：

\[
 \frac{12}{4\pi}\frac{18\sqrt{32}}{\pi}
 \int_{1/2}^{\infty}\tau^{-5/2}\sqrt{\varepsilon+s_0\tau}\,d\tau
 \le \frac{12}{4\pi}\frac{18\sqrt{32}}{\pi}
 \left(\frac{4\sqrt2}{3}\sqrt{\varepsilon}+2\sqrt{s_0}\right)
 <0.00032935 .
\]

平坦有限和的负斜率抵过平坦尾、短时和长时误差及二阶位移界，给出开头的两个不等式。例如第一条带内，任取留在带内的正位移 \(h\)，归一化势至少降 \(0.01116h\)。闭带端点也可按导数的连续性在指定方向微移降能。[Poisson 二阶矩][low] · [复算][replay]

## 4. 固定 KK 标尺下，匹配要求多小的周期谱

取原 \(1\,\mathrm{TeV}\) 中心输入 \(g=(0.467453,0.63811,1.0583)\)、\(b^{\rm SM}=(41/10,-19/6,-7)\)，记 \(\mu_0=1\,\mathrm{TeV}\)、\(A^0_i=4\pi/g_i^2\)。在 \(\mu\ge\mu_0\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 的有限固有时匹配中，

\[
\begin{aligned}
 A_i(\mu)&=A_i^0-\frac{b_i^{\rm SM}\log(\mu/\mu_0)+\sum_r B_{r,i}W_r}{2\pi},\\
 W_r&=\frac12\int_a^b K_{\theta_r}(\tau)\frac{d\tau}{\tau},\qquad
 a=(M_{\rm KK}/\mu)^2,\quad b=(M_{\rm KK}/\mu_0)^2.
\end{aligned}
\]

原 Dirac 群迹行 \(B_r\) 由 \(4/3\) 乘各规范指标，含色、弱旁观维数。以下估计适用于指定的任一光滑等变味联络，故包括相邻步 Serre 族的稳定相位。[场表、中心输入与曝光归一化][fixed]

**先限制下端 \(a\)。** 两条闭带内，\(Q\) 塔角色 \(ze=(1/2+d)e\) 的 \(r=\operatorname{dist}(z,\mathbb Z)>1/4\)。最低味截面与其五循环旋转两步的像有相同平方谱 \(s_Q\)，两者的角色和与差各有标量平方谱隙 \(4r^2\)。由秩二 Gram 恒等式，内积与楔积的总平方范数 \(\ge B^2(2-B^2)\)，总归一化导数能量 \(\le4B^2 s_Q\)。这里 \(B^2=e^{4s_Q}\Theta(4)\) 可作共同点态范数上界。若 \(s_Q\le1/25\)，则 \(s_Q\ge r^2(2-B^2)>1/25\)，因为原动量壳给 \((2-e^{4/25}\Theta(4))/16>1/25\)。故 \(s_Q>1/25\)。[五循环短线 Gram 界][gram] · [复算][replay]

投影 \(p=(5,-3,-2)\) 消去公共逆耦合和 \(W_L\)。它有 \(p\cdot b^{\rm SM}=44\)，且各塔的 \(p\cdot B_r=(-8,4,0,0,4)\)。三支相等时
\(44\log(\mu/\mu_0)=2\pi p\cdot A^0+8W_Q-4W_U-4W_E\)。
先在 \(\tau\le3\) 取消后三项曝光的公共零绕行，再用绝对系数之和 \(16\) 和曝光因子 \(1/2\)。这一段的绝对值至多 \(8S(3)\)，其中

\[
 S(3)=4\int_0^3\sum_{w\ne0}k_w(\tau)\frac{d\tau}{\tau}
 =\frac{4\pi^2}{\sqrt5}\sum_{w\ne0}
 \frac{(1+A_w/3)e^{-A_w/3}}{A_w^2}<1.
\]

在 \(\tau\ge3\) 只保留正项 \(8W_Q\)。由 \(K_Q(3)\le4\Theta(3)<4.2\) 及 \(s_Q>1/25\)，这一段至多为 \(8(2.1)e^{3/25}E_1(3/25)\)，其中 \(E_1(x)=\int_x^\infty e^{-u}du/u\)。代回尺度式给 \(a>26000\)。于是仅用 \(a>10000\)，由 \(1/\tau\le1/10000\) 及同一谱隙得 \(W_Q<10^{-100}\)。把这个界再次用于同一尺度式，得到 \(a>150000\)。[原绕行窗算法][shells] · [复算][replay]

**再限制 \(s_L\)。** 取消尺度投影
\(J=(23/6)(A_1-A_2)-(109/15)(A_2-A_3)\)。
其场表系数按五塔顺序为 \((-12,134/15,88/15,-88/15,46/15)\)。三支相等使 \(J=0\)，而 \(W_U,W_D,W_E\ge0\)。以 \(J_0=J(A^0)\) 得

\[
 W_L\ge\frac{-2\pi J_0-12W_Q}{88/15}>43.46.
\]

如果 \(s_L\ge g=10^{-14}\)，谱尾与 \(K_L(5)\le4\Theta(5)<4.1\) 给 \(W_L\le 2.05 e^{5g} E_1(ag)<40.469\)，矛盾。因此 \(s_L<10^{-14}\)。令 \(\delta=d-d_0\)，其中 \(d_0\) 是对应的带中心。\(L\) 塔角色模整数为 \(-3\delta e\)。在固定联络上，角色变动在协变导数除以 \(2\pi\) 后是范数 \(3\sqrt2|\delta|\) 的常值乘法。三角不等式及最低奇异值的极小表述给

\[
 \sqrt{s_0}\le\sqrt{s_L}+3\sqrt2|\delta|
 <10^{-7}+4.25\times10^{-9},\qquad s_0<1.087\times10^{-14}.
\]

这使第 1–3 节的势斜率适用于固定 KK 标尺下任何此类交汇。连续卫星交点的存在、相邻步实际零点精确命中及主联络的真空选择均是独立的存在性问题。RH 下原双钟的逼近证据给出角的近似读数，命中同一联络的匹配等式与驻点条件各需另证。此处的变分陈述采用固定味背景和独立可动的平坦超荷角，范围为原费米子一圈势。[原消尺度投影][low] · [RH 下原固定尺度逼近][rh] · [《OMEGA 统一》四问][omega]

## 5. 复算

在本目录用 Python 3 与 python-flint 运行。程序核对场表与原格和输入的 SHA-256，使用单线程 192 位 Arb，有号绕行枚举用整数桶。两个模式分别检查第 1–3 节的数值界和第 4 节的匹配常数。省略模式时执行全部检查。[脚本][replay]

~~~sh
python3 -B ch39-sixth-turn-wilson-fermion-force.py force
python3 -B ch39-sixth-turn-wilson-fermion-force.py matching
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/commit/268bda810e83a7ebea8c4aecd516c4a473396364
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[low]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[kato]: https://doi.org/10.4310/jdg/1214435380
[shells]: ch39-uniform-collision-gauge-window-on-interior.py
[gram]: ch39-periodic-spin-one-third-high-window-exclusion.md#2-用五循环给短线谱加下界
[rh]: ch39-rh-shrinking-tolerance-fixed-scale-actual-crossings.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-sixth-turn-wilson-fermion-force.py
[groups]: ch39-fixed-crossing-wilson-closed-subgroup-obstruction.md
