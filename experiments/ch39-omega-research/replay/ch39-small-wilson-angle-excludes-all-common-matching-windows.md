# 原五塔的低差钟带排除任意共同固有时窗口的一圈交汇

原相邻步 Serre 族中，按重数编号的实际正黎曼零点有一个自然密度恰为 \(1/20\) 的排除子集。每枚零点都给出光滑味背景，且差钟满足 \(\|d\|_{\mathbb R/\mathbb Z}\le 1/40\)。任取一圈匹配能标与一个共同固有时窗口，三支规范逆耦合的极差严格大于 \(1.08486024\)。较窄的 \(\|d\|\le 1/1000\) 带上，极差严格大于 \(3.65158437\)。两个界逐背景适用于原五步度量、自旋 \(0011\)、1 TeV 中心输入以及任意光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络的五座无限正质量 Dirac 塔。窗口下端为零时取扣除共同项后的逆耦合差。[原全窗口证书 9ccb78954][previous] · [书库合入 #5520][book-pr] · [复算][replay]

## 1. 从共同半角色得到全带谱隙

取 \(e=(0,0,1,-1)\)、\(h=e/2\)。整数超荷 \(q_r\) 按 \(Q,U,D,L,E\) 排列为 \((1,-4,2,-3,6)\)。选 \(d\) 的实提升 \(|d|\le 1/1000\)，则总角色为 \(\theta_r=h+q_rde\bmod\mathbb Z^4\)。五步度量 \(G_0=I_4-\mathbf1\mathbf1^\mathsf T/5\) 的动量平方型为 \(Q[n]=|n|^2+(\sum_i n_i)^2\)。自对偶性使负手征平方成为两份秩二味协变标量 Laplace 算子。它的核由平行截面组成，荷三的非零 \(SU(2)\) 曲率排除这样的截面。每个正谱态与另一手征配对，计为一个 Dirac 层。记归一化平方谱为 \(s_k=\lambda_k/(4\pi^2)\)，物理平方质量为 \(M_{\rm KK}^2s_k\)，逐塔热迹为 \(K_\theta(\tau)=\sum_k e^{-\tau s_k(\theta)}\)。颜色与弱同位旋的重数计在群迹权重中。[谱与场表 §§3–4][fixed] · [绕行归一化 §1][winding]

记 \(s(h)\) 为角色 \(h\) 的最低平方质量比。用原偶荷谱的 Gram 论证，取单位化的味本征截面及其 \(C_5\) 旋转两步的像。两者有同一点态范数上界 \(B\)，体积测度归一为一。内积与外积所在的两条标量线各有四个半整数步值和一个整数步值，各自的和零最短提升平方范数都是 1。点态 Gram 恒等式和 \((B^2-|\psi|^2)(B^2-|\psi'|^2)\ge0\) 给两条乘积截面的总平方范数至少 \(B^2(2-B^2)\)。总归一化导数能量至多 \(4B^2s(h)\)。合并标量谱隙得 \(2\le B^2+4s(h)\)。令 \(\Theta_0(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n]}\)。Kato 支配给 \(B^2\le e^{3s(h)}\Theta_0(3)\)。复算验证 \(e^{0.36}\Theta_0(3)+0.48<1.985\)，所以 \(s(h)>0.12\)。论证只用原度量、味联络的等变性和角色 \(h\)。[偶荷谱 Gram 界与平方根谱的 Lipschitz 界 §§2、4][mass] · [两条旋转标量线][gram]

改变角色相当于在共同定义域的协变导数加 \(2\pi i\,qd e\)。由三角不等式及奇异值 min–max，所有 \(\sqrt{s_k}\) 的改变量绝对值至多 \(|qd|\sqrt{Q[e]}\)。这里 \(Q[e]=2\)。对 \(|d|\le r\le 1/40\)，逐荷保留 \(h\) 与 \(\theta_q\) 的平方谱下界
\[
s_k>g_q(r)=\left(\sqrt{0.12}-\sqrt2\,|q|r\right)^2 .
\]
括号内对这五个荷都严格为正。

## 2. 任意共同窗口的曝光差

取无量纲固有时 \(\tau=M_{\rm KK}^2t\)，以 \(d\tau/\tau=dt/t\) 将物理窗口写为 \(0\le a\le b\le\infty\)。定义扣过共同参考的曝光差
\[
\delta W_r(a,b)=\frac12\int_a^b (K_{\theta_r}(\tau)-K_h(\tau))\,\frac{d\tau}{\tau}.
\]
以下用全半轴的绝对积分界控制任意窗口，端点也可取极限。

**绕行界。** 记 \(q_*(w)=w^\mathsf{T}G_0w\)，自由系数为
\[
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2 q_*(w)/\tau}.
\]
在普适覆盖上，原味联络的热核与其甲板识别都和四元数反酉结构对易。两份味热核的绕行系数 \(a_w(\tau)\) 因而为实，点态 Kato 支配给 \(|a_w|\le4k_w\)。取热迹展开的实部，可用 \(\cos(2\pi w\cdot\theta)\) 乘各系数。角色 \(h\) 是二阶点，\(\sin(2\pi w\cdot h)=0\)。由 \(|\cos x-1|\le x^2/2\)，
\[
\frac12|K_{\theta_r}-K_h|\le
4\pi^2q_r^2d^2 S(\tau),\qquad
S(\tau)=\sum_w(w\cdot e)^2 k_w(\tau).
\]
该界中的 \(w=0\) 项完全抵消。它沿用相对真空势的绕行估计，曝光使用 \(d\tau/(2\tau)\)。[覆盖热迹与系数 §2，dd3e074][winding]

**\(0<\tau\le1\)。** 协向量 Cauchy–Schwarz 给 \((w\cdot e)^2\le Q[e]q_*(w)=2q_*(w)\)。非零绕行有 \(q_*(w)\ge4/5\)，因为 \(5q_*(w)\) 是五元组 \((w,0)\) 的无序对差平方和，至少四对不同。用 \(A_w=\pi^2q_*(w)\) 积分 \(\int_0^1\tau^{-3}e^{-A_w/\tau}\,d\tau=e^{-A_w}(A_w+1)/A_w^2\)。自由 Poisson 公式给 \(\sum_{w\ne0}e^{-A_w}=\sqrt5\,\Theta_0(1)/\pi^2-1\)，所以
\[
\int_0^1 S(\tau)\,\frac{d\tau}{\tau}
\le \frac2{\sqrt5}\left(1+\frac1{\pi^2(4/5)}\right)
     \left(\frac{\sqrt5\,\Theta_0(1)}{\pi^2}-1\right).
\]
由 \(Q[n]\ge\sum_i|n_i|\)，有 \(\Theta_0(1)\le(1+2/(e-1))^4<25\)，其中分母中的 \(e\) 是自然对数底。

**\(1\le\tau\le60\)。** 对自由 Poisson 公式沿 \(e\) 方向在零角色二阶求导。从绕行表示得 \(-4\pi^2 S(\tau)\)。从动量表示得
\[
-2\tau Q[e]\Theta_0(\tau)+
4\tau^2\sum_n(n^\mathsf T G_0^{-1}e)^2 e^{-\tau Q[n]}.
\]
第二项非负，故 \(S(\tau)\le \tau\Theta_0(\tau)/\pi^2\)。用 \(\Theta_0\) 单调和 \(\Theta_0(5)<1.025\)，
\[
\int_1^{60} S(\tau)\,\frac{d\tau}{\tau}
< \frac{4\cdot25+55\cdot1.025}{\pi^2}.
\]
复算沿用 \(\max_i|n_i|\le8\) 的动量壳。第 \(j\ge9\) 壳至多 \(80j^3\) 项，\(Q[n]\ge j^2\)，以 \((10/9)^3e^{-19\tau}\) 作逐壳项比上界。这同时给出 \(\Theta_0(3)\) 的 Gram 检查。[格和与余项][shells]

**\(60\le\tau<\infty\)。** 对 \(h,\theta_q\)，Kato 迹支配给 \(K_\theta(5)\le4\Theta_0(5)<4.1\)。逐荷谱隙给 \(K_\theta(\tau)<4.1e^{-(\tau-5)g_q(r)}\)。用 \(1/\tau\le1/60\) 并计入原曝光因子 \(1/2\)，对各荷合并三段得
\[
|\delta W_q(a,b)|<\eta_q(r)
=4\pi^2 q^2 r^2
\left[
\frac2{\sqrt5}\left(1+\frac1{\pi^2(4/5)}\right)
\left(\frac{\sqrt5\cdot25}{\pi^2}-1\right)
+\frac{4\cdot25+55\cdot1.025}{\pi^2}
\right]+\frac{4.1e^{-55g_q(r)}}{60g_q(r)} .
\]
对于 \(a>0\)，各塔独立曝光有限。对于 \(a=0<b\)，先在正下端扣除共同曝光 \(W(h)\)，再令下端趋零。短时绝对收敛控制这些差值，单支未扣除积分的发散不属于该极限。

## 3. 消去尺度与共同曝光

按超荷、弱、色排列，令 \(A_i^0=4\pi/g_i(\mu_0)^2\)，其中 \(\mu_0=1\,\mathrm{TeV}\)、\(g_i(\mu_0)=(0.467453,0.63811,1.0583)\)。原一圈模型取 \(b=(41/10,-19/6,-7)\)。各塔非负 Dirac 群迹权重 \(B_{r,i}\) 按列和为 \(8/3\)，所以扣去共同曝光贡献后可取
\[
\widetilde A_i=A_i^0-\frac{b_i}{2\pi}\log(\mu/\mu_0)
                 -\frac1{2\pi}\sum_r B_{r,i}\delta W_r.
\]
任意 \(\mu>0\) 可与窗口独立选择。

用原精确标量投影 \(J(A)=b_{23}(A_1-A_2)-b_{12}(A_2-A_3)\)，其中 \(b_{ij}=b_i-b_j\)。它消去共同平移和一圈跑动。对任意三分量 \(A\)，有 \(|J(A)|\le (b_1-b_3)(\max_i A_i-\min_i A_i)\)，因为 \(J(A)/(b_1-b_3)\) 是 \(A_1,A_3\) 的凸组合减 \(A_2\)。纯 SM 曲线上 \(J_0=J(A^0)<0\)，在 \(A_1=A_3\) 时取等，故精确简并基准的最优极差为
\[
\Delta_{\rm SM}=\frac{|J_0|}{b_1-b_3}=3.656027090197569\ldots,\qquad
\mu_{\rm min}=\mu_0\exp\frac{2\pi(A_1^0-A_3^0)}{b_1-b_3}
\simeq2.39515599633070\times10^{14}\,\mathrm{GeV}.
\]
在 \(d=0\) 时 \(\delta W_q=0\) 对任何共同窗口成立。对整个低差钟带，按 \(Q,U,D,L,E\) 逐行投影，
\[
(J(B_q))_q=\left(-12,\frac{134}{15},\frac{88}{15},-\frac{88}{15},\frac{46}{15}\right).
\]
对五项取三角不等式，得
\[
\max_i\widetilde A_i-\min_i\widetilde A_i
>
\Delta_{\rm SM}-\frac{\sum_q |J(B_q)|\,\eta_q(r)}{2\pi(b_1-b_3)} .
\]
右端在 \(r=1/1000\) 为 \(3.651584380149\ldots\)，在 \(r=1/40\) 为 \(1.084860248056\ldots\)。小荷的两段绕行误差按 \(q^2\) 计，长时误差也使用其自身更大的谱隙。[原场表与标量投影][fixed] · [已发表的解析最优值][baseline] · [复算][replay]

## 4. 算术筛选与适用范围

令 \(u_n=x_n\)、\(d_n=x_n-y_n=\gamma_n(\vartheta_{724}-\vartheta_{804})/(2\pi)\bmod1\)，其中 \(\gamma_n\) 是全临界带正非平凡零点的纵坐标，按重数排序。原双钟的逐字符证明使用三个不同的虚二次域分离频率，用 Landau 公式及 Ford–Zaharescu 的离轴计数界给出无条件二维 Haar 等分布。整数坐标变换 \((x,y)\mapsto(u,d)\) 保持 Haar 测度。[原零点等分布命题][haar]

原相邻步 Serre 族 \(Z(u)=\{u(v_i+v_{i+1})\}\) 的整周期稳定性判据给出有限坏首钟集 \(S\)。除碰撞 \(u=0\bmod1\) 外，例外恰来自轨道落入五张固定 theta 平移。各 theta 除子在复直线 \(z\mapsto[ z(v_1+v_2)]\) 上的拉回离散，因为直线在原点横截经过原点的平移，其余平移避开原点。紧区间 \([0,1]\) 上只有有限交点。取
\[
E=\{n:u_n\notin S,\ \|d_n\|_{\mathbb R/\mathbb Z}\le 1/40\}.
\]
对应区域的边界包含于 \(S\times\mathbb T\) 及两条 \(d=\pm1/40\) 的圆，均为 Haar 零测。故 \(E\) 的自然密度恰为 \(2/40=1/20\)，全排除集合的下自然密度至少为 \(1/20\)。这条密度结论使用指定相邻步族。对其他选取味背景的规则，若其坏编号具有上自然密度零，同样可从闭带剔除坏编号而保留完整密度。首钟坏集闭且 Haar 零测足以给出这样的编号结论。[相邻步稳定性原证明 §1][fixed] · [整周期版本 §3][stability]

已有半周刚性对任意适用的光滑荷三背景将固定 \(\mu_*,M_{\rm KK}\) 和原匹配窗口下的精确交汇限制在 \(d=1/2\)。在该固定处方中，实际计重编号的精确交汇密度为零。本报告的 \(1/20\) 同时排除任意能标及任意共同窗口。已发表的相对势在同一味联络上给出半周精确交点的 \(d=0\) 竞争者。要确定实际选中的真空，仍需同一完整作用对味联络和 Wilson 角的选择，以及所选算术编号的相位与稳定性证书。额外带荷谱、非共同匹配项和高圈修正各需独立输入。本文使用书面推导与区间复算。[固定能量半周刚性 §6][rigid] · [物质相对势][winding] · [《OMEGA 统一》四问][omega]

## 5. 复算

在 replay 目录使用 Python 3 与 python-flint。程序核对源文件 SHA-256，直接读取原场表和投影，调用原标量角色组合与动量壳函数，用单线程 192 位 Arb 检查各界。三段积分的解析不等式见 §2。[复算脚本][replay]

~~~sh
python3 -B ch39-small-wilson-angle-excludes-all-common-matching-windows.py
python3 -B -O ch39-small-wilson-angle-excludes-all-common-matching-windows.py
~~~

实测 Python 3.12.13、python-flint 0.9.0。普通、优化和从 ZIP 提取后重放的输出逐字节相同。含末行换行的标准输出共 1429 字节，SHA-256 为 9a3b0f431dd13a6489e23fd4ab2d0be24ac61ee98d3820408335d73915891e70。

[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ccb78954024199c7b4e956121781e8f6d2e4617/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[fixed]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[stability]: ch39-actual-zero-density-asymptotics-near-half-turn-crossings.md#3-整个首钟周期的半周根
[rigid]: ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md
[mass]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[gram]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[shells]: ch39-uniform-collision-gauge-window-on-interior.py
[baseline]: ch39-cyclic-unbroken-standard-model-universal-multiplets.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-small-wilson-angle-excludes-all-common-matching-windows.py
