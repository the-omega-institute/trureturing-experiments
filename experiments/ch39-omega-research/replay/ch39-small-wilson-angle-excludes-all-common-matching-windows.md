# 原五塔的低差钟带排除任意共同固有时窗口的一圈交汇

沿用书库已合入的相邻步模型、原五座无限正质量 Dirac 塔、自旋 \(0011\) 与 1 TeV 中心输入。在原五步度量上，取任意光滑、保联络 \(C_5\) 等变、自对偶的荷三 \(SU(2)\) 味联络。若短线差钟满足 \(\|d\|_{\mathbb R/\mathbb Z}\le 1/1000\)，任取一圈匹配能标与一个共同固有时窗口，三支规范逆耦合的极差都严格大于 \(3.63\)。在窗口下端为零时，结论用于扣除共同项后的逆耦合差。精确 \(d=0\) 的最优极差 \(3.656027090197569\ldots\) 是已有纯 SM 差值基准。本次书面推导把排除扩展到整条角带、整个正质量谱与独立选择的窗口和能标。[书库合入 #5520][book-pr] · [原固定尺度模型][fixed] · [已有简并基准 §4][baseline] · [复算][replay]

## 1. 从共同半角色得到全带谱隙

取 \(e=(0,0,1,-1)\)、\(h=e/2\)。整数超荷 \(q_r\) 按 \(Q,U,D,L,E\) 排列为 \((1,-4,2,-3,6)\)。选 \(d\) 的实提升 \(|d|\le 1/1000\)，则总角色为 \(\theta_r=h+q_rde\bmod\mathbb Z^4\)。五步度量 \(G_0=I_4-\mathbf1\mathbf1^\mathsf T/5\) 的动量平方型为 \(Q[n]=|n|^2+(\sum_i n_i)^2\)。自对偶性使负手征平方成为两份秩二味协变标量 Laplace 算子。它的核由平行截面组成，荷三的非零 \(SU(2)\) 曲率排除这样的截面。每个正谱态与另一手征配对，计为一个 Dirac 层。记归一化平方谱为 \(s_k=\lambda_k/(4\pi^2)\)，物理平方质量为 \(M_{\rm KK}^2s_k\)，逐塔热迹为 \(K_\theta(\tau)=\sum_k e^{-\tau s_k(\theta)}\)。颜色与弱同位旋的重数计在群迹权重中。[谱与场表 §§3–4][fixed] · [绕行归一化 §1][winding]

记 \(s(h)\) 为角色 \(h\) 的最低平方质量比。用原偶荷谱的 Gram 论证，取单位化的味本征截面及其 \(C_5\) 旋转两步的像。两者有同一点态范数上界 \(B\)，体积测度归一为一。内积与外积所在的两条标量线各有四个半整数步值和一个整数步值，各自的和零最短提升平方范数都是 1。点态 Gram 恒等式和 \((B^2-|\psi|^2)(B^2-|\psi'|^2)\ge0\) 给两条乘积截面的总平方范数至少 \(B^2(2-B^2)\)。总归一化导数能量至多 \(4B^2s(h)\)。合并标量谱隙得 \(2\le B^2+4s(h)\)。令 \(\Theta_0(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n]}\)。Kato 支配给 \(B^2\le e^{3s(h)}\Theta_0(3)\)。复算验证 \(e^{0.36}\Theta_0(3)+0.48<1.985\)，所以 \(s(h)>0.12\)。论证只用原度量、味联络的等变性和角色 \(h\)。[偶荷谱 Gram 界与平方根谱的 Lipschitz 界 §§2、4][mass] · [两条旋转标量线][gram]

改变角色相当于在共同定义域的协变导数加 \(2\pi i\,q_rd e\)。由三角不等式及奇异值 min–max，所有 \(\sqrt{s_k}\) 的改变量绝对值至多 \(|q_rd|\sqrt{Q[e]}\)。这里 \(Q[e]=2\)、\(\max_r|q_r|=6\)，于是 \(h\) 与所有 \(\theta_r\) 都有统一平方谱下界
\[
s_k>g=\left(\sqrt{0.12}-\frac{6\sqrt2}{1000}\right)^2>0.11419.
\]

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

**\(60\le\tau<\infty\)。** 对两个角色，Kato 迹支配给 \(K_\theta(5)\le4\Theta_0(5)<4.1\)。统一谱隙给 \(K_\theta(\tau)<4.1e^{-(\tau-5)g}\)。用 \(1/\tau\le1/60\) 并计入原曝光因子 \(1/2\)，两迹之和的绝对积分上界为 \(4.1e^{-55g}/(60g)\)。三段之和给
\[
|\delta W_r(a,b)|<
4\pi^2\left(\frac6{1000}\right)^2
\left[
\frac2{\sqrt5}\left(1+\frac1{\pi^2(4/5)}\right)
\left(\frac{\sqrt5\cdot25}{\pi^2}-1\right)
+\frac{4\cdot25+55\cdot1.025}{\pi^2}
\right]+\frac{4.1e^{-55g}}{60g}
<\eta,\qquad \eta=0.030319 .
\]
对于 \(a>0\)，各塔独立曝光有限。对于 \(a=0<b\)，先在正下端扣除共同曝光 \(W(h)\)，再令下端趋零。短时绝对收敛控制这些差值，单支未扣除积分的发散不属于该极限。

## 3. 消去尺度与共同曝光

按超荷、弱、色排列，令 \(A_i^0=4\pi/g_i(\mu_0)^2\)，其中 \(\mu_0=1\,\mathrm{TeV}\)、\(g_i(\mu_0)=(0.467453,0.63811,1.0583)\)。原一圈模型取 \(b=(41/10,-19/6,-7)\)。各塔非负 Dirac 群迹权重 \(B_{r,i}\) 按列和为 \(8/3\)，所以扣去共同曝光贡献后可取
\[
\widetilde A_i=A_i^0-\frac{b_i}{2\pi}\log(\mu/\mu_0)
                 -\frac1{2\pi}\sum_r B_{r,i}\delta W_r.
\]
任意 \(\mu>0\) 可与窗口独立选择。各分量的塔修正绝对值至多 \((8/3)\eta/(2\pi)\)。

用原精确标量投影 \(J(A)=b_{23}(A_1-A_2)-b_{12}(A_2-A_3)\)，其中 \(b_{ij}=b_i-b_j\)。它消去共同平移和一圈跑动。对任意三分量 \(A\)，有 \(|J(A)|\le (b_1-b_3)(\max_i A_i-\min_i A_i)\)，因为 \(J(A)/(b_1-b_3)\) 是 \(A_1,A_3\) 的凸组合减 \(A_2\)。纯 SM 曲线上 \(J_0=J(A^0)<0\)，在 \(A_1=A_3\) 时取等，故精确简并基准的最优极差为
\[
\Delta_{\rm SM}=\frac{|J_0|}{b_1-b_3}=3.656027090197569\ldots,\qquad
\mu_{\rm min}=\mu_0\exp\frac{2\pi(A_1^0-A_3^0)}{b_1-b_3}
\simeq2.39515599633070\times10^{14}\,\mathrm{GeV}.
\]
在 \(d=0\) 时 \(\delta W_r=0\) 对任何共同窗口成立。对整个低差钟带，估计最大分量与最小分量的各自误差给
\[
\max_i\widetilde A_i-\min_i\widetilde A_i
\ \ge\ \Delta_{\rm SM}-\frac{8\eta}{3\pi}
\ >\ 3.63029\ >\ 3.63 .
\]
直接投影五行群迹权重更紧。由 \(\sum_r|J(B_r)|=536/15\)，相同 \(\eta\) 给出下界 \(\Delta_{\rm SM}-(536/15)\eta/[2\pi(b_1-b_3)]>3.6404\)。[原场表与标量投影][fixed] · [已发表的解析最优值][baseline] · [复算][replay]

## 4. 算术筛选与适用范围

对原实际零点双钟 \(d_n=\gamma_n(\vartheta_{724}-\vartheta_{804})/(2\pi)\bmod1\)，若可靠的相位区间完全落入 \(\|d_n\|_{\mathbb R/\mathbb Z}\le1/1000\)，且该编号的首钟给出上述光滑味背景，则它通过这项排除判据。估计无需 RH，也无需在该编号重新计算五塔全谱。要确定实际选中的真空，仍须给出同一作用对 Wilson 角和味联络的选择，或给出带编号的相位与稳定性证书。原角若可独立变化，已发表的相对势证明在半周精确交点的同一味联络上 \(d=0\) 能量更低。本项结果约束这片低角带在同一五塔一圈处方内的规范匹配。共同局部项已扣除，额外带荷谱、非共同匹配项及高圈修正需要各自的输入。论证是书面推导与区间复算，主联络闭合仍为开放问题。[原双钟与固定尺度结论 §6][fixed] · [已发表的物质相对势][winding] · [《OMEGA 统一》四问][omega]

## 5. 复算

在 replay 目录使用 Python 3 与 python-flint。程序核对源文件 SHA-256，直接读取原场表和投影，调用原标量角色组合与动量壳函数，用单线程 192 位 Arb 检查各界。三段积分的解析不等式见 §2。[复算脚本][replay]

~~~sh
python3 -B ch39-small-wilson-angle-excludes-all-common-matching-windows.py
python3 -B -O ch39-small-wilson-angle-excludes-all-common-matching-windows.py
~~~

实测 Python 3.12.13、python-flint 0.9.0。两种模式均退出 0，标准错误为空，标准输出逐字节相同。含末行换行的标准输出共 627 字节，SHA-256 为 5c089d922c1bcdf29b6f5b68723f6004e93f9d23de46d86dbb285bc44d049fac。

[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[fixed]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[mass]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[gram]: ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[winding]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[shells]: ch39-uniform-collision-gauge-window-on-interior.py
[baseline]: ch39-cyclic-unbroken-standard-model-universal-multiplets.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-small-wilson-angle-excludes-all-common-matching-windows.py
