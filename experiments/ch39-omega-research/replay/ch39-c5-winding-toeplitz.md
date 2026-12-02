# 五步绕行的 Toeplitz 约束与中支驻定筛

固定原五步四环面、五座 Dirac 味塔、自旋 \(0011\)、两档共 168 个周期复标量分量、零标量 VEV 和 \(M_0=2\times10^{16}\,\mathrm{GeV}\)。在任一光滑荷三、保联络 \(C_5\) 等变的自对偶 \(SU(2)\) 味联络上，沿 \(b=de\)、\(e=(0,0,1,-1)\) 改变以周计的角 \(d\)，并固定联络和尺度。51 个格点的有限 Toeplitz 检验给出 \(F_A''(d)>7.18118\) 及 \(F_A'(d)/d>7.18118\)，适用原 \(|d|\le93.49\times10^{-9}\) 周，后一式取 \(d\ne0\)。第 9,246,927,185 枚在自然味素数对 \((29,443)\) 的 609 路由需要约 \(12.292077918\)。若该枚联络的最短绕行积分归一值 \(\alpha_{v_1}\ge-0.107\)，则 \(F_A'(d)/d>12.29419\)，足以排除驻定。[原场表和曲率界][prior] · [原 609 证书][routing] · [复算][code]

## 正算子与带高斯的 Toeplitz 矩阵

取 \(\Lambda=\mathbb Z^4\)，五步为 \(v_1,\ldots,v_4=e_1,\ldots,e_4\)、\(v_5=-\boldsymbol 1\)，其 Gram 矩阵为 \(I_5-J_5/5\)。五元组 \(w=(w_1,\dots,w_5)\) 模共同整平移表示 \(\sum_iw_i v_i\)，\(q_*(w)=\sum_iw_i^2-(\sum_iw_i)^2/5\)。记 \(\ell=w_3-w_4\)。原自旋的扭转因子是 \((-1)^\ell\)，保联络的 \(C_5\) 对称性作用于乘回自旋因子之前的系数。自对偶性使负手征平方成为两份秩二协变标量 Laplace 算子。荷三背景的负手征零模为空，正手征的三枚指标零模在相对势中相消。[原覆盖热核、手征计重和等变性][prior] · [原相邻步对 Serre 族][geometry]

对任意平坦角色（以周计）\(\theta\)，令 \(L_\theta=\nabla_{A\otimes\theta}^*\nabla_{A\otimes\theta}/(4\pi^2)\)。它是紧环面上非负自伴的椭圆算子，故 \(Z_t(\theta)=2\operatorname{Tr}e^{-tL_\theta}=2\sum_j e^{-t\lambda_j(\theta)}>0\) 对每个 \(t>0\) 成立。普适覆盖上的平坦线可平行平凡化，甲板平移 \(w\) 的作用额外乘上角色 \(\chi_w(\theta)=e^{2\pi i\theta\cdot w}\)。将覆盖热核按此作用求和得到扭转热核，再在基本域取对角迹。热核方程与初值给出这一步的唯一性，Kato 高斯包络给出甲板和的绝对收敛。得到 \(Z_t(\theta)=\sum_w a_w(t)\chi_w(\theta)\)，其中 \(a_{Rw}=a_{-w}=a_w\in\mathbb R\)。反用角色的约定只交换 \(w\) 与 \(-w\)。[覆盖绕行与热核支配][kernel] · [原五循环证明][prior]

对有限的 \(p_i\in\Lambda\) 和任意 \(z_i\in\mathbb C\)，用概率 Haar 测度积分得到
\[
\sum_{i,j}\overline z_i z_j\,a_{p_i-p_j}(t)
=\int Z_t(\theta)\left|\sum_i z_i\chi_{p_i}(\theta)\right|^2\,d\theta\ge0 .
\]
定义 \(c(t)=4\pi^2/(\sqrt5\,t^2)\)、\(g_w(t)=e^{-\pi^2q_*(w)/t}\)、\(x_w(t)=a_w(t)/c(t)\)，故 \(|x_w|\le g_w\)。统一除以 \(c(t)>0\) 保留矩阵半正定性。上式使用含 \(g_w\) 的矩阵。举例取五个前缀 \(0,v_1,v_1+v_2,v_1+v_2+v_3,-v_5\) 和全一向量，20 个有序差中 10 个为单步或其反向，10 个为相邻步对或其反向。因此 \(x_{v_1}+x_{v_1+v_2}\ge-x_0/2\ge-1/2\)。当 \(g_{v_1}+g_{v_1+v_2}>1/2\)，两项无法同时取各自的负包络端点。[高斯归一化][prior]

## 51 点有理见证

令 \(P=\{p\in\Lambda:q_*(p)\le2\}\)、\(N=|P|=51\)，则
\[
Q(\theta)=N^{-1}\left|\sum_{p\in P}\chi_p(\theta)\right|^2\ge0.
\]
这是由有理秩一 Gram 矩阵给出的非负三角多项式。记 \(m_w=N^{-1}\#\{(p,p')\in P^2:p-p'=w\}\)，所以 \(m_0=1\)。在每个五循环轨道上平均自旋权，定义 \(h_w=\frac15\sum_{i=1}^5(-1)^{w_i-w_{i+1}}(w_i-w_{i+1})^2\)，下标模五。令 \(\epsilon_w=-1\) 当 \(h_w<0\)，否则取 \(+1\)。每一热时的费米子权相对逐轨道绝对上界的缺额为
\[
\Delta(t)=\sum_{w\ne0}\bigl(|h_w|g_w(t)-h_w x_w(t)\bigr)\ge0 .
\]
展开 \(\int Z_t Q/c(t)\) 后，用 \(x_0\le1\)，再对 \(h_w\ge0\) 的差用 \(x_w\le g_w\)。仅 \(h_w<0\) 的差能让展开值超过
\[
U(t)=1+\sum_{w\ne0} m_w\epsilon_w g_w(t).
\]
逐差的上升至多 \(m_w(x_w+g_w)\)。令 \(\rho=\max_{m_w>0,\ h_w<0}m_w/|h_w|=20/17\)，则 \(0\le\int Z_tQ/c(t)\le U(t)+\rho\Delta(t)\)，即 \(\Delta(t)\ge\max(0,-U(t))/\rho\)。这个不等式只需矩阵的一个有理向量检验和各差的 Kato 界。五元组取 \(p_5=0\) 时，\(q_*\ge(\max_i p_i-\min_i p_i)^2/2\)，故枚举每坐标 \([-2,2]\) 即得到整个 \(P\)。[整数差表与有理乘子][code]

按两份负手征旋量、原塔简并及四维固有时归一，费米子项为 \(-60\int_0^\infty t^{-3}\sum_{w\ne0}h_w a_w(t)\,dt\)。因此零角改进至少为
\[
\frac{240\pi^2}{\sqrt5\,\rho}\int_0^\infty s^3\max(0,-U(1/s))\,ds,\qquad s=1/t .
\]
把有理切片 \([j/1000,(j+1)/1000]\)、\(20\le j\le250\) 逐一代入。按有号系数选择每项指数的单调端点，得到切片上的 \(U\) 上界。上界严格为负时乘精确的 \(\int s^3\,ds\)，其余切片取零。积分增益严格大于 \(0.72856846\)。原零角绝对轨道下界大于 \(6.45261875\)，而原全窗漂移小于 \(2.46\times10^{-8}\)。合并得到 \(7.18118\)，再用 \(F_A'(0)=0\) 积分得到平均刚度的同一界。[原归一、尾与漂移][prior] · [逐切片 Arb 包围][code]

## 逐热时正性的能力边界

令 \(W\) 为直径一的全部非零绕行，按 \(q_*=4/5,6/5\) 分别有 10、20 个，设 \(G(t)=\sum_{w\in W}g_w(t)\)。取 \(a_0(t)=c(t)\)，在 \(W\) 上取
\[
a_w(t)=-\frac{c(t)g_w(t)}{\sqrt{1+G(t)^2}},
\]
其余绕行取零。系数实偶、\(C_5\) 等变并满足 Kato 包络。对所有正热时和全部角色都有 \(Z_t(\theta)\ge c(t)\,[1-G(t)/\sqrt{1+G(t)^2}]>0\)，所以满足全部有限 Toeplitz 检验。此族对正热时解析，且可直接代入同一相对势的线性积分。按两层的 \(-\sum h_w=4,12\) 积分，只用 \(s\in[0,3]\) 的有理分割下包费米子矩，再加完整玻色上界与原漂移，得到 \(F''(d),F'(d)/d<11.65\)。[分层计数及有向积分][code]

这个例子只检验逐热时的放松条件。对每个固定 \(\theta\)，此族的 \(t^2Z_t(\theta)\) 在 \(t\to\infty\) 有严格正的有限极限，因为 \(G(t)\to30\)。实际紧环面上固定联络的离散谱有最低本征值，故同一极限在最低值为正时为零，在最低值为零时为无穷。真实紧环面热迹的跨热时谱条件在这里给出可直接检查的区别。原 Serre 联络还固定荷三、自对偶、等变结构和由首钟选定的背景。[原 Serre 联络及谱条件][geometry]

## 第 9,246,927,185 枚缺少的输入

对 \(w\ne0\)，定义
\[
\alpha_w=\frac{\int_0^\infty t^{-3}a_w(t)\,dt}
               {\int_0^\infty t^{-3}c(t)g_w(t)\,dt},
\qquad
\mathcal M_A=\sum_{w\ne0}\frac{h_w\alpha_w}{q_*(w)^4}.
\]
原曲率为 \(\chi_A=F_A''(0)=k(60S+1194S_\beta-960\mathcal M_A)\)，其中 \(k=3/(2\sqrt5\pi^6)\)。路由证书给出的实际所需刚度落在 \([12.29207791792,12.29207791804]\)。用该角的逐点漂移和已发表的玻色矩端点换算，驻定要求 \(10.08211269<\mathcal M_{A(u)}<10.08211271\)。最短十个绕行的 \(\mathcal M_A\) 贡献是 \(-\frac{625}{64}\alpha_{v_1}\)。即使让其他绕行各自取绝对值最坏端点，从 \(\alpha_{v_1}\ge-0.107\) 也能推出 \(F_A'(d)/d>12.29419\)。因此一个首要可核对输入是该号 \(u\approx0.68322251773328\) 的联络在任一最短绕行上的带符号固有时积分下界。若达不到这条充分条件，可直接认证 \(\mathcal M_{A(u)}\) 并与必要区间比较。区间内仍需检验精确驻定及其他变分方向。[编号、首钟及 609 所需值][routing] · [原玻色矩与全绕行尾][prior] · [复算][code]

冻结声明 \(\texttt{D5/S3/Zeros/GRH.riemannHypothesis}\) 给出非平凡零点在临界线上的全局结论。实际编号、窄相位盒和配分式用有限算术证书；51 点 Gram 和有理切片的权可用 OmegaMath 的整数与有理数表示，指数与已有格和的实数包围由 Arb 检验。联络热迹、物理场表及 609 路由决定本页物理检验的范围。半周 Wilson 角的动力学选择、实际联络积分和共同作用下的精确统一仍需独立证据。[冻结 RH][rh] · [OmegaMath 的证据范围][omega] · [统一问题研究图谱](../README.md#统一问题研究图谱)

## 重放

在复算目录或下载包解压根目录用 Python 3.12 与 python-flint 0.9.0 执行。程序固定两份输入的 SHA-256，复用原曲率检查，从 609 证书读取该枚的向外端点，重算 Gram 差表、区间和及单绕行阈值。[复算程序][code] · [下载包](../ch39-omega-math-replay.zip)

~~~sh
python3 -B -O ch39-c5-winding-toeplitz.py
~~~

[code]: ch39-c5-winding-toeplitz.py
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/78f58de11ad606bf654498775a9b5ef28b734583/experiments/ch39-omega-research/replay/ch39-c5-serre-curvature.md
[routing]: https://github.com/the-omega-institute/trureturing-experiments/blob/fb39b0b3f6dfa92eb8b40ae0754379acc5ac036c/experiments/ch39-omega-research/replay/ch39-flavor-pair-609.md
[kernel]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
