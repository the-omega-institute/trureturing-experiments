# 在具名规范交汇的整个能标区间识别两枚 Regge 候选

第 2,852,211,511 枚实际正 ζ 零点在原两档规范流中存在精确交汇，已公开证书将其包在
\[
482961003526687\le\mu_{\rm match}/\mathrm{GeV}\le482961879347306.
\]
第 1,665,780,304 枚在原顶初值带和物理尺度窗内无精确规范交汇。现在将前者的匹配尺度作为外格距倒数，提出一个额外的物理识别 \(a_2=1/\mu_{\rm match}\)。固定原 168 个周期复标量及内部尺度 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，记 \(s_i=(10^9\,\mathrm{GeV}\,a_i)^2\)。该识别使 \(s_2\) 位于 \((4.28720540,4.28722102)\times10^{-12}\)。下面所有严格余量覆盖整个已证交汇盒。[具名规范交汇][gauge] · [复算][replay]

| 完整标量塔读数 | 第一枚，同一外格距 | 第二枚，同一外格距 | 第二枚减第一枚 |
| --- | --- | --- | --- |
| \(\Phi_{24}(s)\) | (0.6105942785448536, 0.6105942785448610) | (0.6105942785450114, 0.6105942785450188) | (1.5785, 1.5788) × 10⁻¹³ |
| \(\Phi_{28}(s)\) | (0.6470157316264887, 0.6470157316264968) | (0.6470157316263972, 0.6470157316264053) | (−9.1540, −9.1520) × 10⁻¹⁴ |
| \(\Phi_{28}(2s)\) | (0.6470157315046978, 0.6470157315047139) | (0.6470157315045147, 0.6470157315045308) | (−1.83061, −1.83059) × 10⁻¹³ |

第三项使用相同 28 胞探针，把实际格距乘以 \(\sqrt2\)。各列区间均严格分离，即使允许两候选各取交汇盒中的不同能标。更强地，令第一枚自由选择任意正外格距，则 \(\Phi_{28}(s_1,d_1)=\Phi_{28}(s_2,d_2)\) 唯一限定
\[
1.000751<s_1/s_2<1.000753.
\]
在这唯一配对的整段上，
\[
\begin{aligned}
\Phi_{24}(s_2,d_2)-\Phi_{24}(s_1,d_1)&>9.52\times10^{-19},\\
\Phi_{28}(2s_2,d_2)-\Phi_{28}(2s_1,d_1)&<-6.53\times10^{-19}.
\end{aligned}
\]
所以任意改变对照零点的外格距也无法同时匹配这三项，甚至不能同时匹配原格距的两项。此前完整塔的双读数交点在远大的 \(s\) 窗内，已发表的三读数分辨证书覆盖 \(s_1\in[10^{-5},10]\)。这里直接验证规范交汇对应的小尺度盒。[双读数交点][collisions] · [同格距零层单交叉][crossover] · [过去的三读数证书][three]

## 有限算术与完整塔复算

重放固定公开提交 0230377c8 的规范交汇 JSON 与完整 Regge 塔源码，以 SHA-256 校验两者。JSON 包含两枚实际编号的有限临界带计数、内切口 Hardy 符号、精确二进高度护栏和能标盒。用整个高度护栏重新计算
\[
d_i=k_i-(\theta_{804}-\theta_{724})\gamma_i/(2\pi),
\quad \theta_j=\arccos(1-j/1734).
\]
全塔在 \(d\mapsto-d\) 下由内动量反演保持不变，故后续用 \(|d_i|\)。已有算术证书认证了编号和高度，本次重放固定该证书输入进行角传播和新的 Regge 区间检查。冻结的 RH 声明给出全局临界线定位，而具名零点隔离由有限算术证书承担。七行标量、质量、KK 度量、外四球探针及极小曲率耦合均为给定模型输入。[规范交汇证书][gauge] · [OMEGA MATH][omega] · [冻结 RH][rh]

复算重建四个对偶图和精确行列式之比 \(p_g/r_g\)。记 \(f_g=\log(p_g/r_g)\)，对每个周期复标量和内格点 \(v\) 求和 \(\Phi_g=\sum_{r,v}N_rf_g(x_{r,v})\)，其中
\[
x_{r,v}(s,d)=s\left((m_r/10^9\mathrm{GeV})^2+4\times10^{14}Q(v+q_rd e)\right),\quad
Q(w)=\sum_jw_j^2+(\sum_jw_j)^2,\quad e=(0,0,1,-1).
\]
整数行列式系数证明 \(0<f_g(x)\le C_g/x^6\)，\(C_{24}=42, C_{28}=36\)。保留 \(\|v\|_\infty\le2\) 的全部 625 个格点并按 \((Q(v),v_3-v_4)\) 合并同类。对 \(j\ge3\)，\(Q(v+q_rd e)\ge(0.999999j)^2\) 且每壳有 \(64j^3+16j\le80j^3\) 个格点，因此遗漏塔和在
\[
0\le R_g\le \frac{168 C_g\,10}{2^8(0.999999)^{12}(4\times10^{14}s)^6}
\]
内。取各盒最小尺度给尾界，全部算术采用 Arb 向外区间。直接和给绝对读数。差值用均值定理，以 \(x_2-x_1\) 的显式差式乘区间导数，从而保持共同尺度的依赖关系。

\(W_g=p_gr'_g-p'_gr_g\)，故 \(f'_g=-W_g/(p_gr_g)\)。\(W_{28}\) 系数均正，整个 \(\Phi_{28}\) 严格下降。对 \(s_1=(1+\epsilon)s_2\)，在 \(\epsilon=0.000751,0.000753\) 的两个精确十进有理端点，整盒 \(\Phi_{28}(s_2,d_2)-\Phi_{28}(s_1,d_1)\) 分别被包在 \((-7.71,-5.84)\times10^{-17}\) 和 \((1.66,1.86)\times10^{-16}\)。连续性与单调性给唯一配对。置 \(\eta=6|d_2|\)，证书检查
\[
0.000751(1-\eta)^2>24(|d_2|-|d_1|)+72(d_2^2-d_1^2).
\]
使用 \(Q(v)\ge j^2\)、\(|v_3-v_4|\le2j\) 可知在这个配对盒内每个非零内动量的参数均有 \(x_1>x_2>1\)。

为控制主层中接近相消的差值，取 \(c=-f'_{24}(0)/f'_{28}(0)>0\)，令 \(L=f_{24}+cf_{28}\)。\(L'(0)=0\)，主层差的绝对值由二阶导数包住，小于 \(1.65\times10^{-23}\)。在 \(x>1\)，\(f'_{24}<0\) 且 \(f'_{28}<0\)，所以所有非零模式对该组合差作正贡献。仅保留的非零模式贡献已大于 \(9.5285\times10^{-19}\)，其余同号。由于原格距的 \(\Phi_{28}\) 已匹配，组合差就是 \(\Phi_{24}\) 的差。第三读数采用 \(h(x)=f_{28}(2x)-2f_{28}(x)\)，同样有 \(h'(0)=0\)。证书检查 \(f''_{28}\) 的分子多项式平移 \(x\mapsto x+1\) 后系数非负且常数为正，故在 \(x>1\) 有 \(h'(x)>0\)。所有非零模式的 \(h\) 差为负，主层用二阶导数包围，再由原格距匹配关系得到上述第三项严格上界。

## 有限引力系数与物理识别

沿用已发表的标量一圈 proper-time 方案，在共同外背景和同一尺度下令 \(L_\mu=(M_{\rm KK}/\mu)^2\)，以项 \(-HR/(16\pi)\) 定义逆 Newton 系数。两候选的有限差为
\[
\Delta H_\mu=\frac{M_{\rm KK}^2}{6\pi}\int_{L_\mu}^\infty
\frac{K_{d_2}(z)-K_{d_1}(z)}{z^2}\,dz.
\]
直接重放整个交汇盒给出
\[
\Delta H_\mu\in(-7.473367074,-7.473365782)\times10^{18}\,\mathrm{GeV}^2,
\quad a^2\Delta H_\mu\in(-3.203998,-3.203985)\times10^{-11}.
\]
在该盒 \(L_\mu>1600\)，每行零动量积分差为负，随下限增加单调增加。用原证书的 \(I_2(X;L)=e^{-LX}/L+X\operatorname{Ei}(-LX)\) 在两个区间端点计算主层差，非零模式以 \(Q\ge0.99j^2\) 及 \(160\sum_{j\ge1}j^3e^{-0.99\cdot1600j^2}\) 包围每个复分量的两角热权和。积分尾再乘 \(1/1600\)，并恢复物理单位。[物理单位与紫外有限差证书][newton]

此处 \(a=1/\mu_{\rm match}\) 是新增待检验识别。若独立的物理 Regge 读数与上述盒不相容，即可排除固定标量模型下的这一识别。目前没有测得三项读数或独立外格距的输入。四球每对总体积、铰链阶数与等边积分曲率相同，裸宇宙项及裸 \(H\) 项在各对中抵消。共同局域反项 \(\delta H\int(-R/16\pi)\sqrt g\,d^4x\) 与零点无关时也从两角差中消去，却仍改变绝对 \(H=G_N^{-1}\)。整体作用及物理源的归一化同样需要独立确定。允许额外的角依赖物理耦合或曲率非极小项还会改变差值，须纳入共同作用重新验收。获得实际 Newton 常数需要绝对减除条件、其他物质与引力扇区及引力传播子和源的归一化。第一问的精确规范交汇、有限算术零点与第四问的条件性形状读数建立了可重放的跨问比较，格距动力学、完整真空和引力常数仍是开放问题。[统一问题][roadmap]

## 精确重放

在公开分支的检出根目录使用 Python 3 和 python-flint 0.9.0（单线程 192 位 Arb），两种模式均重建精确几何、传播有限算术盒并检查全部新数值。

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-outer-gauge-regge-window.py
python3 -B -O experiments/ch39-omega-research/replay/ch39-outer-gauge-regge-window.py
~~~

[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/0230377c837847b679511b13ca38fffd69af4bc0/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[collisions]: https://github.com/the-omega-institute/trureturing-experiments/blob/0230377c837847b679511b13ca38fffd69af4bc0/experiments/ch39-omega-research/replay/ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.md
[crossover]: https://github.com/the-omega-institute/trureturing-experiments/blob/0230377c837847b679511b13ca38fffd69af4bc0/experiments/ch39-omega-research/replay/ch39-two-fixed-actual-zeros-regge-crossover.md
[three]: https://github.com/the-omega-institute/trureturing-experiments/blob/0230377c837847b679511b13ca38fffd69af4bc0/experiments/ch39-omega-research/replay/ch39-three-regge-readouts-identify-two-actual-zeros.md
[newton]: https://github.com/the-omega-institute/trureturing-experiments/blob/0230377c837847b679511b13ca38fffd69af4bc0/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-outer-gauge-regge-window.py
