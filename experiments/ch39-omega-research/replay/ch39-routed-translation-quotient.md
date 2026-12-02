# 609 路由的平移商与二次字符手征核

把 29 个汇的整体平移规定为规范冗余后，原 609 路由模型的普通归一热迹在每一组源相位与热参数下逐点相等。商空间保留的乘法群 \(C_{28}\) 中，只有二次字符的一个联合荷块具有奇重数。存在一个同时对易乘法群和全部原 \(C_3\) 相位线性荷的内部分次与自伴 Dirac 算符，其核恰为一条正手征二次字符线。与已有三条正手征几何核作标准偶积，总核维数为 \((3,0)\)。[原 609 模型][source] · [全标号障碍][obstruction] · [整数证书][certificate] · [图][figure]

## 平移商逐参数保持统计

记 \(p=29,\ M=609,\ s=21,\ N=sM=12789,\ b=19^M\)。把汇标号识别为 \(\mathbb F_{29}\)。每条微观基状态含 \(N\) 个可分辨标记的路由 \(f\)、以及各汇按复制序号排列的 \(M\) 个壳本征基向量。每个壳在所有汇均采用同一 \(C_3\) 本征基，三个角色的重数为 \(7,6,6\)。仿射作用同时搬动路由的目标与目标处完整壳列，保留复制序号和内部基向量。

令 \(n_{ba}\) 是源 \(b\) 送往汇 \(a\) 的标记数，\(K_{aj}\) 是该汇角色 \(j\in\{0,1,2\}\) 的壳数。原每源的实际相位荷由
\[
 J_{bj}=\sum_{a\in\mathbb F_{29}}n_{ba}K_{aj},
 \qquad \sum_jJ_{bj}=M^2
\]
确定。每个 \(H_b\) 的本征值是 \(J_{bj}\) 的实线性组合，按原模型加参数依赖的公共背景与归一系数。改变每源 \(C_3\) 的复相位系数即可取角色的实部、虚部两项，连同行和固定，得到整个 \(J\) 的联合分块。所有 \(J_{bj}\) 在汇重标号下守恒。

平移自由作用，因为首标记的汇随任一非零平移改变。每条轨道有唯一首标记送往 \(0\) 的代表，轨道向量取 \(p^{-1/2}\) 倍的基向量和。记原空间为 \(V\)，平移不变空间为 \(W\)，则
\[
 D=\dim V=p^N b^p,\qquad I=\dim W=D/p.
\]
任一轨道上各 \(J\) 相同。故每个联合荷 \(J\) 的计数在 \(V\) 恰为 \(W\) 的 \(p\) 倍。对所有联合函数 \(F\) 有
\[
 I^{-1}\operatorname{Tr}_{W} F(J)=D^{-1}\operatorname{Tr}_{V}F(J).
\]
代入原 Hamiltonian 的指数给出普通归一热迹恒等式。原模型在 \([6.899,6.8995]\) 纳周内的两个符号极小及约 \(3.7558851272\times10^{14}\,\mathrm{GeV}\) 的共同规范流证书仍适用，沿用原物质场表和阈值处方时全顶带 \(\Delta<0.000736\)。归一因子是恒等式的一部分。[原势、固定联络条件与全顶带流][source]

## 剩余乘法角色与联合荷

仿射群按平移商化为 \(\mathbb F_{29}^{\times}\cong C_{28}\)，在首标记固定为 \(0\) 的代表上就是乘法。阶 \(d>1\) 的乘数若固定一个代表，所有可分辨标记都须送往它唯一固定的汇 \(0\)。其余 28 个汇组成 \(28/d\) 条循环。每条循环可独立选一个 \(b\) 维壳列的基标签。因而总特征标和任一联合荷块的特征标分别给出
\[
 \chi_W(1)=I,\qquad
 \chi_W(a)=b^{1+28/d},\qquad
 \chi_{W_J}(a)=A_J b^{28/d}\quad(d>1),
\]
其中 \(A_J\) 是所有标记送往 \(0\) 时，活跃汇可实现 \(J\) 的壳列数。此时 \(J_{bj}=M K_{0j}\) 对每个源相同。对任意固定生成元，以 \(j\) 编号的角色重数为
\[
 m_j=\frac{I+\displaystyle\sum_{d\mid28,\ d>1}c_d(j)b^{1+28/d}}{28},
 \qquad c_d(j)=\sum_{e\mid\gcd(d,j)}e\,\mu(d/e).
\]
证书以任意精度整数计算上述 28 个商，并以循环长度按除数递推独立重算。另取分子模 56，只有 \(j=14\) 给出 \(28\)，其余给出 \(0\)。可手算复核。\(b\equiv I\equiv27\pmod{56}\)，在 \(d=1,2,4,7,14,28\) 处特征标模 56 依序为 \(27,27,1,27,27,1\)。代入六项 Ramanujan 和即可取得逐角色余数，整数证书记录了所有 28 项。[整数证书][certificate]

写 \(J^*\) 为每源 \((M^2,0,0)\)。等价地，每个有标记送达的汇上全部壳都在角色 0。对任意 \(J\ne J^*\)，按首次送达的标记顺序排列已用汇，在首个含非平凡角色壳的汇选最早的此类复制。对该壳在角色内部把六个基标签按三对互换。这个无不动点的对合和残余乘法可交换，保持路由、复制序号和所有 \(J_{bj}\)。若一个乘数送去配对态，它须固定每个标记的已用汇，因此也固定所选壳的基标签，矛盾。故对合配对不同的残余乘法轨道，每对具有相同循环长度与表示。每个 \(J\ne J^*\) 的每个等型重数均偶。\(J^*\) 恰有二次角色为奇。也可用下式独立算 \(J^*\) 的单位元迹，其中 \(U(N,k)\) 是满射数，以容斥计算。
\[
 \dim W_{J^*}=\frac{1}{29}\sum_{k=1}^{29}
 \binom{29}{k} U(N,k)\,7^{Mk}b^{29-k},
 \qquad U(N,k)=\sum_{i=0}^k(-1)^{k-i}\binom{k}{i}i^N.
\]
非单位元迹取 \(A_{J^*}=7^M\)。证书还给出 \(J^*\) 的六个迹模 56 依序为 \(7,7,21,7,7,21\)。程序分别计算全空间、\(J^*\) 和余块之和三套整数重数。逐个非极大荷块的偶性来自上面的等变对合。[程序][replay]

## 算符、几何积与中性条件

在每个 \(W_{J,\chi_j}\) 取一组正交基并两两配对。每对的 \(\Gamma_i=\operatorname{diag}(1,-1)\)，\(D_i\) 为交换矩阵。余下 \(W_{J^*,\chi_{14}}\) 一线取 \(\Gamma_i=1\) 和 \(D_i=0\)。因为原 \(H_b\) 与残余群在每个块上都为标量作用，所构造的两算符与它们同时对易。若几何分次 \(\Gamma_g\) 与自伴奇算符 \(D_g\) 给定，且几何核恰含三条正手征线，则
\[
 D_{\mathrm{tot}}=D_g\otimes1+\Gamma_g\otimes D_i,\qquad
 D_{\mathrm{tot}}^2=D_g^2\otimes1+1\otimes D_i^2.
\]
两项皆非负，积核恰为几何核张量内部核，三个总核同手征。几何若承载平凡的 \(C_{28}\) 作用，总核承载二次字符。可选几何因子包括固定假设下的荷三稳定替代。[几何核][geometry]

逐块中性约束给出另一结果。每个 \(W_{J,\chi_0}\) 的维数均偶，任何保持全部联合荷的自伴奇算符在各中性块的核维亦偶。所构造的算符限制到这一扇区可逆。把整个仿射群作为内部规范群时，只留这个中性扇区。它的归一联合荷分布也发生严格变化。确切地说，令 \(S=\sum_{a\ne1}\chi_W(a)\) 及 \(S_J=\sum_{a\ne1}\chi_{W_J}(a)\)，则中性荷概率为 \((\dim W_J+S_J)/(I+S)\)。它是原分布和以 \(S_J/S\) 为权的分布的混合，因此总变差至多
\[
 \frac{S}{I+S}\le\frac{27}{29^{12788}(19^{609})^{14}}.
\]
严格变化可用两源全用不同汇、其活跃壳分别全为角色 0 与角色 1 的联合荷证明。该荷的 \(\dim W_J>0\) 而 \(S_J=0\)，中性投影后该荷概率严格变小。此证据比较整个联合荷族。

\(D_i^2\) 在配对块取 1，核上为 0。若要求平方为原微观热 Hamiltonian 减最低能的正倍数，在非零角对齐相位时只计全标记送到一个汇，最低能重数已至少为 \(7^{609}19^{28\cdot609}\)，因此单核与该要求不相容。局域顶角、主联络为何实现这个平移规范、连续规范表示、传播阈值反馈及跨联络稳定性仍待确定。[热平方根障碍][obstruction] · [第 39 章统一问题][book]

## 证据与复算

《OMEGA MATH》所引冻结 RH 定理给出非平凡零点的临界线位置。此处的表示论和整数复算对任意原模型的相位参数成立。代入实际零点的素数相位，恒等式也逐点保持既有有限筛选结论。原双素数未旋转等权模型在高度 \(10^{10}\) 内排除双相位过门，其 609 角盒的每源无量纲自由能差严格大于 \(1.1257\times10^{-21}\)。实际编号的真空选择、局域实现及完整统一仍有上述输入缺口。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限高度证书][finite]

复算已在 Python 3.12.13 与 NumPy 2.5.4 上执行。在公开包解包根目录或本目录运行以下命令。四个小素数模型共枚举 1,004,952 个商态、234 个联合荷块。程序逐配置枚举乘法轨道，以循环长度和整数 Ramanujan 公式精确比较每个联合荷，再以离散 FFT 作浮点交叉检验。\(p=3\) 的十九态壳还逐配置核对全标号计数等于商计数的三倍。\(p=5,7\) 的缩小谱检出多个奇角色，显示单个二次角色依赖完整参数。609 模型核对全精度整数与模 56 余数，逐个非极大荷空间的证明使用等变对合。[证书][certificate] · [图][figure] · [下载包][archive]

~~~sh
python3 -B -O ch39-routed-translation-quotient.py --output-dir /tmp/ch39-translation-quotient-replay
~~~

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[obstruction]: https://github.com/the-omega-institute/trureturing-experiments/blob/10807f554de673d07203a27e15b0cca9b437f38a/experiments/ch39-omega-research/replay/ch39-routed-shell-chiral-kernel.md
[geometry]: ch39-rank-five-self-dual-stable-replacement.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[finite]: ch39-routed-two-prime-energy-gap.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[certificate]: ch39-routed-translation-quotient.json
[figure]: ch39-routed-translation-quotient.svg
[replay]: ch39-routed-translation-quotient.py
[archive]: ../ch39-omega-math-replay.zip
