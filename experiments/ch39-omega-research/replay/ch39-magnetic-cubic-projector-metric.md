# 原磁性三次投影的度量与四单形体积

在原十九点贝伦德球壳的接地六维字符上，取固定的 \(q=1\) 双钟磁性三次差。第一枚正虚部黎曼零点处，正谱投影的 Hilbert–Schmidt 角向度量最小特征值大于 \(0.0893874827\)。它给出两条独立的切向读数。以该零点为顶点的两组角向与两组同一高度曲线上的有限四单形都有严格正的外在体积。一般双角四单形的体积上界按角步长的六次方缩小。限制在同一高度曲线上时，上界按高度步长的十次方缩小。证据为指定模型内的书面证明与 Arb/ACB 向外区间复算。[固定模型][cubic] · [复算证书](ch39-magnetic-cubic-projector-metric.json)

## 原算子与比较度量

用固定源的壳点、边序、单位输运、接地和全图度数。在六维 \(\omega=e^{2\pi i/3}\) 字符上，记两个角（弧度）为 \(\phi=(\phi_{724},\phi_{804})\)，限制后的磁性拉普拉斯为 \(A(\phi)\)。原反幺正比较给出 \(B(\phi)=A(-\phi)\)，保留磁输运的原取向。令
\[
D(\phi)=A(\phi)^3-A(-\phi)^3,\qquad P(\phi)=\mathbf 1_{(0,\infty)}(D(\phi)).
\]
把所有点的投影放在同一带根站点框架。实 Hilbert–Schmidt 内积为 \(\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^\dagger Y)\)。在接地空间的其他字符上延拓为零给出同样的内积。共同酉变换保持点与点之间的距离。若在每个点独立换框，比较仍需指定连接两个框的输运。仅依赖 \(\phi\) 的光滑换框仍通过同一个双角域分解。[原壳、反幺正比较和框架][cubic]

在零谱隙为正的开域上，\(P\) 光滑。对 \(C^1\) 四维相场 \(\phi(x)\)，角向矩阵 \(g_{ab}=\langle\partial_a P,\partial_b P\rangle\) 给出的四维矩阵为 \((d\phi)^{\mathsf T}g\,d\phi\)，逐点秩至多二，且半正定。原共同高度律是 \(\phi(t)=t\,\nu\bmod 2\pi\)，其中 \(\nu_d=\arccos(1-d/1734)-\arccos(1-244/1734)\)。若共用一个 \(C^1\) 高度场 \(t(x)\)，拉回是 \((\nu^{\mathsf T}g\nu)\,dt\otimes dt\)。时间轨道整体稠密与否不改变局部结论。若只知 \(t(x)\) 连续而 \(P(\phi(t(x)))\) 可微，秩仍至多一。沿高度的投影在有隙点解析。若曲线局部非常值，其首个非零 Taylor 系数张成一条直线，邻点割线偏离该直线的分量是割线范数的 \(o(1)\) 倍，因而可微复合映射的导数落在该直线。若曲线局部常值，导数为零。

对秩 \(r=3\) 的归一化态 \(P/r\)，这里用平方 Bures 距离 \(2(1-\operatorname{tr}\sqrt{\sqrt{\rho}\,\sigma\sqrt{\rho}})\)。若 \(c_a\) 是两个子空间的主角余弦，则
\[
d_{\mathrm B}^2=\frac{2}{r}\sum_{a=1}^{r}(1-c_a)
=\frac{d_{\mathrm{HS}}^2}{2r}+\frac{1}{r}\sum_{a=1}^{r}(1-c_a)^2.
\]
这是由 \(\operatorname{tr}(PQ)=\sum_a c_a^2\) 和正平方根的谱直接得到的。末项介于 \(0\) 与 \(d_{\mathrm{HS}}^4/(4r)\) 之间，故 Bures 无穷小度量为 \(g/(2r)\)，同样受秩界约束。

## 有隙角图中的导数界

在一个角坐标提升内，取以 \(\phi_0\) 为中心的闭欧氏球，半径 \(R\)，令 \(\delta>0\) 是球内全部 \(|\lambda(D)|\) 的共同下界。要求整球落在所选坐标图内。记 \(L_j\) 为沿任一欧氏单位方向的 \(D\) 的 \(j\) 阶导数算子范数上界。若 \(A=\sum_k A_k e^{ik\cdot\phi}\)，则十九点壳只用频率 \(0,\pm(1,0),\pm(0,1)\)。三次卷积后 \(D_k=(A^3)_k-(A^3)_{-k}\)，故 \(L_j\) 可取 \(\sum_k\|D_k\|_{\rm HS}|k|^j\)。也可将 \(L_1\) 收紧为
\[
\left(\sum_a\|\partial_a D(\phi_0)\|_{\rm HS}^2\right)^{1/2}+R L_2 .
\]
第二项由频率和给出的全局混合二阶界控制。两个导数公式适用于整球及穿过球心的直线段。

由厄米矩阵谱分解，
\[
P=\tfrac12 I+\frac{1}{2\pi}\lim_{M\to\infty}\int_{-M}^M(D-iyI)^{-1}\,dy.
\]
一阶及以上的被积导数绝对可积。令 \(S=(D-iyI)^{-1}\)，则 \(\|S\|\le(\delta^2+y^2)^{-1/2}\)。沿任意单位直线求导，一阶项为 \(-SD'S\)，二阶项为 \(2SD'SD'S-SD''S\)。积分并用 \(\|X\|_{\rm HS}\le\sqrt6\,\|X\|\) 得到投影的一、二阶方向导数界
\[
M_1=\sqrt6\,\frac{L_1}{2\delta},\qquad
M_2=\sqrt6\left(\frac{L_2}{2\delta}+\frac{2L_1^2}{\pi\delta^2}\right).
\]
对 \(k=1,\dots,4\)，展开逆矩阵的 Taylor 系数。取恰有 \(m\) 个 \(D\) 的正阶导数的各项，并用 \((\delta^2+y^2)^{-(m+1)/2}\le\delta^{1-m}(\delta^2+y^2)^{-1}\)，可取
\[
M_k^{*}=\frac{\sqrt6\,k!}{2}
\sum_{m=1}^k\frac{1}{\delta^m}
\sum_{\substack{j_1,\ldots,j_m\ge1\\ j_1+\cdots+j_m=k}}
\prod_{\ell=1}^m\frac{L_{j_\ell}}{j_\ell!}.
\]
沿高度直线的对应导数界是 \(K_k=|\nu|^k M_k^*\)。

## 五点的有限体积界

五点中的基点为 \(\phi_0\)。其余四点的角位移为 \(u_i\)，且 \(\max_i|u_i|\le h\le R\)。用 \(e_i=P(\phi_0+u_i)-P(\phi_0)\) 定义四维欧氏体积 \(V_4=\sqrt{\det(\langle e_i,e_j\rangle)}/24\)。Taylor 展开给出 \(e_i=dP_{\phi_0}(u_i)+q_i\)，两项的范数分别至多 \(T=M_1h\) 与 \(N=M_2h^2/2\)。在四重外积展开中，含三个或四个线性项的项为零，因为所有线性项共处至多二维的实子空间。逐项应用外积范数界，得到
\[
24V_4\le 6T^2N^2+4TN^3+N^4.
\]
当 \(h\to0\) 且图、隙和导数界固定时，\(V_4/h^4=O(h^2)\)。对四维坐标半径 \(\varepsilon\) 的细化，若相场局部 Lipschitz，则 \(h=O(\varepsilon)\)，从而 \(V_4/\varepsilon^4=O(\varepsilon^2)\)。若最长投影边与 \(h\) 同阶，以该边长作归一化也得到同样的零极限。

若五个点为 \(F(t_i)=P(\phi(t_i))\)，且整段 \([\min_i t_i,\max_i t_i]\) 在有隙图内，设 \(\sup\|F^{(k)}\|_{\rm HS}\le K_k\)。对相异节点，Newton 插值将四个边列同时写成差商列 \([t_0,\ldots,t_k]F\) 的三角组合，变换的对角元为 \(\prod_{j<k}(t_k-t_j)\)，其中 \(k=1,\ldots,4\)。积分差商公式给出第 \(k\) 列范数至多 \(K_k/k!\)，因此
\[
24V_4\le \left|\prod_{0\le i<j\le4}(t_j-t_i)\right|\prod_{k=1}^4\frac{K_k}{k!}.
\]
节点相同则体积为零。用 \(H=\max_i|t_i-t_0|\) 可将前因子换为 \(64H^{10}\)，因为基点的四个因子至多 \(H\)，另外六个因子至多 \(2H\)。等步长节点 \(t_0+js\) 的前因子恰为 \(288|s|^{10}\)。若高度场局部 Lipschitz，四维坐标半径为 \(\varepsilon\) 的细化也满足 \(V_4=O(\varepsilon^{10})\)。仅有连续性时，十次界仍按高度步长成立，换算成坐标步长需另给连续模。

若有限边用 Bures 距离，令 \(G^{\rm B}_{ij}=[d_{\rm B}(i,0)^2+d_{\rm B}(j,0)^2-d_{\rm B}(i,j)^2]/2\)。该距离 Gram 矩阵在四维欧氏单形可实现时给出其体积。由距离的四阶误差以及 \(d_{\rm HS}(i,j)\le2M_1h\)，它和 \(G^{\rm HS}/(2r)\) 的差的算子范数至多 \(C h^4\)，其中 \(C=9M_1^4/r\)。边列算子最大的两个奇异值至多 \(2M_1h\)，其余两个至多 \(2N\)，后一界来自其秩二近似。Weyl 扰动界遂给出
\[
\frac{\sqrt{|\det G^{\rm B}|}}{24}
\le \frac{(2M_1^2/r+C h^2)\,(M_2^2/(2r)+C)}{24}\,h^6.
\]
这也给出在 Gram 不定时的行列式界。沿高度曲线，若全段的投影两两算子距离小于一，Bures 距离平方由 \(\operatorname{tr}\sqrt{I+P(t)(P(u)-I)P(t)}\) 的解析矩阵平方根给出，减去恒定的补空间迹。此时距离 Gram 核 \(G^{\rm B}(t,u)\) 具有连续混合导数 \(\partial_t^i\partial_u^j\) 至 \(i,j\le4\)。令 \(C_*\) 为区间平方上这些导数范数除以 \(i!j!\) 的最大值（\(1\le i,j\le4\)）。对核的两变量分别作 Newton 列、行变换。它在任一变量等于基点时为零，保留下来的四阶矩阵条目是双变量差商，各绝对值至多 \(C_*\)。Hadamard 界得 \(\sqrt{|\det G^{\rm B}|}/24\le C_*^2 |\prod_{i<j}(t_j-t_i)|/6\)。下列数值体积用 Hilbert–Schmidt 边。

## 第一枚真实零点的证书

Arb/ACB 用 Hardy \(Z\) 端点符号 \((-1,+1)\) 与临界带全计数 \((0,1)\) 验证高度 \(\gamma_1\) 的宽 \(2^{-192}\) 闭区间。区间包含于原固定源的宽 \(2^{-50}\) 区间。全图计算采用 384 位精度。两角提升为 \(\phi_0\in(0,2\pi)^2\)，约为 \((5.8250332023,0.3288214262)\)，到角图边界的距离大于 \(0.3288\) 弧度。

取 \(R=2^{-20}\) 弧度。原壳边表给出 \(A-B=uw^\dagger+wu^\dagger\)，其中 \(u\) 是两钟边共同轨道的单位字符向量，\(w=(A-B)u\)。写 \(C=[u,w,Au,Aw,A^2u,A^2w]\)。固定源的精确分解给出 \(\det D=-|\det C|^2\)，反幺正对称使非零本征值正负成对。用 \(C\) 的 Fourier 系数计算球内
\[
\|C(\phi_0)^{-1}(C(\phi)-C(\phi_0))\|
\le R \left(\sum_a\|C(\phi_0)^{-1}\partial_a C(\phi_0)\|_{\rm HS}^2\right)^{1/2}
+\tfrac12R^2\sum_k\|C(\phi_0)^{-1}C_k\|_{\rm HS}|k|^2
<0.1805043824 .
\]
若右端为 \(\eta\)，则 \(|\det C(\phi)|\ge|\det C(\phi_0)|(1-\eta)^6\)。最大的两个正特征值分别不超过中心值加 \(R L_1\)。用上述行列式下界除以这两个特征值的上界，得到全图 \(\delta>4.5945\times10^{-6}\)。区间计算给出的整数上界是 \((L_1,L_2,L_3,L_4)\le(3078,5190,5420,5811)\)，直接代入复算界得到 \(M_1<8.204\times10^8\)、\(M_2<6.996\times10^{17}\)。JSON 保留代入所用的精细界。

在 \(\phi_0\) 把 \(D\) 的六个简单本征值和对应右本征向量围在区间内。记 \(D=V\,\operatorname{diag}(\lambda_i)\,V^{-1}\) 和 \(p_i=\mathbf1_{\lambda_i>0}\)。对 \(D'\)，由 \(P^2=P\) 与 \([D,P]=0\) 求导。在本征基中，同号块为零，异号项为 \((p_i-p_j)(V^{-1}D'V)_{ij}/(\lambda_i-\lambda_j)\)。复算用经验证的特征向量矩阵和区间逆，独立求两个角向导数。以 \(10^{-10}\) 为单位得到外包围
\[
g_{11}\in[5593197462,5593197463],\quad
g_{12}\in[4674563381,4674563382],\quad
g_{22}\in[5713836505,5713836506].
\]
这里每个区间端点乘 \(10^{-10}\)。直接区间行列式满足 \(\det g\in[0.1010707303,0.1010707304]\)，故 \(\lambda_{\min}(g)\ge\det g/\operatorname{tr}g>0.0893874827\)。高度度量 \(\nu^{\mathsf T}g\nu\in[0.4002528913,0.4002528914]\)，所以这一维的切向读数也严格非零。角图是模型的双角延拓。两条独立角向微扰与高度样点均从真实零点锚出发，其他顶点按下列规定产生。

| 五点处方（含基点） | 步长 | \(V_4\) 的外包围 | \(V_4/\text{步长}^4\) 的外包围 |
| --- | ---: | ---: | ---: |
| \(\phi_0,\phi_0\pm h(1,0),\phi_0\pm h(0,1)\) | \(2^{-21}\) 弧度 | \([4.851801071,4.851801072]\times10^{-40}\) | \([9.38474,9.38475]\times10^{-15}\) |
| 同一角向处方 | \(2^{-22}\) 弧度 | \([7.58093917,7.58093918]\times10^{-42}\) | \([2.34618,2.34619]\times10^{-15}\) |
| \(\phi(\gamma_1+js),\ j=0,\ldots,4\) | \(2^{-22}\) 高度单位 | \([6.40579939235,6.40579939236]\times10^{-65}\) | \([1.98249888785,1.98249888786]\times10^{-38}\) |
| 同一高度处方 | \(2^{-23}\) 高度单位 | \([6.25555596686,6.25555596687]\times10^{-68}\) | \([3.09760127974,3.09760127975]\times10^{-40}\) |

证书直接用五个投影的 Gram 行列式验证正体积，并分别与上述非渐近上界比较。四组见证使用固定有理步长，无需调整原算子或引入物理拟合参数。全图导数常数取绝对值估计，因而普适上界远松于这四组直接包围。角向组步长减半时，归一化体积约除以 4。高度组约除以 64。高度组沿同一连续模型曲线采样，真实 ζ 零点是其中的基点。

## 对 Q4 的范围

书中的独立 Freudenthal–Kuhn Regge 构造给定四维背景 \(g_0=I-\mathbf 1\mathbf 1^{\mathsf T}/5\)、十五个平方边长类型和 Regge 作用。任一坐标链单形的四条基边列是单位坐标向量的前缀和，系数矩阵行列式绝对值为一。坐标步长 \(\varepsilon\) 时体积为 \(\varepsilon^4\sqrt{\det g_0}/24=\varepsilon^4/(24\sqrt5)\)。其自由长波论证从平方边长作用的 Hessian 和守恒源耦合出发。这些都是双角投影距离规则之外的输入。[书中独立 Regge 构造][regge]

普通的 \(2\pi\) 换图保持投影与秩界。穿越零谱隙时投影的解析性和统一 \(\delta\) 可以失效，跨不同支或伴随跳跃的割线不在该有限界的适用域。用非光滑、强振荡或随分辨率改变的相场时，从坐标步长到相步长的统一控制须重新证明。

若同一微观作用要无后验拟合地解决 Q4，仍须从作用中导出可产生非坍缩四维背景的度量自由度或独立输运，再导出守恒应力源的正留数洛伦兹自旋二极点及其适用的连续极限。当前拉回为半正定，且光滑背景的秩不足四。还需从同一作用固定物理长度单位、Einstein 项系数和绝对真空能，并在不给定视界半径的前提下证明 \(G_N\) 的绝对归一化及 \(\Lambda_{\rm cos}\ell_P^2\) 为正且量级为 \(10^{-122}\)。以上障碍限于使用原双角正谱投影距离生成度量的方案，原四问的总完成条件保持开放。[原 Q4][q4] · [绝对真空曲率问题][lambda]

## 复算

使用 Python 3 与 <code>python-flint==0.9.0</code>。在 <code>replay/</code> 运行以下命令。程序核对原算子文件的 SHA-256，并在相邻文件改变时接受 <code>--source</code> 指向同一固定源的副本。JSON 字段名中 <code>ticks</code> 后的部分指定十进单位，两个整数为向外舍入的区间端点。[固定复算源][source] · [本实验程序](ch39-magnetic-cubic-projector-metric.py) · [机器证书](ch39-magnetic-cubic-projector-metric.json)

~~~sh
python3 -B ch39-magnetic-cubic-projector-metric.py | diff -u ch39-magnetic-cubic-projector-metric.json -
~~~

[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[source]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.py
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4
[regge]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch10-regge-gravity-and-spin2.md#sec-ch10-spin2-reflection-shear
[lambda]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch34-s23-cosmological-arrow-and-horizon-floor.md#prob-ch34-past-hypothesis-and-cosmological-constant
