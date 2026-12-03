# 磁平移排除热轨道上的素数三次行列式势

在正通量比较所用的四环面上，取 \(c_1(B_N)=dx_1\wedge dx_2+N\,dx_3\wedge dx_4\)，\(N\ge1\)，以及体积一的平坦极小形状。取 \(0<\kappa\le6\) 的零味凝聚背景，改变单位荷味联络 \(a_{B,\theta}=a_{B,0}+\theta\,dx_4\)。味作用和荷三标量的二次谱与 \(\theta\) 无关。加入固定弱行列式、中心弱联络、中心色联络和五种费米表示后，在弱对称背景 \(H=0\) 上，每种表示的最小耦合二次算子仍沿整个和乐圆酉等价。所有保持这项等价的谱调节给出恒定实一圈势。热轨道所需的非零素数三次系数在这个背景上精确为零。[正通量热轨道][heat] · [经典扇区能量][flux] · [弱与色参考联络][weak]

## 固定弱与色联络时的磁平移

记 \(e_{ij}=dx_i\wedge dx_j\)、\(z_N=e_{12}+Ne_{34}\) 和 \(\ell=e_{13}\)。弱行列式为 \(A^3\)，其中 \(c_1(A)=\ell\)。色丛为 \(A^{-1}\otimes\mathbb C^3\)。取公开参考的中心曲率与常耦合，按同一丛公式只更换 \(B_N\)。各费米表示参考曲率为 \(2\pi(qz_N+m\ell) I\)，其联络随 \(\theta\) 在原丛上增加 \(q\theta\,dx_4 I\)。各标量与费米表示的参数如下。[中心联络与五种表示][weak] · [荷三标量源作用][vortex]

| 场 | 味荷 \(q\) | \(m\) | 秩 |
| --- | ---: | ---: | ---: |
| \(Q\) | \(1\) | \(1/2\) | \(6\) |
| \(L\) | \(1\) | \(-3/2\) | \(2\) |
| \(u^c\) | \(-1\) | \(-2\) | \(3\) |
| \(d^c\) | \(-1\) | \(1\) | \(3\) |
| \(e^c\) | \(-1\) | \(3\) | \(1\) |
| 三份味标量中的每一份 | \(3\) | \(0\) | \(1\) |

设 \(T_{sv}\) 是平坦环面上的平移，覆盖映射由沿直线 \(s\mapsto x+sv\) 的丛平行输运给出。将拉回联络用这个丛同构送回原丛，其导数在约定 \(D=d-ia\) 下为曲率收缩 \(\iota_v F\) 经同一覆盖映射的拉回。这是主丛联络形式对水平提升向量场取 Lie 导数的公式。中心常曲率使收缩与 \(s\) 无关，积分给出平移前后的全局联络差。这个做法也适用于有非对易粘接矩阵的弱双重态。固定自旋结构的平坦自旋联络同样沿该平移输运。

令 \(\Delta\theta\) 为任一实数，分别在每个带荷块取
\[
v=\frac{\Delta\theta}{2\pi N}(0,-m/q,1,0).
\]
可直接核对 \(\iota_v[2\pi(qz_N+m\ell)]=q\,\Delta\theta\,dx_4\)。在每个块的联络和度规上由此得到酉等价，包括 Dirac 算子、保手征的 \(D^\dagger D\)、荷三标量 Hessian 和它们的本征空间。零味凝聚消去规范与味标量的二次混合。零弱 Higgs 消去三个 Yukawa 顶点在费米 Hessian 中的左右混合。味中性的弱、色、规范鬼场和度规块若纳入协变的二次近似，只能通过背景味曲率等局部张量读取味场。这些张量在该族上恒定于 \(\theta\)。外部时空因子、热边界条件和外动量可以固定，平移只作用于内部方向。

在谱行列式有定义的范围内，有限谱截断、热核、zeta 及其它保持酉共轭的谱调节，都给与和乐无关的实谱行列式。相同的谱规则也能处理零本征值，例如用共同红外质量或取约化行列式。此结论包括 \(\kappa=6\) 的二次零模边界。这里的范围是由原作用和协变规范固定产生的二次算子，涵盖实的绝对值行列式。手征行列式线的相位和量子测度需要单独构造。逐块使用不同的平移向量，足以比较二次谱。带顶点的圈图需要检验共同变换。

固定弱参考联络在这里有实际作用。直接共同平移 \(x_3\) 会同时移动 \(A\) 沿 \(x_1\) 的平直扭曲，因为 \(\iota_{\partial_3}\ell=-dx_1\)。若允许一并拉回这些参考数据、荷三涡旋截面和弱 Higgs，则任何协变算子在整条共同平移轨道上酉等价。若对该轨道上的其它自由度积分且测度在这个变量替换下不变，推前至 \(\theta\) 的测度是均匀的。这项结论需要整个积分域由平移保持，包括随动的参考联络。固定标准弱行列式、色联络或空间剖面时，逐块证明只有在上述二次解耦等条件下才适用。

## 固定 \(\eta\) 所需的 Fourier 系数

上游探针在每次乘 \(e^{2\pi i x_3}\) 后重新投到最低磁能带。该投影后的三次迹只在 \(N\mid3\) 时存活。归一化单角读数为 \(e^{-3\pi/(2N)}\cos((3/N)\theta)\)。取 \(\theta=\gamma\log19+\phi\) 后，在高度 \(2048\) 以内的 \(1561\) 个实际正零点上以 \(2/2048\) 加权，两个活跃扇区的振幅满足
\[
0.000414972<A_1<0.000414973,\qquad
0.044603712<A_3<0.044603713.
\]
在对角度 \(\phi\) 作热积分前，非零实 \(\eta\) 要求行列式势有对应非零 Fourier 系数。譬如在 \(N=3\) 的单角势中，\(e^{-i\theta}\) 系数须为 \(\eta e^{-\pi/2}/2\)。采样使这一系数乘上非零的实际零点相位和。在上述二次作用中，单角势是常数，故任意这样的采样也为常数。由该势产生的三次探针系数只能是 \(\eta=0\)。[磁能带三次迹、源算符与零点区间][cubic]

上游的热积分因子 \(I_0(\beta|\eta| A_N)\) 来自带这个谐波的玻尔兹曼指数。若 \(|\eta|>0\)，它对 \(N=3\) 的自由能降低严格大于对 \(N=1\) 的降低。在 \(\beta=1\)，要超越经典间隔 \(18\)，上游临界值介于 \(458.0375\) 和 \(458.0378\)。本计算排除了经这个谐波取得该降低的机制。行列式仍允许有依赖 \(N\) 的常数项，通量统计权重和它们对量子基态次序的影响需要另外计算。上游的 \(N\ge1\)、各扇区等权、固定内部度量比较仍是模型条件。[热阈值与比较范围][heat]

## 固定非均匀背景时可算的绕圈系数

保持味凝聚为零，允许固定的味中性外场依赖位置，例如保留一个非平行的弱 Higgs 剖面。指定一个味荷 \(q\) 的协变二阶正椭圆块 \(L_\theta\)，或将允许的 Yukawa 混合整理到相同味荷的块中，取带红外质量的平方算子。假设延伸到覆盖空间的系数和过渡函数来自同一个给定光滑背景。对有限固有时间窗 \(0<a<b<\infty\) 定义实对数行列式贡献 \(\Gamma_{a,b}=-\int_a^b \mathrm{Tr}(e^{-tL_\theta})dt/t\)，省略场种对应的总符号与重数。直接微分给出
\[
\partial_\theta\Gamma_{a,b}(\theta)
=\int_a^b\mathrm{Tr}\big((\partial_\theta L_\theta)e^{-t L_\theta}\big)\,dt.
\]
更显式地，覆盖空间上 \(a_{B,\theta}-a_{B,0}\) 可由乘 \(e^{iq\theta x_4}\) 消去。设 \(K_0(t;x,y)\) 是该覆盖空间上 \(\theta=0\) 的核，\(J_w(x):E_x\to E_{x+w}\) 是丛、旋量及固定扭曲的周期识别。对 \(w\in\mathbb Z^4\) 定义
\[
\mathcal K_w(t)=\int_{[0,1]^4}\operatorname{tr}(K_0(t;x,x+w)J_w(x))\,dV(x).
\]
按覆盖变换对核求和得到 \(\mathrm{Tr}(e^{-tL_\theta})=\sum_w e^{-iq\theta w_4}\mathcal K_w(t)\)。在有限固有时间窗，覆盖空间上的高斯尾界允许逐项取迹、求导和积分。以 \(e^{-ik\theta}\) 为约定，任一 \(k\ne0\) 的系数为
\[
-\int_a^b \frac{dt}{t}\sum_{w:\,q w_4=k}\mathcal K_w(t).
\]
调节窗以外的极限需要相应的红外控制。固定的味中性背景加一个平直联络在每个小坐标球中规范等价，所以局部热系数与 \(\theta\) 无关。局部反项的非零频 Fourier 系数为零。绕圈核决定了这些系数的全部贡献。这个公式提供了在同一作用给定破缺剖面时检验 \(k=1,3\) 的直接读数，特殊的 \(N\mid3\) 选择律仍需从该核推导。味涡旋非零且标量固定时，移除平直联络的局部规范变换也会重写标量，公式的固定背景假设随之改变。对一条明确给定的平滑涡旋族及其正椭圆 Hessian，固有时间的导数公式仍可应用。

## 对第 39 章原四问的覆盖

1. **规范阈值与 Higgs 标度。** 固定行列式模型已有磁阈值 \(2\lambda_Hv^2=3\pi\) 和破缺分支。这里的二次等价使用该弱对称参考，未给出从圆弧作用求规范交汇、Higgs 极点及电弱尺度的谱匹配。[弱阈值与五种表示][weak] · [弱破缺模型][broken]
2. **格点手征与三代。** 指定 \(N=3\) 和已凝聚味涡旋时，五个连续体探针核为 \((18,6,9,9,3)\)，含色与弱重数，反手征核为空。这里排除了热轨道利用原高斯行列式生成三次选择势的路径。格点测度、零和反向通量、真正的扇区权重及凝聚后的基态比较仍需推导。热轨道的 \(0<\kappa\le6\) 与三代最优形状的味涡旋条件 \(\kappa>6\sqrt3\) 互不相交。[手征谱范围][broken] · [涡旋阈值][vortex] · [热轨道][heat]
3. **Yukawa、混合与质子。** 六个弱 Higgs 方向的带电压缩矩阵使用给定的三个局域顶点。它们在弱 Higgs 为零的二次计算中不贡献费米混合。绝对味谱、CKM、PMNS、中微子算符和紫外重子算符需由原作用给出。现有带电重叠没有给出共同 \(\eta\) 的来源。[六方向矩阵及其适用范围][yukawa]
4. **洛伦兹引力与真空。** 原平坦非零 BPS 味涡旋在最小八维 Einstein–Maxwell–Higgs 作用中无法成为无翘曲直积源，任意常数裸宇宙项都不能抵消其空间依赖。允许翘曲的环面方程要求有效势某处严格为负。本计算保持热轨道的平坦内部度量，只给固定背景行列式约束。完整引力反作用、无质量自旋二、\(G_N\) 与 \(\Lambda_{\mathrm{cos}}\) 仍需同一作用的独立推导。[局部引力方程与范围][gravity]

整体完成度为 \(0/4\)。十九点贝伦德球壳给上游探针三次阶数的动机。球壳到环面算符的动力学映射、零点采样规则、非零谐波系数与可供四问同时使用的凝聚及引力解，仍是不同的待验环节。[第 39 章原题][original] · [球壳与环面探针的关系][cubic]

## 复算

在公开复算目录或 ZIP 解包目录中运行下列命令。

~~~sh
python3 -B ch39-prime-cubic-determinant-obstruction.py | diff - ch39-prime-cubic-determinant-obstruction.json
~~~

程序以整数分数核对收缩公式中 \(N^0\) 与 \(N^1\) 的系数，核对固定输入的 SHA-256、振幅区间和热阈值。上面的丛同构与谱等价由书面推导给出。实际零点证书可用 python-flint 0.9.0 运行上游 ch39-prime-cubic-flux-selector.py 重新生成，热阈值可运行上游 ch39-flux-origin-integral.py 精确复算。[本次复算程序](ch39-prime-cubic-determinant-obstruction.py) · [本次证书](ch39-prime-cubic-determinant-obstruction.json)

[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md
[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[weak]: https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md
[broken]: https://github.com/the-omega-institute/trureturing-experiments/blob/03f1c2358c31f018315aa9054152dac0277d649e/experiments/ch39-omega-research/replay/ch39-broken-weak-higgs-five-kernels.md
[yukawa]: https://github.com/the-omega-institute/trureturing-experiments/blob/1fb49c87f297595000d5e532ba832cf992baeee5/experiments/ch39-omega-research/replay/ch39-weak-higgs-six-ray-yukawa.md
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/6a6eb5bed81ef94e3b9db95fd525cb79e74a0e65/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-gravity.md
[original]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
