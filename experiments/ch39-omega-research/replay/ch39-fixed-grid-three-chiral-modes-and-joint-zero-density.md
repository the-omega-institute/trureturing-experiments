# 同一五步格上的三手征零模与实际 ζ 零点的联合密度

在原相邻步对 Serre 族上，取单锥五步重叠核 \(m=1\)，首钟离整周和半周至少 \(1/50\)。存在一个有限整数 \(N_{1/50}\)，使固定任意一个 \(N\ge N_{1/50}\) 后，下列三项在同一批实际正 ζ 零点上同时成立，按解析重数计的自然下密度至少为 \(2.76\times10^{-10}\)。编号 \(1665780304\) 和 \(2852211511\) 都在这批编号内。每个编号使用自身的首钟联络与有号差钟，所有编号共用格边长 \(N\) 和规范匹配能标。[全顶带闭段][extended] · [五步重叠核 §7][overlap] · [角盒复算][replay]

- 在 \(N^4\) 周期格上，五种荷各自有物理手征核 \((3,0)\)，即三个同手征零模且反手征核为空。
- 在 \(t=\log(\mu/(1\,\mathrm{TeV}))=26.90320645\)，整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 上，原连续全塔模型的三个逆耦合 \(A_i=4\pi/g_i^2\) 均大于 \(27.65\)，且 \(\Delta=\max A_i-\min A_i<0.000465\)。
- 九个 CKM 模方、三个下型 Yukawa 奇异值和有号 \(J\) 的相对误差组上界依次为 \(0.000885,\ 0.000000157,\ 0.000541\)。六边闭路读出使用编号 \(11661\) 的既有标定。[六边味证书][flavor]

公开研究分支在提交 `0baf9433072593b52348624651cdedb95b4ad7f3`$ 已有逐联络的五步核定理和全顶带连续阈值密度。相同双钟上的旧联合面积上界使用 \(13^4\) 格、\(m=139/40\) 磁单线净指数及另一规范流。全圈平坦扭转三模报告则使用分裂磁线。这里把同一个不可约 Serre 族、精确手征维数以及原两档标量全顶窗接在一起。[公开研究图谱][map] · [旧联合面积上界][oldarea] · [分裂磁线报告][split]

## 同一联络与统一细化门槛

令 \(v_i=e_i\)（\(i=1,\ldots,4\)）、\(v_5=-(1,1,1,1)\)，下标按五循环。首钟 \(u\in\mathbb R/\mathbb Z\) 选取五个支点 \(Z(u)=\{[u(v_i+v_{i+1})]\}\)。原相邻步对构造在度量 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\) 和原五角星主极化上，取 \(L=L_0\otimes\chi\)，由唯一的等变扩张类线给出
\[
0\longrightarrow L^{-1}\longrightarrow E_u\longrightarrow L I_{Z(u)}
  \longrightarrow 0,\qquad \det E_u\simeq\mathcal O_X,\qquad c_2(E_u)=3 .
\]
全实圈稳定性证书与原构造使用同一 \(Z(u)\)、主极化及线性化。由精确 theta 分离，光滑斜率稳定域为 \(U=(\mathbb R/\mathbb Z)\setminus\{0,1/2\}\)。整周支点碰撞，非整数半周严格半稳定。对 \(u\in U\)，取固定行列式的 HYM 联络 \(A(u)\)。它不可约，在物理取向下自对偶，并由 HYM 唯一性保持原 \(C_5\) 提升。[相邻步对扩张 §§1–3][adjacent] · [全实圈稳定域][stable] · [HYM 参数正则性 §1][smooth]

全顶带闭段沿用原五座 Dirac 味塔、自旋 \(0011\)、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\) 及两档味单态周期标量。原密度报告明确把稳定首钟的味联络指定为相邻步对 \(A(u)\)，闭段延伸继承该选取。该连续热迹以 \(A(u)\) 的扭转协变 Laplace 正谱计五座味塔，把连续的三手征零模计进低能场表。格点端对同一 \(A(u)\) 取坐标边平行输运，沿用 \(T_5=(T_1T_2T_3T_4)^{-1}\)、单位 Wilson 系数和 \(m=1\)。两端使用相同的
\[
e=(0,0,1,-1),\qquad \sigma=(0,0,1/2,1/2),\qquad
\vartheta_q=\sigma+qd e,\qquad q\in\{1,-4,2,-3,6\}.
\]
五步重叠核的结论覆盖基本与对偶味表示。其普通格点 \(\Gamma\) 手征维数按 \((+,-)\) 排列为 \((0,3)\)，换成物理 \((S^+,S^-)\) 为 \((3,0)\)。[原连续计数 §3][adjacent] · [原联合模型与全顶带][joint] · [两档标量和两编号][actual] · [格点路径和手征约定 §§1、7][overlap]

对任意固定 \(0<\eta<1/4\)，取
\[
U_\eta=\{u:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}
       =[\eta,1/2-\eta]\cup[1/2+\eta,1-\eta].
\]
闭端点也在稳定域内。原相邻步对构造在每个 \(u_0\in U\) 附近给出全纯丛族。用局部平凡化把各丛拉回 \(E_{u_0}\)，固定行列式后，HYM 方程在无迹 Hermitian 端同态上的线性化是可逆的 Dolbeault Laplacian。隐函数定理与椭圆正则性给出在光滑酉识别下的局部联络依赖。可在每个所需的 \(C^k\) 范数中应用同一论证，HYM 唯一性保证各阶的联络相容。任何 \(u_j\in U_\eta\) 有子序列趋向某个 \(u_0\in U_\eta\)。用该点的一套固定有限图，子序列的联络光滑收敛，局部导数和 Taylor 余量在收敛子序列上一致受控。平坦角色本身取紧环面，局部代表可在子序列上收敛。极限仍是不可约荷三联络的平坦扭转，连续物理核仍为 \((3,0)\)。这逐项满足单锥五步证书 §7 的紧族条件。[局部解析识别][smooth] · [一致重叠核门槛][overlap]

因此存在有限 \(N_\eta\)，使每个整数 \(N\ge N_\eta\) 对所有 \(u\in U_\eta\) 与全部平坦角色给出精确手征维数。这个量词包括整个 \(I\) 上的五种物质荷。若不存在统一门槛，可取 \(N_j\to\infty\) 和一列违反计数的背景，抽上述光滑子序列后应用原证明的反手征隙、低谱配对与采样紧性，对极限连续核的维数产生矛盾。\(N_\eta\) 的存在依赖给定的 HYM 族、平滑局部识别和固定调节器。其数值需要对该族的局部输运误差、连续反手征谱隙和格点低谱收敛给出有效界。[五步核的紧性证明 §§3–7][overlap]

## 联合密度和两枚实际编号

按解析重数编号正非平凡零点的纵坐标 \(\gamma_n\)，设
\[
u_n=\left\{\frac{\theta_{724}-\theta_{244}}{2\pi}\gamma_n\right\},\qquad
d_n=k_n-\frac{\theta_{804}-\theta_{724}}{2\pi}\gamma_n,\qquad
\theta_s=\arccos(1-s/1734).
\]
取使 \(d_n\in[-1/2,1/2)\) 的整数 \(k_n\)。冻结 Lean 声明 \(\texttt{riemannHypothesis}\) 给出经典 ζ 零点的全局临界线输入。对任一非零整数双频，原频率分离保证其对应的实角速 \(\lambda\ne0\)。对固定 \(x=e^{|\lambda|}\) 用兰道公式，再用 RH 将 \(x^{\rho-1/2}\) 化为纯相位，对应 Weyl 字符和为 \(O_x(T)\)。除以计重 \(N_\zeta(T)\sim T\log T/(2\pi)\)，用 Weyl 判据得到 Haar 等分布。按编号截断时，最后一个同高重数块最多改变 \(O(\log T)\) 项。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [原双钟计数证明][joint]

全顶带认证差钟为
\[
I=[93.34,93.49]\times 10^{-9}\ \cup\ [-93.49,-93.34]\times 10^{-9}.
\]
对每个固定 \(\eta\) 与 \(N\ge N_\eta\)，认证集 \(\{n:(u_n,d_n)\in U_\eta\times I\}\) 的边界为 Haar 零测，故其自然密度恰为
\[
 |U_\eta||I|=(1-4\eta)\,2(93.49-93.34)10^{-9}
          =(1-4\eta)\frac{3}{10^{10}}.
\]
本次重放了原内段 16 格和延伸段 4 格的全顶带区间推进。三个分段的最大极差区间上端分别低于 0.000462851490、0.000192368832、0.000464422686。原连续全塔规范界覆盖全部 \(U\times I\)，味窗 \(|d|\le10^{-7}\) 覆盖 \(I\)。于是联合达标集合的自然下密度至少为上述值。这是同一双钟相位的集合包含关系。取 \(\eta=1/50\) 时，保留 \(U\) 的 \(23/25\)，联合认证集的密度为 \(69/250000000000=2.76\times10^{-10}\)。在同一个 \(I\) 内，因首钟紧性截断而被排除出本证书的相位体积为 \(4\eta|I|=3/125000000000=2.4\times10^{-11}\)。这些相位的格点三模状态仍需各自的证据。改变 \(\eta\) 时 \(N_\eta\) 可随之改变，整个 \(U\) 上的统一有限门槛仍待证明。[闭段与连续全塔界][extended] · [味误差界][flavor] · [有理复算][replay]

| 计重编号 \(n\) | \(k_n\) | 首钟 \(u_n\) 的严格角盒 | 有号差钟 \(10^9d_n\) 的严格角盒 | 到 \(\{0,1/2\}\) 的严格距离下界 |
| ---: | ---: | --- | --- | ---: |
| 1665780304 | 5336817 | \((0.97213736899854510,0.97213736899854511)\) | \((-93.3795355399,-93.3795355397)\) | 0.0278 |
| 2852211511 | 8877903 | \((0.66082244122865152,0.66082244122865153)\) | \((93.4152325953,93.4152325955)\) | 0.1608 |

两个首钟盒严格位于 \(U_{1/50}\) 的第二个区间内。复算用新选的宽 \(2^{-52}\) 的二进有理高度护栏，各自复核全临界带计数和 Hardy \(Z\) 端点符号。两组计数为 \((1665780303,1665780304)\)、\((2852211510,2852211511)\)，符号为 \((+,-)\)、\((-,+)\)。每盒计数差一且严格变号，各自隔离一枚简单临界线零点。再二分 16 次，把整个高度盒传给原两钟，逐项核对表中有理角盒和 \(k_n\)。两枚还分别具有逐点连续全顶带 \(\Delta<0.0001421\) 与 \(\Delta<0.0001090\)。[原零点与逐点全顶带][actual] · [独立角盒复算][replay]

## 同一格距上的标量读数

公开的有限循环 \(A_4\) 标量角序允许在上述同一 \(N\) 取其格距参数 \(L=N\ge2\)。在周期一坐标上，平坦标量的四个动量标签属于 \((\mathbb Z/N)^4\)，第五个是前四个的负和。由于 \(e\) 的坐标和为零，五维扭转只是第三、第四坐标上的一对相反移角。对指定周期余弦色散和相同共同质量平方移位，两编号的盒严格给出 \(0<|qd_{1665780304}|<|qd_{2852211511}|<1/2\)。因此后一个编号的有限内部标量对数行列式逐分量严格较大，覆盖原场表的 168 个带荷复分量。该读数只用给定的标量色散及相同格距，两个非零差钟下无质量档也有角隙。[任意有限循环格的角序及场表][scalar] · [角盒顺序复算][replay]

## 证据与物理输入

固定格上的手征计数是基于光滑 Serre 族与单锥重叠定理的书面推导。精确 Haar 体积用有理数计算，两个实际编号与角盒用 Arb 复核。冻结 Lean RH 用在从朗道公式到双钟 Weyl 平均的一步。联合结论在同一 \((u_n,d_n)\) 和同一有限 \(N\) 上使用手征证书，同时读取原连续规范阈值和校准味证书。将规范跑动改成有限格正谱的热迹并控制误差、把六边观测导出为该格上零模的 Yukawa 矩阵元，以及数值化 \(N_\eta\)，仍需额外输入。[单锥手征证明][overlap] · [连续阈值证书][extended] · [十三项味读数][flavor] · [冻结 RH][rh]

固定自旋、度量、KK 标尺、两档场表和零标量 VEV 是物理模型输入。原连续一圈相对势中，同一味联络的零差钟能量更低。固定其余参数的非零绕行物质势在整个短线圆上排除有限半径局部极小。由共同作用选出联络、角、场表及标定读出，构造相互作用下的格点外尔测度，并证明完整真空稳定性和精确等耦合，仍是第 39 章的开放问题。[相对势与固定点][actual] · [全圆径向排除][radial] · [第 39 章统一问题][book]

## 复算

在本目录用 Python 3.12 和 python-flint 0.9.0。两种模式都执行严格检查。脚本独立计算有理密度和角盒，不加载旧运行结果。连续阈值、味读数及稳定域可从所引证书分别重放。[本次复算脚本][replay]

~~~sh
python3 -B ch39-fixed-grid-three-chiral-modes-and-joint-zero-density.py
python3 -B -O ch39-fixed-grid-three-chiral-modes-and-joint-zero-density.py
~~~

[replay]: ch39-fixed-grid-three-chiral-modes-and-joint-zero-density.py
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/0baf9433072593b52348624651cdedb95b4ad7f3/experiments/ch39-omega-research/README.md#统一问题研究图谱
[oldarea]: https://github.com/the-omega-institute/trureturing-experiments/blob/0baf9433072593b52348624651cdedb95b4ad7f3/experiments/ch39-omega-research/replay/ch39-joint-gauge-chiral-index-area.md
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/0baf9433072593b52348624651cdedb95b4ad7f3/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md
[extended]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-extended-joint-box.md
[overlap]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.md#7-参数量词与第39章的联系
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[smooth]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-actual-zero-density-asymptotics-near-half-turn-crossings.md#1-相邻步族在实际度量上的解析性
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-joint-six-edge-density.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/3e6d143ca1a6c16c541401e01e04f9b89e07d5f2/experiments/ch39-omega-research/replay/ch39-six-edge-algebraic-quark-observables.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/0baf9433072593b52348624651cdedb95b4ad7f3/experiments/ch39-omega-research/replay/ch39-all-finite-cyclic-a4-grids-scalar-angle-order.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
