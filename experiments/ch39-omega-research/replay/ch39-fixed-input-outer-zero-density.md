# 固定低能输入的外支精确交汇密度

在相邻步 Serre 族的稳定首钟域内，取绝对差钟 \(x=10^9|d|\in I=[93.3795,93.4153]\)，单位为纳周。固定任意一组共同的 1 TeV 输入
\[
(g_1,g_2)=(0.467453,0.63811),\qquad
(g_3,y_t)\in[1.0553,1.0613]\times[0.8573,0.8659].
\]
每个 \((u,d)\) 沿自己的完整流求唯一的 \(D_{12}=0\) 时间。对这组固定输入，在此角盒命中两条精确等式的实际正 ζ 零点，其按解析重数的自然密度为 **零**。任意两次精确命中的绝对角之差小于 \(5.63\times10^{-12}\) 纳周。把热尾积分截在已认证的根时间上界后，这个距离可收紧到 \(1.413\times10^{-81}\) 纳周。若固定 \(g_3=1.058303\) 并允许逐锚选 \(y_t\)，则整个稳定角盒都可精确交汇，计重自然密度为 \(7.16\times10^{-11}\)。[全矩形来源][outer] · [有理与 Arb 证书][data]

## 统一热尾与有限角分辨率

沿用原五步度量、相邻步 Serre 味联络 \(A(u)\)、五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量分量、零标量 VEV 和 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。有向短线取 \(b=d(0,0,1,-1)\)。规范流采用同一固有时热权的两圈方程和一圈 SM 顶反馈。写 \(A_i=4\pi/g_i^2\)、\(D_{ij}=A_i-A_j\)、\(t=\log(\mu/(1\,\mathrm{TeV}))\)。\(t_{12}\) 和 \(t_{12,0}\) 分别是全塔和仅保留标量零动量层的流在 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 的首差根。把沿各自根取值的第二差分别记为 \(R(u,d)\) 和 \(R_0(x)\)，低能输入在记号中省略。[原场表和流][fields] · [全矩形证明][outer]

原谱隙证明对每个光滑、\(C_5\) 保联络、物理取向自对偶的荷三味联络，用固定 \(G_0\) 和共同半角色给半角色的平方谱隙 \(>0.12\)。Kato 支配给任一平坦角色的统一热迹界 \(K(5)<4.1\)。相邻步族在 \(U=\mathbb T\setminus\{0,1/2\}\) 中逐点满足这些条件。场表、度量、自旋、Kähler 数据和短线均固定。首钟指定不同的味联络，给定 \(u\) 后只沿该联络的平坦角色改变 \(d\)。\(\sqrt{2}|6Y_r d|\) 的位移界保住 Dirac 平方隙 \(>0.11999\)，同时使非零标量动量二次型至少为原来的 \(0.99\) 倍。两界统一涵盖两个有向角号、两个稳定分量和整个闭角段。截断流只含 \(d^2\) 的标量零层热权，六个状态初值与 \(u,d\) 无关。由此同一固定输入的所有 \((u,d)\) 共用一条 \(R_0(x)\)。[谱隙及配对归一化][gap] · [稳定域][stable] · [原场表和流][fields]

\(32912065e\) 的全盒 Taylor 证明检查了首次退出时间管、首差根两侧异号和全窗 \(\partial_t D_{12}<-0.85784\)。在截断流自己的根，变分和隐函数求导给
\[
\partial_xR_0\in[0.004263740076382,0.004323389567967],\qquad
m=0.00426374,\quad M=0.00432340.
\]
这里的下界与上界均逐输入成立。全塔和零层的 \(t_{12}\) 均低于 \(T_*=26.9059547\)。证书中的全塔根包围也覆盖零层根，因为其中分子和速度分母的扰动区间都含零。两根间的证书给截断流 \(|\partial_tD_{23}/\partial_tD_{12}|<2\)。因此逐状态 Grönwall 界 \(B\) 在两根间传播为 \(|R-R_0|\le3B\)。用全窗强迫 \(<10^{-18}\)、Lipschitz 界 \(1/4\) 和 \(t\le\log(10^{12})\)，得 \(3B<1.2\times10^{-14}=E_0\)。[全矩形程序][outer-py] · [全矩形数据][outer-data]

可以用更早的 \(T_*\) 计算同一个值误差。此时全段热参 \(a=(M_{\rm KK}/\mu)^2\) 至少为 \(a_*=(2\times10^{13})^2 e^{-2T_*}>1705.47\)。每塔尾权小于 \(\delta_*=4.1e^{-(a_*-5)0.11999}<10^{-88}\)，标量高层的格点尾界更小。上游逐规范投影行的 \(\sum_r(|b_{ir}|+\sum_j |M_{ijr}|/10)\) 上界最大为 3，顶方程的直接热尾为零。用同一起点、同一物理时间管及同一常数 \(1/4\)，因此
\[
 |R-R_0|\le 3B(T_*)<36\delta_*(e^{T_*/4}-1)<3.01\times10^{-84}=E_*.
\]
这两个 \(E\) 都是模型截断的残差值误差。有限编号的角和输入校准精度仍由各自的区间证书确定。[全矩形数据][outer-data] · [收紧热尾的 Arb 复算][replay]

固定输入后，若两个稳定点在各自首差根都有 \(|R|\le\varepsilon\)，则两点各满足 \(|R_0(x)|\le E+\varepsilon\)。由斜率下界，二者的绝对角差至多 \(2(E+\varepsilon)/m\)，即使首钟不同或有向角号相反。可取 \(E=E_0\) 或 \(E_*\)。整个允许绝对角集包含在同一个闭段 \(I\cap R_0^{-1}([-E-\varepsilon,E+\varepsilon])\)，其长度至多
\[
 w_E(\varepsilon)=\min\left(0.0358,\frac{2(E+\varepsilon)}{m}\right).
\]
这里的残差容差用于各自 \(D_{12}=0\) 的尺度，在该尺度 \(\Delta=|R|\)。精确交汇也等价于在整个物理尺度窗存在使两差同时为零的能标。

## 计重 Haar 上界

令 \(U_\eta=\{u\in U:\operatorname{dist}(u,\{0,1/2\})\ge\eta\}\)，\(0\le\eta\le1/4\)。其归一化长度是 \(1-4\eta\)，\(\eta=0\) 对应整个稳定域。正负两个差钟段的总长度以周为单位至多为 \(2\cdot10^{-9}w_E(\varepsilon)\)。于是固定输入的实际零点计重上自然密度 \(\overline{\delta}_\eta\) 满足
\[
 \overline{\delta}_\eta(\varepsilon)
 \le (1-4\eta)\,2\cdot10^{-9}w_E(\varepsilon).
\]
仅在指定稳定角盒内作条件计数时，对于 \(\eta<1/4\)，比例上界为 \(w_E(\varepsilon)/0.0358\)。这一推导用共同的零层允许角段覆盖所有首钟。乘积面积来自 Haar 测度。[双钟 Weyl 证明][haar] · [有理证书][data]

| 残差容差 \(\varepsilon\) | 采用值误差 | 全部稳定首钟的密度上界 | \(\eta=1/50\) 的密度上界 |
| ---: | ---: | ---: | ---: |
| 0 | \(E_0\) | \(<1.126\times10^{-20}\) | \(<1.036\times10^{-20}\) |
| 0 | \(E_*\) | \(<2.826\times10^{-90}\) | \(<2.600\times10^{-90}\) |
| \(10^{-12}\) | \(E_0\) | \(<9.495\times10^{-19}\) | \(<8.735\times10^{-19}\) |
| \(10^{-9}\) | \(E_0\) | \(<9.382\times10^{-16}\) | \(<8.632\times10^{-16}\) |
| \(10^{-6}\) | \(E_0\) | \(<9.382\times10^{-13}\) | \(<8.631\times10^{-13}\) |

表中数字均向外放宽。盒的两个有向角段和首钟门的边界为 Haar 零测。依据《OMEGA MATH》引用的冻结经典 RH 声明，正非平凡 ζ 零点在临界线上。原双钟的频率整数分离与固定频率兰道公式给 \(O_x(T)\) 字符和。用 \(N(T)\sim T\log T/(2\pi)\) 归一化，Weyl 判据给计重 Haar 极限。任一同高重数块长 \(O(\log T)\)，因此也可在编号序列任意位置截断。这些密度未给有限起算高度。两枚具名编号的高度护栏、角号和角盒取自原全临界带计数与 Hardy \(Z\) 变号的有限复算。[双钟证明及算术输入][haar] · [OMEGA MATH][omega] · [冻结 RH 声明][rh] · [具名编号证书][outer]

## 完整残差的解析性与密度零

同一个相邻步族已有全纯相对 Serre 扩张。在任意稳定 \(u_0\) 附近，支点是固定 Kähler 环面上的五个互异全纯图。取值对偶的 \(C_5\) 不变直线给局部非零扩张类，五个局部留数均非零。固定行列式后，把局部丛拉回固定光滑丛。HYM 方程在无迹 Hermitian 端同态上的线性化是 Dolbeault Laplacian。稳定使其核为零。椭圆隐函数定理给局部实解析的度量与酉联络，HYM 唯一性使不同局部识别给出同一规范不变量。首钟以一周为周期，两条稳定分量内各有这种局部构造。对坏壁可用首钟窄邻域的测度趋零处理。[相邻步构造][serre] · [同族的 HYM 解析证明第 1 节][analytic]

对每个已固定的 \(u\)，Dirac 塔平坦角色为 \(e/2+q_rde\)，\(e=(0,0,1,-1)\)。在固定 Hermitian 丛的公共型域 \(H^1\) 上，这是给连接加常系数零阶项。负手征平方约化成味协变 Laplace 谱，统一正隙保证这里取完整正质量谱时无需随参数删去跃迁的零层。原热迹解析证明第 2 节适用这一平坦变参并同时允许上面的局部解析 \(u\)。对本处固定流，将共同热时 \(a(t)=(M_{\rm KK}/\mu)^2\) 也纳入其局部证明。具体地，在正实热时 \(a_0\) 附近复化 \((u,d,a)\)，将 \(aH(u,d)\) 视为 \(a_0H_{\rm ref}\) 的小相对型扰动。缩小多圆盘后，实部型下界可取 \((a_0/2)H_{\rm ref}-C\)。对基准谱的有限投影，Schur 分解与凸性把复热迹的模控制在 \(e^C\operatorname{Tr}e^{-a_0H_{\rm ref}/2}\) 以下。实参数上 Rayleigh–Ritz 给正谱热迹极限，局部有界性和恒等定理给唯一的全纯延拓。周期标量的动量高斯和也在正热时的局部复邻域一致绝对收敛，因其平方型的主项固定正定。这给出各全塔热权在 \((u,d,t)\) 上的局部实解析性。[同族全热迹证明第 2 节][analytic] · [原五塔谱定义][gap]

完整向量场在物理时间管内对状态实解析。由解析 ODE 的参数依赖，完整流在每个稳定参数点附近对 \((u,d,t)\) 解析。全窗的时间斜率和两侧符号证书使解析隐函数定理给唯一的 \(t_{12}(u,d)\)，包括两个角闭段的端点所需的局部延拓。故 \(R\) 联合连续，并在每个有向角段内对角实解析。这个结论来自完整椭圆族和 ODE。有限热尾用于比较残差值，给出两绝对角端点的完整值差
\[
R(u,\sigma\,93.4153\cdot10^{-9})
 -
R(u,\sigma\,93.3795\cdot10^{-9})
\,>\,m(93.4153-93.3795)-2E_*>0.00015264
\]
对所有稳定 \(u\)、两种 \(\sigma\in\{+1,-1\}\) 及每组固定输入均成立。[根与变分证书][outer] · [端点差复算][data]

固定 \(u\) 与 \(\sigma\) 后，非恒定的实解析函数在紧角段上的零集有限，因端点也有局部延拓。Fubini 给稳定紧集 \(U_\eta\) 上的精确命中集 Haar 零测。它是闭集，Weyl 的闭集上界给实际计重编号的上自然密度零。如果 \(\eta=0\)，取命中集在全环面的闭包。联合连续性使新增点只能在 \(\{0,1/2\}\times\mathbb T\)，这两条圈的 Haar 测度也为零。故整个稳定域的精确命中自然密度等于零。相同论证用于 \(R=\pm\varepsilon\) 两个边界水平，给每个固定 \(\varepsilon>0\) 的自然密度存在且等于对应 Haar 面积。密度零允许个别已校准的实际编号精确命中。[双钟 Weyl 证明][haar] · [原校准存在性][outer]

## 逐锚校准的正密度

固定 \(g_3=1.058303\)。\(32912065e\) 对编号 \(1665780304\) 在 \(y_t=0.8576\) 给正残差下界，对编号 \(2852211511\) 在 \(y_t=0.8652\) 给负残差上界。用 \(R_0\) 单调性，只有从第一枚向盒的较小端点、从第二枚向较大端点移动时需要扣除余量。用上斜率 \(M\) 乘各自距离并再扣除两次 \(E_0\)，得全部稳定首钟、整个绝对角段和两角号统一满足
\[
R(u,d;0.8576)>3.28\times10^{-6},\qquad
R(u,d;0.8652)<-3.94\times10^{-6}.
\]
由完整残差对 \(y_t\) 的连续依赖，每个 \((u,d)\) 可在 \((0.8576,0.8652)\) 内选顶初值达到交汇。因此整个指定角盒在逐锚校准量词下通过，计重自然密度是 \((1-4\eta)7.16\times10^{-11}\)。\(\eta=1/50\) 时是 \(6.5872\times10^{-11}\)。这里的顶初值由交汇条件反求。长期统一仍需同一作用和独立边界条件决定低能输入、味联络、Wilson 角、稳定真空及物理匹配阈值。[具名符号证书][outer] · [余量复算][data] · [第 39 章统一问题][open]

## 复算

复算使用 Python 3.12 和 python-flint 0.9.0。第一条独立重跑全矩形与具名端点，第二条核对原数据。最后两条从固定原数据复核热尾收紧、面积、容差界和逐锚符号转移，并比对 JSON。连续谱解析性、Weyl 及 Fubini 部分见上面的书面证明。[原程序][outer-py] · [新程序][replay] · [数据][data] · [复算包][archive]

~~~sh
python3 -B -O ch39-outer-zeros-shared-low-energy-inputs.py > outer-recomputed.json
cmp ch39-outer-zeros-shared-low-energy-inputs.json outer-recomputed.json
python3 -B -O ch39-fixed-input-outer-zero-density.py > density-recomputed.json
cmp ch39-fixed-input-outer-zero-density.json density-recomputed.json
~~~

[outer]: ch39-outer-zeros-shared-low-energy-inputs.md
[outer-py]: ch39-outer-zeros-shared-low-energy-inputs.py
[outer-data]: ch39-outer-zeros-shared-low-energy-inputs.json
[fields]: ch39-two-fixed-mass-actual-zeros.md
[gap]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[stable]: ch39-adjacent-serre-real-phase-separation.md
[serre]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[analytic]: ch39-actual-zero-density-asymptotics-near-half-turn-crossings.md
[haar]: ch39-two-fixed-mass-joint-six-edge-density.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[open]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[replay]: ch39-fixed-input-outer-zero-density.py
[data]: ch39-fixed-input-outer-zero-density.json
[archive]: ../ch39-omega-math-replay.zip
