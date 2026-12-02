# 80 座重周期 Dirac 塔使短线零角失稳并保留六枚实际匹配

在原五步四环面上，固定各自的稳定味联络 \(A=A(u)\)、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、原五座自旋 \(0011\) 的 Dirac 塔、七行两档周期标量及零标量 VEV。令 \(b=de\)、\(e=(0,0,1,-1)\)，\(d\in\mathbb R/\mathbb Z\) 以周为单位。新增 **80 座**相同的自由矢量 Dirac 塔，各取平凡周期自旋 \(0000\) 与平凡平坦味双态，规范表示为 \(SU(3)\times SU(2)\) 单态且 \(q=6Y=6\)。固定物理体质量 \(m=M/2=10^{16}\,\mathrm{GeV}\)，新增 Yukawa 和标量门户取零。沿指定热权处方和原 1 TeV 边界，六枚实际零点在各自原能标、整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 上仍有绝对逆耦合极差 \(\Delta<0.001\)。同一构造使零角成为短线严格局部极大，短线圆的任一全局极小距零角严格超过 \(10^{-5}\) 周。低支的 \(2\times10^{-9}\) 周由实际零点提供，落在该势的严格降能段。[原场表及六枚证书][pairs] · [原外支复算][outer] · [Arb 证书][replay]

## 自由谱和行列式

取 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，\(Q[n]=n^{\mathsf T}G_0^{-1}n\)，\(q_*(w)=w^{\mathsf T}G_0w\)，\(\ell=w_3-w_4\)。具体的固定背景二次模型为每个 \(n\in\mathbb Z^4\) 放入四个正质量的四维矢量 Dirac 模，每模
\[
 m_n^2(d)=m^2+M^2Q[n+6de].
\]
重数来自两个内负手征自旋分量与两个平坦味分量，即 \(\operatorname{rk}_{\mathbb C}S^-\otimes\mathbb C^2=4\)。可在每个模上以 \(m_n(d)\) 配对同荷的左右四维分量。零动量在 \(d=0\) 处也具有体质量 \(m\)，故全塔有质量隙且新增无质量手征态为零。这个构造指定了固定背景的自由谱及其四维二次算子。若另要求从具备完整八维局部对称性的作用导出该谱，需要给出场的八维手征内容、允许的质量项和相应简并度。[负手征热迹的原计数约定][grid]

自由周期热权在 \(a=(M/\mu)^2\) 处是
\[
 H(a,d)=4e^{-a/4}\Theta_{6de}(a),\qquad
 \Theta_{\theta}(a)=\sum_n e^{-aQ[n+\theta]}
 =\frac{\pi^2}{\sqrt5\,a^2}\sum_w e^{-\pi^2q_*(w)/a} e^{2\pi i w\cdot\theta}.
\]
这里的 \(4\) 已计入每一层的 Dirac 重数。用同一零绕行减除，四维 Dirac 的欧氏行列式给 \(-2\int d^4p/(2\pi)^4\log(p^2+m_n^2)\)。对数的 Schwinger 表示使角依赖的绕行系数取正号，外部四维积分给 \((4\pi t)^{-2}\)，令 \(\tau=M^2t\)。积分内的 \(4\cdot2=8\) 由负手征内秩与四维 Dirac 因子产生，逐层规范群迹使用下节的单模系数。写
\[
 r_\beta(q_*)=\frac16\int_0^\infty v^3 e^{-v-\beta^2\pi^2 q_*/v}\,dv,
 \qquad \beta=m/M=\tfrac12,\qquad k=\frac{3}{2\sqrt5\pi^6}.
\]
换元 \(v=\pi^2q_*/\tau\) 给每座新增塔的归一化角势
\[
 G(d)=\frac{8k}{(2\pi)^2}\sum_{w\ne0} q_*^{-4}r_\beta(q_*)[\cos(2\pi\cdot6\ell d)-1].
\]
因此 \(G''(0)=-8\cdot36\,k S_\beta\)，\(S_\beta=\sum_{w\ne0}\ell^2 q_*^{-4}r_\beta(q_*)\)。绕行用有向 \(w\)，正反两项均已显式保留。[原 Schwinger 符号与 Poisson 归一化][fermion] · [原全圆绕行表示][radial]

## 四条绕行和三支角窗

只取四条 \(w=\pm e_3,\pm e_4\)，各有 \(q_*=4/5\)、\(\ell^2=1\)，对 \(-G''(0)\) 的贡献均为正。在 \([2,4]\) 取 256 个等长有理子区间。函数 \(v^3e^{-v}\) 在 \(v=3\) 两侧分别单调上升和下降，\(e^{-\pi^2/(5v)}\) 始终上升。分别乘每因子的端点极值，再乘区间长度并除以 6，得到截断积分的上下和。Arb 外向包围的下和大于 \(0.21594282\)，上和小于 \(0.21660931\)。只用这四条绕行和该积分段，80 座已给 \(-80G''(0)>33.90223\)。同一截断即使用上和，79 座的贡献仍小于 \(33.889\)。80 是**这份四绕行、截断积分证书**所需的最小整数。允许使用更多绕行或积分区间时，真正的最小份数尚待估计。[Arb 复算][replay]

原势 \(F_A(d)=[V_A(de)-V_A(0)]/M^4\) 的全圆绝对曲率上界为 \(2214kS<33.888472\)，\(S=\sum_{w\ne0}\ell^2q_*^{-4}\)。令 \(j\) 为 \((w,0)\) 的直径，原壳估计给 \(q_*\ge j^2/2\)、\(|\ell|\le j\)、每壳 \(20j^3+10j\) 项及 \(S-S_J<40/J^2+10/J^4\)。这些估计也给原势和新增势的二阶一致绝对收敛，故可在短线圆逐项求导。取 \(J=10^6\)，由 \(0<r_\beta\le1\) 以及近壳 \(1-\cos x\le x^2/2\)、远壳 \(1-\cos x\le2\)，得
\[
 |80G''(d)-80G''(0)|\le 80\cdot8\cdot36\,k
 \left[8(2\pi\cdot6d)^2\{20(1+\log J)+10\zeta(3)\}
       +2(40/J^2+10/J^4)\right].
\]
在 \(|d|\le93.49\times10^{-9}\) 上，上式小于 \(5\times10^{-7}\)，所以 \((F_A+80G)''<-0.013\)。在较宽的 \(|d|\le10^{-5}\) 上，上式小于 \(0.005645\)，仍有 \((F_A+80G)''<-0.0075\)。[原曲率与绝对壳尾][curvature] · [角变差估计][variation] · [Arb 复算][replay]

原势与新增势均为偶函数，所以和势的零角斜率为零。从零积分得 \(\operatorname{sgn}(d)(F_A+80G)'(d)<-0.013|d|\)，覆盖三支角窗的全部非零点。六个见证在各自的 \(A(u)\) 切片有匹配，却都有严格向外的降能方向。连续周期势在圆上取得全局最小，且在闭区间 \(|d|\le10^{-5}\) 内零角为严格局部极大，其余点均有非零斜率。因此同一固定联络的短线圆有非零真空，低支、其余两支以及其间的这些小角都无法由这项修正后的物质势驻定。由 3305a680，原五塔加七行场上，在整个三支角带要有额外同类塔抵消原恢复力，必要条件是 \(\sum Dq^2\ge37\)。一座这样的塔只贡献 36，80 座贡献 2880。本例越过该必要条件并产生朝外的角力，实际匹配点仍越不过驻定检验。[整数必要门槛][budget]

## 同一热权下六枚匹配的稳定性

\(A_i=4\pi/g_i^2\)，\(z=\log y_t^2\)。每个四维 Dirac 模在 GUT 归一化下 \(T_1=C_1=(3/5)Y^2=3/5\)，故 \(b_1=4/5\)、\(B_{11}=36/25\)，其余一圈、两圈矩阵增量全为零。同一 \(H(a,d)\) 乘这两个系数。一圈顶方程只有通过 \(A_i\) 的反馈。以 \(H\) 的自由连续谱直接给出统一界。任意平移点可把 \(\theta\) 约到 \([-1/2,1/2]^4\)，且 \(Q[x]\ge |x|^2\)。每坐标的非零整数 \(n\) 满足 \(|n+\theta_i|^2\ge(|n|-1/2)^2\ge |n|/4\)。令 \(x=e^{-a/4}\)，则
\[
 \Theta_\theta(a)\le[(1+x)/(1-x)]^4 .
\]
在 \(\mu\le10^{15}\,\mathrm{GeV}\) 有 \(a/4\ge100\)，故 \(H\le 4e^{-100}\Theta_{6de}(a)<5e^{-100}\)。六枚的能标均严格小于 \(4.83\times10^{14}\,\mathrm{GeV}\)，此前 \(a/4>428.65\)，逐塔 \(H<2.76\times10^{-186}\)。[原规范流与群迹归一][flow] · [Arb 复算][replay]

在原连续解所在的 \(A_i>10,z<0\) 时间管外扩至 \(A_i>9,z<1\)。旧费米权逐塔小于一，旧标量权逐行小于二，包含省略层。把原各行 SM、标量和 Dirac 的两圈群矩阵绝对行和相加，以 \(1/(8\pi^2\cdot9^2)\) 界逆耦合项导数，加上 \(c_i e/(32\pi^3)\) 的顶反馈上界。三行均小于 \(0.083\)。顶行的界是 \(( (9/2)e+4\pi(0.85+2.25+8)/9^2)/(8\pi^2)<0.177\)。故可取无穷范数 Lipschitz 常数 \(1/2\)。同一状态处，新旧向量场相差仅 \(A_1\) 行，其绝对值小于
\[
 \epsilon=80\left[\frac{4/5}{2\pi}+\frac{36/25}{8\pi^2\cdot9}\right](2.76\times10^{-186})
 <2.86\times10^{-185}.
\]
两解同初值。首次退出比较给 \(\|X_{\rm new}(t)-X_{\rm old}(t)\|_\infty\le2\epsilon(e^{t/2}-1)\)，远小于外扩管的单位余量。极差是 \(2\)-Lipschitz，故到最长见证时刻 \(T=26.90320645\) 的增加量小于 \(8\times10^{-179}\)。全顶带旧上界和新严格余量如下，余量列同时容纳 \(4\times10^{-8}\) 的有限格误差。

| 实际正零点编号 | 固定 \(t=\log(\mu/\mathrm{TeV})\) | \(d\)（周，约） | 旧全顶带 \(\Delta\) 上界 | 新匹配严余量下界 |
| ---: | ---: | ---: | ---: | ---: |
| 11261467729 | 26.62457383 | \(+2.210681619\times10^{-9}\) | 0.000788444 | 0.000211516 |
| 17407131733 | 26.62457383 | \(-2.221624330\times10^{-9}\) | 0.000452556 | 0.000547404 |
| 8533062591 | 26.6508 | \(+6.812834032\times10^{-9}\) | 0.000360069 | 0.000639891 |
| 9246927185 | 26.6508 | \(-6.815134002\times10^{-9}\) | 0.000309079 | 0.000690881 |
| 1665780304 | 26.90320645 | \(-9.337953554\times10^{-8}\) | 0.0001421 | 0.000857860 |
| 2852211511 | 26.90320645 | \(+9.341523260\times10^{-8}\) | 0.0001090 | 0.000890960 |

若采用 6ac4813c 的共同五步格热权处方，可把平坦塔取为同一单锥重叠核的自由 Fourier 谱，在归一化平方谱上加固定的 \(1/4\)，再取负手征迹。由该核的小动量极限及自由强制界，格上的每个固定模保重收敛，其高动量迹由可求和的高斯尾控制。这在六个扭转和共同的紧正热参窗上一致。故存在共同的 \(L_*\) 使每座新增塔的热权误差小于 \(10^{-17}\)。在原十二行误差向量场预算 \(1000\cdot10^{-17}+2\cdot10^{-80}\) 上，再加新部门小于 \(11(10^{-17}+2.76\times10^{-186})\)。合并后以 \(1100\cdot10^{-17}+3\cdot10^{-80}\) 做同样的首次退出比较，规范极差误差小于 \(4\times10^{-8}\)。有限格结论沿用这一存在性门槛，未指定 \(L_*\) 的数值。角势证明用的是连续非零绕行势。[原同格收敛与管域][grid] · [原编号与匹配][pairs] · [Arb 复算][replay]

## 模型的物理边界

80 座各自的四个零动量层全部激活时，新增 \(b_1=256\)、\(B_{11}=2304/5\)。即使取原热权，在 \(\mu=m\)、整个三支角带上，零动量层独自给出有效 \(\Delta b_1=256e^{-1-8(6d)^2}>94\)。低能误差证书的边界是指定的热插值、零新 Yukawa 与门户及相同低能输入。完整高能理论的重阈值、微扰性和局部反项依赖其额外作用，尚未认证。[Arb 复算][replay]

将径向尺度放开时，这些有正物理体质量的费米塔给 \(+8\cdot80F_p((m/M)^2,6d)\) 的归一化径向导数，\(F_p\) 为原全圆径向证明中定义的函数。它与原标量带来的符号相反，原纯周期标量的径向极小排除无法直接移植到混合场表。固定切片的角极小只解决 Wilson 短线的非零性，长期统一问题仍需共同作用导出味背景与半径、全角空间稳定性和相互作用，并让匹配角处的角导数与两项独立规范差同时为零。[原径向证明][radial]

《OMEGA MATH》引用的冻结 RH 声明给出全局临界线结论。此处六个有限编号来自已公开的全临界带计数与 Hardy \(Z\) 变号，相位和全顶流各有 Arb 证书。重塔的谱、质量和耦合条件是物理模型输入，角曲率及热插值稳定性是上述书面推导与独立区间检验的结果。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限编号][pairs]

## 重放

在复算目录或对应 ZIP 解包根目录，使用 Python 3.12 和 python-flint 0.9.0。前两条重放 80 座的增量证书，检查固定来源的 SHA-256 并逐枚传递旧全顶带余量。后两条重放原实际编号、角盒和规范流。

~~~sh
python3 -B ch39-heavy-flat-dirac-wilson-instability.py
python3 -B -O ch39-heavy-flat-dirac-wilson-instability.py
python3 -B -O ch39-three-scale-reflected-zero-pairs.py
python3 -B -O ch39-two-fixed-mass-actual-zeros.py
~~~

[replay]: ch39-heavy-flat-dirac-wilson-instability.py
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/10a381df577f5bf4e21424f83f03c234eb141a88/experiments/ch39-omega-research/replay/ch39-uniform-overlap-heat-trace-and-all-finite-gauge-chirality.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf5277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[variation]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad7a1ba2c84f038e746d6d05bc6c3cb5b3c42b79/experiments/ch39-omega-research/replay/ch39-fixed-body-wilson-top-crossing.md
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/3305a680239e32e7af35af9fbd7787338f8c6fd1/experiments/ch39-omega-research/replay/ch39-three-branch-dirac-integer-budget.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
