# 固定实际双素数相位的 609 路由刚度

原四枚规范候选在指定整周平坦壁上都没有短线角驻点。第 11,261,467,729 枚要求负的物质刚度，在允许的光滑联络上也无法驻定。其余三枚要求正刚度。若各自的 Serre 联络恰好提供所需刚度，驻点沿短线仍有严格负曲率，因而四枚均无法成为此模型的局部真空。第 8,533,062,591 枚可用同一枚零点的实际双素数相位和两列全正振幅复现 1 TeV CKM 中央矩阵及指定质量比。[原规范候选][pairs] · [固定壁规范复算][trial] · [逐号区间][certificate]

## 固定相位的力与曲率

取 \(e=(0,0,1,-1)\)、\(F_A(d)=[V_A(de)-V_A(0)]/M_0^4\)，角按周计。固定联络 \(A\)、\(M_0=2\times10^{16}\,\mathrm{GeV}\)、\(\lambda=10^9\,\mathrm{GeV}/M_0=5\times10^{-8}\)，原五座 Dirac 塔、两档 168 个周期复标量分量、自旋 0011 与零标量 VEV。每个标记等概率选 29 个汇之一，原 21 源各有 609 个标记，每汇以 609 份贝伦德十九态壳形成平均复荷。总标记数 \(N=21\cdot609=12789\)。记每汇平均复荷为 \(Q_a\)，标记荷载为 \(j_a\)，全路由复荷 \(Y=N^{-1}\sum_a j_a Q_a\) 满足 \(|Y|\le1\)。[原退火路由][trace] · [同相位能量规约][trial]

对同一 \(\gamma\) 取 \(z_p=e^{i\gamma\log p}\)（\(p=2,3\)），独立变动该号的 Wilson 角，固定两个绝对相位。令 \(d=\sigma t\)、\(t=|d|>0\)，则
\[
 w=\tfrac12(z_2+z_3)e^{i\pi\sigma(t+1/2)},\qquad
 \xi=(2\sin(\pi t)/\lambda)w,\qquad
 g=w(\cos\pi t+i\sigma\sin\pi t).
\]
对该半支的 \(t\) 求导有 \(w'=i\pi\sigma w\)、\(\xi'=2\pi g/\lambda\)、\(g'=2i\pi\sigma g\)。写 \(L=N^{-1}\log Z\)、\(H_A=F_A-\lambda^2L\)，其中 \(Z=\mathbb E_0\exp(N\Re(Y\xi))\)。由于 \(F_A\) 为偶函数，向外的一阶导数为
\[
 \partial_t H_A=F_A'(t)-tK_{\rm req}(t),\qquad
 K_{\rm req}(t)=\frac{2\pi\lambda}{t}\,\mathbb E_\xi[\Re(Yg)] .
\]
有号坐标的导数是 \(H'_A(d)=\sigma\partial_t H_A\)。二阶导数在两坐标共用
\[
 H''_A(d)=F''_A(t)
 -(2\pi)^2\left(N\operatorname{Var}_\xi[\Re(Yg)]
                 -\sigma\lambda\mathbb E_\xi[\Im(Yg)]\right).
\]

约定 \(\omega=e^{2\pi i/3}\)，壳权是 \((7,6,6)\)，三项用 \(\Re(\omega^j\xi)\)。对齐线上 \(w=1\)，原公开力为 \(2\pi\lambda\cos(\pi t)R(x)\)，\(x=2\sin(\pi t)/\lambda\)，\(R=dL(x)/dx\)。若在一个已经对齐的点固定绝对相位再作变分，额外正交分量的均值因共轭对称而消失，一阶力也归于同一公式。程序在原极小角盒中点核对 \(L,R,R'\) 和两符号的一阶力。[对齐卷积][trace]

## 四枚零点的区间证书

从公开二进制高度端点核对全临界带按重数计数 \((n-1,n)\)。对每枚用 Hardy \(Z\) 保号二分 44 次，并核对内端点异号。唯一简单零点的同一个有向高度盒同时包围 \(u,d,z_2,z_3\)。首钟 \(u\) 严格离整数及半整数壁超过 0.005 周。差钟使用 \(\theta_j=\arccos(1-j/1734)\) 和原整数提升 \(d=k-\gamma(\theta_{804}-\theta_{724})/(2\pi)\)。[公开计数盒与规范窗][pairs] · [实际绝对相位][trial]

在 \(\xi\) 和 \(g\) 的 Arb 中心求完整配分和矩。第 \(j\) 个荷载系数为
\[
 \frac{(N/29)^j}{j!}\left(\frac{\sum_{k=0}^2 m_k
          \exp(j\Re(\omega^k\xi)/609)}{19}\right)^{609}.
\]
同一系数乘 \(j\) 倍壳投影均值给一阶矩；乘 \(j^2\) 倍壳投影均值平方加 \(j^2/609\) 倍方差给二阶矩。二阶卷积包括两个不同汇的交叉项。提取次数 \(N\)，用原配分归一。设 \(\delta_\xi=|\xi-\xi_c|\)，则真 Gibbs 权与中心权的密度比在 \([e^{-2N\delta_\xi},e^{2N\delta_\xi}]\)。对线性和平方读数再加上用 \(|Y|\le1\) 控制的 \(g\) 变化，得到盒上的矩包围。[原卷积][trace] · [复算程序][code]

令 \(\chi_A=F_A''(0)\)。公开近远绕行余项给 \(|F_A''(s)-\chi_A|<2.46\times10^{-8}\) 于 \(0\le s\le93.49\) 纳周。积分给 \(|F_A'(t)/t-\chi_A|\) 同一界。下表直接用更紧的逐角半径余项，并在假定驻定后用两倍逐角余项围住 \(F_A''(t)-K_{\rm req}\)。指定壁的 \(\chi_{\rm flat}\) 严格在 \((18.2125926048,18.2125926051)\)，同一余项用于壁导数。[原恢复力][restore] · [壁 Ewald 复算][wall] · [有向整数结果][certificate]

| 正零点编号 | \(10^9d\) 约值 | \(K_{\rm req}\) 外包围 | 若驻定，\(\chi_A\) 外包围 | 固定壁的有号 \(H'_A(d)\) | 若驻定，\(H''_A(d)\) 上界 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11,261,467,729 | +2.210681619 | [−0.41793332440, −0.41793332437] | [−0.41793332490, −0.41793332387] | \(>4.1\times10^{-8}\) | \(<-0.49\) |
| 17,407,131,733 | −2.221624330 | [9.0717509340, 9.0717509361] | [9.0717509335, 9.0717509366] | \(<-2.0\times10^{-8}\) | \(<-5.10\) |
| 8,533,062,591 | +6.812834032 | [8.2789968946, 8.2789968958] | [8.2789968940, 8.2789968964] | \(>6.5\times10^{-8}\) | \(<-1.21\) |
| 9,246,927,185 | −6.815134002 | [8.3100824265, 8.3100824278] | [8.3100824258, 8.3100824284] | \(<-6.5\times10^{-8}\) | \(<-1.05\) |

第 11,261,467,729 枚的负刚度与已复算的通用下界 \(F_A'(t)/t>0.0163715754425\) 冲突。此号在自身联络上的向外总斜率 \(>9.60\times10^{-10}\)。其余三个正刚度窗落在已发表并重放的 \((4.2566196,33.888472)\) 统一带内。是否恰好等于各自实际 \(A(u_n)\) 的 \(F_{A(u_n)}'(t)/t\)，三枚分别仍未知。需要对实际联络的带号绕行热核固有时积分给出逐号证书。即使相等，表列负曲率也足以排除每枚的短线局部极小。[源势正界][restore] · [公开 Kato 粗界及余项][uniform]

## 第 8,533,062,591 枚的两源全正 CKM 见证

沿用公开 1 TeV 中央值 \((\theta_{12},\theta_{23},\theta_{13},\delta)=(0.22704,0.04275,0.00377,1.139)\) 与指定 \(\rho=0.0004\)。上型本征轴取三个字符轴。记 \(U=\sqrt\rho V_{:2},B=V_{:3}\)，则目标归一化下型矩阵是 \(G=UU^\dagger+BB^\dagger\)。取两列
\[
 a=\frac{U-\bar z B}{\sqrt{1+|z|^2}},\qquad
 b=\frac{B+zU}{\sqrt{1+|z|^2}},\qquad
 e_i=(0,1,2)_i .
\]
列变换酉，故始终有 \(aa^\dagger+bb^\dagger=G\)。令 \(q_i=b_i\bar a_i(z_2\bar z_3)^{e_i}\)，用公开的中央 CKM 复算求 \(f(z)=(\Im(q_2\bar q_1),\Im(q_3\bar q_1))=0\)。程序传入本页 Wilson 力实际使用的同一高度盒，在 \((0.002742628123,-0.133743980533)\) 附近重验公开的闭盒收缩证书。收缩常数 \(<10^{-5}\)。两项实部严格为正，六个振幅均 \(>10^{-4}\)。因此可用第二列的共同相位对齐所有比值，再取三条行相位 \(R_i=a_i/(|a_i|z_2^{e_i})\)。两列恰可写成 \(R_i|a_i|z_2^{e_i}\) 与 \(R_i|b_i|z_3^{e_i}\)。两列振幅分别约为 \((0.004008914,0.019999928,0.132503862)\) 与 \((0.004290474,0.042490634,0.990253905)\)。公开的五维 32 格证书另给逐输入重选振幅的全盒存在性。本页复算中央输入。[公开中央构造][central] · [五维闭盒][fullbox] · [本页同高度证书][certificate]

全正见证允许两列全支撑，预置一处零的模型仍有公开相位排除。[预置零证书][schur]振幅由观测矩阵和真实素数相位重建。609 势保留原等权双素数统计。第 39 章统一还要求同一作用导出这些振幅、质量与规范阈值，在同一完整真空检验精确规范交汇、径向和联络稳定性及质子通道。冻结 RH 的 \(\texttt{D5.S3.Zeros.GRH.riemannHypothesis}\) 给出全局临界线位置。四枚的编号和相位区间由有限计数与 Hardy 异号独立核验。曲率、CKM 与局部真空判别属于上述有限物理模型。[预置零证书][schur] · [冻结 RH][rh] · [OMEGA MATH][omega] · [研究图谱][map]

## 复算

在本目录或复算包解压根目录用 Python 3.12 与 python-flint 0.9.0 运行。程序以单线程 256 位 Arb 和有理算术重算公开依赖与四枚结果，再逐字段比较 JSON。角单位为周，势以 \(M_0^4\) 归一。有向结果用整数分子与明示分母表示。[复算包][archive]

~~~sh
python3 -B -O ch39-actual-phase-609-stiffness.py --compare ch39-actual-phase-609-stiffness.json
~~~

[certificate]: ch39-actual-phase-609-stiffness.json
[code]: ch39-actual-phase-609-stiffness.py
[map]: ../README.md
[archive]: ../ch39-omega-math-replay.zip
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[trial]: https://github.com/the-omega-institute/trureturing-experiments/blob/ddd138d7449da8a57d01ff0ce3cf036d922bbc74/experiments/ch39-omega-research/replay/ch39-routed-actual-zero-trial.md
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[restore]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[uniform]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[central]: https://github.com/the-omega-institute/trureturing-experiments/blob/146a94c865c4976f48228af7f29e95b347d55c03/experiments/ch39-omega-research/replay/ch39-independent-prime-clock-ckm.md
[fullbox]: https://github.com/the-omega-institute/trureturing-experiments/blob/5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf/experiments/ch39-omega-research/replay/ch39-positive-prime-ckm-box.md
[schur]: https://github.com/the-omega-institute/trureturing-experiments/blob/353067b12fc79906b9a9b77cf9b653c8305f6a16/experiments/ch39-omega-research/replay/ch39-two-prime-schur-ckm.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
