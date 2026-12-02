# 原五塔与两档标量的相对势极小点排除固定尺度匹配

固定原五座 Dirac 塔、自旋 \(0011\)、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、两档普通周期味单态复标量和零标量 VEV。九份完整重家族外，零质量档加入 \(2Q+U\)，\(10^9\,\mathrm{GeV}\) 档加入 \(Q+6L\)。第 \(n\) 枚实际正非平凡 ζ 零点按高度计重编号。只取稳定首钟 \(u_n\notin\tfrac12\mathbb Z\) 所定的原味联络 \(A(u_n)\)，并用最靠近零的有号差钟 \(d_n\in[-1/2,1/2]\)，以周为单位。对每个包含第 138053051 枚零点的有限前缀，若按各自的完整一圈物质相对势
\[
F_u(d)=\frac{V_{A(u)}(de)-V_{A(u)}(0)}{M^4},\qquad e=(0,0,1,-1),
\]
选取候选，则每个极小候选都有 \(|d_n|<5.30\times10^{-9}\) 周。固定 \(t_* =\log(\mu/(1\,\mathrm{TeV}))=26.90320645\) 和三支 1 TeV 规范中心 \(g=(0.467453,0.63811,1.0583)\)，对整个 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)，每个极小候选均有 \(\Delta=\max_i A_i-\min_i A_i>0.1\)，其中 \(A_i=4\pi/g_i^2\)。该闭域判定覆盖并列极小点，也适用于将首钟限制为距半整数格至少 \(0.0259\) 的稳定紧集。[固定能标和模型][flow] · [已认证锚点及内闭窗][inner] · [新复算][replay]

## 直径十二的统一曲率界

采用完整固有时一圈行列式。令 \(q_*(w)=|w|^2-(\sum_iw_i)^2/5\)、\(\ell=w_3-w_4\)，并令 \(C=6/(16\sqrt5\,\pi^8)\)。一个无质量复标量分量的非零绕行系数为 \(Cq_*^{-4}\)。正质量标量另乘固有时权 \(e^{-\tau(m/M)^2}\)。Dirac 行列式相对于复标量有因子 2，负手征覆盖热核的相应绕行系数由 4 倍自由核控制。四元数实性和自伴性允许按 \(w,-w\) 作余弦配对，半角色贡献符号 \((-1)^\ell\)。各荷 \(q=6Y\) 的余弦相位是 \(2\pi q\ell d\)。绕行二阶矩绝对可和，故 \(F_u\) 为偶的 \(C^2\) 函数，且 \(F_u(0)=F'_u(0)=0\)。这些界对全部允许的 \(A(u)\) 一致。[覆盖核、适用条件和恢复力][force] · [四维归一化与绕行格][radial]

以 \((w_1,w_2,w_3,w_4,0)\) 模共同平移表示绕行，直径 \(j\) 层有 \(20j^3+10j\) 项，且 \(q_*\ge j^2/2\)、\(|\ell|\le j\)。任意按 \(q_*\) 与直径选取的置换不变集合上，\(\ell^2\) 的对称平均是 \(q_*/2\)。置
\[
S_{12}=\frac12\sum_{1\le j\le12}q_*^{-3},\qquad
T_{12}=4\left(\frac{10}{12^2}+\frac{5}{2\cdot12^4}\right).
\]
程序按原 Wilson Hessian 的整数绕行计数核对 122460 个绕行，并由积分尾给 \(\sum_{j>12}\ell^2q_*^{-4}\le T_{12}\)。四个带色弱维数、拷贝数和 Dirac 核支配的电荷矩分别为重标量二阶 1194、轻标量二阶 60、原费米子二阶 960 和全部四阶 40518。[原整数计数][hessian] · [两档场表][mass]

在零角，标量二阶项逐项正。用 \(1-e^{-s\tau}\le\sqrt{s\tau}\)、\(s=(m/M)^2\)，重标量对无质量比较式的曲率损失至多为
\[
L_m=C(2\pi)^2\cdot1194\cdot\frac mM\,\pi\frac{\Gamma(7/2)}{\Gamma(4)}
            \sum_{w\ne0}\ell^2q_*^{-7/2},\qquad m=10^9\,\mathrm{GeV}.
\]
末和以直径十二的半个 \(\sum q_*^{-5/2}\) 加积分尾 \(2\sqrt2(20/12+10/(3\cdot12^3))\) 包围。保留标量的近壳，扣除全部费米子界，给零角曲率下界 \(C(2\pi)^2[294S_{12}-960T_{12}]-L_m\)。曲率上界在全圆成立，为 \(C(2\pi)^2\cdot2214(S_{12}+T_{12})\)。为把零角下界延至 \(|d|\le r=93.49\times10^{-9}\)，按 \(j\le J=10^6\) 用 \(1-\cos x\le x^2/2\)，在 \(j>J\) 用 \(1-\cos x\le2\)。两段曲率变差的绝对和至多为
\[
8C(2\pi)^4 r^2\cdot40518\,[20(1+\log J)+10\zeta(3)]
 +32C(2\pi)^2\cdot2214\left(10/J^2+5/(2J^4)\right).
\]
Arb 扣除该变差后验证 \(4.25661<F_u''(d)<33.88854\)，角单位为周。全圆另用已证的四维环面势界 \(0.0040929|b|^2\)，沿 \(b=de\) 取最近整格代表，得 \(F_u(d)\ge0.0081858d^2\)。新增标量的自由绕行势差逐项非负，保留此下界。[全环面下界][mass] · [复算][replay]

## 任意有限前缀

锚点 \(w=138053051\) 的精确二进高度盒有全临界带计数差一及 Hardy \(Z\) 异号，认证 \(|d_w|<1.874\times10^{-9}\)、\(0.47409<u_w<0.47410\) 及首钟到半整数格距离大于 \(0.0259\)。对任何包含它的前缀，极小候选 \(n\) 的 \(F_{u_n}(d_n)\) 至多是锚点能量。由曲率上界两次积分，
\[
F_{u_w}(d_w)<\tfrac12\cdot33.88854(1.874\times10^{-9})^2<5.951\times10^{-17}.
\]
若 \(|d_n|\ge r\)，全圆二次下界给 \(F_{u_n}(d_n)\ge0.0081858r^2>7.154\times10^{-17}\)，故此段不存在极小点。在 \(|d_n|<r\) 的剩余段，两次积分曲率下界，得到
\[
|d_n|<\sqrt{33.88854/4.25661}\,(1.874\times10^{-9})<5.30\times10^{-9}.
\]
比较只用该前缀包含锚点及对 \(u\) 一致的能量界。当前有限锚点和严格数值包围均有固定公开证书。[单枚锚点证书][inner] · [远段和半径的有理比较][replay]

## 固定能标的全顶排除

在 \(0\le |d|\le1.874\times10^{-9}\) 已有独立中点区间证书 \(\Delta>0.248\)。这里直接复用 32a07d22 的含顶区间 ODE，在 \([1874,5300]\times10^{-12}\) 周取 14 个相邻有理闭段，每段把整段角和整个顶带作为参数盒。三个 \(A_i\) 和两个直接积分的差连同 \(\log(y_t^2)\) 用二阶 Taylor 法及三阶管内余项推进。标量零层质量平方的 \(d\) 依赖是 \(2(qM d/\mu_0)^2\)，故正负反射共用同一个零层方程。高层估计依赖 \(|d|\) 和 \(\sqrt{Q[e]}=\sqrt2\)，逐符号、逐允许联络均覆盖全部省略的原五塔和标量非零动量层。共用时间管内每行省略项小于 \(10^{-80}\)，逐步比较加半径 \(10^{-80}h e^{h/4}\)。两符号完整流各自落在区间传播的包围内。[内闭窗][inner] · [原时间推进和谱隙][flow] · [外闭窗复算][replay]

每段的终点包围都有三支 \(A_i>10\) 且 \(D_{23}=A_2-A_3<-0.1\)，故 \(\Delta>0.1\)。两份证书在 \(|d|=1.874\times10^{-9}\) 的公共端点重叠，共同覆盖 \([0,5.30\times10^{-9}]\)。结论涵盖固定 \(t_*\) 的整个顶带，使用已指定的共同热权两圈规范流和一圈 SM 顶流。[内闭窗][inner] · [外闭窗复算][replay]

## 前缀极限与真空输入

对任意 \(0<\epsilon<1/2\)，原双钟的 Haar 等分布保证有实际编号落在稳定条带 \(|d|<\epsilon\) 内。取距半整数格大于 \(0.0259\) 的首钟仍有正密度。这样的编号一经进入前缀，就以统一二次上界把最小相对势压至 \(O(\epsilon^2)\)，再用全圆二次下界推出任意极小候选序列的 \(|d|\to0\)。这是按计重前缀的定性极限。冻结的经典 RH 给出全体非平凡零点的临界线定位。有限锚点另由计数与异号见证，此处使用的双钟等分布是公开的无条件书面推导。[原双钟等分布 §6][haar] · [OMEGA MATH][omega] · [冻结 RH][rh]

跨联络比较实际总真空还需要相同减除下的 \(V_{A(u)}(0)\)、相互作用势及允许的角、味联络和半径变分。相应的有质量两圈阈值、标量 VEV 与固定谱如何由共同作用产生，仍是第 39 章的物理输入与开放问题。[原匹配模型][flow] · [径向变分与局部项][radial]

## 复算

在本目录或复算包解压根使用 Python 3.12 与 python-flint 0.9.0。程序以 192 位 Arb 检查固定输入、曲率和能量比较、全塔余项及 14 个闭角段。锚点隔离与内闭窗的独立复算见对应证书。[复算程序][replay] · [已认证锚点及内闭窗][inner]

~~~sh
python3 -B ch39-two-fixed-mass-prefix-angle-obstruction.py
~~~

[replay]: ch39-two-fixed-mass-prefix-angle-obstruction.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[inner]: https://github.com/the-omega-institute/trureturing-experiments/blob/68d558e8cad3d8e97b1a40569f488456ced1a68c/experiments/ch39-omega-research/replay/ch39-periodic-scalars-arbitrary-prefix-minimum.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/655776a7c37061b31e8888fd7f608d39fb069e07/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-periodic-scalars.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[force]: https://github.com/the-omega-institute/trureturing-experiments/blob/804d3f233199d7efcf2521be6ef79f2e29d6bff2/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[hessian]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.py
[haar]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md#6-实际零点与量词
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
