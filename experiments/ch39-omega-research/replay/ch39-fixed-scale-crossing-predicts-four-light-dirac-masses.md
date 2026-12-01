# 固定 KK 标尺的一圈交点要求每座 \(Q,L\) 塔恰有四个等质量轻层

在已发表的相邻步对构造中，取 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、精确差钟 \(d=1/2\)、自旋 \(0011\) 和给定的 1 TeV 中心耦合。对同一五步度量上任意光滑、物理自对偶、保联络 \(C_5\) 等变的荷三 \(SU(2)\) 味背景，凡满足原五塔有限固有时一圈精确交点的见证，\(Q,L\) **各有四个 Dirac 多重态**，八个多重态的几何质量相等，约为 \(14167366094059.2451\,\mathrm{GeV}\)。各奇荷塔的第五层起 \(m>\sqrt{1.54}M_{\rm KK}>1.24M_{\rm KK}\)，三个偶荷塔的全部质量 \(m>\sqrt{0.12}M_{\rm KK}>0.3464M_{\rm KK}\)。下文的区间和谱隙对每个精确见证同时成立，包括相邻步族可能有多个交点的情形。推导只用交点方程、场表和统一谱界。[固定尺度证明 §§3–6][fixed] · [偶荷谱的 Gram 估计][gram]

## 1. 固定交点与谱计数

设 \(G_0=I-\boldsymbol1\boldsymbol1^\mathsf T/5\)，\(Q[n]=n^\mathsf T G_0^{-1}n=|n|^2+(\sum_i n_i)^2\)，\(e=(0,0,1,-1)\)。自旋 \(\sigma=(0,0,1/2,1/2)\equiv e/2\) 与超荷 \(q_r\) 合为 \(\theta_r=\sigma+q_r d e\bmod\mathbb Z^4\)。按 \(Q,U,D,L,E\) 排列，\(q_r=(1,-4,2,-3,6)\)。在 \(d=1/2\) 时，\(Q,L\) 的角色都是 \(0\)，\(U,D,E\) 的角色都是 \(e/2\)。平行交替式酉线性识别 \(SU(2)\) 味基本表示与其对偶，自对偶曲率的 Clifford 项在负手征上为零。吸收自旋角色后，负手征平方是两份秩二味协变标量 Laplacian 的直和。其归一化平方谱按复重数记为 \(s_k(\theta)=\lambda_k/(4\pi^2)\)，几何质量为 \(M_{\rm KK}\sqrt{s_k(\theta)}\)。[固定尺度证明 §3][fixed] · [谱收敛、计数和量纲 §§2–3][spectrum]

负手征核中的截面若非零，则平行且处处非零。曲率在味纤维的一条线上消失，而无迹反厄米二阶矩阵若有零特征值则为零。这与荷三矛盾。指标因此给每种扭转三个正手征零模。正平方谱在两手征间一一配对，按负手征谱计一次 Dirac 层。在未扭转味丛上，\(SU(2)\) 基本表示的平行反酉 \(J\) 满足 \(J^2=-1\)，与协变标量 Laplacian 对易，故其本征空间复维数为偶数。再乘两重常负手征旋量，每个 \(s_k(0)\) 的重数都是四的倍数。色与弱同位旋分量已经计入各多重态的一圈群迹权重。[固定尺度证明 §3][fixed] · [荷三非零核判据 §4][gram] · [四重计数][moving]

令 \(\mu_0=10^3\,\mathrm{GeV}\)，并令
\[
 w(m)=\tfrac12\int_{\mu_*^{-2}}^{\mu_0^{-2}} e^{-v m^2}\,\frac{dv}{v},
 \qquad
 a=(M_{\rm KK}/\mu_*)^2,\quad b=(M_{\rm KK}/\mu_0)^2.
\]
单座奇荷与偶荷塔的总曝光量分别记为 \(W_o,W_e\)。其一圈权重和为 \(B_o=(8/15,8/3,4/3)\)、\(B_e=(32/15,0,4/3)\)。令 \(A^0_i=4\pi/g_i(\mu_0)^2\)，其中中心输入 \(g(\mu_0)=(0.467453,0.63811,1.0583)\) 按给出的有限小数精确取值。对原一圈方程用两独立投影 \(P=(5,3,-8)\)、\(j=(23/6,-111/10,109/15)\) 消元。它们都杀掉共同平移，且对 \(b^{\rm SM}=(41/10,-19/6,-7)\) 有 \(P\cdot b^{\rm SM}=67,\ j\cdot b^{\rm SM}=0\)，对 \(B_o\) 有 \(P\cdot B_o=0,\ j\cdot B_o=-268/15\)。精确交点等价于
\[
 \log(\mu_*/\mu_0)=2\pi P\cdot A^0/67,\qquad
 W_o-W_e=W_*=-2\pi j\cdot A^0/(268/15).
\]
Arb 得 \(14.27147027368415741<W_*<14.27147027368415742\)，
\(669943233741440.89<\mu_*/\mathrm{GeV}<669943233741440.90\)，
\(891.21806465<a<891.21806466\)，且 \(b=4\times10^{26}\)。[固定尺度证明 §4][fixed] · [移动标尺的两个投影][moving] · [中心输入表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

## 2. 统一热迹界与重谱

Kato 半群支配在归一化时间 \(T>0\) 给每座塔 \(K_\theta(T)=\sum_k e^{-Ts_k(\theta)}\le 4\Theta(T)\)，其中 \(\Theta(T)=\sum_{n\in\mathbb Z^4}e^{-TQ[n]}\)。复算复用 \(\max_i |n_i|\le8\) 的动量壳。第 \(j\ge9\) 个外壳至多 \(80j^3\) 个点，\(Q[n]\ge j^2\)。以 \(r=(10/9)^3 e^{-19T}<1\) 作项比上界，格和余项至多 \(80\cdot9^3 e^{-81T}/(1-r)\)。尤其 \(K_\theta(5)<4.1\)。若所计子塔满足 \(s\ge g>0\)，则对 \(\tau\ge a>5\) 有 \(K_{\rm sub}(\tau)\le4.1e^{-(\tau-5)g}\)，故曝光量严格小于
\[
 R(g)=\frac{4.1e^{-(a-5)g}}{2ag}.
 \tag{1}
\]
这里以 \(1/a\) 上界代替积分内 \(1/\tau\)，并以正性将上端延伸到无穷。[热核支配与完整谱尾 §6][spectrum] · [格和复算](ch39-uniform-collision-gauge-window-on-interior.py)

**偶荷塔。** \(\theta=e/2\) 与 \(\theta'=(R^2)^*\theta\) 的两条标量组合线 \(\theta'\pm\theta\) 各有四个半整数步值和一个零步值，并有和为零的最短提升。五步角色的平方范数是五个提升步值的平方和，故两条组合线的最低平方能量恰为 1。取最低秩二本征截面以及它的 \(R^2\) 旋像，各以体积概率测度单位化。它们同有点态范数上确界 \(B\)。源 Gram 恒等式给内积与外积两标量截面的联合范数平方至少 \(B^2(2-B^2)\)，其归一化导数能量至多 \(4B^2s\)。结合标量隙 1 得 \(2\le B^2+4s\)。Kato 给 \(B^2\le e^{3s}\Theta(3)\)。若 \(s\le 0.12\)，则 \(e^{0.36}\Theta(3)+0.48<1.985\)，矛盾。用原证明 \(s>0.04\) 已得 \(W_e<R(0.04)<2.32\times10^{-17}\)。加强后 \(W_e<R(0.12)<1.3\times10^{-48}\)。此处 \(C_5\) 的作用用于把低截面旋到另一角色。[两个旋转角色与标量 Gram 恒等式 §§1–3][gram] · [固定尺度证明 §5][fixed]

**奇荷塔。** 四重计数给 \(s_1=\cdots=s_4\) 及 \(s_5=\cdots=s_8\)，允许两组暂时相等。由前八层的热迹下界，
\[
 2 e^{-T s_5}\le \Theta(T),\qquad
 s_5\ge T^{-1}\log(2/\Theta(T)).
\]
\(T=4\) 给 \(s_5>0.17\)，从第五层起的曝光量 \(W_{o,\ge5}<R(0.17)<5.1\times10^{-68}\)。若 \(m=M_{\rm KK}\sqrt{s_1}\)，交点方程给
\[
 F(m):=4w(m)-W_* = W_e-W_{o,\ge5}.
 \tag{2}
\]
\(F\) 严格下降。以原 \(w\) 的有限双端公式，复算得 \(F(1.4\times10^{13}\,\mathrm{GeV})>R(0.12)\)，而 \(F(1.417\times10^{13}\,\mathrm{GeV})<-R(0.17)\)。因此第一层质量在这两个端点之间，尤其 \(s_1<5.02\times10^{-7}\)。将前四层单独代入 \(T=7\) 的热迹下界，得
\[
 e^{-7s_1}+e^{-7s_5}\le\Theta(7).
\]
复算验证 \(e^{-7(5.02\times10^{-7})}+e^{-7(1.54)}>\Theta(7)\)。于是 \(s_5>1.54\)，最低层恰为四重，且 \(W_{o,\ge5}<R(1.54)<3\times10^{-596}\)。这条加强隙适用于任意满足同样谱定义且 \(s_1(0)\le5.02\times10^{-7}\) 的背景，可用于未到达精确交点的谱检验。[四重计数][moving] · [热核支配][spectrum] · [复算][replay]

## 3. 质量区间与移动标尺的比较

定义 \(m_0>0\) 为 \(4w(m_0)=W_*\) 的唯一根，其中 \(2w(m)=E_1((m/\mu_*)^2)-E_1((m/\mu_0)^2)\)。\(4w(0)=4\log(\mu_*/\mu_0)>W_*\)，而 \(w\) 严格下降至零。复算用 Arb 在有理端点比较 \(F\) 的符号，给 \(m_0/\mathrm{GeV}\) 的开区间
\[
 (
 14167366094059.2451014147334773238530714252769720788305,\
 14167366094059.2451014147334773238530714252769720788306
 ).
\]
显式导数为
\[
 F'(m)=-\frac{4}{m}
   \big(e^{-(m/\mu_*)^2}-e^{-(m/\mu_0)^2}\big).
\]
在上一节的粗质量带内 \(|F'|>2.8\times10^{-13}\,\mathrm{GeV}^{-1}\)。由 (2) 及两条非负余项界，得到
\[
 -3\times10^{-596}<F(m)<1.3\times10^{-48},\qquad
 |m-m_0|<5\times10^{-36}\,\mathrm{GeV}.
\]
因此所有精确交点的共同轻层质量满足
\[
 14167366094059.24510141473347732385307142527697207
 <m/\mathrm{GeV}<
 14167366094059.24510141473347732385307142527697209 .
\]
该区间宽 \(2\times10^{-35}\,\mathrm{GeV}\)，平方比满足
\[
 5.01785655107748777295102\times10^{-7}
 <s_1(0)<
 5.01785655107748777295103\times10^{-7}.
\]
区间精度对应给定中心输入在一圈模型内的几何质量。它同时保留了低能减项和重谱余项。[固定尺度证明 §4][fixed] · [复算][replay]

移动标尺的证明在平凡平坦端点附近逐背景选择 \(M_{\rm KK}\)。它给光滑内点的有限固有时质量带 \((14167000000000,14167500000000)\,\mathrm{GeV}\)，并将 \(4w=W_*\) 的根置于极限区间 \((14167366094059,14167366094060)\,\mathrm{GeV}\)。这里从固定 \(M_{\rm KK}\) 的实际 \(a\) 估计重谱，因此同一个极限方程也确定每个有限标尺精确交点的质量，误差由上式给出。尖阈值处方有另一根，以上预测采用有限固有时。[移动标尺的质量带与极限根][moving]

## 4. 实际编号的两项谱检验

对按重数编号的正非平凡黎曼零点纵坐标 \(\gamma_n\)，使用固定尺度证明的原双钟
\[
 (x_n,y_n)=\frac{\gamma_n}{2\pi}
 (\vartheta_{724}-\vartheta_{244},\vartheta_{804}-\vartheta_{244})\bmod1,\qquad
 \vartheta_D=\arccos(1-D/1734),\qquad (u_n,d_n)=(x_n,x_n-y_n).
\]
在已认证为光滑荷三纤维的 \(u_n\) 上，只需比较 \(d_n\) 与同一联络的未扭转第一平方本征值 \(s_1(u_n,0)\)。以圆周最短距离 \(h=\|d_n-1/2\|_{\mathbb R/\mathbb Z}\)，取
\[
 s_c=5.01785655107748777295\times10^{-7},\qquad
 |s_1(u_n,0)-s_c|<10^{-20},\qquad h<10^{-18}.
 \tag{3}
\]
一次通过要有包含 \(d_n\) 和 \(s_1(u_n,0)\) 的可靠区间，且整段区间都落在相应开界内。跨边界的数值区间给待判定。条件 (3) 是固定标尺近交点的充分条件。对 \(d=1/2\) 的精确交点，可以用 §3 的更紧平方谱区间作必要检验。[原双钟与固定尺度密度 §6][fixed] · [复算][replay]

对于任何同样背景，用 \(\rho_k=\sqrt{s_k}\) 表示归一化质量比。换一个平坦角色等价于在共用定义域的协变导数上加有界乘子 \(2\pi i\,\delta\)。三角不等式和奇异值 min–max 给
\[
 |\rho_k(\theta+\delta)-\rho_k(\theta)|\le \|\delta\|_{G_0^{-1}}
\]
对所有序号成立。取 \(d-1/2\) 的最短实提升，则每座塔的偏移上界是
\(\delta_r=|q_r|\sqrt 2\,h\)。未扭转第一层有四个相等的序号，实际 \(Q,L\) 塔的前四层各自落在这个共同基准的 \(\delta_r\) 邻域，同一塔中任两质量差至多 \(2M_{\rm KK}\delta_r\)。反酉 \(J\) 一般把角色 \(\theta\) 送到 \(-\theta\)。角色偏离二阶点时，味 Kramers 简并可能解除，两重平坦负手征旋量因子仍在。偏离半周期后 \(Q,L\) 两座塔也可以分离。[角色的奇异值 Lipschitz 界 §2][spectrum] · [四重计数][moving]

设 \(z=m_0/M_{\rm KK}\) 和 \(\eta=|s_1(u,0)-s_c|\)。§3 给 \(|z^2-s_c|<10^{-27}\)。只要 \(s_c-\eta>0\) 且 \(s_c+\eta\le5.02\times10^{-7}\)，每座奇荷塔的四个轻层满足
\[
 |\rho_k-z|\le \Delta_r:=
 \frac{\eta+10^{-27}}{\sqrt{s_c-\eta}+z}+\delta_r,\qquad 1\le k\le4.
\]
第五层起 \(\rho_k>\sqrt{1.54}-\delta_r\)，偶荷各层 \(\rho_k>\sqrt{0.12}-\delta_r\)。由 §3 的单层导数，\(|d w(M_{\rm KK}\rho)/d\rho|\le 1/\rho\)。于是当 \(0\le\Delta_r<z\) 且相应的谱隙正时，可以用 (1) 取
\[
 \begin{aligned}
 C_r&=\frac{4\Delta_r}{z-\Delta_r}+R((\sqrt{1.54}-\delta_r)^2)
     &&(r=Q,L),\\
 C_r&=R((\sqrt{0.12}-\delta_r)^2)
     &&(r=U,D,E).
 \end{aligned}
\]
\(C_r\) 分别上界 \(|W_r-W_*|\) 和 \(W_r\)。若 \(B_{r,i}\) 是该表示对第 \(i\) 支的 Dirac 群迹权，固定能量处相对共同参考值的两差满足
\[
 |A_i-A_j|\le(2\pi)^{-1}\sum_r |B_{r,i}-B_{r,j}| C_r .
\]
对 (3) 的明示阈值，复算选取奇、偶质量平方隙 \(1.53,0.119\) 作为 (1) 的输入。对两座奇荷塔，前四层每层与 \(m_0\) 相差小于 \(0.23\,\mathrm{GeV}\)，塔内首四层质量极差小于 \(0.17\,\mathrm{GeV}\)。三座偶荷塔的质量均大于 \(0.344M_{\rm KK}\)，两座奇荷塔的第五层起大于 \(1.23M_{\rm KK}\)。每支 \(A_i\) 在 \((38,39)\)，三支两两之差的绝对值均小于 \(2.1\times10^{-14}\)。这些界在符合 (3) 的光滑背景上统一成立。[角色的奇异值 Lipschitz 界 §2][spectrum] · [复算][replay]

固定尺度证明给相邻步族至少一个稳定 \(u_*\)，且 §3 的平方谱区间使 \(s_1(u_*,0)\) 严格满足 (3) 的第一谱容差。在该点附近，局部光滑联络识别与 min–max 给连续性。于是存在 \(r_u>0\)，使 \(|u-u_*|<r_u\) 的区间全落在稳定区并满足谱容差。与 \(h<10^{-18}\) 取积，得到具有正面积 \(4r_u10^{-18}\) 的矩形。原双钟对按重数编号的实际零点无条件 Haar 等分布，矩形边界为零测，故通过 (3) 的编号集合下自然密度至少为该面积。更一般地，对任意固定正容差，要求交点极差小于该容差且八个轻层与某个精确见证的质量各相差小于指定正容差，由联合连续性在该见证周围另得正面积矩形。同一对固定能标适用于所有命中。\(r_u\) 的显式数值、首命中编号和实际编号的精确零残差仍待求取。[固定尺度证明 §§3、6][fixed] · [原双钟的 Weyl 证明][haar]

## 5. 标量探针与适用范围

若另以周期、味中性、\(q_H=3\) 的体标量作探针，其平方动量为 \(Q[n+3de]\)。在 \(d=1/2\) 时，前两坐标可取零，后两坐标的绝对值至少 \(1/2\)，相反符号达到平方和 \(1/2\) 并使坐标和为零。因此几何质量 \(m_H=M_{\rm KK}/\sqrt2\)，约 \(1.4142135623730950\times10^{16}\,\mathrm{GeV}\)。只取该动量项时，这就是树级探针质量。若另有非负平方质量项，则该值是几何下界。五座费米子塔的交点方程沿用原场表，标量探针的极点质量和破缺真空仍需势能与量子匹配。[体标量的周期角色与动量](ch39-self-dual-flat-flavor-bulk-higgs-crossing.md#平坦谱与轻体希格斯) · [原五塔匹配][fixed]

普适质量结论要求原五步平坦度量、秩二 \(SU(2)\) 物理自对偶荷三联络、保持联络及行列式的 \(C_5\) 提升、原场表、自旋、精确半周期和两固定尺度。相邻步轨道提供存在性以及实际零点的邻域族。原章四问仍按同一主联络、无事后拟合的标准记为 \(0/4\)。两圈与电弱闭合、相互作用格点三代、汤川与质子选择定则、洛伦兹引力与暗能量仍开放。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

## 6. 复算

在 replay 目录运行以下命令。程序核对源文件的 SHA-256，复用既有场表、平坦格谱、动量壳和格和余项，并用单线程 256 位 Arb 的严格区间比较检验交点投影、重谱尾、质量区间和编号检验的误差预算。局部联络的连续性和下自然密度使用上述解析证明。该检验的输入是任意候选编号对应的已围住首本征值和差钟，复算程序验证判据常数。[复算程序][replay]

~~~sh
python3 -B ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.py
~~~

实测环境为 Python 3.12.13、python-flint 0.9.0。退出码为 0，标准错误为空。标准输出含末行换行共 1346 字节，SHA-256 为 `df8ae60be2f80ad1b7233852ec4a13aca091a634aba40e7c1cfea5f710443e72`。

[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[moving]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-trivial-flat-boundary-physical-gauge-intersection.md
[gram]: https://github.com/the-omega-institute/trureturing-experiments/blob/e93a258ff17c1aafaf03cad655971f3cfa9cd962/experiments/ch39-omega-research/replay/ch39-equivariant-low-spectrum-spin-gauge-obstruction.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.py
