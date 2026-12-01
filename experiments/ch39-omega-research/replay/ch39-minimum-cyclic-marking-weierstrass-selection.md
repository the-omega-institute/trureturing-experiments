# 固定五循环下最短的 Weierstrass 相容换标

在原生格与度量上，要求半周期落在固定 theta 曲线的非零 Weierstrass 点，并最小化步长平方，恰好选出五个相邻和 \(v_i+v_{i+1}\) 及其负向。最小平方长为 \(6/5\)，即使把搜索扩大到全体整格向量也一样。若要求的是原半步 Serre 证书的四点满秩与 theta 避让，最短的循环整换标给回原步，平方长 \(4/5\)。两种结论各自依赖指定的半周期条件。 [原半步证书 §§2–4][half] · [相邻和模型 §1][adjacent]

## 1. 固定的数据和比较对象

置 \(\Lambda=\mathbb Z^4\)，\(v_i=e_i\)（\(1\le i\le4\)），\(v_5=-\sum_{i=1}^4 v_i\)。下标按模五，\(Rv_i=v_{i+1}\)。原 Gram 矩阵和主极化类为

\[
G_0=I_4-J_4/5,\qquad f=(0,1,-1,0,1,0)
\quad\text{（按 }12,13,14,23,24,34\text{ 排列）}.
\]

这里 \(J_4\) 是全一矩阵。沿用原证书由 \(G_0,f\) 和反向取向确定的复结构，以及 \(f\) 类中唯一 \(R\) 不变的对称线丛 \(L_0\) 和其光滑属二 theta 曲线 \(\Theta\)。在二阶点 \(x/2\) 上，采用原证书的二次细化

\[
q(x)=x_1+x_2+x_3+x_4+x_1x_3+x_1x_4+x_2x_4\pmod 2.
\]

原证明给出 \(\Theta\cap(\tfrac12\Lambda/\Lambda)=\{x/2:q(x)=0\}\)，共六点。这些点是 \([-1]\) 在 \(\Theta\) 上的全部固定点。Riemann–Hurwitz 给出商曲线属零，所以这六点恰是 Weierstrass 点。比较的对象是固定环面中的步 \(Uv_i\)，其中 \(U\in\mathrm{GL}(\Lambda)\) 且 \(UR=RU\)。等式固定了带标签的生成元 \(R\)。 [固定首零点证书 5e5fe96ff §§1–2][first] · [原五步轨道 61933acbd §§1–3][orbit] · [原半步证书 §§1–2][half]

## 2. 全部整换标

记 \(A=I+R\)。每个满足条件的 \(U\) 可唯一写作

\[
U=\epsilon R^j A^k,\qquad
\epsilon\in\{1,-1\},\quad j\in\mathbb Z/5,\quad k\in\mathbb Z .
\]

令 \(\zeta=e^{2\pi i/5}\)。由于 \(v_1,Rv_1,R^2v_1,R^3v_1\) 是一组整基，映射 \(P(\zeta)\mapsto P(R)v_1\) 实现 \(\mathbb Z[\zeta]\simeq\Lambda\)，其中关系为 \(\Phi_5(R)=0\)。任意与 \(R\) 交换的整自同态由 \(Uv_1\) 唯一确定，因此恰是乘以某个 \(u\in\mathbb Z[\zeta]\)。其逆若存在也与 \(R\) 交换，故整自同构恰对应单位。

对这样的单位 \(u\)，\(u/\bar u\) 是代数整数，每个共轭的绝对值都是一。Kronecker 定理给出它是单位根。这里也可直接应用定理的有限性论证。该比值的各次幂均有这四个绝对值为一的共轭值，故四个共轭值所成的首一整多项式只有有限种，所有幂只取有限个值。

\(\mathbb Q(\zeta)\) 的单位根群是 \(\mu_{10}\)。若含阶 \(n\) 的根，则 \(\varphi(n)\mid4\)，候选 \(n\) 为 \(1,2,3,4,5,6,8,10,12\)。伽罗瓦群是循环四阶，唯一二次子域为实二次域，排除含三阶或四阶根的候选。再模 \(1-\zeta\) 约化。商环为 \(\mathbb F_5\)，共轭在其上恒等，而 \(u\) 的像可逆，故 \(u/\bar u\equiv1\)。在 \(\mu_{10}\) 中这恰选出 \(\mu_5\)，也就是 \(\mu_{10}\) 的平方子群。若 \(u/\bar u=\zeta^a\)，选 \(2j\equiv a\bmod5\)，则 \(u\zeta^{-j}\) 是实单位。

实子环为 \(\mathbb Z[\zeta+\zeta^{-1}]=\mathbb Z[\phi]\)，其中 \(\phi=(1+\sqrt5)/2=1+\zeta+\zeta^{-1}\)。把分圆整数写成五个整系数模共同加常数。共轭固定的条件迫使系数向量和其反射的差为常向量。第零位固定，所以这个常数为零。写 \(b=\zeta+\zeta^{-1}\)，用 \(\zeta^2+\zeta^{-2}=-1-b\) 即得到实子环，同时 \(b^2=1-b\)。因 \(b=2\cos(2\pi/5)>0\)，故 \(1+b=(1+\sqrt5)/2\)。

实单位群为 \(\{\pm\phi^k:k\in\mathbb Z\}\)。因 \(\phi\) 的范数为 \(-1\)，任一实单位可乘符号与 \(\phi\) 的整幂，将第一嵌入的值化为 \(t\in[1,\phi)\)。若范数为 \(+1\)，整数迹 \(t+1/t\in[2,\sqrt5)\)，只能等于二，故 \(t=1\)。若范数为 \(-1\)，整数迹 \(t-1/t\in[0,1)\)，只能等于零，也迫使 \(t=1\)，但单位 \(1\) 的范数为 \(+1\)。最后 \(1+\zeta=-\zeta^3\phi\)。这给出所求生成元。第一复嵌入中的绝对值为 \(\phi^k\)，故 \(k\) 唯一，再由 \(\mu_{10}\) 得出符号和 \(j\) 唯一。每个单位的有理范数为正，故这些整换标的行列式均为 \(+1\)。

## 3. 长度、度量和极化

把 \(\Lambda\) 表为 \(\mathbb Z^5/\mathbb Z(1,1,1,1,1)\)，把 \(v_i\) 实现为第 \(i\) 个坐标向量向和为零超平面的正交投影。这给出 \(\langle v_i,v_j\rangle=\delta_{ij}-1/5\)，即原生 \(A_4^\vee\) 的 Gram 矩阵。对 \(w=\sum_{i=1}^5 a_iv_i\)，离散 Fourier 的 Parseval 等式给出

\[
\|w\|_{G_0}^2
=\frac15\sum_{r=1}^4\left|\sum_{i=1}^5 a_i\zeta^{r(i-1)}\right|^2 .
\]

这四项是 \(w\) 对应的分圆整数在四个嵌入中的模平方。对 \(Uv_1\)，扭转 \(\pm\zeta^j\) 不改变模长，实单位 \(\phi^k\) 在两对嵌入的绝对值分别是 \(\phi^k,\phi^{-k}\)。因此五个步都满足

\[
\|Uv_i\|_{G_0}^2=\frac25(\phi^{2k}+\phi^{-2k}).
\]

令 \(s_k=\phi^{2k}+\phi^{-2k}\)。它关于 \(k\) 偶对称，\(s_0=2,s_1=3\)，满足 \(s_{k+2}=3s_{k+1}-s_k\)，故随 \(|k|\) 严格递增。复算中，相对于 \(G_0\) 的伴随为 \(A^*=I+R^{-1}\)，矩阵 \(B=A^*A\) 满足 \(B^2-3B+I=0\)，给出同一递推。

若 \(U\) 为原度量等距换标，步长必须等于原步的 \(4/5\)，所以 \(k=0\)。反之 \(R,-I\) 均保持 \(G_0\)。固定原极化 \(f\) 单独也给相同的稳定子。令 \(F\) 为 \(f\) 的非退化交替矩阵，由 \(R^{\mathsf T}FR=F\) 得 \(R^{\mathsf T}F=FR^{-1}\)。对任一 \(U=P(R)\)，有 \(U^{\mathsf T}FU=F\,P(R^{-1})P(R)\)。于是 \(U^*f=f\) 当且仅当 \(\bar u u=1\)，即 \(\phi^{2k}=1\)。所以在中心化子中，原度量、原极化各自的稳定子及二者共同的稳定子均为十元群 \(\{\pm R^j\}\)。它也保持由度量和极化确定的复结构及唯一不变对称线丛 \(L_0\)。

例如 \(A\) 的整逆是 \(-R-R^3\)，故 \(A\) 给出一组整基。若把它用作被动坐标变换，原几何在新坐标的矩阵分别是 \(A^{\mathsf T}G_0A\) 与 \(A^{\mathsf T}FA\)，二阶读数为 \(q(Ax)\)。这里比较的是对固定 \(G_0,f,q\) 主动选取的新步 \(Av_i\)。 [原度量、极化与复结构][half]

## 4. 二阶轨道与两个最短性问题

\(\Phi_5\) 在 \(\mathbb F_2\) 上不可约，因为任一原始五阶根的次数是 \(2\) 模 \(5\) 的乘法阶四。故 \(\Lambda/2\Lambda\) 可识别为 \(\mathbb F_{16}\)，\(R\) 对应乘以一个五阶根。特征二中

\[
(I+R)^3=I+R+R^2+R^3=R^4 .
\]

\(A v_1\bmod2=1100\) 不在 \(v_1\) 的五轨道上，故 \(A\) 的模二像有阶十五。非零元素按 \(\langle R\rangle\) 分成三个陪集，\(\mathbb F_{16}^{\times}/\langle R\rangle\) 为三阶循环群，由 \(A\) 生成。符号模二消失，故半周期轨道只依赖 \(k\bmod3\)。下表按 \(R\) 的顺序写位串，并用原 Kummer 表读出避让及四点取值秩。避让指每个 theta 平移都至少漏掉轨道的一点。 [原 Kummer 表和截面证书 §4][half]

| \(k\bmod3\) | 模二步的五轨道 | \(q\) | 避让 | 任意四点的取值秩 |
| --- | --- | --- | --- | --- |
| 0 | \(1000,0100,0010,0001,1111\) | 1 | 是 | 4 |
| 1 | \(1100,0110,0011,1110,0111\) | 0 | 否 | 3 |
| 2 | \(1010,0101,1101,1001,1011\) | 1 | 是 | 4 |

Weierstrass 相容的换标恰是 \(k\equiv1\pmod3\)。该剩余类中 \(|k|\) 的唯一最小值在 \(k=+1\) 取得，故全部最短换标为 \(\pm R^j A\)，每步平方长 \(6/5\)。若选满秩及避让条件，允许类为 \(0,2\)。最短在 \(k=0\)，平方长 \(4/5\)。取 \(k=-1\) 则平方长同为 \(6/5\)，而 \(A^{-1}v_1=-v_2-v_4\) 是隔一位的双步和，半周期满秩。

## 5. 全体整格向量的最短性

对任意 \(w\in\Lambda\) 选唯一的五坐标代表 \(a\in\mathbb Z^5\) 使 \(\min_i a_i=0\)。投影公式给出

\[
5\|w\|_{G_0}^2
=5\sum_i a_i^2-\left(\sum_i a_i\right)^2
=\sum_{i<j}(a_i-a_j)^2 .
\]

设极差 \(d=\max_i a_i-\min_i a_i\)。若 \(d\ge2\)，极值两位互差贡献 \(d^2\)，其余三位与这两位的六个平方差各按一位成对相加，每对至少为 \(d^2/2\)。故 \(5\|w\|_{G_0}^2\ge(5/2)d^2\ge10\)。因此所有平方长至多 \(6/5\) 的非零向量都由同时含零和一的五位二值向量表示。

若有 \(m\) 个一，平方长为 \(m(5-m)/5\)。取补集会反号，\(m=1,4\) 给十个 \(\pm v_i\)，其半周期 \(q=1\)。\(m=2,3\) 给二十个 \(\pm(v_i+v_j)\)（\(i<j\)）。相邻和是 \(Av_i\)，隔一位的和是 \(-A^{-1}v_i\)，其中下标遍历五位。反号模二相同。由上表，非零 Weierstrass 条件的全部最短向量正是十个 \(\pm(v_i+v_{i+1})\)，各半周期点有两个反号的最短提升。这一极差界覆盖任意整向量。

## 6. 相邻规则的适用范围

在固定 \(G_0,R,f,\Theta\) 下，先指定非零 Weierstrass 半周期，再比较原度量的步长，就可在任何规范耦合输入之前选出相邻轨道。换起点与整体反号仍给同一等价类。非零 Weierstrass 条件是这一选择原则的独立几何前提。原度量把相邻和与隔一位的双步和赋予同一平方长。若要求来自原半步 Serre 证书的几何条件，最短者反而是原单步。要把 Weierstrass 条件及这项最小化变为主联络的选择律，仍需从主联络给出这两个要求。

固定首零点的扩张证书和原相位轨道是原单步模型。\(968d192c8\) 的 §6 比较固定荷扇区普通杨–米尔斯作用，\(919d1d912\) 的 §§1–2 研究指定的原单步在整周相位的极限。本篇的最小量是固定格度量的步长平方。Q1 所需的规范阈值、希格斯质量与电弱标度仍待由同一主联络导出。按原书的无事后拟合标准，手征格点、味与质子、洛伦兹引力与暗能量三问也仍开放，即 \(0/4\)。 [首零点 5e5fe96ff][first] · [原相位轨道 61933acbd][orbit] · [荷三模量 968d192c8 §6][moduli] · [整周研究 919d1d912 §§1–2][integer] · [原书 §33.9 四问][qg] · [《Omega 统一》§15.3][omega]

## 7. 精确复算

在同一 `replay` 目录中运行下列命令。新脚本核对原半步文档、原半步脚本和矩阵算术脚本的 SHA-256，复用原 \(R,v_i,f,q\) 和矩阵运算。它检查整逆、度量与极化的伴随关系、长度递推矩阵恒等式、全部十五个单位模二像和极差界内全部三十个非零向量。原脚本另行复算两个满秩五轨道的三角截面支持。无限范围的单位分类、稳定子和极差界由上面的证明给出。 [新复算][replay] · [原复算][half-replay]

~~~sh
python3 -B ch39-native-half-step-kummer-serre-witness.py
python3 -B ch39-minimum-cyclic-marking-weierstrass-selection.py
~~~

实测 Python 3.12.13。两条命令均退出 0，标准错误均为空。原脚本输出 916 字节，SHA-256 为 `1067841d0aeaef2288a9e1afcf6d8e0ef566e395caaea960be4db48f6a910045`。新脚本输出 424 字节，SHA-256 为 `0963aa1c8be7b3865ad28e5ba6838948ff5db6bdec5924567799089c64d95b4f`。字节数和摘要均包含结尾换行。

~~~text
det(R)=det(I+R)=1; (I+R)^(-1)=-R-R^3; (A^*A)^2-3(A^*A)+I=0
k mod 3=0, q=1, orbit=1000 0100 0010 0001 1111
k mod 3=1, q=0, orbit=1100 0110 0011 1110 0111
k mod 3=2, q=1, orbit=1010 0101 1101 1001 1011
mod 2: (I+R)^3=R^4; 15 unit images, 3 orbit classes
k=-1,0,1,2: 5*length^2=6,4,6,14
5*length^2<=6: 30 nonzero vectors; length numerators 4:10, 6:20
shortest nonzero Weierstrass half-period lifts=10, all signed adjacent sums
~~~

[replay]: ch39-minimum-cyclic-marking-weierstrass-selection.py
[half]: ch39-native-half-step-kummer-serre-witness.md
[half-replay]: ch39-native-half-step-kummer-serre-witness.py
[adjacent]: ch39-adjacent-step-weierstrass-triple-bubble.md#1-标记特征与-weierstrass-点
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-five-step-orbit-serre-index.md
[moduli]: https://github.com/the-omega-institute/trureturing-experiments/blob/968d192c833de5189a910c37409c3dd5dbfe2924/experiments/ch39-omega-research/replay/ch39-cyclic-serre-invariant-moduli-dimension.md#6-经典作用与实际零点选择
[integer]: https://github.com/the-omega-institute/trureturing-experiments/blob/919d1d912cff0c70cf909897497a3a806d2e40c6/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[qg]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
