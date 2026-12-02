# 短线根方向的周期标量热迹排序与共同质量导数

在固定五步四环面的形状及 KK 尺度 \(M\) 上，沿根方向 \(e=(0,0,1,-1)\) 转动 Wilson 角。对每个 \(z>0\)，周期标量的无质量热迹 \(\Theta(z,x)\) 在 \(0\le x\le 1/4\) 严格下降。因而同一套正重数周期标量在较大绝对角上具有较高的一圈相对真空能和较低的最小耦合逆牛顿读数。对两枚实际 ζ 零点 \(1665780304\)、\(2852211511\)，用后者减前者，两档标量给出 \(\Delta V(0)\simeq 1.01597159244\times10^{49}\,\mathrm{GeV}^4\) 和 \(\Delta H(0)\simeq-9.90727895087\times10^{18}\,\mathrm{GeV}^2\)。这里 \(H\) 是乘积标架中标量诱导的逆牛顿系数。对两边全部体质量平方同时加 \(h\)，这两个角差满足精确关系 \(\partial_h\Delta V=3\Delta H/(8\pi)\)。[两枚编号与场表][actual] · [复算][replay]

## 1. 奇偶分解与逐固有时排序

记 \(\mathbf1=(1,1,1,1)^{\mathsf T}\)、\(A=I_4+\mathbf1\mathbf1^{\mathsf T}\)，并取 \(Q(n)=n^{\mathsf T}An\)。设
\[
 \Theta(z,x)=\sum_{n\in\mathbb Z^4}e^{-z Q(n+xe)},\qquad
 s=n_3+n_4,\quad r=n_3-n_4 .
\]
因此 \(s\equiv r\pmod2\)，反变换为 \(n_3=(s+r)/2\)、\(n_4=(s-r)/2\)。移角只把 \(r\) 变成 \(r+2x\)。令
\[
 B=\operatorname{diag}(1,1,1/2)+\mathbf1_3\mathbf1_3^{\mathsf T},\qquad
 P(n_1,n_2,s)=n_1^2+n_2^2+\tfrac12s^2+(n_1+n_2+s)^2.
\]
则 \(Q(n+xe)=P(n_1,n_2,s)+(r+2x)^2/2\)。坐标变换的行列式绝对值为 2，像格在 \((n_1,n_2,s,r)\) 的欧氏坐标中协体积为 2。\(P\) 的整数底格 \(\mathbb Z^3\) 协体积为 1，按 \(s\) 奇偶分别限制时是协体积 2 的子格及其陪集。

以 \(E(z),O(z)\) 分别记 \(P\) 在偶 \(s\)、奇 \(s\) 上的高斯和，并置 \(T_a(x)=\sum_{j\in\mathbb Z}e^{-a(j+x)^2}\)。先按 \(r\) 的奇偶求和，再将 \(T_{z/2}(2x)\) 按其求和指标的奇偶拆开，得到
\[
 \Theta(z,x)
 =E(z)T_{2z}(x)+O(z)T_{2z}(x+1/2)
 =(E(z)-O(z))T_{2z}(x)+O(z)T_{z/2}(2x).
\]
三维交错和在整个 \(\mathbb Z^3\) 上带字符 \(e^{2\pi i s/2}\)。采用傅里叶核 \(e^{-2\pi i \xi\cdot v}\)，在协体积 1 的坐标格上应用 Poisson 求和，得到
\[
 E(z)-O(z)
 =\frac{(\pi/z)^{3/2}}{\sqrt{\det B}}
   \sum_{m\in\mathbb Z^3}
       \exp\!\left[-\frac{\pi^2}{z}(m-\eta)^{\mathsf T}B^{-1}(m-\eta)\right]>0,\qquad
 \eta=(0,0,1/2),\quad \det B=5/2 .
\]
这里 \(\sqrt{\det B}\) 来自高斯傅里叶变换。等价地，将度量吸收到 \(B^{1/2}\mathbb Z^3\) 的向量中，该欧氏格的协体积为 \(\sqrt{5/2}\)。

一维 Poisson 求和及 Jacobi 三重积给出
\[
 T_a(x)=\sqrt{\pi/a}\prod_{j\ge1}(1-b^{2j})
       (1+2b^{2j-1}\cos(2\pi x)+b^{4j-2}),
 \qquad b=e^{-\pi^2/a}\in(0,1).
\]
各含角因子严格为正。其对数导数在 \(0<x<1/2\) 每项严格为负，因为 \(\sin(2\pi x)>0\)。对固定 \(a>0\)，因子以几何速度趋近 1，对数导数一致绝对收敛。于是 \(T_a\) 在闭区间 \([0,1/2]\) 严格下降。代回分解，\(T_{2z}(x)\) 在 \(0<x\le 1/4\) 导数严格为负，另一项在该范围导数非正。\(E-O>0\) 给出全区间的严格排序，且 \(\Theta(z,-x)=\Theta(z,x)\)。该推导对每个 \(z>0\) 成立。[Jacobi 三重积][jacobi]

## 2. 真空能、曲率与质量移位

取有限个普通周期、味单态标量。以复标量分量为单位，表中第 \(i\) 项具有重数 \(N_i>0\)、整数荷 \(q_i\)、体质量 \(m_i\ge0\)，实分量取 \(1/2\) 权。令 \(q_{\max}=\max_i|q_i|>0\)。以有量纲固有时 \(t\) 定义
\[
 K(d,t)=\sum_i N_i e^{-tm_i^2}\Theta(M^2t,q_i d),\qquad
 D(t)=K(d_1,t)-K(d_2,t).
\]
只要 \(0\le d_1<d_2\le1/(4q_{\max})\)，就有 \(D(t)>0\) 对每个 \(t>0\) 成立。中性项逐项抵消。两个角共用质量平方移位 \(h\ge0\)，固定 \(M\)、两角和其余模型背景，则 \(D\) 乘 \(e^{-ht}\)。

在同一乘积标架及同一减除约定下，以 \(d_2\) 减 \(d_1\)，有
\[
 \Delta V(h)=\frac1{16\pi^2}\int_0^\infty e^{-ht} D(t)\,\frac{dt}{t^3}>0,\qquad
 \Delta H(h)=-\frac1{6\pi}\int_0^\infty e^{-ht} D(t)\,\frac{dt}{t^2}<0 .
\]
复标量欧氏行列式的外部热核因子为 \((4\pi t)^{-2}(1+t\mathcal R/6+\cdots)\)。在有效作用中取 \(\int\sqrt{g}(V-H\mathcal R/(16\pi)+\cdots)\)，即得所用 \(V,H\) 的归一化。等式中的相对量均在相同的固定外部度量读出。[同一标量行列式的质量与绕行约定][radial]

四维 Poisson 求和使用原坐标整数格协体积 1，且 \(\det A=5\)。欧氏度量格 \(A^{1/2}\mathbb Z^4\) 的协体积是 \(\sqrt5\)。在 \((n_1,n_2,s,r)\) 中同一协体积等于 \(2\sqrt{\det(B)/2}=\sqrt5\)。写 \(Q_*(w)=|w|^2-(\sum_i w_i)^2/5\)，则
\[
 \Theta(z,x)=\frac{(\pi/z)^2}{\sqrt5}\sum_{w\in\mathbb Z^4}
          e^{-\pi^2 Q_*(w)/z}\cos(2\pi(w_3-w_4)x).
\]
零绕行在每个角差中逐项抵消。由 \(Q_*(w)\ge |w|^2/5\)，有 \(D(t)=O(t^{-2}e^{-c/t})\) 于 \(t\downarrow0\)，其中 \(c>0\)。乘上任意导数带来的 \(t^j\) 后，紫外积分仍收敛。

当 \(h>0\) 时，正质量移位控制红外端，故对每个整数 \(j\ge0\) 都有
\[
 (-1)^j\,\partial_h^j\Delta V(h)
 =\frac1{16\pi^2}\int_0^\infty t^{j-3}e^{-ht}D(t)\,dt>0,
 \qquad
 \partial_h\Delta V(h)=\frac{3}{8\pi}\Delta H(h).
\]
若 \(d_1>0\)，每个带荷塔在两角的动量谱都有隙。若 \(d_1=0\) 而带荷塔的裸质量均严格为正，体质量给出所需谱隙。在这两种情形，上式也给出 \(h=0\) 的各阶右导数。若 \(d_1=0\) 且有带荷裸无质量塔，\(D(t)\) 在红外趋于这些塔的总重数。此时 \(\Delta V(0)\)、\(\Delta H(0)\) 与 \(\partial_h^+\Delta V(0)\) 仍有限并满足同一关系。二阶矩在红外按 \(\int^\infty dt/t\) 发散，更高矩存在幂次发散。

## 3. 两个实际编号与可复算余项

记 \(\theta_j=\arccos(1-j/1734)\)。对编号 \(n\) 的高度 \(\gamma_n\)，使用原有符号差钟 \(d=k-(\theta_{804}-\theta_{724})\gamma_n/(2\pi)\)。复算从两对精确二进有理端点的全带计重 \(N(t)\) 和 Hardy \(Z\) 异号开始。每盒计数差一，异号见证线上的简单零点。分别二分 86 次并在整个区间计算差钟，同时检验 \(k\) 确为最近整数。两枚实际零点的角按绝对值满足 \(0<d_1<d_2<1/24\)。势和曲率计算在 \(M=2\times10^{16}\,\mathrm{GeV}\) 上复用固定的七行场表。[算术输入与固定场表][actual] · [复算][replay]

| 正零点编号 | 最近整数 \(k\) | 精确外侧高度端点 | 有符号差钟（周，约值） |
|---:|---:|---|---:|
| 1665780304 | 5336817 | \(602267490.9375,\ 602267490.953125\) | \(-9.3379535539835912\times10^{-8}\) |
| 2852211511 | 8877903 | \(1001884150.15625,\ 1001884150.1875\) | \(+9.3415232595477075\times10^{-8}\) |

复算先核对有限格上的整数二次型恒等式，再用带盒外界的 Arb 算术在两种正热时和三个角上对照直接热迹与奇偶分解。对实际输入，以 \(u=M^2t\) 在 \(u=\pi\) 切开两种矩 \(\int D(u/M^2)u^{-p}\,du\)，其中 \(p=2,3\)。

- \(u\ge\pi\) 用动量格，保留 \(\|n\|_\infty\le5\)。对两个输入的所有带荷行，\(\sqrt{Q(xe)}<1/200\)。对盒外点，\(\sqrt{Q(n)}\ge1\)，故 \(Q(n+xe)\ge0.99Q(n)\ge0.99\|n\|_\infty^2\)。第 \(j\) 壳有 \(64j^3+16j\le80j^3\) 个点。每角热迹乘 \(u^{-p}\) 后以 \(\pi^{1-p}e^{-0.99\pi j^2}/(p-1)\) 逐点控制积分；两角再乘 2。
- \(0<u\le\pi\) 用绕行格，保留非零的 \((w_1,w_2,w_3,w_4,0)\) 直径至多 8 的代表。直径 \(j\) 的计数为 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\le30j^3\)。两极端坐标到五点均值的平方偏差之和给出 \(Q_*\ge j^2/2\)。相位差绝对值至多为 2。代换 \(y=\pi/u\)，用 \(\int_1^\infty y^p e^{-ay}\,dy=e^{-a}\sum_{\ell=0}^{p} p!/[(p-\ell)!\,a^{\ell+1}]\) 逐壳控制尾积分，其中 \(a=\pi j^2/2\)。在保留的壳上，体质量因子 \(e^{-u(m_i/M)^2}\) 取其全区间包络。其余逐项积分用指数积分或整数阶不完全 Gamma 函数求值。[绕行直径计数的全圆证书][radial-code]

两尾均可用首项和相邻项比的严格上界求和。对 \(p=2,3\)，每复分量的动量尾分别小于 \(2.601\times10^{-45}\)、\(4.139\times10^{-46}\)，绕行尾分别小于 \(2.750\times10^{-54}\)、\(8.822\times10^{-55}\)。复算用相应尺度因子和正重数传播余项，在 \(h=0\) 给出严格区间。

| 量 | Arb 验证区间 |
|---|---:|
| \(\Delta V(0)/\mathrm{GeV}^4\) | \((1.0159715924,\ 1.0159715925)\times10^{49}\) |
| \(\Delta H(0)/\mathrm{GeV}^2\) | \((-9.907278951,\ -9.907278950)\times10^{18}\) |
| \((\partial_h^+\Delta V)(0)/\mathrm{GeV}^2\) | \((-1.182594314,\ -1.182594313)\times10^{18}\) |

## 4. 证据与物理范围

《OMEGA MATH》引用经典分析层的冻结声明 \(\mathtt{D5/S3/Zeros/GRH.riemannHypothesis}\)，它确立经典 ζ 非平凡零点的全局临界线位置。两枚指定编号和差钟区间由上面的有限计数和变号独立确定。奇偶分解、Jacobi 乘积和质量导数是本篇的书面分析。冻结 RH 的库依赖包括 Mathlib，标准公理闭包为 \(\mathtt{Classical.choice}\)、\(\mathtt{Quot.sound}\)、\(\mathtt{propext}\)。[《OMEGA MATH》的证据边界][omega] · [固定修订上的冻结声明][rh]

物理应用使用同一固定形状、尺度、标量场表、零标量背景和最小耦合二次算子。两枚实际输入可以各有自己的味联络，普通味单态标量只读取短线角。若较大绝对角对应的候选在同一总作用中能量不高于另一候选，余下作用在两点的势差必须至多为 \(-\Delta V(h)\)。要令两点的总逆牛顿读数相同，余下作用的读数差须精确补上 \(-\Delta H(h)\)。实际比较还需在共同减除和度量约定下计算原费米塔的味联络基线、相互作用和其余局部项，并检验总作用的驻定与稳定性。全圆径向证书讨论允许改变半径时的一圈模型，这里的角序和质量导数使用固定半径。[原五塔与径向变分][radial] · [固定尺度匹配条件][actual]

## 复算

使用 Python 3.12 和 python-flint 0.9.0，在本文件目录运行。所有严格检查在普通和优化模式均执行。

~~~sh
python3 -B ch39-periodic-scalar-root-theta-order-and-mass-derivative.py
python3 -B -O ch39-periodic-scalar-root-theta-order-and-mass-derivative.py
~~~

[replay]: ch39-periodic-scalar-root-theta-order-and-mass-derivative.py
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[radial-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[jacobi]: https://dlmf.nist.gov/20.5.E3
