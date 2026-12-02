# 固定尺度交点的 Wilson Hessian 在四维超荷和乐环面上有三个负方向

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、原五塔、自旋 \(0011\) 和原 1 TeV 中心输入。取任何在 \(d=1/2\) 达到原有限固有时一圈精确交点的光滑荷三、物理自对偶且保联络 \(C_5\) 等变的 \(SU(2)\) 味联络，保持该联络固定。完整费米子一圈实势在半周严格驻定。沿 \(e=(0,0,1,-1)\) 的原 Wilson 线有严格局部极小，且以周数 \(d\) 为变量有
\[
4.28 < M_{\rm KK}^{-4}\,\frac{d^2 V_F}{d d^2}\bigg|_{d=1/2}<6.10 .
\]
在四个独立平坦超荷和乐方向上，Hessian 的惯性为 \((3\text{ 负},0\text{ 零},1\text{ 正})\)。在整个垂直于 \(e\) 的三维子空间内，曲率严格为负。原线的 \(d=0\) 仍是能量更低的竞争点，因此半周的短线局部极小与先前的两点能差相容。[固定标尺交点][fixed] · [精确交点轻层][mass] · [固定联络势差][energy] · [本次复算][replay]

## 1. 实势、角色与 Hessian 归一化

以 \(b\in\mathbb R^4/\mathbb Z^4\) 表示共同超荷和乐，每个坐标以一周为单位，原线是 \(b=d e\)。设 \(h=e/2\)。自旋角色 \(\sigma=(0,0,1/2,1/2)\) 模整数等于 \(h\)，塔 \(r\) 的总角色为 \(\theta_r=\sigma+q_r b\)。场表按 \(Q,U,D,L,E\) 排列，整数超荷为 \((1,-4,2,-3,6)\)，色与弱重数 \(m_r\) 为 \((6,3,3,2,1)\)。在 \(b=h\) 时，\(Q,L\) 取角色 \(0\)，其余三塔取角色 \(h\)。由此
\[
\sum_{r=Q,L}m_r q_r^2=24,\qquad
\sum_{r=U,D,E}m_r q_r^2=96 .
\]
在五步度量 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\) 下，记 \(q_*(w)=w^{\mathsf T}G_0w\)、\(Q[n]=n^{\mathsf T}G_0^{-1}n\)。[场表与固定标尺][fixed] · [五步度量与势归一化][energy]

负手征热迹 \(K_\theta(\tau)\) 含两份秩二味协变标量热迹，计入每个正 Dirac 层一次。三个正手征零模的 Weyl 质量对所有平坦角色恒为零，且固定味曲率在某点可逆，排除负手征平行零模。这些 Weyl 零模的实势贡献是共同项。外部四维高斯动量积分与 Dirac 行列式给正固有时因子 \(2/(4\pi)^2=1/(8\pi^2)\)。采用同一局部重整化处方，以任一参考 \(b_0\) 相减，
\[
\frac{V_F(b)-V_F(b_0)}{M_{\rm KK}^4}
=\frac{1}{8\pi^2}\int_0^\infty\frac{1}{\tau^3}
\sum_r m_r\bigl(K_{\sigma+q_r b}(\tau)-K_{\sigma+q_r b_0}(\tau)\bigr)\,d\tau .
\]
积分覆盖全部固有时。用于规范交点的有限窗提供谱输入。局部热核项在相减时消去。[Dirac 计数与局部反项][energy] · [轻层计数与固有时窗][mass]

取源势差的覆盖绕行系数 \(a_w\) 和自由系数
\[
k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}\,\exp(-\pi^2q_*(w)/\tau),\qquad
K_\theta(\tau)=\sum_{w\in\mathbb Z^4}a_w(\tau)e^{2\pi i w\cdot\theta}.
\]
平行四元数反酉使 \(a_w\) 为实数，自伴热核给 \(a_{-w}=a_w\)，覆盖半群支配给 \(|a_w|\le 4k_w\)。参考相减去掉 \(w=0\)。对 \(w\ne0\) 有
\[
\int_0^\infty k_w(\tau)\tau^{-3}\,d\tau
=\frac{6}{\sqrt5\,\pi^6 q_*(w)^4}.
\]
因此该 Fourier 级数连同至多二阶的导数在全环面绝对一致收敛。支配和由 \(\sum_{w\ne0}|w|^j q_*(w)^{-4}<\infty\) 给出，其中 \(j\le2\)。在 \(b=h\) 时，两种总角色的正弦逐项为零，故一阶导数在全部四个方向精确为零。[实绕行系数与热核支配][energy] · [半群支配][kato]

令 \(C=12/(\sqrt5\,\pi^6)\in(0.00558,0.00559)\)，用 \(H=(CM_{\rm KK}^4)^{-1}D_b^2 V_F(h)\) 表示无量纲 Hessian。记 \(A_w=24+96(-1)^{w_3-w_4}\)，则
\[
H=-\frac{1}{2C}\sum_{w\ne0}A_w\,ww^{\mathsf T}
\int_0^\infty a_w(\tau)\tau^{-3}\,d\tau,\qquad
H_{\rm flat}=-\sum_{w\ne0}\frac{A_w\,ww^{\mathsf T}}{q_*(w)^4}.
\]
二阶求导带来 \(-(2\pi)^2 q_r^2\)，平坦参照使用 \(a_w=4k_w\)。若把共同全周角坐标换成弧度 \(2\pi b\)，物理 Hessian 乘 \((2\pi)^{-2}\)。以下矩阵比较采用方向度量 \(G_0^{-1}\)，即单位方向满足 \(v^{\mathsf T}G_0^{-1}v=1\)。惯性在坐标改变或任意正定动能度量下相同。

## 2. 平坦参照的三个区间

把 \(w\) 写成整数五元组 \((w_1,w_2,w_3,w_4,0)\) 模去共同平移，取代表 \(X\)。方向 \(v\) 对应 \(Y=(v_1,v_2,v_3,v_4,-\sum v_i)\)。于是 \(w\cdot v=X\cdot Y\)，\(q_*(w)=|X-\overline X\mathbf1|^2\)，\(\|Y\|^2=v^{\mathsf T}G_0^{-1}v\)。绕行奇偶性只依赖第 3、4 位的差。平坦二次型对第 3、4 位交换和剩下三位的排列不变，故在五元组的零和空间分解成三个正交子空间，每个子空间上的二次型是欧氏内积的标量倍数。

| 子空间 | 代表 \(Y\) | 维数 | 平坦费米子特征值 |
| --- | --- | ---: | ---: |
| 短线 | \((0,0,1,-1,0)\) | 1 | \((447,482)\) |
| 第 1、2、5 位零和 | \((1,-1,0,0,0)\) | 2 | \((-653,-619)\) |
| 两组内分别为常数 | \((2,2,-3,-3,2)\) | 1 | \((-364,-330)\) |

有限和取直径 \(\max X_i-\min X_i\le N=12\)。先取最小坐标为零，再按排序的五元组枚举，共 \(1819\) 个非零排列轨道。对排序元组的每对带标签的不同位置，设值为 \(a,b\)，放入第 3、4 位。令总和为 \(S\)，其余三位的和与平方和为 \(S_3,R_3\)。双向放置 \(a,b\)，并枚举剩下三位的 \(3!\) 个次序。三行单位方向二阶矩的五倍分别加
\[
30(a-b)^2,\qquad 10(3 R_3-S_3^2),\qquad 2(2S-5(a+b))^2 .
\]
每组加到奇偶性对应的桶中，再除以各重复值重数的阶乘乘积。径向项只依赖整数 \(5q_*(w)=5\sum_i X_i^2-S^2\)。这样只需对径向桶求区间和。[本次复算][replay]

直径恰为 \(j\ge1\) 的点数是 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\)。由平方范数控制两项极差得 \(q_*(w)\ge j^2/2\)。对每个完整 \(S_5\) 不变径向壳，任一单位方向的二阶矩等于该壳的 \(q_*\) 和除以四。对尾部去掉带符号权并取 \(|A_w|\le120\)，得平坦算子范数尾
\[
\frac{120}{4}\sum_{\mathrm{diam}>N}q_*(w)^{-3}
<30\left(\frac{80}{N^2}+\frac{20}{N^4}\right)<16.70 .
\]
这里用 \(8(20j^{-3}+10j^{-5})\) 控制每个壳的 \(q_*^{-3}\) 和，再取积分尾界。不带权的五位排列对称性只用于自由径向和。[本次复算][replay]

## 3. 适用于每个精确交点的误差界

令 \(\delta_w=4k_w-a_w\) 和 \(D_0(\tau)=\sum_w\delta_w=4\Theta_0(\tau)-K_0(\tau)\)，其中 \(\Theta_0(\tau)=\sum_n e^{-\tau Q[n]}=\sum_w k_w(\tau)\)。覆盖支配给 \(0\le\delta_w\le8k_w\)。对任一单位方向，曲联络与平坦参照的二次型差绝对值由下式控制
\[
\frac{120}{2C}\int_0^\infty \tau^{-3}
\sum_{w\ne0}(v\cdot w)^2\delta_w(\tau)\,d\tau .
\]
三段上界均以这一无量纲 Hessian 为单位。它们对所有方向统一，故也给出 \(G_0^{-1}\) 度量的算子范数界。[覆盖支配与框架][energy]

**短时 \(0<\tau\le a=4/5\)。** 用 \(8k_w\) 控制 \(\delta_w\)，并用径向二阶矩恒等式。令 \(z=\pi^2q_*(w)/a\)，\(\mathcal P(z)=z^3+3z^2+6z+6\)。逐项积分给上界
\[
10\sum_{w\ne0}q_*(w)^{-3}\,e^{-z}\mathcal P(z).
\]
仍用直径 12 的壳。设 \(\beta=\pi^2/a\)，则 \(q^{-3}\mathcal P(\beta q)\) 随 \(q\) 递减。直径 \(j\) 壳另用 \(q\ge j^2/2\) 和点数 \(\le30j^3\)。从 \(J=13\) 起的 \(j^3e^{-\beta j^2/2}\) 项比至多 \(((J+1)/J)^3e^{-\beta(2J+1)/2}\)。几何尾给遗漏贡献 \(<10^{-440}\)。含全部绕行的短时误差 \(<13.50\)。[本次复算][replay]

**中段 \(a\le\tau\le R=10^4\)。** 取秩二味标量算子角色 \(0\) 的单位最低截面 \(\psi\) 和其平行反酉像 \(J\psi\)。两列 \(e^{2\pi i n\cdot x}\psi,e^{2\pi i n\cdot x}J\psi\) 的框架算子是 \(|\psi(x)|^2 I\)。两列各为单位态，每个 \(n\) 的两态能量平均是 \(s+Q[n]\)，其中 \(s=s_1(0)\) 且线性流项互消。对两列用谱 Jensen 不等式，再对全部 \(n\) 求和并计入两份自旋，给 \(K_0(\tau)\ge4 e^{-s\tau}\Theta_0(\tau)/\sup|\psi|^2\)。半群支配在时间 \(5\) 给 \(\sup|\psi|^2\le e^{10s}\Theta_0(10)\)。源交点证书给
\[
s< s_+=5.01785655107748777295103\times10^{-7},\qquad
\varepsilon=e^{10s_+}\Theta_0(10)-1<5.060\times10^{-6}.
\]
由 \(1-e^{-s\tau}\le s\tau\) 得 \(D_0(\tau)\le4\Theta_0(\tau)(\varepsilon+s_+\tau)\)。[源框架证明][energy] · [交点轻层复算][mass-script]

Cauchy–Schwarz 给
\[
\sum_{w\ne0} (v\cdot w)^2\delta_w
\le \sqrt{D_0(\tau)\sum_{w\ne0} 8 k_w(v\cdot w)^4} .
\]
因为 \((v\cdot w)^2\le q_*(w)\)，用一次径向二阶矩恒等式，根号内第二个因子至多 \(2\sum_w q_*^2 k_w\)。用 \(z^2e^{-z/2}\le16e^{-2}\) 及 \(k_w(2\tau)\) 的归一化，得到
\[
2\sum_w q_*^2 k_w
\le 128 e^{-2}(\tau/\pi^2)^2\Theta_0(2\tau).
\]
因此中段被
\[
\frac{120}{2C}\frac{\sqrt{512}\,e^{-1}}{\pi^2}\int_a^R
\tau^{-2}\sqrt{\Theta_0(\tau)\Theta_0(2\tau)(\varepsilon+s_+\tau)}\,d\tau
\]
控制。按 \(65/64\) 的倍率分段，最后一段截到 \(R\)。每段对两个 \(\Theta_0\) 取左端上界，对 \(\varepsilon+s_+\tau\) 取右端，再精确积分 \(\tau^{-2}\)。对时间 \(\ge 10\) 使用 \(\Theta_0(10)\)，其余时间用源动量壳 \(\max|n_i|\le8\) 加高斯余项。所用动量尾小于 \(5.2\times10^{-24}\)。所得中段误差 \(<49.62\)。[动量壳与几何尾][window] · [本次复算][replay]

**长时 \(\tau\ge R\)。** 直接使用 \(8k_w\) 与径向二阶矩，给 \(\sum (v\cdot w)^2\delta_w\le2\sum q_* k_w\)。对自由高斯展开求导，
\[
\sum q_* k_w=\frac{\tau}{\pi^2}\bigl(2\Theta_0(\tau)+\tau\Theta_0'(\tau)\bigr)
\le \frac{2\tau}{\pi^2}\Theta_0(10).
\]
其中 \(\Theta_0'\le0\) 来自动量表示。积分给长时误差 \(<0.436\)。三段合计严格小于 \(64\)。这项估计用到精确交点的轻层上界，对符合假设的每个联络分别成立。[本次复算][replay]

## 4. 惯性与附加 Higgs 项

在 \(G_0^{-1}\) 度量下，由有限和、平坦尾和曲联络误差直接得到下表。每行范围约束相应子空间内每个单位方向的 \(v^{\mathsf T}Hv\)。同一数表也给出按序排列的广义特征值区间，计数来自自伴算子的极小极大原理和统一范数误差。

| 子空间 | 费米子 \(H\) | 广义特征值个数 |
| --- | ---: | ---: |
| 短线 | \((383,546)\) | 1 |
| 第 1、2、5 位零和 | \((-717,-555)\) | 2 |
| 两组内分别为常数 | \((-428,-266)\) | 1 |

后两行所张成的整个三维空间严格为负，因为平坦参照在该空间的最大特征值加上统一误差仍小于零。该空间在原周期坐标中为 \(v_3=v_4\)，与 \(e\) 垂直。例如 \((1,-1,0,0)\) 的曲率除以 \(CM_{\rm KK}^4\) 在 \((-1434,-1110)\) 内。短线的 \(e^{\mathsf T}G_0^{-1}e=2\)，直接从有限和及误差得到 \(767<e^{\mathsf T}He<1091\)。两种符号和恰好四个独立方向给出所述惯性，且允许实际 Hessian 有交叉项。[本次复算][replay]

若另纳入周期、味单态、\(q_H=3\) 的零体质量复弱双重态，其总角色在半周为 \(h\)。四个实分量的高斯对数行列式给固有时因子 \(-1/(8\pi^2)\)。同样减去参考角后，附加 Hessian 的精确级数为
\[
\frac{D_b^2 V_H(h)}{CM_{\rm KK}^4}
=\frac94\sum_{w\ne0}\frac{(-1)^{w_3-w_4}ww^{\mathsf T}}{q_*(w)^4}.
\]
其三个子空间按表中顺序取值于 \((-18,-16)\)、\((8,10)\)、\((1,3)\)。平坦尾的同一估计给标量算子范数尾 \(<0.314\)。标量一阶导数也逐项为零，加入该项后短线仍为严格局部极小，且 \(v_3=v_4\) 上仍严格为负。此项按原费米子交点背景评估，交点条件仍取原五塔场表。[周期体标量][higgs] · [本次复算][replay]

算术取样原来约束 \(u=x,d=x-y\)，其中 \(u\) 决定味联络。这里固定 \(u\)，并把共同超荷和乐作为连续变分参数。把这些方向纳入实际零点真空的动力学，还需要给出允许的变分和真空选择。研究结论属于固定背景的一圈实势，原章四个第一性原理问题仍为 \(0/4\)。[固定尺度与实际零点逼近][fixed] · [《量子计算的几何直觉》§33.9][book] · [《OMEGA 统一》§15.3][omega]

## 5. 复算

在本目录运行命令。脚本核对固定势差源和其谱证书依赖的 SHA-256，重跑交点轻层区间和源谱隙证书，再以单线程 256 位 Arb 验证和乐 Hessian 的有限和及余项。方向矩用整数和有理数算到径向分桶为止。绕行展开、框架不等式和惯性转移依据上述书面证明。[本次复算][replay]

~~~sh
python3 -B ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.py
~~~

实测 Python 3.12.13、python-flint 0.9.0。退出码为 0，标准错误为空。含末行换行的标准输出为 1914 字节，SHA-256 为 `ad175775f6a0dce0b9385af08810431c3038014399cf13129d25fe812b20cd02`。

[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/7a09d7d46f49a319378f27a5b498c11fb7bd0f89/experiments/ch39-omega-research/replay/ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[mass-script]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.py
[window]: ch39-uniform-collision-gauge-window-on-interior.py
[kato]: https://doi.org/10.4310/jdg/1214435380
[higgs]: ch39-self-dual-flat-flavor-bulk-higgs-crossing.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.py
