# 不相交根方向上周期标量热迹的全半周排序

给定 \(z>0\)，在 \(A_{N-1}=\{n\in\mathbb Z^N:\sum_i n_i=0\}\) 中选 \(k\) 条互不相交的坐标对，每对分别移位 \(x_j,-x_j\)。热迹在每个 \(x_j\in[0,1/2]\) 上严格下降，其余根角可同时固定在任意半周位置。改用 \(y_j=1+\cos(2\pi x_j)\) 后，热迹的任意阶混合偏导在闭盒 \([0,2]^k\) 上均严格为正。原 \(A_4\) 两档标量场表由此在差钟 \(0\le |d|\le1/12\) 上有逐热时排序。此前的单根奇偶分解证明覆盖每个带荷角的四分之一周。[四分之一周证明与质量导数][quarter] · [直接格和与常数项复算][replay]

## 常数项和 Jacobi 乘积

令 \(\sigma=(x_1,-x_1,\ldots,x_k,-x_k,0,\ldots,0)\) 并定义
\[
 \Theta(z,\mathbf x)=\sum_{n\in A_{N-1}} e^{-z|n+\sigma|^2},\qquad
 S_{z,x}(\phi)=\sum_{n\in\mathbb Z}e^{-z(n+x)^2}e^{in\phi},\qquad
 \theta_z=S_{z,0}.
\]
绝对收敛允许逐项取总坐标和为零的常数项。换指标 \(n\mapsto -n\) 给出 \(S_{z,-x}(\phi)=\overline{S_{z,x}(\phi)}\)，故
\[
 \Theta(z,\mathbf x)=\frac1{2\pi}\int_{-\pi}^{\pi}
       \theta_z(\phi)^{N-2k}\prod_{j=1}^k |S_{z,x_j}(\phi)|^2\,d\phi .
\]
用傅里叶核 \(e^{-2\pi i\ell u}\) 对 \(e^{-zu^2}e^{iu\phi}\) 作 Poisson 求和，得到
\[
 S_{z,x}(\phi)=\sqrt{\pi/z}\,e^{-ix\phi}
      \sum_{\ell\in\mathbb Z}e^{-(\phi-2\pi\ell)^2/(4z)}e^{2\pi i\ell x}.
\]
在 \(x=0\) 时右侧为正高斯和，故 \(\theta_z(\phi)>0\)。置 \(\rho=e^{-\pi^2/z}\)、\(v=\phi/(2\pi)\)，则这列高斯权是 \(\rho^{(\ell-v)^2}\)。提取 \(\rho^{v^2}\)，对剩余的 \(\sum_\ell \rho^{\ell^2}(\rho^{-2v}e^{2\pi i x})^\ell\) 应用 Jacobi 三重积。取模平方得到
\[
 |S_{z,x}(\phi)|^2
   = C_z(v)\prod_{m\ge1}
      \bigl((1-a_m)^2+2a_m y\bigr)
      \bigl((1-b_m)^2+2b_m y\bigr),\qquad y=1+\cos(2\pi x),
\]
\[
 C_z(v)=\frac{\pi}{z}\rho^{2v^2}\prod_{m\ge1}(1-\rho^{2m})^2>0,\qquad
 a_m=\rho^{2m-1-2v},\quad b_m=\rho^{2m-1+2v}.
\]
[Jacobi 三重积][jacobi]

固定 \(z\)。对 \(|v|\le1/2\)，\(0<a_m,b_m\le\rho^{2m-2}\)，而因子 \((1-r)^2+2r y\) 与 \(1\) 的差是 \(2r(y-1)+r^2\)。在任意有界复 \(y\) 圆盘上，这些差的绝对值可用与 \(v\) 无关的可求和几何界控制。有限乘积在紧集上一致收敛，整函数极限及各阶导数由 Cauchy 公式局部一致收敛。有限个根角的乘积同样成立，故可对积分逐阶求偏导。

对实 \(y_j\ge0\)，每个截断积的任意混合偏导都是非负项的和。严格性可以在 \(|v|<1/2\) 内逐点看出。对多重指标 \(\alpha\)，在第 \(j\) 个根角的因子列中固定 \(\alpha_j\) 个不同因子并各取一次导数。在截断积的导数中，这一项给出正斜率乘余下因子。余下的无限乘积严格为正，因为所有因子均正，且与 \(1\) 的偏差绝对可和。于是积分内的偏导在整个开区间为正。对 \(v=\pm1/2\) 的个别零截距，局部一致收敛已保证积分和偏导的连续性。这个论证也覆盖 \(y_j=0\) 和 \(y_j=2\)。

\(y(x)\) 在整个闭半周严格下降，由 \(\partial_{y_j}\Theta>0\) 即得闭区间的严格角序。单个根角换号可交换其坐标对，整数平移可重标格点。故每个实角只通过折叠角 \(\delta(x)=\operatorname{dist}(x,\mathbb Z)\in[0,1/2]\) 进入。对固定的其他角，两根各向外移动给出
\[
 \Theta(x_0,y_0)-\Theta(x_1,y_0)-\Theta(x_0,y_1)+\Theta(x_1,y_1)>0
 \quad (0\le x_0<x_1\le1/2,\;0\le y_0<y_1\le1/2),
\]
这里矩形中的两个自变量都用原角，热时省略。这由余弦变量的正混合偏导在相应矩形上积分得到。

## \(A_4\) 的相反方向变化

映射 \(n\mapsto(n_1,n_2,n_3,n_4,-\sum_{i=1}^4 n_i)\) 的诱导范数是 \(Q=I_4+\mathbf1\mathbf1^{\mathsf T}\)。例如 \((x,-x,y,-y,0)\) 给出两条不相交短根。不同根向相反方向变化时，单靠折叠角一般不能给出所有热时的次序。取 \(A=(0,1/2)\) 与 \(B=(1/3,1/3)\)。两者最小移位平方范数分别为 \(1/2\) 和 \(4/9\)。逐坐标取最近整数即给出这些下界，零格点同时达到各坐标的下界。故在大 \(z\) 时 \(\Theta_B>\Theta_A\)。

小 \(z\) 时用 \(A_4\) 对偶格的首个非零 Poisson 壳。将绕行代表为五元整数列模共同平移，其平方长度 \(Q_*\) 是各坐标相对于平均数的平方偏差之和。直径至少为 \(2\) 时 \(Q_*\ge 2\)。直径为 \(1\) 的代表有 \(r\) 个 \(1\) 和 \(5-r\) 个 \(0\)，故 \(Q_*=r(5-r)/5\)。最短十个向量的 \(Q_*\) 是 \(4/5\)，字符和为 \(2[1+2\cos(2\pi x)+2\cos(2\pi y)]\)。它在 \(A\) 上为 \(2\)，在 \(B\) 上为 \(-2\)。零绕行相同，其余壳的 \(Q_*\ge6/5\)，可用收敛的格高斯和控制。因此在小 \(z\) 时 \(\Theta_A>\Theta_B\)。下表给出有限热时的两种次序。[全圆径向证书的绕行坐标][radial] · [复算][replay]

## 固定尺度的一圈角势

取同一固定 \(A_4\) 形状、\(M=M_{\rm KK}\)、场表和零标量背景。每行是最小耦合、普通周期、味单态标量，体质量平方和重数非负，实标量权重为半个复分量。对近、远两个角配置，要求每个正重数带荷行的每个折叠角满足
\(\delta(q_i d_j^{\rm near})\le\delta(q_i d_j^{\rm far})\)，且至少一项严格。中性场的贡献逐项抵消，包括无质量中性场。整数荷允许共反射 \(\mathbf d\mapsto-\mathbf d\) 或整数平移后的同一反射，所有角度差按同一周期约定读出。原两档场表 \(\max_i|q_i|=6\)，因此同一短根上的 \(0\le d_{\rm near}<d_{\rm far}\le1/12\) 满足这些条件。更远的两点可直接比较各行折叠角。[固定场表与实际差钟][actual]

记 \(\tau>0\) 为有量纲固有时，\(D(\tau)\) 为两配置的含体质量标量热迹之差，取近角减远角，在该偏序下逐点严格为正。对两边所有质量平方共同加 \(h\ge0\)，\(D\) 乘上 \(e^{-h\tau}\)。按四分之一周证明中的同一乘积标架、曲率读数 \(H\) 与相对减除，取远角减近角，得到
\[
 \Delta V(h)=\frac1{16\pi^2}\int_0^\infty e^{-h\tau}D(\tau)\frac{d\tau}{\tau^3}>0,\qquad
 \Delta H(h)=-\frac1{6\pi}\int_0^\infty e^{-h\tau}D(\tau)\frac{d\tau}{\tau^2}<0.
\]
零绕行与角无关，所以角差在紫外指数衰减。红外的 \(D\) 有界，\(h>0\) 时任意阶导数的矩均收敛，于是
\[
 (-1)^j\partial_h^j\Delta V(h)=\frac1{16\pi^2}
   \int_0^\infty \tau^{j-3}e^{-h\tau}D(\tau)\,d\tau>0,\qquad
 \Delta V'(h)=\frac{3}{8\pi}\Delta H(h).
\]
完全单调适用于 \(h>0\)。\(h=0\) 有有限的连续值与一阶右导数，同一等式成立。若所有未抵消的谱有正隙，则各阶右导数也有限。若有正重数无质量零模仅出现在近角，则 \(D(\tau)\) 趋于正数，二阶右导数发散。此处的质量移位是外加同一非负质量平方，\(H\) 是该处方下的诱导系数。[归一化与端点积分证明][quarter]

## Arb 有限复算

在四个自由整数坐标上求带移位的直接格和，再用五个单变量截断 Laurent 多项式的常数项独立计算。第一种方法在四个自由坐标保留 \(|n_i|\le10\)，第五坐标由总和固定。第二种在五个坐标都保留 \(|n_i|\le10\)。对任意 \(|x|\le1/2\)，\(|n|=j\ge1\) 的单项至多为 \(e^{-z(j-1/2)^2}\)。全一维和至多 \(U=1+2e^{-z/4}/(1-e^{-2z})\)，而从 \(j=11\) 起的双侧尾至多 \(T=2e^{-z(10.5)^2}/(1-e^{-22z})\)。丢掉零和约束并按遗漏坐标求并界，两种截断的误差均至多 \(5TU^4\)。程序用 Arb 加入尾界，核对两种包络重叠，并分别验证 12 个严格符号。表中数值为保留位数的显示，脚本输出区间。[独立复算][replay]

| 正差 | \(z\) | 差值约数 |
| --- | ---: | ---: |
| 单根 \(1/3\) 减 \(5/12\) | 1 | \(0.002545534943667012\) |
| 单根 \(5/12\) 减 \(1/2\) | 3 | \(0.03439648906053586\) |
| 两根 \((5/16,3/8)\) 减 \((1/2,7/16)\) | 1 | \(0.005423204426083291\) |
| 同一两根矩形的混合差 | 1 | \(0.00003396261843515238\) |
| \(A\) 减 \(B\) | 1 | \(0.006383619874621768\) |
| \(B\) 减 \(A\) | 20 | \(0.00004711384270451816\) |

在本目录用 Python 3.12 和 python-flint 0.9.0 重放。两种模式均执行严格检查。

~~~sh
python3 -B ch39-full-half-root-theta-order-for-disjoint-wilson-angles.py
python3 -B -O ch39-full-half-root-theta-order-for-disjoint-wilson-angles.py
~~~

## 第 39 章的证据范围

《OMEGA MATH》引用的冻结 RH 声明提供经典 ζ 零点的临界线结论。第 \(1665780304\) 和 \(2852211511\) 枚正零点则各有公开的有限计数、Hardy 变号和稳定差钟区间。后者的绝对差钟更大，且两者都落在这里的角序内，故其标量一圈相对势较高。此角序来自书面分析，Arb 复算的是指定热时和角度的有限例子。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [两枚编号与固定尺度证书][actual]

若后者在共同处方的总势中与前者等能或更低，原费米塔、味联络基线和其余作用项的合计势差必须至多为 \(-\Delta V(h)\)。第 39 章仍需给出同一主作用如何决定物质场表和 Wilson 角，并据此计算总势与允许变分的稳定性。在固定角允许半径变分时，已有全圆径向结果适用于其单独的一圈物质模型。相互作用的角响应与超共形场论归属仍需独立输入。[全圆径向结论及其假设][radial]

[replay]: ch39-full-half-root-theta-order-for-disjoint-wilson-angles.py
[quarter]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e16ff5f23eb6c7a47513689e9a4dc75b665cdba/experiments/ch39-omega-research/replay/ch39-periodic-scalar-root-theta-order-and-mass-derivative.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[jacobi]: https://dlmf.nist.gov/20.5.E3
