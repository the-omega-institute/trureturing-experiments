# 秩五味模型的费米子 Casimir 势把双重态共振置于局部极大

固定原双钟 $z=(x,y)$、内度量、磁通和共同质量标尺。只让新增短磁线对 $M,M^*$ 的两分量平坦味角 $\kappa$ 变化。令 $h=z+\kappa$、$d=x-y$，角均以周为单位。对**每个**固定 $z$，点 $h_0=(1/2,1/2)$ 都是新增费米子一圈势的驻点。周期自旋、未破缺 SM 的五种带荷表示给出如下结果。在 $d_0=1/6$，两份 $L$ 的磁基态恰无质量，但 $h_0$ 是严格局部极大。以 $(1,1)/\sqrt 2,(1,-1)/\sqrt 2$ 为角坐标的单位方向，Hessian 的两个本征值除以 $M_{\rm KK}^4$ 分别在 $(-0.27905,-0.27898)$ 和 $(-0.02329,-0.02322)$。在开相位带 $|d-1/6|<10^{-5}$ 内，只要任一新增 $L$ 的质量低于 $10^{-5}M_{\rm KK}$，该点就有负定 Hessian。因此这一费米子势的极小化不能维持原扩展所需的双重态共振。[秩五扩展及六阶角](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [任务给定的实验仓库快照](https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research)

## 谱、相对固有时与统计因子

设 $e=(1,-1)$。原扩展在两条短磁线上的相位为 $a_{\pm,r}=\pm\epsilon_r h+q_r d e$。其中 $r=(Q,U,D,L,E)$，超荷整数 $q_r=6Y_r=(1,-4,2,-3,6)$，味符号 $\epsilon_r=(+,-,-,+,-)$。同一表示在两条线上的 $q_r$ 相同。各表示的简并 $w_r=(6,3,3,2,1)$ 是 $SU(3)_c$ 与 $SU(2)_L$ 的表示维数乘积。$Q$ 有三个颜色和两个弱权，$L$ 有两个弱权，可选的中性 $N$ 未加入此场表。以下固定原三条味线，其行列式在同一 $z$ 的相对比较中消去。[相位、内手征配对及原三代](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [原短线超荷角色](ch39-hypercharge-from-native-short-flavor-line.md)

零格周期 Gram 及其逆矩阵为
$$
H=\frac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},\qquad
G=H^{-1}=\frac13\begin{pmatrix}4&1\\1&4\end{pmatrix}.
$$
记 $G[v]=v^{\mathsf T}Gv$、$H[k]=k^{\mathsf T}Hk$，磁质量平方步长为 $\beta=\sqrt3/\pi$，质量平方以 $M_{\rm KK}^2$ 为单位。对每条线和每个 $n\in\mathbb Z^2$，有一份磁基态四维 Dirac 模和每层两份正磁激发 Dirac 模。反转磁通保留这一计数。恰在 $n+a=0$ 时，同一磁基态的两个四维 Weyl 分量组成一份无质量 Dirac 模。计一份 Dirac 模的热迹为
$$
\Theta_a(t)=\sum_{n\in\mathbb Z^2} e^{-tG[n+a]},\qquad
K_a(t)=\coth(\beta t/2)\Theta_a(t).
$$
每份四维 Dirac 模给实欧氏有效作用量密度 $-2\int d^4p/(2\pi)^4\,\log(p^2+m^2)$。费米子负号来自 Grassmann 积分，系数 2 来自四分量 Dirac 行列式平方化。Schwinger 表示中的 $\log A-\log B=-\int_0^\infty(ds/s)(e^{-sA}-e^{-sB})$ 反转符号。外部四维高斯积分给 $(4\pi s)^{-2}$。固定参考角 $\kappa_*$ 后，令 $t=sM_{\rm KK}^2$，得到每单位外部四维体积的实势差
$$
V(\kappa;z)-V(\kappa_*;z)
=\frac{M_{\rm KK}^4}{8\pi^2}
 \sum_r w_r\sum_{\sigma=\pm}\int_0^\infty
   \frac{K_{a_{\sigma,r}(\kappa)}(t)-K_{a_{\sigma,r}(\kappa_*)}(t)}{t^3}\,dt.
$$
这一步固定完整质量谱，积分覆盖全部固有时。局部 UV 项由热迹的零 Fourier 模给出，并在同曲率、同标尺的相对比较中消去。加任意只依赖固定背景的常数给同一味角变分。[短磁线 Gram、步长、热迹与 Poisson 归一化](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

## Poisson 展开、一阶与二阶导数

Poisson 公式给 $\Theta_a(t)=(\pi\sqrt{\det H}/t)\sum_{k\in\mathbb Z^2} e^{-\pi^2 H[k]/t} e^{2\pi i k\cdot a}$。设
$$
p_k=\pi^2 H[k],\quad
A_k=\frac{\pi^6}{2}\int_0^\infty t^{-4}\coth(\beta t/2)e^{-p_k/t}\,dt,\quad
S_k(d)=\sum_r w_r\cos\!\big(2\pi q_rd(k_1-k_2)\big),\quad
C=\frac{M_{\rm KK}^4\sqrt{\det H}}{2\pi^7}>0.
$$
对两条线合并余弦后，每个味符号 $\epsilon_r$ 消去。选 $h$ 环面平均为零的相对常数，就有
$$
\begin{aligned}
V(h;d)/C &= \sum_{k\ne0} A_k S_k(d)\cos(2\pi k\cdot h),\\
\nabla_\kappa V(h;d)/C &= -2\pi \sum_{k\ne0} A_k S_k(d) k\sin(2\pi k\cdot h),\\
D_\kappa^2 V(h;d)/(4\pi^2 C) &= -\sum_{k\ne0} A_k S_k(d) kk^{\mathsf T}\cos(2\pi k\cdot h).
\end{aligned}
$$
从第一行减去参考点值即得前节的势差。对固定 $z$，$\partial_\kappa=\partial_h$。若 $2h$ 是整数向量，则 $a_{+,r}\equiv a_{-,r}$ 模整数，两边对 $\kappa$ 的相位导数互为相反数。等价地，每个 Fourier 正弦项都等于零。驻点结论对任意 $d$ 成立，所以覆盖所有双钟输入，包括所有实际零点给出的 $z$。

由 $1\le\coth(\beta t/2)\le 1+2/(\beta t)$ 得到
$$
H[k]^{-3}\le A_k\le H[k]^{-3}+B H[k]^{-4},
\qquad B=\frac{6}{\beta\pi^2},\qquad
H[k]\ge \tfrac35 |k|^2.
$$
势的各项至多按 $|k|^{-6}$ 衰减。在二维格上，对 $h,d$ 至多三阶的逐项导数均绝对一致收敛，故势与 Hessian 穿过 $a=0$ 时连续。固有时形式也给出这一点。UV 端去掉 $k=0$ 后余项指数衰减。IR 端的无质量热迹趋常数，外部权重 $t^{-3}$ 可积。取无质量处附近的一个轻 Dirac 模，其平方质量 $u$ 对相位偏移为二次型。它的非解析项为 $-u^2\log(u/\mu^2)/(16\pi^2)$，对相位的二阶导数趋于零。$t^{-1}$ 型规范阈值积分在这一点的 IR 对数属于另一种可观测量。[规范阈值行列式的固有时权重](ch39-source-clock-gauge-mismatch-light-mode.md#相对固有时行列式)

## 中心点的有限和及余项

在 $d_0=1/6$，$S_k(d_0)$ 随 $k_1-k_2\bmod6$ 依次为 $15,-1,-3,-1,-3,-1$。在 $h_0$ 余弦为 $(-1)^{k_1+k_2}$。两种交换 $k\mapsto-k$、$(k_1,k_2)\mapsto(k_2,k_1)$ 都保留系数。记 $T=D_\kappa^2 V/(4\pi^2 C)$。第二种交换保证两对角元相等，其本征向量为 $u_\pm=(1,\pm1)/\sqrt2$，本征值就是
$$
\lambda_\pm(T)=-\sum_{k\ne0} A_k S_k(d_0)(-1)^{k_1+k_2}(k_1\pm k_2)^2/2.
$$

复算将绕数截在 $\|k\|_\infty\le R=256$，并使用
$$
A_k=\frac1{H[k]^3}+2\pi^6\sum_{j\ge1}
   \left(\frac{j\beta}{p_k}\right)^{3/2}
    K_3\!\left(2\sqrt{p_k j\beta}\right).
$$
这里 $K_3$ 是第二类修正 Bessel 函数。公式来自 $\coth(\beta t/2)=1+2\sum_{j\ge1}e^{-j\beta t}$，逐项积分的核非负。[Bessel 积分表示](https://dlmf.nist.gov/10.32.E10)

令 $c_3=(5/3)^3,\ c_4=B(5/3)^4$。用 $|S_k|\le15$、$\|kk^{\mathsf T}\|_{\rm op}=|k|^2$ 和方形第 $n$ 圈恰有 $8n$ 个绕数，弃去 $\|k\|_\infty>R$ 给下列绝对误差。$s=0$ 用于 $V/C$，$s=2$ 用于 $T$ 的算子范数。
$$
E_s^{\rm wind}
=120\left(\frac{c_3}{(4-s)R^{4-s}}+
           \frac{c_4}{(6-s)R^{6-s}}\right).
$$
每个保留绕数只加 $1\le j\le J_k$，其中 $J_k=\lceil64/H[k]\rceil-1$。余下的磁热迹为 $2e^{-(J_k+1)\beta t}/(1-e^{-\beta t})$。用
$$
\frac1{1-e^{-\beta t}}\le 1+\frac1{\beta t},\qquad
\frac{p_k}{2t}+(J_k+1)\beta t
   \ge\sqrt{2p_k(J_k+1)\beta}
$$
把指数包络提出。余下的 $t$ 积分给 $0\le A_k-A_k^{(J_k)}\le 16e^{-\sqrt{128\pi^2\beta}}\big(H[k]^{-3}+B H[k]^{-4}\big)$。再按方形圈求和，以 $\zeta(v)\le1+1/(v-1)$ 包住全部保留绕数的误差，得到
$$
E_s^{\rm mag}
=1920e^{-\sqrt{128\pi^2\beta}}
 \left[c_3\left(1+\frac1{4-s}\right)+c_4\left(1+\frac1{6-s}\right)\right].
$$

128 位 Arb 运算加上述两个误差，给中心点以下严格区间。物理列使用 $4\pi^2 C/M_{\rm KK}^4=2\sqrt{3/5}/\pi^5$。

| 方向 | $\lambda(T)$ | $\lambda(D_\kappa^2V)/M_{\rm KK}^4$ |
|---|---:|---:|
| $u_+$ | $(-55.119,-55.109)$ | $(-0.27905,-0.27898)$ |
| $u_-$ | $(-4.599,-4.589)$ | $(-0.02329,-0.02322)$ |

中心点在零平均约定下有 $35.3293263<V/C<35.3293267$。两条曲率严格为负，且梯度精确为零，因此中心点为严格局部极大。[区间复算](ch39-casimir-stationary-short-line-resonance.py)

## 开相位带与轻双重态

由上面的绕数包络和同一个方形计数，$\sum_{k\ne0}A_k|k|^3\le 8(2c_3+4c_4/3)$。一方面 $|S_k|\le15$，另一方面 $\sum_r w_r|q_r|=36$。用余弦的 Lipschitz 界、$|k_1-k_2|\le\sqrt2 |k|$，得到
$$
\|T(h,d)-T(h_0,d_0)\|_{\rm op}
\le 2\pi\sqrt2\left(15\|h-h_0\|_\infty+36|d-d_0|\right)8(2c_3+4c_4/3).
$$
在 $|d-d_0|<10^{-5}$、$\|h-h_0\|_\infty<4\cdot10^{-5}$ 内，上界小于 $1.41$，故 $\lambda_{\max}(T)<-3.17$。因此 $h_0$ 对该开带里的每个固定双钟仍是严格局部极大，整个所给角盒没有局部极小。

对一条新增短线，$L$ 的无质量点为 $h\equiv\pm3d e$ 模整周，两份同时无质量的充要条件是 $6d\in\mathbb Z$ 且 $h$ 等于其中任一个同余类。在 $d_0$ 这两个类都等于 $h_0$，其余 $Q,U,D,E$ 在两条线上均有隙。在 $|d-d_0|<10^{-5}$ 内，两个无质量点各自距 $h_0$ 的环面无穷范数至多 $3|d-d_0|$。若任一 $L$ 有 $m_L/M_{\rm KK}<10^{-5}$，由 $G\succeq I$ 及磁激发下界 $\beta>1/2$，该模在磁基态，且 $h$ 距对应无质量点不到 $10^{-5}$。所以它必处于负定曲率角盒。原扩展的相位盒满足 $|d-d_0|\le 2\cdot10^{-15}$，其规定的两份轻模都低于 $9.2\cdot10^{-13}M_{\rm KK}$，属于此排除范围。在 $z=(1/3,1/6)$ 正好有 $\kappa=h_0-z=(1/6,1/3)$。偏离该双钟后，驻点跟随 $\kappa=h_0-z$。这条驻点分支给费米子势的极大，原先固定六阶角的阈值见证依然需要独立的稳定机制。[原扩展的相位盒、质量窗与阈值见证](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

经典曲率项和指定的可缩 Wilson 方格沿这族平坦扭转恒定。固定 SM 联络与度量时，味中性的纯 SM 一圈规范算子也对 $\kappa$ 恒定。味规范场的非对角分量可读两条线的相对味和乐，完整味规范及 ghost 行列式、其他带味场和更高圈项需要各自计算。量子物质也可能改变原钟、通量背景、度量或共同能标的驻点，以及应力条件。上述负定性只裁定固定背景和指定开带中的五种费米子一圈变分。原书 §33.9 的规范与电弱尺度、非微扰手征三代、味与质子定则、洛伦兹引力和暗能量四问均开放。[经典作用的适用范围](ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

在本目录用已有的 Python 和 python-flint 运行下列命令。程序核对秩五源文、源复算和短线谱证书的 SHA-256，调用原证书的精确通量与相位检查，并分别给出两个计算余项和整个开盒的 Hessian 上界。[复算程序](ch39-casimir-stationary-short-line-resonance.py)

~~~sh
python3 -B ch39-casimir-stationary-short-line-resonance.py
~~~
