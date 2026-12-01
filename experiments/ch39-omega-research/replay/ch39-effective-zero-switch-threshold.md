# 实际零点相邻标签翻转的显式起算高度

沿用固定实验的双钟与原闭窗。$G$ 表示原十九站壳、固定第 35 枚参考塔和十二份目标塔的两圈规范流在 $w\in[-0.45,-0.40]$、$\mu/\mathrm{GeV}\in[10^{15},10^{16}]$ 恰有一组交点。$Y$ 还要求原右手零动量源的等权强度 $J>0.49196$，并按原定义排除 Wilson 核奇异相位。令 $\gamma_n$ 为按重数排列的 $\zeta$ 非平凡零点的正纵坐标。对每个 $E\in\{G,Y\}$，令 $F_E^{ab}(T)$ 数所有满足 $T\le\gamma_n\le\gamma_{n+1}\le2T$、且两端标签依次为 $a,b$ 的相邻编号对。相位和事件定义与公开翻转证明一致。[固定翻转定理](https://github.com/the-omega-institute/trureturing-experiments/blob/fda89090c61dd3dce3bdffcafc4ea95814accad6/experiments/ch39-omega-research/replay/ch39-zero-label-switch-count.md)

取 $T_0=2^{2^{34850}}$。由经典 RH 和下述固定全盒证书，对**每个实数** $T\ge T_0$、每个事件 $E$，有

$$
F_E^{01}(T)\ge \frac{T}{50000},\qquad
F_E^{10}(T)\ge \frac{T}{50000},\qquad
F_E^{01}(T)+F_E^{10}(T)\ge\frac{T}{25000}.
$$

证明使用 Simonič 的 RH 界。书库引用了经典 RH 的冻结定理 `D5/S3/Zeros/GRH.riemannHypothesis`。本证明的有限阈值由书面推导和精确算术证书给出。[经典 RH 冻结登记](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 正、负、正全盒与严格子窗

写 $\theta_d=\arccos(1-d/1734)$、$v=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$、$x(t)=tv\bmod 2\pi$。固定 $t_1=\gamma_{48067}$、$t_2=\gamma_{48068}$、$\Delta=t_2-t_1$。公开区间证书在以 $x(t_1),x(t_2)$ 为中心、坐标半宽 $\rho=3/500$ 的闭方盒上证明标签同为 $1$，在以 $x((t_1+t_2)/2)$ 为中心的同宽闭方盒上证明规范窗无根，故两个标签同为 $0$。同反号保持连续弧谱与等权强度，反号的三盒具有相同标签。沿正时间用两个起点 $p_+=x(t_1)$ 和 $p_-=-x(t_2)$，精确偏移 $0,\Delta/2,\Delta$ 便分别到达两条正、负、正序列。[两正盒、反号对称与强度证书](ch39-adjacent-phase-density-lower-six-boxes.md) · [中点全盒排除](ch39-joint-density-lag-endpoints.py)

取 $q=1/3$、$h=1/4000$、$r=29/5000$、$A=163/500$。令 $B_\pm$ 为以 $p_\pm$ 为中心、坐标半宽 $r$ 的闭方盒。证书用固定高度表的二进包围重算

$$
0.32611<\Delta<0.32612,\qquad \|v\|_\infty<47/100,\qquad
\operatorname{dist}_{\mathbb T}(p_{+,1},p_{-,1})>0.016 .
$$

因此 $B_+$、$B_-$ 不交。若 $x(qj)\in B_+\cup B_-$，则在三个闭子窗

$$
[qj-h,qj+h],\quad [qj+A/2-h,qj+A/2+h],\quad [qj+A-h,qj+A+h]
$$

上，两个事件的标签依次恒为 $1,0,1$。每个窗内的相位到相应证书盒中心的最大坐标距离至多 $r+(47/100)(h+|\Delta-A|)<\rho-0.00002$。中间窗的偏移误差至多 $|\Delta-A|/2$，第一个窗的偏移误差为零。$2h<A/2$ 保证同轮三窗不交，$A+2h<q$ 保证整轮高度段不交。

计入完整落在 $[T,2T]$ 内的轮次。其候选整数 $j$ 组成闭区间 $[(T+h)/q,(2T-A-h)/q]$ 中的连续整数块。长度为 $L$ 的闭区间至少含 $L-1$ 个整数。于是候选数 $N>3T-2\ge(2999/1000)T$，最后一步用 $T\ge2000$。只有起相位落入 $B_+\cup B_-$ 的候选轮次用于数翻转。

## 有理步长的频率下界

令 $d$ 依次为 $244,724,804$，以及

$$
\alpha_d=\frac{1734-d+\sqrt{-d(3468-d)}}{1734}=e^{i\theta_d}.
$$

三个正根号因子 $d(3468-d)$ 依次分解为 $4^2(2\cdot13\cdot31\cdot61)$、$28^2(2\cdot7\cdot181)$、$12^2(2\cdot3\cdot37\cdot67)$。负平方类独立，由独占素因子 $13,7,3$ 可逐个核对。三个平方根生成的分裂域 $K$ 的 Galois 群嵌入三维符号群。若像为真子群，必有一个非平凡乘积字符在像上恒为 $1$，对应的平方根乘积就会是有理数，与平方类独立矛盾。故 $[K:\mathbb Q]=8$，各自变号把相应 $\alpha_d$ 换成 $\alpha_d^{-1}$。它们的每个共轭都在单位圆上，且 $\alpha_d+\alpha_d^{-1}=2-d/867$ 为非整数有理数。单位根及其倒数都是代数整数，故各 $\alpha_d$ 均非单位根。

对任一正有理步长 $a/b$ 和非零 $k=(k_1,k_2)\in\mathbb Z^2$ 写 $z=e^{i(a/b)k\cdot v}$。则

$$
z^b=\alpha_{724}^{ak_1}\alpha_{804}^{ak_2}\alpha_{244}^{-a(k_1+k_2)}.
$$

若 $z^b=1$，分别反转 $724,804$ 的根号再除以原等式，会得到 $\alpha_{724}^{2ak_1}=\alpha_{804}^{2ak_2}=1$，迫使 $k=0$。置 $D=1734^{a(|k_1|+|k_2|+|k_1+k_2|)}$。两种转子 $\alpha_d^{\pm1}$ 乘以 $1734$ 都有代数整数分子，所以 $D(1-z^b)$ 是非零代数整数。其范数为非零整数，其余七个共轭中各有 $|1-\sigma(z^b)|\le2$。由范数乘积和 $|1-z^b|\le b|1-z|$ 得

$$
|1-z|\ge\frac{1}{b\,2^7D^8}.
$$

固定 $a=1,b=3$，若 $0<\|k\|_\infty\le H$，则 $D\le1734^{4H}$，因此 $|1-z|>2^{-(9+352H)}$，其中 $1734<2^{11}$、$3\cdot2^7<2^9$。从任意整数 $j_0$ 和任意初相 $p$ 开始，对连续 $N$ 项等比求和给出

$$
\left|\frac1N\sum_{j=j_0}^{j_0+N-1}e^{ik\cdot(p+qjv)}\right|
\le \frac{2}{N|1-z|}
< \frac{2^{10+352H}}{N}.
$$

## 有限带宽给出回返比例

在圆周取归一化 Haar 测度 $dx/(2\pi)$。取 $m=2^{55}$、$H=m-1$，使用 Fejér 核

$$
K_m(u)=\frac1m\left|\sum_{\ell=0}^{m-1}e^{i\ell u}\right|^2.
$$

它非负，有频率 $|k|\le H$，且积分为一。取内半宽 $s=579/100000$、$\delta=r-s=1/100000$，令 $f={\bf1}_{[-s,s]}*K_m$，其中卷积使用归一化 Haar 测度。于是 $0\le f\le1$，平均为 $s/\pi$，带宽仍为 $H$。若 $u$ 到零的圆周距离至少为 $\delta$，等比和及 $\sin(|u|/2)\ge |u|/\pi$（取主值 $|u|\le\pi$）给出 $K_m(u)\le\pi^2/(m\delta^2)$。若 $x$ 到零的圆周距离至少为 $r$，则卷积每一项的核自变量到零至少为 $\delta$，故

$$
f(x)\le \frac{\pi s}{m\delta^2}<\varepsilon,\qquad
\varepsilon=\frac{(22/7)s}{m\delta^2}.
$$

对每个起点 $p_\pm$，$\prod_{i=1}^2 f(x_i-p_{\pm,i})-\varepsilon$ 逐点不超过相应盒的指示函数。盒外至少有一项小于 $\varepsilon$，另一项至多为一。盒内乘积至多为一。把两个多项式相加，记为 $P(x)$。方盒不交，故 $P\le{\bf1}_{B_+\cup B_-}$。$P$ 的零频系数为 $2((s/\pi)^2-\varepsilon)$，非零系数模至多为 $2$，因为每个被平移的乘积函数值在 $[0,1]$ 内。最多有 $(2H+1)^2-1<2^{112}$ 个非零模式。前节的等比和界将 $P$ 在任意这样的连续块上的平均与其零频系数之差控制在

$$
\frac{2^{123+352H}}{N}.
$$

所以 $N\ge 2^{150+352H}$ 时，该差小于 $2^{-27}$，命中比例大于

$$
\beta=2\left((s/(22/7))^2-\varepsilon\right)-2^{-27}.
$$

证书算得 $150+352H=12682136550675316534<2^{64}$。对 $T\ge T_0$，由 $N>T\ge T_0\ge 2^{150+352H}$ 得到所需样本数。命中轮次数大于 $(2999/1000)\beta T$，精确系数为

$$
\frac{2999}{1000}\beta
=\frac{47272994572375841870189}{2328215871815680000000000000}
>0.0000203043>\frac{1}{50000}.
$$

## 每个子窗都有实际零点

对非跳点 $t>0$ 有精确计数式 $N_\zeta(t)=M(t)+S(t)$，其中 $M(t)=1+\vartheta(t)/\pi$，$\vartheta(t)=\operatorname{Im}\log\Gamma(1/4+it/2)-(t/2)\log\pi$，对数分支从实轴连续延拓。正零点按重数计。Simonič 推论 1 在 RH 下对 $t>2\pi$ 给 $|S(t)|\le(24/25)\log t/\log\log t$。在跳点用非跳点的两侧极限，余项界连续，因此仍控制每一侧。[精确计数式，Brent–Platt–Trudgian，引理 2 证明](https://arxiv.org/pdf/2009.13791v1) · [Simonič，推论 1](https://arxiv.org/pdf/2010.13307v2)

令 $y=t/2$、$a=1/4$、$g(u)=(u+a)/((u+a)^2+y^2)$。Digamma 级数和 $\lim_{n\to\infty}(1+1/2+\cdots+1/n-\log n)=\gamma$ 给出

$$
\operatorname{Re}\psi(a+iy)
=\lim_{n\to\infty}\left(\log n-\sum_{j=0}^{n-1}g(j)\right).
$$

在每个单位段上，$|g(j)-\int_j^{j+1}g(u)\,du|\le\int_j^{j+1}|g'(u)|\,du$。函数 $g$ 至多先增后减，最大值不超过 $1/(2y)$，且趋于零，故全变差不超过 $1/y$。积分有原函数 $\frac12\log((u+a)^2+y^2)$。由此

$$
\operatorname{Re}\psi(a+iy)\ge\tfrac12\log(a^2+y^2)-1/y\ge\log(t/2)-2/t .
$$

因而对 $t\in[T,2T]$ 且 $T\ge2000$，

$$
M'(t)\ge\frac{\log t-\log(2\pi)-2/t}{2\pi}
>\frac{\log T-4}{2\pi}.
$$

末式用 $\pi<4$ 与 $1/2<\log2<1$。该推导只用 Digamma 级数与积分比较。[DLMF 5.7.6](https://dlmf.nist.gov/5.7.E6)

取 $B=34850$。由 $\log 2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ 的头三项得 $\log 2>693/1000>1/2$，而 $\log 2<1$ 来自 $\log 2=\int_1^2 dx/x$。于是 $\log\log 2>-1$，并且对于 $T\ge2^{2^B}$，

$$
\log T>2^{B-1}\ge10000,\qquad
\log\log T>B(693/1000)-1>24150 .
$$

对任一子窗 $[u,w]\subset[T,2T]$，$w-u=2h=1/2000$。其开区间零点数为 $N_\zeta(w-)-N_\zeta(u+)$。对端点 $t$ 用 $\log t\le\log T+\log2<(10001/10000)\log T$，且 $\log\log t\ge\log\log T$。从主项增量减去两端误差后，零点数严格大于

$$
\left(\frac{17493}{220000000}-\frac{10001}{125781250}\right)\log T
=\frac{457}{177100000000}\log T>0.
$$

第一系数是 $(1/2000)(1-4/10000)/(2(22/7))$，第二系数是 $2(24/25)(10001/10000)/24150$。因此每个窗内部有零点，也覆盖端点恰好是跳点的情形。

## 从三枚零点到两次相邻翻转

在每次命中轮的三个子窗中各取一枚实际零点。按编号严格递增，两个事件的标签序列均为 $1,0,1$。从第一个编号到第二个编号必有一对相邻编号作 $1\to0$，第二个到第三个必有一对作 $0\to1$。同高重复编号的相位和标签相同。两段编号对的集合不交，不同轮的整轮高度段也不交。所取的相邻对两端都在 $[T,2T]$。将回返比例给出的命中下界分别用于两个方向得到开头结论。

## 复算范围

在公开实验的 replay 目录运行以下命令。

~~~sh
python3 -B ch39-effective-zero-switch-threshold.py
~~~

Python 标准库证书读取已认证高度表 `ch39-prime-two-zero-heights.u96be`，SHA-256 为 `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef`。用半角式和交错 arctan 级数，从有理端点重算角速度和圆周距离。用 Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 包围 $\pi$。两个级数均用第 40 和第 41 项结束的部分和夹逼。恒等式可用正切加减公式核对，$4\arctan(1/5)-\arctan(1/239)$ 位于 $(0,\pi/2)$ 且正切为一。证书还检查转子分解、误差系数、方向系数和两层幂的指数比较。$T_0$、Weyl 样本门槛和共轭分离界以符号幂表示，可用有限整数运算比较。证明无需展开 $T_0$、枚举傅里叶模式或搜索高处零点。

原全盒标签由固定提交的区间脚本用 Arb/FLINT 和 NumPy 复算。标准库脚本以这些全盒标签、零点高度证书和 Simonič 的文献定理为输入，检查新证明所用的有限算术。下载的 Simonič v2 PDF 的 SHA-256 为 `c215ee0d12cb616dfae568a56d795ad94a804d5b62583887603ee904642754e5`。[原正盒复算](ch39-adjacent-phase-density-lower-six-boxes.py) · [原中点复算](ch39-joint-density-lag-endpoints.py) · [原高度编号证书](ch39-consecutive-actual-gauge-48067.md)

在固定提交 `fda89090c61dd3dce3bdffcafc4ea95814accad6` 的 replay 目录分别复算原几何、标签盒及有限目录计数。

~~~sh
python3 -B ch39-zero-label-switch-count.py --geometry
python3 -B ch39-adjacent-phase-density-lower-six-boxes.py
python3 -B ch39-joint-density-lag-endpoints.py
~~~

公开第五批（编号 76153 至 77152）在 999 个批内相邻对中测得 $G$ 与 $Y$ 各 12 次翻转，每个方向各 6 次。该批高度远低于 $T_0$。这里得到的是逐高度窗的保证，方向通量的极限、最小起算高度以及原四问仍待确定。[第五批原始位图](ch39-prime-square-fifth-thousand-verification.md) · [第五批相邻计数](ch39-zero-label-switch-count.md)
