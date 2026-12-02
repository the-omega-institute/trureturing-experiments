# 周期标量零角模型在每个显式移动窗的实际零点下界

固定 15f70e86a 的周期标量谱、自旋 $0011$、原五座 Dirac 塔、1 TeV 中心输入、共同 KK 标尺与原一圈有限匹配处方。令 $A_W(B)$ 是闭窗 $[B-W,B+W]$ 中满足稳定首钟和千分之一规范匹配的正非平凡 $\zeta$ 零点数，按解析重数计。对每个实数 $B\ge\exp(10^{17})$，取

$$
 L=10^{14},\qquad h=\exp(2\cdot10^{13}),\qquad W=10^{19}h .
$$

则 $A_W(B)>h\log B/(8L)>0$。证明实际给出同样多的计重编号，其 $\Delta<0.00097712$，三支逆耦合都大于 $28.60931$，在各自的固定味联络上，短线角相对零角的势能损失小于 $2.522625\times10^{-26}M_{\rm KK}^4$。零角是该固定联络的四维 Wilson 势唯一全局极小。零点的临界线定位来自冻结的经典 RH 定理，本窗下界及其模型推论为书面证明与有限常数复算。[书库 #5520][book] · [原固定模型][model] · [小角匹配和势差][tolerance] · [中央零角唯一性][unique] · [OMEGA MATH 的 RH 输入][omega] · [冻结声明][rh]

## 1. 有限三角权

设 $\theta_D=\arccos(1-D/1734)$，$a=(\theta_{724}-\theta_{244})/(2\pi)$，$v=(\theta_{804}-\theta_{724})/(2\pi)>0$。以周为单位，$u(t)=at\bmod1$，$d(t)=-vt\bmod1$，后者取最短有号代表。原相邻步对 Serre 族在且仅在 $u\notin\tfrac12\mathbb Z$ 时光滑斜率稳定。[原时钟及稳定域][tolerance] · [全实圈稳定性][stability]

写 $e(x)=\exp(2\pi i x)$，$a_j=(L-|j|)_+$，$P(d)=\sum_j a_j e(jd)$，$Q(d)=|P(d)|^2$，$r=4/10^{27}$。取实权

$$
 H(u,d)=\sin^2(2\pi u)\,[r-(1-\cos(2\pi d))]\,Q(d).
$$

由 $1-\cos(2\pi d)=2\sin^2(\pi|d|)$ 在 $|d|\in[0,1/2]$ 上单调，以及 $2\sin^2(\pi\cdot1.55\times10^{-14})>r$，$H>0$ 保证 $|d|<1.55\times10^{-14}$ 和 $u\notin\tfrac12\mathbb Z$。始终有 $H\le r L^4=40L^2$。将这些相位代入原模型的小角谱匹配界与相对能量界。$\Delta$ 度量逆耦合极差，$h,W,B$ 均与无量纲的 $\zeta$ 纵坐标同尺度，势差另以 $M_{\rm KK}^4$ 计。[原有限物理窗][tolerance] · [原费米子相对势 dd3e074][fermion]

有限和给出 $\sum_j a_j=L^2$，$\sum_j a_j^2=L(2L^2+1)/3$，$\sum_j(a_{j+1}-a_j)^2=2L$。中间一式来自 $L^2+2\sum_{k=1}^{L-1}k^2$。二阶差分 $\Delta^2 a_j=a_{j-1}-2a_j+a_{j+1}$ 在 $-L,0,L$ 的非零值为 $1,-2,1$，故其绝对和为 $4$。因此 $(1-\cos(2\pi d))P(d)$ 的 Fourier 系数绝对和为 $2$。与 $\overline P$ 卷积给出 $(1-\cos(2\pi d))Q(d)$ 的系数绝对和至多 $2L^2$，常系数为 $\sum_j a_j^2-\sum_j a_j a_{j+1}=L$。

展开 $H=\sum_{j,\ell}c_{j,\ell}e(jd+\ell u)$，其中 $|j|\le2L$，$\ell=0,\pm2$。$\sin^2(2\pi u)$ 的系数绝对和为一。$8\cdot10^{27}H$ 的各 Fourier 系数为整数。归一 Haar 测度的常系数与 Fourier 系数绝对和满足

$$
 c_0=\frac{rL(2L^2+1)/3-L}{2}>\frac{77}{6}L,\qquad
 M_H:=\sum_{j,\ell}|c_{j,\ell}|\le rL^4+2L^2=42L^2,\qquad
 M_H/c_0<3.5L.
$$

取角频率 $\lambda_{j,\ell}=2\pi(-jv+\ell a)$，于是 $e(jd(t)+\ell u(t))=\exp(i\lambda_{j,\ell}t)$。外向区间给 $0.055<2\pi v<0.056$，$0.412<2\pi a<0.413$，$14.80<2a/v<14.81$。有 $\ell=\pm2$ 时，$\operatorname{dist}(2a/v,\mathbb Z)>0.19$。有 $\ell=0,j\ne0$ 时，$|\lambda|\ge2\pi v$。故除了 $(j,\ell)=(0,0)$，均有 $0.01<|\lambda|<1.2\cdot10^{13}$。这条分离只需核对一个比值。[外向复算][replay]

## 2. 每条字符的显式公式

令 $f(t)=(\sin((t-B)/h)/((t-B)/h))^2$，以连续延拓定义 $f(B)=1$。取变换 $\widehat{g}(s)=\int_{\mathbb R}g(t)e^{-ist}\,dt$。正弦商来自两个等宽矩形的 Fourier 卷积，因此

$$
 \widehat f(s)=\pi h\,e^{-iBs}(1-h|s|/2)_+,\qquad \int_{\mathbb R} f(t)\,dt=\pi h .
$$

对 $g(t)=f(t)e^{i\lambda t}$ 有 $\widehat g(s)=\widehat f(s-\lambda)$。$g$ 是整函数，在任何固定水平条带有 $O((1+|\Re t|)^{-2})$ 衰减。Guinand–Weil 显式公式适用，等价地可先以 $(g(t)+g(-t))/2$ 取偶部。经典 RH 将求和点化为实纵坐标。计入正负两侧及各自重数，公式在此变换约定下为

$$
\begin{aligned}
 \sum_\gamma g(\gamma)
  ={}&g(i/2)+g(-i/2)
 +\frac1{2\pi}\int_{\mathbb R}g(t)
         [\Re\psi(1/4+it/2)-\log\pi]\,dt\\
 &-\frac1{2\pi}\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
         [\widehat g(\log n)+\widehat g(-\log n)] .
\end{aligned}
$$

两极点系数均为 $1$。偶化时两项 Fourier 读数之和保持不变。因 $c_{-j,-\ell}=\overline{c_{j,\ell}}$，成对字符的零点和及公式右侧对应各项互为共轭。中心平移的 Fourier 相位保留在 $\widehat f$ 中。[Guinand–Weil 公式，Iwaniec–Kowalski §25，式 (25.10)][weil] · [Simonič 的公式出处][simonic]

**素数幂。** 若 $\lambda=0$，$\log 2>2/h$，两支均空。对 $|\lambda|>0.01$，最多一支能落入支撑。该支在正实数 $n$ 上的长度至多 $4h^{-1}\exp(|\lambda|+2/h)<1$，由 $|\lambda|<1.2\cdot10^{13}$ 与 $\log h=2\cdot10^{13}$ 可直接比较指数。因此该支最多含一个整数，允许它是精确或近共振的素数幂。由 $\Lambda(n)\le\log n$ 及 $\sup_{x>0}xe^{-x/2}=2/e$，连同 $1/(2\pi)$ 后，素数项绝对值至多 $h/e<h$。

**Gamma 项。** 对 $z=5/4+it/2$，Euler 求和的首项给 $\psi(z)=\log z-1/(2z)+R(z)$，其中 $|R(z)|\le\tfrac12\int_0^\infty |z+x|^{-2}dx\le2/5$。这是将周期余数 $\{x\}-1/2$ 与 $(z+x)^{-2}$ 积分。加上 $1/(2|z|)\le2/5$，再用递推 $\psi(z-1)=\psi(z)-1/(z-1)$，误差增加至多 $4$。由 $(2+|t|)/4<|z|<2+|t|$，得到 $|\Re\psi(1/4+it/2)-\log(2+|t|)|<7$。[Digamma 的积分表示与递推][digamma]

将 $\log B$ 从 Gamma 括号中提出。因 $\int g=\widehat f(-\lambda)$，其贡献精确为 $\mathbf 1_{\lambda=0}h\log B/2$。在 $|t-B|\le B/2$，比值 $(2+|t|)/B$ 在 $[1/2,2]$，其对数绝对值小于 $2$。在尾部，置 $x=|t-B|\ge B/2$。比值至少为 $2/B$，至多为 $4x/B$，所以对数绝对值至多 $\log B+\log 2+\log(2x/B)$。由 $f(t)\le h^2/x^2$，两边积分总计至多

$$
 \frac{4h^2}{B}(\log B+\log 2+1)\le\frac{8h^2\log B}{B}< h .
$$

最后一步用 $X=\log B\ge10^{17}$，$\log h<X/2$，$Xe^{-X/2}\le8/X$。计入 $|\log\pi|<2$ 和变换因子，Gamma 项余量小于 $6h$。

**极点。** 对 $\pm i/2$，有 $|((\pm i/2)-B)/h|\ge B/h$，$|\sin((\pm i/2-B)/h)|\le e^{1/(2h)}$。两模之和至多 $2(h/B)^2\exp(1/h+|\lambda|/2)<1<h$，由 $\log B\ge10^{17}$ 与频率上界核对。以上逐项给出

$$
 \left|\sum_\gamma g(\gamma)-\mathbf 1_{\lambda=0}\frac{h\log B}{2}\right|<20h.
$$

## 3. 绝对尾界、计数和归一比例

以 $M(t)=\frac{t}{2\pi}(\log(t/(2\pi))-1)+7/8$。Brent、Platt 与 Trudgian 在引理 1 的脚注给出 $|N(t)-M(t)|\le0.28\log t$，适用于 $t\ge2\pi e$。对端点取单侧极限，计数可全含或全排端点重数。对 $x\ge20$，闭单位窗 $[x,x+1]$ 的计数至多 $(1/6+0.56)\log(x+1)$，用 $M'(t)=\log(t/(2\pi))/(2\pi)$ 积分。对 $0\le x<20$，计数至多 $N_+(21)<19$。负高度由共轭反射，跨零的单位窗也包含于 $[-21,21]$。故任意实 $x$ 的闭窗 $[x,x+1]$ 的计数至多 $100\log(2+|x|)$，计入重数和端点。这个界也保证显式公式的零点侧绝对收敛。[BPT，引理 1 脚注及 §2][bpt]

在中心两边各用闭单位窗覆盖 $|\gamma-B|>W$，第 $k\ge0$ 个窗离中心至少 $x_k=W+k$。因 $W<B/2$，有 $3+B+x_k\le 3B(x_k/W)$。每边第 $k$ 窗的 $f$ 权和至多 $100h^2 x_k^{-2}\log(3+B+x_k)$。对 $W\ge1$，积分比较给 $\sum_k x_k^{-2}\le2/W$ 及 $\sum_k x_k^{-2}\log(x_k/W)\le3/W$。第二式可用 $\log y\le\sqrt y$ 对 $y\ge1$ 作上界，再对 $x_k^{-3/2}$ 积分。于是

$$
 \sum_{|\gamma-B|>W} f(\gamma)
 \le\frac{200h^2}{W}[2\log(3B)+3]
 < \frac{800h^2}{W}\log B .
$$

以 $H(t)$ 表示 $H(u(t),d(t))$。全实零点和的主项是 $c_0h\log B/2$，逐字符误差至多 $20h M_H$。用 $|H|\le M_H$ 扣除尾部后得到

$$
 \sum_{|\gamma-B|\le W} f(\gamma)H(\gamma)
 > h\log B\left(\frac{c_0}{2}
             -\frac{20M_H}{\log B}
             -\frac{800M_H}{10^{19}}\right)
 >5Lh\log B .
$$

括号按 $L$ 归一后严格大于 $77/12-840/1000-336/1000>5$。各项实数的符号由 $H$ 决定。删去非正项，余下每项至多 $40L^2$，所以 $H>0$ 的计重数严格大于 $h\log B/(8L)$。由于 $B-W>0$，这些都是正零点；每个解析重数是一个正整数。计数对闭窗端点成立。全窗计重总数至多 $N_+(B+W)-N_-(B-W)\le W\log B$，因为主项差小于 $(2W/5)\log B$，两端余量之和小于 $(3/5)\log B$。所以窗内按计重编号等概率抽取时，达标概率大于 $1/(8\cdot10^{19}L)$。若在全实纵坐标上用 $f(\gamma)$ 权重抽取，窗内正项的总权严格大于 $h\log B/(8L)$，而总权小于 $h\log B/2+20h$，故抽中窗内达标点的概率大于 $1/(5L)$。

## 4. 已公开的计数与物理适用域

同一模型的固定条带有无条件下自然密度 $3.10\times10^{-14}$，这使用全局编号比例。01ed4a21f 在每个充分晚的 $k/v$ 附近给出一段连续实际编号和约 $112.85$ 高度的渐近事件间距，起算高度依赖 $\log\log t_k$ 及渐近误差。原倍高窗结果给随 $1/\log T$ 缩小的二维相位盒。此处的三角权覆盖从明给起点开始的所有实中心，绝对半宽固定，给出同窗已达标编号下界。以左端写成 $[B,B+2W]$ 时，中心 $B+W$ 也满足起始高度要求。同一固定谱的有限前缀排除到高度 $10^8$、计重编号 $248{,}008{,}025$。另一公开的共振盒绝对编号上界基于不同的扩展场表以及双指数起点。[全局比例][tolerance] · [逐事件渐近][events] · [倍高窗][dyadic] · [同模型有限排除][finite-prefix] · [扩展场表的编号上界][ordinal]

此证明使用一次冻结 RH 定理来识别真实非平凡零点与临界线纵坐标。Weil 估计、测度、移动窗计数与模型传递均有上面的书面推导，有限常数由 Arb 与精确有理数复算。$u$ 的稳定性来自标记 Serre 族，角能差来自同一个允许联络。统一作用仍需给出周期场谱、调谐质量和共同的跨联络能量基线。是否有实际零点恰达 $d=0$ 仍未知。[原模型的场表与势差][model] · [精确零角边界][unique] · [跨联络条件][events]

## 复算

在复算目录或公开 ZIP 的解压目录，用 Python 3.12.13、python-flint 0.9.0 分别运行以下两种模式。程序钉定并复用已公开的小角匹配计算，使用 256 位外向区间复算角频率、有限余量及相关常数。高度阈值与宽度用精确指数式表示。两种模式的退出码均为零，标准错误均为空。标准输出各为 1681 字节，SHA-256 为 `4a0c8813c47ce6cefe0e0720fe1236e7200b185fcf6f82b4f907508172ffed9b`。[复算程序][replay] · [公开 ZIP][archive]

~~~sh
python3 -B ch39-periodic-scalars-moving-zero-window.py
python3 -B -O ch39-periodic-scalars-moving-zero-window.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[tolerance]: ch39-periodic-scalars-actual-zero-angle-tolerance.md
[unique]: ch39-periodic-scalars-central-gauge-uniqueness.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[stability]: ch39-adjacent-serre-real-phase-separation.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/commit/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8
[weil]: https://doi.org/10.1090/coll/053
[simonic]: https://arxiv.org/pdf/2010.13307v2
[digamma]: https://dlmf.nist.gov/5.9
[bpt]: https://arxiv.org/pdf/2009.13791
[events]: ch39-periodic-scalars-every-wilson-zero-event.md
[dyadic]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[ordinal]: ch39-actual-resonance-ordinal-bound.md
[replay]: ch39-periodic-scalars-moving-zero-window.py
[archive]: ../ch39-omega-math-replay.zip
[finite-prefix]: ch39-periodic-scalars-hundred-million-height.md
