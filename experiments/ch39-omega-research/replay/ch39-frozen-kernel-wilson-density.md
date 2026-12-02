# 固定双素数味核与原 Wilson 闭窗的计重密度

中支 $(29,443)$ 的五项味闭盒与原 Wilson 差钟闭窗在实际正 $\zeta$ 零点编号上的联合自然密度约为 $8.5996807841456\times10^{-15}$。低支 $(31,389)$ 约为 $6.0436075619322\times10^{-15}$。两个数都相对于全部正高度非平凡零点，按解析重数计。原首返证书分别扫到第 $9{,}246{,}927{,}185$ 和 $17{,}407{,}131{,}733$ 枚为止。本页复用那两组固定核和原闭窗，求的是全列的极限比例，并给出其倒数和按指定高度换算的 Haar 体积。[原首返证书][first] · [固定核相位证书][arcs]

## 有限有理包围

| 支路 | 素数对 | $10^9\lvert d\rvert$ 原闭窗 | 密度 $D$ 的有理包围，乘 $10^{-30}$ | $D^{-1}$ 的有理包围，乘 $10^{-3}$ | $N(10^{10})D$ 的有理包围，乘 $10^{-21}$ |
| --- | --- | --- | --- | --- | --- |
| 中 | $(29,443)$ | $[6.812,6.816]$ | $[8599680784145604,8599680784145621]$ | $[116283385988419579,116283385988419809]$ | $[276309105053061599,276309105053062144]$ |
| 低 | $(31,389)$ | $[2.210,2.222]$ | $[6043607561932133,6043607561932186]$ | $[165464085772023990,165464085772025437]$ | $[194182067758610603,194182067758612301]$ |

复算给出 $N(10^{10})=32{,}130{,}158{,}315$。末列约为 $0.000276309105053062$ 和 $0.000194182067758611$，表示把极限 Haar 体积乘以这个严格计重的零点总数。该换算没有认证有限联合命中数、首返编号、随机保证或高能规范流的精确交会。事实上两支已证首返的编号均小于 $N(10^{10})$，所以在该高度内各至少有一枚实际角窗与味盒联合见证。固定频率的极限本身未提供足以控制如此窄闭窗的有限高度误差。[有理复算][code] · [逐点首返与全带计数][first]

## 实际零点的联合极限

设 $\gamma_n$ 为按正高度和解析重数编号的非平凡零点。原角取 $\theta_s=\arccos(1-s/1734)$，令 $\alpha=\theta_{724}-\theta_{244}$，$\beta=\theta_{724}-\theta_{804}<0$。在 $\mathbb R/\mathbb Z$ 上的首钟、差钟和每支的相对素数相位为

$$
u_n=\frac{\alpha\gamma_n}{2\pi}\pmod 1,\qquad
d_n=\frac{\beta\gamma_n}{2\pi}\pmod 1,\qquad
f_n=-\frac{\gamma_n\log(q/p)}{2\pi}\pmod 1 .
$$

$d_n$ 取 $[-1/2,1/2)$ 中的代表，与首返中的 $k-v\gamma_n$ 相同。$f_n$ 取 $[0,1)$ 中的代表，对应原味核的有号相位 $\phi=2\pi f_n$。整数指标 $(h,j,\ell)$ 的 Weyl 字符是 $\exp(2\pi i(hu_n+jd_n+\ell f_n))=\exp(i\lambda\gamma_n)$，其中

$$
\lambda=h\alpha+j\beta-\ell\log(q/p).
$$

三个钟的定义都含 $2\pi$，字符的 $2\pi$ 与分母抵消。对任意 $(j,\ell)\ne(0,0)$，$\lambda$ 在 $h=0$ 时非零。若 $\ell=0$，由 $\beta\ne0$ 即得。若 $\ell\ne0$ 且假定为零，则对 $R=(q/p)^\ell\in\mathbb Q_{>0}\setminus\{1\}$ 有 $R^i=e^{ij\beta}$，左边以实对数定义。Gelfond–Schneider 定理给出其超越性，因 $R$ 是异于 $0,1$ 的代数数，$i$ 是代数无理数。右边是代数数，因为每个 $e^{i\theta_s}$ 的实部是有理数、虚部是正的代数平方根。清分母后同一论证排除 $\beta$ 与 $\log(q/p)$ 的任意非平凡有理线性关系。若同时保留首钟，$\ell\ne0$ 时右边改为代数数 $e^{i(h\alpha+j\beta)}$，$\ell=0$ 时沿用原双钟非零字符证明。这一步适用任意整数频率，所用超越性是外部定理。Omega Math 口径下的有限有理读数在下节单独复算。[双钟与素数相位的逐字符证明][clocks] · [Gelfond–Schneider 定理][gs]

对每个固定非零 $\lambda$ 取 $x=e^{|\lambda|}>1$。冻结声明 `riemannHypothesis` 给出 $\rho=1/2+i\gamma_n$，使 Landau 和的 $x^\rho/\sqrt{x}$ 化为 $e^{i|\lambda|\gamma_n}$，负频取共轭。固定 $x$ 的主项为 $-T\Lambda(x)/(2\pi\sqrt x)$，余项为 $O_x(\log T)$。由 $N(T)\sim T\log T/(2\pi)$，归一化后每个非平凡字符均趋于零。高度截断与编号截断最多相差一个同高重数块，Riemann–von Mangoldt 计数给出这块为 $O(\log T)$。Weyl 判据于是给出乘积 Haar 极限。每个闭窗的边界零测，故高度和编号两种截断给出同一个自然密度。[冻结 RH][rh] · [Landau 式 (1.1)][landau] · [计重与截断][clocks]

## 从半角有理弧到体积

原五项条件为下型质量平方差比 $\rho$ 与四项 1 TeV CKM 读数。在每个固定核上，它们共同给出一条相位闭弧 $F$。用 $\phi=2\arctan s$ 将首象限的有理半角弧转为这一相位。取原证书的有理内弧 $[a_{\rm in},b_{\rm in}]$ 与外弧 $[a_{\rm out},b_{\rm out}]$。将同一图中任一 $[a,b]$ 的转数宽度写成

$$
L(a,b)=\frac{\arctan b-\arctan a}{\pi}
=\frac{1}{\pi}\arctan\!\left(\frac{b-a}{1+ab}\right).
$$

令真弧两个半角端点为 $a_*,b_*$。写 $[A,B]$ 为原 $|d|$ 闭窗（周数），$I=[-B,-A]\cup[A,B]$。两段的总长为 $2(B-A)$，中支为 $8\times10^{-12}$，低支为 $24\times10^{-12}$。精确自然密度为

$$
D=2(B-A)L(a_*,b_*),\qquad
0<2(B-A)L(a_{\rm in},b_{\rm in})\le D\le 2(B-A)L(a_{\rm out},b_{\rm out}).
$$

复算以有理交错级数的第 8、9 个部分和夹住 $\arctan((b-a)/(1+ab))$。Machin 公式 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 配合第 26、27 个部分和给出有理的 $\pi$ 内外界。用内弧分子下界除以 $\pi$ 上界，再用外弧分子上界除以 $\pi$ 下界，得到严格正密度包围。将区间先取倒数后反转端点，并按表中单位向外取整。表中两支数值各来自自身相位弧与两段差钟的乘积，每支只计一次五项味盒。[原有理半角端点][arcs] · [区间数据][numbers]

若再限定首钟，对每个事先固定且边界零测的首钟集合 $K$，三项同时命中在全列中的自然密度为 $|K|D$。若 $|K|>0$，相对于满足 $u_n\in K$ 的子列的条件密度仍为 $D$。例如取已用的稳定闭集 $K=[1/50,12/25]\cup[13/25,49/50]$，长度为 $23/25$，要求每枚命中的首钟离两道壁均至少 $1/50$ 周。加入该门后，以全列为分母，密度分别在 $10^{-30}[7911706321413955,7911706321413972]$ 和 $10^{-30}[5560118956977562,5560118956977612]$。每个这样的固定正长度门与每支固定闭盒都有任意高的命中编号。此量词不涵盖随截止高度改变或收缩的门，也不给出统一起算高度。[既有稳定闭集][stable] · [加入稳定门的倒数与体积换算][numbers]

若两组核在同一编号读取同一个 $d_n$，则两支事件的交集为空。因为 $2.222\times10^{-9}<6.812\times10^{-9}$，单个 $|d_n|$ 无法进入两支原闭窗。两支素数相位即使服从联合 Haar 分布，共享的规范角仍给出严格零联合密度。

## 模型使用范围与复算

两支规范能标固定为 $t=\log(\mu/1\,\mathrm{TeV})=26.6508$ 与 $26.62457383$。这里的规范角事件是原 Wilson 容差窗。已有的高能流容差证书逐点覆盖所列见证及其顶输入带。若要将整盒用于高能流，需在该支的完整首钟和差钟子盒上对 $\Delta$ 作统一估计。两个独立规范差在同一尺度严格为零、由共同作用选出固定核和半周角并证明真空稳定，仍需独立动力学输入。密度倒数只表示长期全列比例的倒数。[原规范流与顶带][gauge] · [统一问题研究图谱][map]

在 `replay/` 或公开复算包解压目录运行。Python 3.12 的 `Fraction` 负责有理包围，python-flint 0.9.0 的 192 位 Arb 只复算 $N(10^{10})$。

~~~sh
python3 -B ch39-frozen-kernel-wilson-density.py > recomputed.json
cmp ch39-frozen-kernel-wilson-density.json recomputed.json
~~~

[可执行复算][code] · [机器结果][numbers] · [复算包](../ch39-omega-math-replay.zip)

[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ff70a2da119e9c95b06c1204c4a1255dffbf408/experiments/ch39-omega-research/replay/ch39-frozen-natural-coherent-kernel-first-return.md
[arcs]: https://github.com/the-omega-institute/trureturing-experiments/blob/111349981505983fde8a7d32141ce15d60f774c8/experiments/ch39-omega-research/replay/ch39-frozen-two-prime-ckm-phase-arcs.md
[clocks]: ch39-two-clocks-prime-phases.md
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[landau]: https://arxiv.org/pdf/math/0405459v2
[stable]: ch39-extended-stable-compact-density-with-two-physical-zeros.md
[gauge]: ch39-three-scale-reflected-zero-pairs.md
[map]: ../README.md#统一问题研究图谱
[code]: ch39-frozen-kernel-wilson-density.py
[numbers]: ch39-frozen-kernel-wilson-density.json
