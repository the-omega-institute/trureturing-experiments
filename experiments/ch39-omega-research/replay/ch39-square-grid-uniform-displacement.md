# 首个素数平方项在冻结计数格上的统一位移界

取 $T=32768$，左端 $a=16384$，右端 $b=98304$，格距 $\Delta=1/16$。在全部 $m=1310720$ 个左格点上比较原 $\{2,3,5\}$ 计数和只加 $4=2^2$ 后的计数。两列的未舍入函数在整个实区间 $[a,b]$ 上严格递增，并且
$$
\pi F_0'(t)>\frac{20887}{10000}>2,\qquad
\pi F_1'(t)>\frac{17421}{10000}>0.
$$
任意绝对编号 $n$ 的两种反演高度相差至多 $2\Delta=1/8$，两种方向都达到这个界。第一次达到绝对最大位移的是 $n=17922$，从 $262354/16$ 降到 $262352/16$。第五批有 539 个编号的高度移动，由 544 个不同的格点各跨过一个绝对编号阈值产生。本文给出书面证明和有限复算。四个原研究问题仍开放。[原三素数格](https://github.com/the-omega-institute/trureturing-experiments/blob/a78b2baf1e8052a65ae0be9ef50c340d350a79b4/experiments/ch39-omega-research/replay/ch39-rational-prime-grid-height-block.md) · [平方格](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-prime-square-count-grid.md) · [原四问](https://github.com/the-omega-institute/trureturing-experiments/blob/9b17ba79a54606b9af5e225d10475dd8d7f4fd91/experiments/ch39-omega-research/README.md)

## 未舍入函数的导数

令 $z=1/4+it/2$、$y=t/2$，$\vartheta(t)=\Im\log\Gamma(z)-y\log\pi$，其中 $\log\Gamma$ 在右半平面解析，在正实轴取实值。记
$$
F_0(t)=1+\frac{\vartheta(t)}{\pi}
       -\frac1\pi\sum_{p=2,3,5}\frac{\sin(t\log p)}{\sqrt p},
\qquad
F_1(t)=F_0(t)-\frac{\sin(t\log4)}{4\pi}.
$$
由链式法则，$2\vartheta'(t)=\Re\psi(z)-\log\pi$，其中 $\psi=(\log\Gamma)'$。在右半平面把 digamma 的 Stirling 展开截在 $\log z-1/(2z)$，首个省略项的模是 $1/(12|z|^2)$。复数余项界的因子 $\sec^3(\arg z/2)$ 小于 $2\sqrt2<3$。又 $\Re(1/(2z))=1/(8|z|^2)$，$\log|z|\ge\log y$，所以
$$
\vartheta'(t)>
\tfrac12\log(y/\pi)-\frac{3}{16y^2}
\ge \tfrac12\log(8192/\pi)-\frac{3}{16\cdot8192^2}.
$$
此推导事实上供应 $t\ge a$ 的两条导数下界。[DLMF 5.11.2 与 §5.11(ii)](https://dlmf.nist.gov/5.11)

用 $\pi<22/7$ 得 $\log(8192/\pi)>11\log2+\log(14/11)$。这个圆周率上界也由正积分 $\int_0^1 x^4(1-x)^4/(1+x^2)\,dx=22/7-\pi$ 给出。对每个有理数 $v>1$，设 $r=(v-1)/(v+1)$，定义
$$
L(v)=2\sum_{k=0}^{15}\frac{r^{2k+1}}{2k+1},
\qquad U(v)=L(v)+\frac{2r^{33}}{33(1-r^2)} .
$$
几何级数控制剩余项，给 $L(v)<\log v<U(v)$。以 $s_p=\lfloor\sqrt{p\,2^{32}}\rfloor/2^{16}$ 为 $\sqrt p$ 的下界，则程序用整数、有理数验证
$$
D=\frac{11L(2)+L(14/11)}2-\frac3{16\cdot8192^2}
   -\sum_{p=2,3,5}\frac{U(p)}{s_p}
 >\frac{20887}{10000},\qquad
D-\frac{U(2)}2 >\frac{17421}{10000}.
$$
对各正弦项求导，取 $\cos\le1$，并用 $\log4/4=\log2/2$，得到开头两条严格不等式。

## 两级取整、夹逼和饱和

在 $t_j=a+j\Delta$，$0\le j<m$，令 $Q=2^{20}$，先取 $q_i(j)=\lfloor QF_i(t_j)+1/2\rfloor$，再取 $C_i(j)=\lfloor q_i(j)/Q+1/2\rfloor$。$K_n=Qn-Q/2$ 为整数。对任何整数 $n$ 都有
$$
C_i(j)<n
\ \Longleftrightarrow\ q_i(j)<K_n
\ \Longleftrightarrow\ F_i(t_j)<H_n,\qquad
H_n=n-\tfrac12-\tfrac1{2Q}.
$$
等号恰取 $q_i(j)=K_n$、$C_i(j)=n$，该行不在低于阈值的集合中。因此两次取整合起来等价于 $C_i(j)=\lfloor F_i(t_j)+1/2+1/(2Q)\rfloor$。由于 $|F_1(t)-F_0(t)|\le 1/(4\pi)<1$，每一行满足 $C_1(j)-C_0(j)\in\{-1,0,1\}$。冻结两格原用区间中点生成细码，其 224 位逐行证书使真值的最近细码唯一。这里已重新运行该证书并核对两张整数表的摘要。[公开逐格入口](https://github.com/the-omega-institute/trureturing-experiments/blob/1ce683f2ca267a45df8eba27e957c2f72967a741/experiments/ch39-omega-research/replay/ch39-prime-square-fifth-thousand-forecast.py)

原列每增加 $2\Delta$，函数增量严格大于 $(2/\pi)\cdot2\Delta=1/(4\pi)$。所以在对应格点存在时，
$$
F_0(t_{j-2})<F_1(t_j)<F_0(t_{j+2}).
$$
取整保持次序，故两侧格码可用非严格不等式夹住 $C_1(j)$。令 $k_i(n)=\#\{j:C_i(j)<n\}$。两列非降，所以两个集合恰为前缀 $[0,k_i)$。每个 $0\le j<k_0-2$ 满足 $j+2<k_0$，必在平方列前缀中。若 $j\ge k_0+2$ 且 $j<m$，则 $j-2\ge k_0$，必在平方列前缀外。合起来给
$$
\max(0,k_0-2)\le k_1\le\min(m,k_0+2).
$$
这两端允许空前缀、满前缀和一列先饱和。反演 $h_{i,n}=a+k_i\Delta$ 可以取到右端 $b$，尽管最后一个采样点是 $b-\Delta$。公式中的 $n$ 始终与全局计数比较。

连续反演也能保留更小的位移界。把 $F_i(t)=H_n$ 的唯一解裁在 $[a,b]$，低于 $F_i(a)$ 的阈值返回 $a$，高于 $F_i(b)$ 的阈值返回 $b$，记为 $r_i$。令 $c=20887/10000$。在 $r_1>r_0$ 时，$F_0(r_0)\ge H_n$、$F_1(r_1)\le H_n$，故
$c(r_1-r_0)<\pi(F_0(r_1)-F_0(r_0))\le1/4$。在 $r_1<r_0$ 时交换两端不等号方向，得 $c(r_0-r_1)<\pi(F_0(r_0)-F_0(r_1))\le1/4$。因此 $|r_1-r_0|<2500/20887$。精确格反演是 $h_{i,n}=a+\Delta\lceil(r_i-a)/\Delta\rceil$，严格阈值使恰落在格上的连续解直接返回该格。连续位移上界小于两格，整数上取整后的两格界为锐界。

## 全部编号的有符号移动

两张冻结直方图的计数支撑均从 17905 到 135459，每张共 1310720 行。按 $n$ 递增，分别累加两张直方图的 $C<n$ 桶，再复原有序格码用二分和逐行配对交叉核验。$d_n=k_1(n)-k_0(n)$ 为平方格减原格，单位为一格。

| $d_n$ | 双列未饱和的编号数 | 首枚 | 末枚 |
| ---: | ---: | ---: | ---: |
| −2 | 455 | 17922 | 135421 |
| −1 | 32386 | 17910 | 135455 |
| 0 | 52031 | 17906 | 135459 |
| +1 | 32227 | 17907 | 135458 |
| +2 | 455 | 17965 | 134700 |

两列在 $n\le17905$ 同时返回 $a$，在 $n\ge135460$ 同时返回 $b$。双列未饱和区间恰为 $17906\le n\le135459$，共 117554 枚。首枚未饱和时两个前缀均长 2，末枚未饱和时均长 1310713。首次上移两格的是 $n=17965$，从 $262899/16$ 移至 $262901/16$。使用公开的有理区间计算，在 $n=17922,17965,76290$ 的两列分别认证 $F_i(t_{k_i-1})<H_n<F_i(t_{k_i})$，与直方图的三个见证一致。[有理区间计算入口](https://github.com/the-omega-institute/trureturing-experiments/blob/9b17ba79a54606b9af5e225d10475dd8d7f4fd91/experiments/ch39-omega-research/replay/ch39-omega-square-count-witness.py)

由于同一编号下两个集合是前缀，平方列新纳入的行数是 $\max(d_n,0)$，移出的行数是 $\max(-d_n,0)$。同一阈值不会同时有两种方向，恰有 $|d_n|$ 行改变。由逐行计数差至多 1，每个改变的行 $j$ 恰对应一个跨阈值对 $(j,n)$，且有 $n=\max(C_0(j),C_1(j))$。一个编号可对应两行。全部绝对编号合计有 33137 行纳入、33296 行移出，共 66433 个改变的行。

第五批 $76153\le n\le77152$ 的位移分布为 $-1:268,\ 0:461,\ +1:266,\ +2:5$。因此恰有 $268+266+2\cdot5=544$ 个不同格点各跨一个阈值，按方向为 276 行纳入、268 行移出。第 76290 枚移出 $j=679475$ 一行，原、平方前缀依次长 679476、679475。各列的 1000 个高度码重新编码后与事前冻结摘要一致。[第五批事前冻结](https://github.com/the-omega-institute/trureturing-experiments/blob/1ce683f2ca267a45df8eba27e957c2f72967a741/experiments/ch39-omega-research/replay/ch39-prime-square-fifth-thousand-forecast.md) · [第 76290 枚的独立有理证书](https://github.com/the-omega-institute/trureturing-experiments/blob/9b17ba79a54606b9af5e225d10475dd8d7f4fd91/experiments/ch39-omega-research/replay/ch39-omega-square-count-witness.md)

## 固定物理窗内的稳健判据

固定参考塔、目标塔的生成规则、规范闭窗 $W=[-0.45,-0.40]\times[10^{15},10^{16}]$（第二坐标以 GeV 计）和联合强度门槛 $0.49196$。记 $E\subset\mathbb R$ 为通过某个固定判据的高度集合。规范阳性要求窗内恰一共同根。联合阳性还要求同一谱处的 $J_{\rm Y}$ 严格高于门槛。对任意非空允许高度集合 $I$，稳健阳性的充要条件是 $I\subset E$，稳健阴性的充要条件是 $I\subset E^c$。闭窗边缘的根按原窗纳入，强度恰等于门槛时联合判据为阴性。区间验证可用覆盖 $I$ 的每个小盒证明相同标签。规范阳性需认证根存在、根留在闭窗内且全窗唯一。联合阳性还需 $J_{\rm Y}$ 的统一下界严格超过门槛。全窗排除根可证规范与联合双阴性，统一的 $J_{\rm Y}$ 上界至多为门槛亦可证联合阴性。多个根时规范标签按唯一性定义为阴性。

若事件只依赖固定双钟相位 $\Phi(t)=t(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\bmod 2\pi$，令 $E_\Phi$ 为同一事件在相位环面上的通过集，$V=\max(|\theta_{724}-\theta_{244}|,|\theta_{804}-\theta_{244}|)$。使用弧度和坐标圆周最大距离，$\Phi$ 是 $V$-Lipschitz。若高度 $z$ 的标签已认证，且 $\operatorname{dist}(\Phi(z),\partial E_\Phi)>V\sup_{t\in I}|t-z|$，则 $I$ 内的相位都在同一避开边界的连通区域，标签相同。对闭区间 $I=[L,U]$ 可取中点，使右侧为 $V(U-L)/2$，或使用已有证书的某个 $z\in I$ 并保留相应的两边半径。直接对 $\Phi(I)$ 做全像判定允许接触边界，能处理距离判据不决定的情形。证明规范与联合两项同时恒定时可使用两条边界的并集。[既有逐窗相位条件](https://github.com/the-omega-institute/trureturing-experiments/blob/bdcf4a9d75b1548b711273ffec2453d8c71e75d6/experiments/ch39-omega-research/replay/ch39-rh-capped-prime-grid.md)

本模型 $\theta_d=\arccos(1-d/1734)$，$\theta'_d=1/\sqrt{d(3468-d)}$ 在 $244\le d\le804$ 递减。按五段等距分割，从左端分母向下取整，得到可复算的弧度界
$$
V\le \sum_{i=0}^4\frac{112}{\lfloor\sqrt{(244+112i)(3224-112i)}\rfloor}
=\frac{3823429612429}{7725831794270}<\frac12 .
$$
所以两种预测高度对应的相位距离严格小于 $1/16$ 弧度。对给定编号，可用实际 $|d_n|/16$ 代入距离界。若对两预测中点已有标签证书，则至多需要半个两预测间距的高度半径。规范窗阳性与联合阳性的论证需要使用各自的事件边界。

- **两种预测。** 只比较两点时，认证两点同属 $E$ 或同属 $E^c$ 即可。要求涵盖两点之间每个高度时，需对整个闭区间认证。第 76290 枚两点仅距 $1/16$，规范标签已在本席重新求值，原点阴性，平方点阳性。公开连续根证书将两点间唯一的规范窗穿越定位在 $w=-0.45$。[两点的冻结预测](https://github.com/the-omega-institute/trureturing-experiments/blob/1ce683f2ca267a45df8eba27e957c2f72967a741/experiments/ch39-omega-research/replay/ch39-prime-square-fifth-thousand-forecast.md) · [连续根证书](https://github.com/the-omega-institute/trureturing-experiments/blob/8303859707d9bc5966ec6e2c045934089d88a1d2/experiments/ch39-omega-research/replay/ch39-square-height-gain-decomposition.md)
- **实际零点。** 对同编号实高 $\gamma_n$ 先取得独立端点计数或零点区间，保证 $\gamma_n\in[L_n,U_n]$。要保证真实高度和两预测同标，可对 $[L_n,U_n]\cup\{h_{0,n},h_{1,n}\}$ 验证，也可取包含这三者的闭区间作连续检验。由预测差界只能推出对任意真实高度 $z$，两种绝对误差之差的绝对值不超过 $1/8$。若 $h_1\ne h_0$，新预测更近当且仅当 $(h_1-h_0)(2z-h_0-h_1)>0$。对此仿射式在允许区间的两端验严格符号即可证明整区改善或恶化。第 76290 枚实高约为 $58851.426410307438$，在两预测之间的闭区间之外，实际规范标签重新求值为阴性，公开联合标签也为阴性。[实际零点与原标签](https://github.com/the-omega-institute/trureturing-experiments/blob/605cdc5a9c99d4bd1525660672190e5e030f8ce4/experiments/ch39-omega-research/replay/ch39-prime-square-fifth-thousand-verification.md)
- **任意谱读数。** 得到标量读数 $R(t)$ 的变化上界需要已证的谱包围或连续模。例如给定同一尺寸厄米族 $A(\Phi)$，若 $\|A(\Phi)-A(\Psi)\|_{\rm op}\le L_A\,d(\Phi,\Psi)$，Weyl 不等式给任一按序、带重数的特征值变化至多 $L_A V|t-s|$。对阈值读数还需把整个值区间落在同侧，严格门槛按端点规则处理。任意谱函数可以跳跃。取一维 $A(t)=[t]$ 和 $R(t)=\mathbf1_{\{t\ge c\}}$，相距任意小的两高度跨过 $c$ 时读数相差 1。若要求所有 Borel 谱函数的迹读数都相等，充要条件是两个有限谱的带重数计数测度相等，单点指示函数可分辨任意一个重数差。统一高度界的适用对象是上述两张冻结计数格。

## 固定输入与复算

查重范围是实验仓公开提交 $9b17ba79a54606b9af5e225d10475dd8d7f4fd91$ 的研究图谱、近平方格的文件与历史，以及公开主分支 $9ccccd063854e436d8148b175cf4084dd50922a0$ 上的相关路径。事前记录含第五批分布，误差分解含同批逐号误差和一个连续窗穿越，单枚证书只覆盖 $n=76290$。既有 RH 投影工作含一般相位距离判据。本文新增整个固定窗口的导数、两格锐界、全号完整分布和逐行跨号计数。

在 replay 目录以 Python 3.10 或更新版本运行。复算脚本读取同目录的两份冻结 Markdown，核对输入散列，解压桶计数并分别用前缀、二分和逐行比较复核。脚本全程只用标准库及整数、有理数。第二条独立使用 Arb，在 python-flint 0.9.0 下验证了 2621440 个细码的严格舍入，并返回与两份冻结报告一致的整数表 SHA-256。后两条分别核验三个编号的严格阈值包围与第 76290 枚的原规范闭窗三点判定。

~~~sh
python3 -I -S -B ch39-square-grid-uniform-displacement.py
python3 -B ch39-prime-square-fifth-thousand-forecast.py --rebuild-grid
python3 -S -B - <<'PY'
from fractions import Fraction
from importlib import import_module

witness = import_module("ch39-omega-square-count-witness")
for n, prefixes in ((17922, (210, 208)), (17965, (755, 757)), (76290, (679476, 679475))):
    threshold = n - Fraction(1, 2) - Fraction(1, 2*witness.Q)
    for column, prefix in enumerate(prefixes):
        for j, sign in ((prefix-1, -1), (prefix, 1)):
            t = witness.START + Fraction(j, witness.STEP_DEN)
            poly = sum(witness.WEIGHTS[p]*witness.sin_interval(t*witness.LOGS[p])
                       for p in witness.WEIGHTS)
            if column:
                poly += witness.sin_interval(t*witness.LOGS[4])/4
            assert (sign*(1 + (witness.theta(t)-poly)/witness.PI - threshold)).lo > 0
PY
python3 -B - <<'PY'
from importlib import import_module
from flint import acb, arb, ctx

ctx.prec = 192
n = 76290
z = acb.zeta_zero(n)
actual_code = 71147008908570953276590435452
assert z.real == arb(1)/2
assert (z.imag*2**80 + arb(1)/2).floor().unique_fmpz() == actual_code
solver = import_module("ch39-decoded-catalog-gauge-first-hit-census")
solver.initialize_worker()
for code, expected in ((941620 << 76, False), (941619 << 76, True), (actual_code, False)):
    assert solver.precise_case((n, code)) == (n, expected)
PY
~~~

| 内容 | SHA-256 |
| --- | --- |
| 原直方图报告 | af62ef130a210ecfdef2fb753e341a4244dda6e5154cfbfa761bacc10a329484 |
| 平方直方图报告 | 826a7d4eb4c5c27a120f7afbcc7e4bb2bf84e93ed1d318a47ccc5e0151e6a356 |
| 原整数计数逐行 ASCII + LF | 0f5400462e8074164cda669ed14789766413843ccf13eb8c0eefa653e24cc311 |
| 平方整数计数逐行 ASCII + LF | 8e359a6d38872e26c39fa327d7f18777dbf1a56050366cf6cb5a715193c02dfc |
| 未饱和各行 $n,k_0,k_1,d_n$，无表头，ASCII 制表符分隔与 LF | c837b83fc8108c886431cd9c038f4f1ca698a8bcb468ae0a414e4152ff1ce776 |
| 复算程序 | 60cd2488a9a19f6c4c20cb42af819f2a08a157bd967e3621a337bb0d02406b85 |
| 复算 JSON stdout（含一个末尾 LF） | 4887e26c9dc833aae22f7d1d38b20f33e5d41aea204346d6f37b28b641aeced6 |
