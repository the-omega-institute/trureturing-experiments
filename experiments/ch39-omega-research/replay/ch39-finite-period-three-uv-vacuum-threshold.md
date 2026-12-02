# 四维相对真空势的有限 A4 周期阈值

对指定最近邻动能，有限内谱接到四维外部的一圈热核后，从周期 $L=3$ 起，两角的相对真空势绝对收敛。周期 $L=2$ 时，第 2852211511 枚与第 1665780304 枚正 ζ 零点给出的七行标量谱有正的对数紫外发散系数，内部 16 模行列式之比仍有限。两角的相对逆牛顿系数从 $L=2$ 起就收敛。以下方向统一取第二枚减第一枚。[复算][replay] · [两枚零点的有限算术证书][ordinals]

## 有限字符与首个角度项

设 $N\ge3,\ L\ge2$。动量标签及单个复分量的物理质量平方为

$$
 A_{N-1}(L)=\{n\in(\mathbb Z/L)^N:\ \textstyle\sum_i n_i=0\},
 \qquad
 \lambda_{n,\delta}=h+c\sum_{i=1}^N
 \left[2-2\cos\!\left(\frac{2\pi(n_i+\delta_i)}L\right)\right].
$$

这里 $h\ge0,\ c>0$，两角比较时保持相同的 $h,c$，且用满足 $\sum_i\delta_i=0$ 的实数提升。写 $K_\delta(t)=\sum_n e^{-t\lambda_{n,\delta}}$、$M_k(\delta)=\sum_n\lambda_{n,\delta}^k$。每个迹各有 $L^{N-1}$ 个谱值，含重数。

用 $a=h+2Nc$ 表示常数项，展开 $\lambda_{n,\delta}^k$。每个非恒定因子贡献一项 $-c\,e^{\pm2\pi i(n_j+\delta_j)/L}$。生成的整数频率 $\nu$ 满足 $\|\nu\|_1\le k$。在标签群中取 $n_N=-\sum_{j<N}n_j$，对每个自由坐标 $n_j$ 作有限几何和。归一化平均等于 1 当且仅当 $\nu_j\equiv\nu_N\pmod L$ 对每个 $j<N$ 成立，其余全为 0。这个条件也适用于合数 $L$。若所有 $\nu_i$ 在整数中相等，则扭转相位为 1。若其中一对不等，存活要求它们相差至少 $L$，所以 $\|\nu\|_1\ge L$。因此 $M_k$ 在 $k<L$ 与角度无关。

当 $k=L$ 且有一对整数坐标不等时，这一对的绝对值之和必须恰为 $L$，其余坐标为 0。由于 $N\ge3$，共同模 $L$ 剩余类为 0，故有且仅有 $\nu=\pm Le_j$ 这一类角度相关频率。每个这样的展开项都由同一个方向连续走 $L$ 步产生，系数为 $(-c)^L$。因此

$$
 \Delta M_L=2L^{N-1}(-c)^L
  \sum_j\big[\cos(2\pi\delta_{2j})-\cos(2\pi\delta_{1j})\big],
 \qquad \Delta M_k=0\quad(0\le k<L).
$$

把 $K_i=K_{\delta_i}$ 在零处展开，置 $K_1-K_2=A_Lt^L+O(t^{L+1})$，得到

$$
 A_L=\frac{2L^{N-1}c^L}{L!}
 \sum_j\big[\cos(2\pi\delta_{1j})-\cos(2\pi\delta_{2j})\big].
$$

对单根 $\delta_i=(qd_i,-qd_i,0,\ldots,0)$，若 $0<|qd_1|<|qd_2|<1/2$，两项余弦差相同且严格为正。两端点本身允许用于 UV 公式。若两处余弦和相等，首项消失，即使 $L=2$，真空差也收敛。对这条单根，$|qd|$ 经整周及反号折叠后相等的两点完全等谱，整周改变可用标签平移吸收，反号可用坐标互换吸收。

## 四维热核与有限对数式

外部取四维欧氏平坦背景。每个复标量的一圈迹对数为一个实标量的两倍，按单位外部体积计。四维高斯积分给出 $(4\pi t)^{-2}$。逆牛顿读数采用最小耦合标量热核的 $\mathcal R\,t/6$ 项，以欧氏曲率作用系数 $-H\mathcal R/(16\pi)$ 定义 $H$。两种读数的同截断相对式为

$$
 \Delta V=\frac1{16\pi^2}\int_0^\infty\frac{K_1(t)-K_2(t)}{t^3}\,dt,
 \qquad
 \Delta H=\frac1{6\pi}\int_0^\infty\frac{K_2(t)-K_1(t)}{t^2}\,dt
$$

在积分收敛时取原式。分量重数直接乘入 $K_i$。取 $L=2$ 且 $A_2\ne0$，真空项从 $t=\epsilon$ 起积分为 $A_2\log(t_0/\epsilon)/(16\pi^2)+O(1)$，其中 $t_0>0$ 为固定参考固有时。周期 $L\ge3$ 时真空被积式在零处是 $O(t^{L-3})$。逆牛顿被积式在 $L\ge2$ 时为 $O(t^{L-2})$。这些是固定 $N,L,h,c$ 的零截断结论。正质量平方使大 $t$ 端指数衰减。若某谱值恰为零，大 $t$ 端仍由 $t^{-3}$ 或 $t^{-2}$ 控制，给各谱值加同一正移量并令移量趋零，支配收敛给出下面对数式的端点延拓 $0^p\log0=0$，内部对数行列式则要求无零模。

设 $D=K_1-K_2$。在上述各自的收敛域，分部积分两次给出 $\int_0^\infty D/t^3=\frac12\int_0^\infty D''/t$，一次给出 $-\int_0^\infty D/t^2=-\int_0^\infty D'/t$。边界项由相等迹矩和大 $t$ 端控制。在每个分子中用相等的 $M_2$ 或 $M_1$ 加减参考核 $e^{-t\mu^2}$，再用

$$
 \int_0^\infty\frac{e^{-t\lambda}-e^{-t\mu^2}}{t}\,dt
 =-\log(\lambda/\mu^2),\qquad \lambda,\mu^2>0.
$$

由此得到方向均为第二处减第一处的有限谱闭式

$$
 \Delta V=\frac{\Delta\sum_n\lambda_n^2\log(\lambda_n/\mu^2)}{32\pi^2}
 \quad (L\ge3),\qquad
 \Delta H=\frac{\Delta\sum_n\lambda_n\log(\lambda_n/\mu^2)}{6\pi}
 \quad(L\ge2).
$$

各式标准归一中对应的纯多项式有限项和 $\mu$ 依赖由相等迹矩消去。在 $L=2,\ A_2\ne0$ 的真空情形，$\Delta M_2=-2A_2$，代入对数和将保留减除尺度依赖。内部行列式只涉及 $\Delta\sum\log\lambda_n$。即便这组内谱全部有限且严格为正，外部四维动量积分仍存在，故内部行列式的有限性与四维真空项的对数发散可以同时成立。

## 两个实际编号和七行标量

固定来源证书的实际正零点编号 1665780304 和 2852211511，差钟 $d$ 的有理开盒分别为 $(-9.33795355399,-9.33795355397)\cdot10^{-8}$ 和 $(9.34152325953,9.34152325955)\cdot10^{-8}$ 周。源证书用总零点计数、Hardy $Z$ 异号及严格符号二分确定这些盒。七行 $(q,\text{复分量数})$ 为 $(1,60),(-4,27),(2,27),(-3,30),(6,9),(1,12),(-4,3)$，共 168 个复分量。取共同的 $c=M_{\rm KK}^2$，其中 $M_{\rm KK}=2\cdot10^{16}\,\mathrm{GeV}$，前五行 $h=(10^9\,\mathrm{GeV})^2$，后两行 $h=0$。每行两处均满足 $0<|qd_1|<|qd_2|<1/2$。非整数扭转保证轻行所有谱值严格为正，七行对 $A_L$ 的贡献全部同号。[场表与实际编号][ordinals] · [固定源码][ordinal-code]

对 $N=5$ 置 $a=h+10c$。表中 $P_k$ 是 $\nu=0$ 对 $M_k/L^4$ 的贡献。对每行，$k<L$ 时只取 $P_k$，$k=L$ 时加 $2(-c)^L[3+2\cos(2\pi qd)]$。这些周期至四阶之间没有非零的整数等坐标频率。整数步数枚举核对每个系数，直接谱枚举核对两处各行的矩。

| $L$ | 每个复分量的模数 | $P_0,\ldots,P_L$ |
| ---: | ---: | --- |
| 2 | 16 | $1,\ a,\ a^2+10c^2$ |
| 3 | 81 | 前三项及 $a^3+30ac^2$ |
| 4 | 256 | 前四项及 $a^4+60a^2c^2+270c^4$ |

程序用无量纲谱 $\lambda_n/c$ 和 256 位 Arb 球算术。对各带盒中心直接求谱和，以盒上导数包围乘角偏差捕获整个输入盒的变化。热系数用 $\cos(2\pi x)-\cos(2\pi y)=2\sin(\pi(x+y))\sin(\pi(y-x))$，其中 $x=|qd_1|,\ y=|qd_2|$。下表每项为外向放宽的严格开区间，包含全部 168 个分量。

| $L$ | $A_L/c^L$ | $\Delta H/c$ | $\Delta V/c^2$ |
| ---: | --- | --- | --- |
| 2 | $(5.2817076,5.2817078)\cdot10^{-12}$ | $(-2.711639,-2.711638)\cdot10^{-13}$ | 对数发散，系数在 $(3.3446802,3.3446806)\cdot10^{-14}$ |
| 3 | $(8.9128816,8.9128820)\cdot10^{-12}$ | $(-1.139832,-1.139831)\cdot10^{-13}$ | $(7.203265,7.203266)\cdot10^{-15}$ |
| 4 | $(7.0422768,7.0422771)\cdot10^{-12}$ | $(-6.241144,-6.241142)\cdot10^{-14}$ | $(9.915100,9.915103)\cdot10^{-16}$ |

二元模型的完整内部行列式之比 $\det_2/\det_1$ 在 $(1.13613461,1.13613463)$。它与该模型的非零 $A_2$ 一起见证阈值 $L=3$ 的锐利性。

## 复算与物理范围

在复算目录用 Python 3.12.13 与 python-flint 0.9.0 执行。

~~~sh
python3 -B ch39-finite-period-three-uv-vacuum-threshold.py
python3 -B -O ch39-finite-period-three-uv-vacuum-threshold.py
~~~

两种模式均退出 0，标准错误为空，标准输出逐字节相同，其 SHA-256 为 `016e262258cb12f28855bd51037047b306073abc565c802230b5200d8034d90e`。固定来源的角度子程序也已从提交重放，逐项核对两枚编号、差钟盒、七行场表和物理标度。

《OMEGA MATH》引用的经典分析层冻结声明 `D5/S3/Zeros/GRH.riemannHypothesis` 给出全局临界线定位。这里接入的有限算术输入是两枚编号的差钟盒，盒的认证来自全临界带计数和临界线变号。字符论证和四维积分处理是书面推导，有限矩表与相对读数是整数枚举和球算术证书。最近邻有限动能、物理标度、最小耦合及七行场表属于物理模型输入。[OMEGA MATH 的证据说明][omega] · [冻结 RH][rh] · [有限算术][ordinals]

原四环面热核包含完整周期塔及原五座 Dirac 塔，连续标量的角差通过非零绕行计算。若要将有限格读数接回该作用，须确定同一格距和体积的归一，证明全固有时积分的离散到连续误差界，并给定一致的局域减除。还需在共同作用中给出角与半径动力学、相互作用、裸真空项和裸曲率项，才能求完整真空及绝对 $\Lambda,G$。全圆径向证书给出其假设内的径向约束，原统一问题所需的真空选择仍是开放输入。[原连续角势][ordinals] · [全圆径向证书][radial]

[replay]: ch39-finite-period-three-uv-vacuum-threshold.py
[ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[ordinal-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.py
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
