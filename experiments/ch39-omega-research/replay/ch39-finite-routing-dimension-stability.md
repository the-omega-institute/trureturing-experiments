# 609 整路由在有限精度下的 Gibbs 迹维数下界

在原微温和每标记归一之下，用同一个普通等重 Gibbs 迹逼近 609 整路由的两个指定无量纲力，若各允许绝对误差 $0.001$，仍须有 $\log_{10}D>416.70936$。任意十九态迹的两个力至少一个误差严格大于 $0.08727432$。结论允许任意有限维厄米生成元，包括任意能谱和简并度。[原全路由谱证书][original] · [Arb 复算][script]

## 在原 Wilson 角上读数

原模型有 21 源、29 汇，每源 609 个独立均匀路由标记，每汇 609 份十九态壳。用 $N=21\cdot609=12789$ 归一，对齐短线相位，固定 $\lambda=5\times10^{-8}$，微温 $\tau_0=\lambda^2$。取短线角绝对值 $t=6.899\times10^{-9}$ 周，定义
$$
x=\frac{2\sin(\pi t)}{\lambda},\qquad
y=\frac{x}{2},\qquad
L(u)=\frac{\log Z(u)}{N},\qquad R(u)=L'(u).
$$
$x\simeq0.8669539086846393$，$y\simeq0.4334769543423196$。半倾斜点的角为 $\arcsin(\sin(\pi t)/2)/\pi$，约 $3.4495$ 纳周。两处使用同一微温，角改变了谱幅。下表的两端都是精确十进制有理数，开区间由 Arb 证实。[模型定义与正系数卷积][original] · [有理计数表示][integer] · [Arb 复算][script]

| 读数 | 便于阅读的近似 | 严格包围 |
| --- | --- | --- |
| $L(x)$ | $0.1953715098792954$ | $(0.1953715098792954264638099,\ 0.1953715098792954264638101)$ |
| $L(y)$ | $0.0597046086723630$ | $(0.0597046086723629677543926,\ 0.0597046086723629677543928)$ |
| $R(x)$ | $0.399954477051364$ | $(0.3999544770513636218742966,\ 0.3999544770513636218742968)$ |
| $R(y)$ | $0.224874690599822$ | $(0.2248746905998215834756782,\ 0.2248746905998215834756784)$ |

每标记路由自由能是 $-\tau_0 L$。在原短线角处，$R$ 是由角向恢复力减去总势导数后，除以已知因子 $2\pi\lambda\cos(\pi t)$ 得到的路由力读数。沿同一角方向提高倾斜，完整路由的每标记 Gibbs 平均响应从约 $0.225$ 增至约 $0.400$。两个点间的增量约为 $0.17508$。[原势导数与背景][original]

## 三条维数下界

设 $A=A^*$ 固定，$D\ge1$，$a_1,\ldots,a_D$ 为按重数列出的本征值。参数齐次给出 $Z_D(u)=D^{-1}\operatorname{Tr}\exp(uA)$，故 $L_D(u)=N^{-1}\log Z_D(u)$、$R_D=L_D'$、$L_D(0)=0$。记 $p_i(u)=e^{ua_i}/(D Z_D(u))$，则 $N R_D(u)=\sum_i p_i(u)a_i$。以下 $\log$ 均为自然对数。

Gibbs 分布的 Shannon 熵为
$$
-\sum_i p_i(u)\log p_i(u)=\log D-N\bigl[uR_D(u)-L_D(u)\bigr]\ge0 .
$$
又有 $N R_D'(u)=\operatorname{Var}_{p(u)}(a)\ge0$。从零积分 $R_D$，在 $[0,y]$ 用 $R_D(u)\le R_D(y)$，在 $[y,x]$ 用 $R_D(u)\le R_D(x)$。因此
$$
\log D\ge N[xR_D(x)-L_D(x)]
= N\int_0^x [R_D(x)-R_D(u)]\,du
\ge Ny[R_D(x)-R_D(y)] .
$$
积分只使用归一基点的值 $L_D(0)=0$ 和凸性。右端只需两个力读数。共同变换 $A\mapsto A+cI$ 为两个力都增加 $c/N$，二者之差保持不变。

在 $x=2y$，半倾斜点的碰撞概率为
$$
\sum_i p_i(y)^2=\frac{Z_D(x)}{D\,Z_D(y)^2}\le1.
$$
二阶 Rényi 熵 $-\log\sum_i p_i(y)^2$ 因此非负，给出独立的两点值界
$$
\log D\ge N[L_D(x)-2L_D(y)] .
$$
后式只使用两个每标记对数迹。共同能量平移也在线性组合 $L_D(x)-2L_D(y)$ 中抵消。

## 有限误差怎样进入界

若各观测项分别允许绝对误差 $\epsilon$，用目标读数替换模型读数时，取使下界最小的误差方向。

| 约束 | 可保证的 $\log D$ 下界 | $\epsilon=0.001$ 时的保守严格 $\log_{10}D$ 下界 |
| --- | --- | --- |
| $R(x),R(y)$ | $Ny[R(x)-R(y)-2\epsilon]$ | $416.70936$ |
| $L(x),L(y)$ | $N[L(x)-2L(y)-3\epsilon]$ | $405.24659$ |
| 同点 $L(x),R(x)$ | $N[xR(x)-L(x)-(x+1)\epsilon]$ | $830.37190$ |

对 $D\le19$，设 $e=\max(|R_D(x)-R(x)|,|R_D(y)-R(y)|)$。两力之差至多为 $\log(19)/(Ny)$，约 $0.00053113$。三角不等式给出
$$
e\ge\frac{R(x)-R(y)-\log(19)/(Ny)}2>0.08727432.
$$
表里的三个严格下界和十九态误差下界均由 Arb 直接按公式核验。它们是必要条件，达到该规模后的谱构造仍待给出。[误差传播复算][script]

## 两态手算与非均匀先验

取 $A=\operatorname{diag}(0,1)$，$D=2$，$N=1$，$y=\log 2$，$x=\log 4$。两处归一迹分别为 $3/2$、$5/2$，力分别为 $2/3$、$4/5$。一处力和迹给出 $(4/5)\log 4-\log(5/2)$，两力给出 $(2/15)\log 2$，两迹给出 $\log(10/9)$。三个数都小于 $\log 2$。半倾斜的概率 $(1/3,2/3)$ 的碰撞概率是 $5/9$，故第三式的熵差是 $\log(9/5)$。若只给一个力，可用一维生成元 $A=[N R(x)]$ 精确匹配它。

给定固定先验 $q_i>0$ 且 $\sum_i q_i=1$，在正支持上设 $Z_q(u)=\sum_i q_i e^{ua_i}$、$p_i(u)=q_i e^{ua_i}/Z_q(u)$、$q_{\min}=\min_i q_i$，并以同一 $N$ 定义 $L_q,R_q$。Shannon 式改为相对熵，
$$
N[uR_q(u)-L_q(u)]=\sum_i p_i(u)\log\frac{p_i(u)}{q_i}
\le \log(1/q_{\min}).
$$
凸性仍给 $\log(1/q_{\min})\ge Ny[R_q(x)-R_q(y)]$。两迹界来自
$$
\frac{Z_q(x)}{Z_q(y)^2}
=\sum_i\frac{p_i(y)^2}{q_i}\le \frac{1}{q_{\min}}.
$$
因此两力各允许 $0.001$ 时仍要求 $q_{\min}<10^{-416.70936}$。任意先验下，两态本身就可使两点斜率差任意大。取 $B>0$，$q_2=1/(1+e^B)$ 和 $a_2=B/y$，令 $a_1=0$。此时 $p_2(y)=1/2$，$p_2(2y)=1/(1+e^{-B})$。力差随 $B$ 无界增长。等重先验对应 $q_{\min}=1/D$。

## 证据范围与研究地图

- **物理模型输入。** 原壁上相位对齐的短线、原路由制备、共同微温与 $N=12789$ 固定。维数结论覆盖对这些读数采用同一固定厄米生成元、原倾斜参数与普通等重归一迹的模型。只匹配真空角或单个力读数、使用非线性角依赖、重新缩放微温或改变标记归一，都超出对应的联合读数比较。任意非均匀先验适用上面的权值界。[原模型][original]
- **有限证书。** 路由计数是有限组合恒等式，两个参数的指数、对数和力由 Arb 包围，三条不等式是书面证明。[整系数迹][integer] · [Arb 复算][script]
- **冻结 RH 与实际算术。** OMEGA MATH 中的冻结 RH 约束经典非平凡零点的位置。若要把这些角读数变成实际零点编号的选择条件，仍需另给相位命中、零点隔离和计数证书。当前维数证明的输入是有限壳迹和固定倾斜。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限编号证书示例][zeros]
- **开放问题。** 从同一作用导出原路由制备、微温和场表，并在实际算术相位上联立真空与规范匹配，仍缺相应的动力学与有限命中输入。[统一问题研究图谱][map]

## 复算

使用 Python 3.12 和 python-flint 0.9.0，在本目录或复算包解压根目录运行下列命令。程序核对同目录原求迹源码的 SHA-256，再以 160 位工作精度运行固定提交的正系数卷积，在两点包围 $\log Z/N$ 及其导数。全部常数用有理数构造，只有证实严格区间或不等式后才输出对应数值。

~~~sh
python3 -B -O ch39-finite-routing-dimension-stability.py
~~~

[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[integer]: ch39-finite-routing-integer-trace.md
[script]: ch39-finite-routing-dimension-stability.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-two-fixed-mass-actual-zeros.md
[map]: ../README.md#统一问题研究图谱
