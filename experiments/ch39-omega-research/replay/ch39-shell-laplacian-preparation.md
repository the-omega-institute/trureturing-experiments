# 十九点壳的极点制备与图 Gibbs 态均排除两个 CKM 相容盒

在平方弦长阈值 804 的十九点无权贝伦德图上，保留原整数编号的置换符号律。由极点经图滤波制备的态，在七个强制锚站上的概率至少为 **$1/3$**，一阶滤波达到此界。全图 Gibbs 密度在 $\beta\ge0$ 的最小强制质量严格介于 **0.27867253630** 和 **0.27867253633** 之间。两条制备路径都超过两枚实际高位零点对应的 CKM 全盒允许上界。[原置换符号律][sign] · [原全相容盒][ckm]

## 七站的锚定质量

设 $V=\{v\in\mathbb Z_{\ge0}^3:\|v\|^2=867\}$。整数偏移 $f$ 满足 $f(\sigma v)=\operatorname{sgn}(\sigma)f(v)$ 和 $n+f(v)>0$。含重复坐标的七站组成 $F$，它们各被某次换位固定，故 $f(v)=0$。令 $p_v=\langle e_v,\rho e_v\rangle$ 为站点测量概率。沿用自然双源模型，每列模在站间恒定，原常数项为 $S_{0p}=S_{0q}=1$。因此

$$
z_j=\exp\bigl(i(\gamma_{n+j}-\gamma_n)\log(q/p)\bigr),\qquad
C=\sum_{v\in V}p_v z_{f(v)},\qquad
\alpha=\sum_{v\in F}p_v .
$$

这里 $z_0=1$。由三角不等式，$|C-\alpha|\le1-\alpha$。允许其余站点的单位相位自由取值仍受此界约束。仍用实际零点相位时，镜像编号的两个高度差各自从有限证书读取。 [编号律与原圆盘][sign] · [两锚的实际七点窗][near]

## 极点滤波的锐下界

令 $o=(17,17,17)$。图有 135 条边，$o$ 与其他 18 站均相邻。对组合 Laplacian $L=D-A$，有 $L\mathbf1=0$ 及 $Le_o=19e_o-\mathbf1$。极点投影 $P_o=e_o e_o^\dagger$ 也保持 $W=\operatorname{span}\{e_o,\mathbf1\}$。因此 $L,P_o$ 生成的算子代数、有限合成、谱函数及酉或热演化均保持 $W$。由 $e_o$ 出发，每条非零归一化分支仍在 $W$。正混合的密度支撑仍在 $W$。

对这类密度，18 个非极点站的概率都等于 $(1-p_o)/18$。其中六站在 $F$，所以
$$
\alpha=p_o+\frac6{18}(1-p_o)=\frac13+\frac23p_o.
$$
一阶滤波 $(18I-L)e_o=\mathbf1-e_o$。归一化后 $p_o=0$，在其余 18 站各给 $1/18$，使七站质量恰为 $1/3$。

## 全图 Gibbs 的精确谱权

取 $\rho_\beta=e^{-\beta L}/\operatorname{Tr}(e^{-\beta L})$，$\beta\ge0$。这是在整个十九维站点空间上取迹。对不同特征值 $\lambda$，记重数 $m_\lambda$、谱投影 $E_\lambda$、固定站迹 $t_\lambda=\operatorname{Tr}(P_F E_\lambda)$。复算从整数坐标和弦长规则生成 $L$，精确检验
$$
\det(xI-L)=x(x-11)^3(x-17)^3(x-19)^4Q(x)R(x)^2,
\qquad
Q=x^2-28x+191,\quad R=x^3-41x^2+537x-2201.
$$
平方自由分母 $d=x(x-11)(x-17)(x-19)QR$ 的次数为九。由 $L$ 实对称，迹 resolvent 具有简单极点。展开至 $x^{-9}$ 后，以 $\operatorname{Tr}(P_F L^k)$ 的前九项唯一恢复分子。整数多项式等式给出
$$
\operatorname{Tr}\bigl(P_F(xI-L)^{-1}\bigr)=
\frac7{19x}+\frac{364}{95(x-19)}+\frac{4(x-14)}{5Q(x)}
+\frac{2(x^2-26x+149)}{R(x)}.
$$
对各简单根取留数便得 $t_\lambda$。二次根各得 $2/5$，三次根取 $2(\lambda^2-26\lambda+149)/R'(\lambda)$。下表小数用于显示，证书给出有理外包。

| $\lambda$ | $m_\lambda$ | $t_\lambda$ |
| ---: | ---: | ---: |
| 0 | 1 | $7/19$ |
| 8.246862377 | 2 | 0.080022756 |
| 11 | 3 | 0 |
| 11.763932023 | 1 | $2/5$ |
| 15.235243078 | 2 | 1.881099944 |
| 16.236067977 | 1 | $2/5$ |
| 17 | 3 | 0 |
| 17.517894545 | 2 | 0.038877300 |
| 19 | 4 | $364/95$ |

对 $\lambda=11,17$，$t_\lambda=\sum_{v\in F}\|E_\lambda e_v\|^2=0$。所以每个该特征空间中的单位向量，单独制备时在 $F$ 上的质量均为零。正温 Gibbs 密度同时对所有特征空间赋权。

写 $N=\sum_\lambda t_\lambda e^{-\beta\lambda}$、$Z=\sum_\lambda m_\lambda e^{-\beta\lambda}$。七站质量为 $\alpha_{\mathrm G}=N/Z$。其导数与下式同号
$$
B=N'Z-NZ'=\sum_{\lambda<\mu}(\mu-\lambda)
(t_\lambda m_\mu-t_\mu m_\lambda)e^{-\beta(\lambda+\mu)}.
$$
五条不相交的有理异号根区间穷尽 $Q,R$ 的度数。进一步二分后，192 位 Arb 在 $[0,0.18]$ 的 12 个闭子区间上证得 $B<0$，在 $[0.18,0.19]$ 上证得 $B'>0$，在 $[0.19,0.6]$ 的 12 个闭子区间上证得 $B>0$。共边也在区间内。唯一极小点落在 $(0.183189623416,0.183189623417)$，将整段代入 $N/Z$ 得文首上下界。对于 $\beta\ge0.6$，第一激发特征值大于 8 且 $e^{4.8}>120$。每个激发态的 Boltzmann 因子小于 $1/120$，仅保留分子的基态项就给 $\alpha_{\mathrm G}>(7/19)/(1+18/120)=140/437$。因此上述极小点也是全温区唯一最低点。

## 两锚的全盒排除

对任一相容 $C=x+iy$，圆盘条件要求
$$
\alpha\le\frac{1-|C|^2}{2(1-x)}.
$$
从固定提交 36736632 读取全盒 $x$ 的向上端点及 $|C|$ 的向下端点，代入即得表中的允许上界。复算也从 $x,y$ 的向上端点单独检查圆盘距离，两盒均在实轴下方和圆心左侧。表中上界向上取整，分离距离取严格向下界。

| 正零点编号与素数对 | CKM 允许的固定质量上界 | 极点制备的圆盘分离 | 全温 Gibbs 的圆盘分离 |
| --- | ---: | ---: | ---: |
| 9,246,927,185 · (29,443) | 0.195738 | $>0.20448$ | $>0.12120$ |
| 17,407,131,733 · (31,389) | 0.139883 | $>0.33911$ | $>0.24152$ |

在两盒上 $x<0$，所以 $\sqrt{(x-\alpha)^2+y^2}-(1-\alpha)$ 随 $\alpha$ 严格增加。因而用最小质量计算的分离距离对各自整个制备类成立。

这里使用的是常数项定锚后、随源列换相同步变换的归一化相干 $C$。列相位图涉及源在固定核下改变高度时的 CKM 允许弧。实际邻域的七点构造使用逐目标自由正权。两者各有自己的输入。冻结 RH 给出非平凡零点的临界线位置。两个编号、其相位和 CKM 全盒外包来自有限算术证书。符号律、站点测量及此处的两种制备是物理模型输入。长期统一问题仍需从同一作用导出相干生成律，并在同一 Wilson 角核对规范流、驻定和真空比较。 [列相位弧][phase] · [实际七点窗][near] · [冻结 RH][rh] · [《OMEGA MATH》的证据边界][omega]

## 复算

从复算目录或下载包解压根目录运行 Python 3.12 与 python-flint 0.9.0。图谱由同一程序用 Matplotlib 3.10.8 生成，曲线采样用于显示。全温结论由整数算术、闭区间覆盖和解析尾界给出。

~~~sh
python3 -B ch39-shell-laplacian-preparation.py > recomputed.json
cmp ch39-shell-laplacian-preparation.json recomputed.json
python3 -B ch39-shell-laplacian-preparation.py --figure recomputed.svg > recomputed.json
~~~

[复算源码](ch39-shell-laplacian-preparation.py) · [区间证书](ch39-shell-laplacian-preparation.json) · [温度图谱](ch39-shell-laplacian-preparation.svg) · [下载复算包](../ch39-omega-math-replay.zip)

[sign]: https://github.com/the-omega-institute/trureturing-experiments/blob/34381ad9e8b6539c2eaffa65a77795fb9174ed4c/experiments/ch39-omega-research/replay/ch39-s3-sign-zero-coherence.md
[ckm]: https://github.com/the-omega-institute/trureturing-experiments/blob/36736632af80a26dfe64c6f1f6afc800a1fa08c7/experiments/ch39-omega-research/replay/ch39-nineteen-shell-source-coherence.md
[near]: https://github.com/the-omega-institute/trureturing-experiments/blob/73cd2502654e2a61155e2048a3b48f486d18028f/experiments/ch39-omega-research/replay/ch39-adjacent-zero-coherent-kernel.md
[phase]: https://github.com/the-omega-institute/trureturing-experiments/blob/34381ad9e8b6539c2eaffa65a77795fb9174ed4c/experiments/ch39-omega-research/replay/ch39-frozen-two-prime-ckm-phase-arcs.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
