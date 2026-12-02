# 双素数质量与 CP 约束下的 609 路由真空

固定 $\rho=1/2500$、$J=3/100000$，沿用两条可行余弦及其有号重建。允许素数 2、3 的两相位共同旋转。高振幅支在 $6.87357<10^9|d|<6.87362$ 取得约束全圆最小值。低振幅支单独在 $0.0000817165<10^9|d|<0.0000817168$ 取得全圆最小值。两支共同可行时，由高振幅支取到全局真空。原物质联络、角方向、KK 标尺和规范场表取已发表 609 模型的参数。[质量与 CP 消元][cp] · [原 609 配分与固定联络][routed] · [数值证书][data]

## 共同相位优化

记 $c=\Re(z_2\overline{z_3})$、$r=\sqrt{(1+c)/2}=|(z_2+z_3)/2|$，以及 $t=|d|\in[0,1/2]$。每支 $c$ 固定，原十九态最优相位记为 $z_*(d)$，则 $w=(z_2+z_3)\overline{z_*(d)}/2$ 在圆 $|w|=r$ 上自由转动。固定路由的汇 $a$ 接收 $j_a$ 个标记，其壳倾斜参数为 $k_a=j_ax(t)/609$，其中 $x(t)=2\sin(\pi t)/\lambda$，$\lambda=5\times10^{-8}$。

十九态迹的 Fourier 权 $(7+12\cos(2\pi k/3))/19$ 取 $1$ 或 $1/19$。在固定幅值 $k_a r$ 上，每个余弦项在 $w=r$ 同时最大。若 $k_a r>0$，一次 Fourier 系数严格正，给出唯一方向。$t>0$ 时每条路由至少有一个非空汇，所以这同一个共同旋转最大化所有固定路由的迹，也最大化正权相加后的整路由。$t=0$ 时全部汇倾斜为零。两种相对相位符号通过交换投影权重都实现有号 $J$，且给出同一 $r$。于是相位优化后恰得
\[
H_{A,r}(t)=F_A(t)-\lambda^2 L(r x(t)),\qquad
L(x)=N^{-1}\log Z(x),\quad N=21\cdot609 .
\]
$Z$ 是原 21 源、29 汇的完整退火有限迹。归一化使 $H_{A,r}(0)=0$ 对各支及理想 $r=1$ 同时成立。[十九态 Fourier 展开与正系数卷积][routed]

令 $R=L'$。由原有限 Gibbs 分布，$R(0)=1/19$、$1/19\le R\le1$ 且 $R'=N\operatorname{Var}(Y)$。因此
\[
\begin{split}
H'_{A,r}(t)&=F_A'(t)-2\pi\lambda r\cos(\pi t)R(rx(t)),\\
H''_{A,r}(t)&=F_A''(t)+2\pi^2\lambda r\sin(\pi t)R(rx(t))
                -(2\pi r\cos(\pi t))^2R'(rx(t)).
\end{split}
\]
对 $t>0$，$L(rx(t))$ 随 $r$ 严格上升。对固定 $A$，低支自身的非零极小处已有更低的高支试探能量。理想支、高支、低支的最小能量严格递增。每支有号圆上各有一对反射极小。[有向区间证书][data]

## 全圆与能量证书

$F_A''$ 与 $F_A'/t$ 在 $t\le93.49$ 纳周上同处原曲率盒 $(18.212591575,18.212593635)$。它覆盖指定整周平坦壁，以及满足已发表 $C^2$ 邻壁条件的各个固定平滑 $A$。低支用 $Y\in[-1/2,1]$ 上的 Popoviciu 界 $R'\le9N/16$ 证明该整段严格凸。高支和理想支用四个闭盒，在各自缩放后的倾斜变量上以中心二阶矩分子的对数凸弦与配分的端点切线围住方差，再乘 $r^2$。端点导数严格异号。原 $[6.899,6.8995]$ 纳周盒在高支根右侧，严格凸性给出 $H'_{A,r}>0$ 于该盒。[原邻壁条件][wall] · [程序][code]

高支和理想支在 17.25 纳周以内的凸性盒外，以 $L$ 的弦加 $10^{-14}$ 正弦误差给能量下界。程序从原弦端点重算，每个终止盒的二次下界均高于试探点上界。原物质恢复力使三势在 17.25 纳周至 $4\times10^{-5}$ 周间严格上升。更远处 $H_{A,r}(t)\ge0.0081858t^2-2\pi\lambda r t>0$，三个试探能量都严格为负。程序用根盒中点能量和端点力给出极小能量区间。对每个固定 $A$，从两支各自的区间相减即可包围该 $A$ 上的能差。[恢复力][arms] · [根盒、能量及能差][data]

| 支 | 根盒，纳周 | 曲率下界 | 根盒两端的导数区间 |
| --- | --- | --- | --- |
| 理想 $r=1$ | $(6.89926,6.89928)$ | $2.304900$ | $[-2.986976,-1.565727]\times10^{-14}$ 与 $[2.440386,3.861638]\times10^{-14}$ |
| 高支 $r=0.99970003856457645\ldots$ | $(6.87357,6.87362)$ | $2.313793$ | $[-6.656151,-5.240194]\times10^{-14}$ 与 $[6.901306,8.317273]\times10^{-14}$ |
| 低支 $r=0.00009000901037910\ldots$ | $(0.0000817165,0.0000817168)$ | $18.210290$ | $[-2.60,-2.42]\times10^{-18}$ 与 $[2.87,3.05]\times10^{-18}$ |

理想支与高支分别用 16 和 19 个终止弦盒。每个终止盒到各自试探能量上界的最小裕量分别大于 $1.2188\times10^{-21}$ 与 $4.764\times10^{-22}$。高支多出的三个弦盒来自细分。

能量以每源 $M_{\rm KK}^4$ 归一，用同一固定 $A$ 和共同零角基准。三支最小能量的近似值分别为 $-5.50037\times10^{-17}$、$-5.47446\times10^{-17}$ 和 $-6.0808\times10^{-26}$。高支相对理想真空的提升在 $[2.59064847133,2.59162541222]\times10^{-19}$。低支相对理想真空的提升在 $[5.5003641041852,5.5003690070164]\times10^{-17}$。低支减高支的能差在 $[5.4744527528941,5.4744576194720]\times10^{-17}$。[有向数值区间][data]

## 原规范流与有限同高度筛选

规范流复用原 1 TeV 中心 $g=(0.467453,0.63811,1.0583)$、顶初值闭带 $[0.8573,0.8659]$、五座 Dirac 塔、自旋 0011、两档 168 个周期复标量分量、零标量 VEV 及 $M_{\rm KK}=2\times10^{16}$ GeV。两圈含顶热权流的物理窗为 $[10^{13},10^{15}]$ GeV。两种角符号共用标量零层质量盒与塔尾误差界。高支重放八个闭顶盒，在共同对数尺度 $u=26.65176$ 验证 $|D_{12}|,|D_{23}|,|D_{12}+D_{23}|<0.001$，也围住逐顶唯一最优尺度。低支重放完整物理时间管，在有理时刻两侧分别用 $D_{12}$ 和 $-D_{23}$ 夹住极差，两者在分界 $u=27.171875$ 同时严格大于 $0.76949898$。高支共同能标约 $3.7558851272\times10^{14}$ GeV，全顶带极差小于 $0.00077432$。其逐顶最优对数尺度在 $[26.65140353,26.65148526]$，最优极差在 $[0.00037729,0.00048743]$。[角窗与塔尾][gauge] · [低角的全尺度排除方法][lowflow] · [两支流读数][data]

对两支各自的新角盒，从相对钟 $\alpha=\gamma\log(3/2)/(2\pi)\bmod 1$ 和差钟 $d=k-v\gamma$ 重新求两角符号与两相位符号的整字盒。模数 $2^{64}$，所有可能的 $k$ 在闭区间 $[0,88612071]$。每支四个闭残差带的精确格点计数均为零。故 $0<\gamma\le10^{10}$ 的任意实高度都无法同时命中相应驻角盒及精确相对质量与 CP 条件。共同最优方向所需的两条绝对相位会添加条件。另一份证书直接在包含这两个根盒的宽窗中排除直到 $10^{12}$ 的实际零点。[宽窗零点复算][wide][三次式与整字计数推导][cp] · [新角盒的八条记录][data]

冻结经典 RH 提供非平凡零点的临界线位置。有限高度排除由有理根隔离、区间相位包围和整数取整递推给出。共同旋转、Wilson 作用、质量比和 CP 值均为此变分模型的输入。最轻下型 CKM 列仍由 $(\bar z,-(1+\bar z),1)^T$ 给出，保有首尾等模条件。高支在物理窗的结论是逆耦合容差匹配。更高实际编号、精确三耦合相等、同一作用选择绝对质量与完整 CKM、带荷路由对阈值的反馈、联络及半径的联合稳定性仍有各自的验收条件。[冻结 RH][rh] · [OMEGA MATH][omega] · [CKM 列][ckm] · [研究图谱][map]

## 复算

在本目录用 Python 与 python-flint 0.9.0 执行。程序核对两个原始入口的 SHA-256，重新求有理根盒、区间导数、全圆比较、规范流与同高度格点筛。

~~~sh
python3 -B -O ch39-mass-cp-routed-vacuum.py
~~~

本次复算使用 Python 3.12.13 与 Arb 192 位单线程，退出 0。源码 SHA-256 为 `b5545074bf9c47f663b282ed70e8e0aa12bfa00adfb0dce725c975dac156ef68`。生成的 JSON SHA-256 为 `666ef15b01567fef4c87a12e9ba068e9f1cd8cab04cb0041dadc3533c6dfd8a9`。

[cp]: https://github.com/the-omega-institute/trureturing-experiments/blob/19725faa9542a8b5223420faff5d1ad30ba478b0/experiments/ch39-omega-research/replay/ch39-two-prime-mass-cp-routing.md
[routed]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[data]: ch39-mass-cp-routed-vacuum.json
[code]: ch39-mass-cp-routed-vacuum.py
[wall]: ch39-serre-integer-wall-haar-curvature.md
[arms]: ch39-two-arm-finite-haar-wilson.md
[gauge]: ch39-c5-wall-angle-all-scale.md
[lowflow]: ch39-two-fixed-mass-all-scale-low-angle.md
[ckm]: ch39-three-character-prime-clock-cp.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[map]: ../README.md#统一问题研究图谱
[wide]: https://github.com/the-omega-institute/trureturing-experiments/blob/b98348241f/experiments/ch39-omega-research/replay/ch39-mass-cp-short-angle-height-screen.md
