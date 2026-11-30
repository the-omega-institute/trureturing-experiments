# 同编号真实与平滑判定的分歧计数界

沿用全环面联合事件 $E$，记 $D=\operatorname{area}(E)/(2\pi)^2$。它要求闭合的高能窗内有唯一三支规范交点，且原零动量最低模强度 $J>0.49196$。在 RH 下，前 $N$ 枚正零点中，改用同编号平滑计数中点而改变此判断的编号数为
$$
O_E\!\left(\frac{N}{\log\log N}\right).
$$
实际命中总数为 $DN+O_E(N/\log\log N)$。更一般地，对于 $k_N=o(\log N)$，从前 $N$ 个起点要求随后 $k_N$ 枚连同起点都通过，起点比例与 $D$ 之差为 $O_E(1/\log\log N+k_N/\log N)$。常数依赖这个有限模型的相位边界以及固定壳钟，文中未标定有限样本所需的常数和起算编号。[联合事件、正流与边界的证明](ch39-global-gauge-yukawa-natural-density.md)

## 代数壳钟对低阶谐波的隔离

设 $a=\theta_{724}-\theta_{244}$、$b=\theta_{804}-\theta_{244}$，令 $\alpha_j=(1734-j+i\sqrt{j(3468-j)})/1734$。在三个虚二次域的复合域里，次数 $d\le8$，$\alpha_j$ 的每个共轭模都为一，$1734\alpha_j$ 和 $1734\alpha_j^{-1}$ 均为代数整数。三种不同二次特征空间中的 $\alpha_j$ 模扭独立。对于任意非零 $h=(h_1,h_2)\in\mathbb Z^2$，写 $\|h\|_\infty\le H$，$\lambda=h_1a+h_2b$。则 $z=e^{i\lambda}\ne1$，而 $m=1734^{4H}$ 足以清除 $z$ 的分母。非零代数整数 $m(z-1)$ 的绝对域范数至少为一。其余 $d-1$ 个共轭的模至多 $2m$，所以
$$
|\lambda|\ge |z-1|\ge2^{1-d}m^{-d}\ge2^{-7}1734^{-32H}.
$$
这里给出的是固定弧的显式初等隔离界，不需对每一组谐波另求线性对数界。[弧的平方类与模扭独立性](ch39-零点与标准模型规范群积分.md)

## 平滑中点的矩形差异度

记平滑中点为 $g_n$，即 $\theta(g_n)/\pi=n-3/2$，此处 $\theta$ 为黎曼–西格尔函数。令 $H=\lfloor\log N/1024\rfloor$。由 $\log1734<8$，上述频带内 $1/|\lambda|\le128N^{1/4}$。由 $\theta'(t)=\tfrac12\log(t/(2\pi))+O(t^{-2})$ 及 $\theta''(t)=1/(2t)+O(t^{-3})$，当 $\sqrt N\le n\le N$ 时，间距 $g_{n+1}-g_n$ 单调递减，且一致夹在两个 $1/\log N$ 的正倍数之间。又 $|a|+|b|<2$，取上述 $H$ 后，在这一段上所有 $|\lambda|(g_{n+1}-g_n)$ 都小于 $\pi$。最后一点也可由 $\sup(g_{n+1}-g_n)\le 5\pi/\log N$（充分大的 $N$）直接看出。

在这一段对 $\exp(i\lambda g_n)$ 作分部求和。若 $\delta_n=|\lambda|(g_{n+1}-g_n)$，将每项写为相邻指数之差除以 $e^{i\delta_n}-1$，负 $\lambda$ 取共轭。因为 $0<\delta_n<\pi$ 单调，$1/(e^{i\delta_n}-1)=-\tfrac12-\tfrac i2\cot(\delta_n/2)$ 的全变差连同端点都是 $O(1/\min\delta_n)$。所以每个非平凡谐波的和为 $O(\log N/|\lambda|)$。前 $\sqrt N$ 项的直接估计为 $O(\sqrt N)$。在归一化双角上套用二维 Erdős–Turán–Koksma 不等式，频带权 $1/\prod_i\max(1,|h_i|)$ 之和是 $O((\log(2H))^2)$，得到平滑中点的星差异度
$$
D_N^*(g)=O(1/H)+O\!\left((\log(2H))^2 (N^{-1/2}+N^{-3/4}\log N)\right)
       =O(1/\log N).
$$
矩形位置可以任取，普通轴平行矩形的误差至多为星差异度的四倍。[Drmota 与 Tichy，Discrepancy of sequences](https://doi.org/10.1007/BFb0093405)

## 从矩形转回联合条件

$E$ 的环面边界是紧的全局次解析集，维数至多为一。有限分层后，它由有限个点和有限条可求长曲线组成；可将每个一维弧再切成两坐标都单调的有限段，弧长由两坐标的总变差控制。因此距离边界不超过 $\eta$ 的区域能被 $O_E(1/\eta)$ 个边长 $O(\eta)$ 的方形盖住。落入该区域的平滑中点比例为 $O_E(\eta+D_N^*/\eta)$。另取边长 $\eta$ 的方格，用完全位于 $E$ 内的小格作内逼近。全部格至多 $O(\eta^{-2})$ 个，仅边界格造成 $O_E(\eta)$ 的面积误差。取 $\eta=(\log N)^{-1/3}$，平滑中点的联合命中比例为 $D+O_E((\log N)^{-1/3})$。

RH 上的 $S(t)$ 界给 $|\gamma_n-g_n|=O(1/\log\log n)$，包括按重数排列的编号。舍去至多 $\sqrt N$ 个初始值，当 $\sqrt N\le n\le N$、$0\le j\le k_N=o(\log N)$ 时，$\gamma_{n+j}$ 的双角都落在 $g_n$ 的双角半径 $O(1/\log\log N+k_N/\log N)$ 内。引入该半径的边界邻域。在其外，平滑起点、各个真实编号乃至对应的整段连续高度具有相同分类。按上段邻域计数，$D_N^*/\eta$ 在此尺度被 $O(1/\log\log N)$ 控制，加上平滑命中误差即得所述计数界。[RH 高度偏差与短窗弧长](ch39-consecutive-zeros-joint-gauge-yukawa.md)
