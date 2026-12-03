# 有限素数标签热迹的唯一角极小与临界线权重

在十九态双臂壳的固定恢复背景上，给素数标签一个有限分布，把标签与三个壳方向一起计入 Gibbs 配分和。任意先验下，两种原温比都给出唯一全圆角极小。采用临界线模长权重时，在 RH、有限截止 $X\ge10^{34}$ 与高度 $10\le\gamma\le3\times10^{11}$ 下，极小角的绝对值小于 **0.81 纳周**。三组已认证规范交点盒的内边依次为 2.230、6.817、93.38 纳周，故在这一范围里任何一个盒都无法与这种热迹的角真空重合。高度可取实际零点的纵坐标。将素数标签计作热态是本实验的额外模型输入。[三组角盒](ch39-gauge-crossing-shell-disk.md) · [原背景恢复条件](ch39-four-prime-wilson-vacuum.md) · [有限证书](ch39-prime-label-thermal-trace.json)

## 哪些对象在取迹

取 $z_p=p^{i\gamma}$、$\omega=e^{2\pi i/3}$、$m=(7,6,6)$、$\lambda=5\times10^{-8}$、$T\in\{29/15,29/21\}$ 与 $\tau=T\lambda^2$。令 $\eta$ 为任意非空有限素数集上的概率分布。在以周计的短线角 $d$ 上定义
$$
 h_{pj}=-\Re[(1-e^{2\pi i d})\omega^j z_p]/(T\lambda),\quad
 Z(d)=\sum_{p,j}\eta_p(m_j/19)e^{h_{pj}},\quad
 H(d)=F(d)-\tau\log Z(d).
$$
物质相对势满足 $F(0)=F'(0)=0$ 与下文的原近角及外弧恢复条件。零角给 $Z(0)=1$。在每个壳方向先把 $z_p$ 换成均值 $\sum_p\eta_p z_p$，得到此前研究的另一种配分和。指数的凸性使这一步给出的配分和不大于上式。将先验本身放入原势中共同最小化，又对应此前的纯通道选择问题。[先平均相位的原势](ch39-four-prime-wilson-vacuum.md) · [素数份额参与变分](ch39-prime-weight-variational-curvature.md)

## 对所有先验成立的角界

在 $|d|\le r_0=93.49\times10^{-9}$ 周时，将每枚素数的三条指数写为 $a u_j$，其中 $a=2|\sin(\pi d)|/(T\lambda)\le9$，$u_j=\cos(\phi+2\pi j/3)$。共同中心取 $c(a)=\min(a/2,3/4)$。区间程序把整周分为 720 个闭相位格，把振幅分成 144 个闭段，必要时二分。在每个终端盒，直接验证
$$
 \sum_j m_j e^{a u_j}\,[0.59-(u_j-c(a))^2]>0 .
$$
固定 $a$ 后中心与标签无关。因此先按每个标签的条件 Gibbs 概率求平均，再按其倾斜后的标签概率求平均，也有 $\operatorname{Var}(u)<0.59$。这一步计入不同标签之间的方差。若 $v$ 是将 $h'$ 按 $2\pi/(T\lambda)$ 归一并乘以 $\operatorname{sgn}(d)$ 后的投影，它与 $u$ 只差转动 $\pi d$，故 $|v-u|\le\pi r_0$。两者模不超过 1，二阶矩差与均值平方差分别至多 $2\pi r_0$。零角用连续性。[完整分片与区间代码](ch39-prime-label-thermal-trace.py)

从 $(\log Z)''=\mathbb E h''+\operatorname{Var}(h')$、$\tau|h''|\le4\pi^2\lambda$ 以及原 $F''\ge18.2125915802$ 得
$$
 H''\ge18.2125915802-4\pi^2\lambda-
    (4\pi^2/T)(0.59+4\pi r_0)>1.3457 .
$$
外弧每个指数都不大于 $a$，故壳能量至少为 $-2\lambda|\sin\pi d|$。原恢复界给 $F(d)>2\pi\lambda |d|$ 于 $r_0\le|d|\le1/2$，其依据依次为近弧曲率、至 $4\times10^{-5}$ 周的径向角导数下界，以及其外的 $F(d)\ge0.0081858d^2$。全圆极小在开近弧内且唯一。在零角，三个方向中六份完整轨道相消，剩一份，故
$$
 H'(0)=\frac{2\pi\lambda}{19}\Im\sum_p\eta_p z_p,\qquad
 |d_*|\le\frac{2\pi\lambda}{19\inf_{[-r_0,r_0]}H''}
            \left|\Im\sum_p\eta_p z_p\right|.
$$
若相位均值虚部为零，则 $d_*=0$。其余情形中极小角与该虚部异号。

## 用 RH 包围每个足够大的有限截止

写 $L=\log X$、$Y=\sqrt X$、$G=3\times10^{11}$。取 $W=\sum_{p\le X}p^{-1/2}$、$S=\sum_{p\le X}p^{-1/2+i\gamma}$。用 RH 下的 Schoenfeld 界 $|\vartheta(t)-t|\le\sqrt t\log^2t/(8\pi)$，这里只在 $t\ge Y\ge10^{17}$ 使用。以下各式都除以 $B=\sqrt X/L$。[Schoenfeld 原文](https://doi.org/10.1090/S0025-5718-1976-0457374-X)

分母只保留 $Y<p\le X$ 并以 $L$ 代替 $\log p$。对 $t^{-1/2}$ 分部求和，两个端点的误差至多 $(1+1/4)L^2/(8\pi)$，积分误差至多 $L^3/(48\pi)$，故
$$
 W/B\ge2(1-X^{-1/4})-
 [(5/4)L^2/(8\pi)+L^3/(48\pi)]/\sqrt X >1.99 .
$$
分子中 $p\le Y$ 的总模至多 $2\sqrt Y$。其余写成对 $\vartheta(t)$ 和 $t^{-1/2+i\gamma}/\log t$ 的 Stieltjes 积分。对主积分取原函数 $t^{1/2+i\gamma}/(1/2+i\gamma)$ 再分部，端点与余项合计至多 $B(1+2X^{-1/4}+8/L)/10$。这里 $\log t\ge L/2$ 且 $|1/2+i\gamma|\ge10$。误差积分的两个端点合计至多 $3L/(16\pi)$，导数余项至多 $(G+2)\int_Y^X(\log t)/(8\pi t)\,dt=(G+2)3L^2/(64\pi)$。合并得
$$
 |S|/B\le(1+2X^{-1/4}+8/L)/10+2L X^{-1/4}
  +[3L/(16\pi)+(G+2)3L^2/(64\pi)]L/\sqrt X.
$$
$L^k X^{-b}$ 在 $L>k/b$ 严格下降，故从左端起，分母下界递增，分子上界递减。在 $10^{34}$ 以向外舍入重算有 $|S|/W<0.065849$，代入角界得 $|d_*|<0.810\times10^{-9}$ 周。[端点数值](ch39-prime-label-thermal-trace.json)

固定 $\gamma>0$ 还可读出相位随截止的变化。以上积分中保留上端主项，误差为 $o(B)$，即 $S=X^{1/2+i\gamma}/[(1/2+i\gamma)\log X]+o(B)$。同算 $W=2B+o(B)$，故 $S/W=X^{i\gamma}/(1+2i\gamma)+o(1)$。趋近正、负虚轴的相位可沿两列整数截止取得，例如将对应的实数指数序列取整，其对数扰动趋零。固定恢复背景时，唯一角极小随这两列截止取相反符号。此处渐近只解释有限截止的读数。未归一的标签总权随截止增长。

在复算目录运行下列命令，分片参数遍历 1 至 30 即覆盖整角圆。

~~~sh
python3 -B ch39-prime-label-thermal-trace.py --bounds
python3 -B ch39-prime-label-thermal-trace.py --part 1
~~~
