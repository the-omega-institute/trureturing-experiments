# 共同截止测度的有序牛顿与真空权重

牛顿权与真空权在每个正平方质量层合并后，若两权之比随平方质量非增，则任意一组共同互异正节点都给出严格凹图。共同截止测度的总权下界由唯一的单原子达到，上界由带端的唯一混合达到。反序双层可使曲率两次换号。在下文的有理例中，即使两核之比在所取截止带内严格递增，总权的两个极值仍互换。比例权是此处有序权的特例。[公开基线 01e1ccff](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-joint-newton-vacuum-cutoff-mass.md)

## 归一化与导数

固定外部质量单位 $M_P$，设已知平方质量 $z=m^2/M_P^2$ 有限多层，基准逆截止 $y=M_P^2/Q_0^2$ 的未知有限正测度 $\nu$ 支撑在 $[\ell,h]\subset(0,\infty)$，其中 $\ell<h$。两通道共用测度 $\nu$ 和移尺 $t$，所以每个基准逆截止在读点 $t$ 变成 $ty$。牛顿通道取 $j=1$、原始读数 $2\pi K$、权 $a_z$，真空通道取 $j=2$、原始读数 $-32\pi^2\rho_{\mathrm{vac}}/M_P^4$、权 $b_z$。每个通道各有背景多项式 $P_j(t)$。[附录 F 的单通道归一化](https://github.com/the-omega-institute/trureturing-books/blob/71971bcbacb8957ac8be928c8f333858dc69abb9/books/omega-unification/zh/appendix-f-smooth-exposure-and-mixed-readings.md#L317-L349)

先在各通道分别把同一 $z$ 的权相加，以下只用合并后的权。令 $w_{1,z}=a_z,\ w_{2,z}=b_z$，取 $n+1$ 个共同互异正节点 $t_0,\ldots,t_n$，要求 $n>j$ 且 $n>j+\deg P_j$ 适用于两通道。令 $L=[t_0,\ldots,t_n]$、$S_1=\sum_{z>0}a_z z>0$、$S_2=\sum_{z>0}b_z z^2>0$，以 $H_j=t^jR_j^{\mathrm{raw}}$ 表示乘上 $t^j$ 的原始读数。则
$$
H_j(t)=t^jP_j(t)+\sum_z w_{j,z}\int y^{-j}E_{j+1}(zty)\,d\nu(y),
\qquad
E_k(x)=\int_1^\infty v^{-k}e^{-xv}\,dv .
$$
$L$ 消去 $t^jP_j(t)$。在 $z=0$ 时，$y^{-j}E_{j+1}(0)=y^{-j}/j$ 对 $t$ 为常数，故零质量层也从读数消失，且对 $S_j$ 无贡献。四节点可同时消去牛顿仿射背景和真空常数背景，两通道各有未知线性项时至少取五节点。

令 $\lambda$ 为均匀单纯形概率按 $\sum_i s_i t_i$ 的推前。Hermite–Genocchi 公式为 $Lf=(1/n!)\int f^{(n)}(t)\,d\lambda(t)$。记
$$
m=n-j,\qquad
D_m=\int t^{-m}\,d\lambda(t),\qquad
q_m(x)=e^{-x}\sum_{k=0}^{m-1}\frac{x^k}{k!},\qquad
A(x)=\int e^{-tx}\,d\lambda(t).
$$
其中 $D_m>0$。对 $z>0$ 直接求 $t$ 的 $n$ 阶导数，
$$
\begin{aligned}
\partial_t^n(t^j\log t)&=(-1)^{m-1}j!(m-1)!\,t^{-m},\\
\partial_t^n\bigl[y^{-j}E_{j+1}(zty)\bigr]
&=(-1)^n y^{-j}(zy)^n E_{1-m}(zty)
 =(-1)^n(m-1)!\,z^j t^{-m}q_m(zty).
\end{aligned}
$$
后一式用 $\int_1^\infty v^{m-1}e^{-xv}\,dv=(m-1)!x^{-m}q_m(x)$。于是
$$
\widehat M_j=\frac{(-1)^{j+1}j!}{S_j}\frac{L H_j}{L(t^j\log t)}
           =\int \kappa_j(y)\,d\nu(y),\qquad
\kappa_j(y)=\frac{1}{S_jD_m}\sum_{z>0} w_{j,z}z^j\int t^{-m}q_m(zty)\,d\lambda(t).
$$
因为 $q_m'(x)=-e^{-x}x^{m-1}/(m-1)!$，求 $y$ 导数的链式因子 $zt$ 使 $t^{-m}$ 完全约去，
$$
\kappa_j'(y)=-\frac{y^{n-j-1}}{(n-j-1)!\,S_jD_{n-j}}
                \sum_{z>0}w_{j,z}z^n A(zy).
$$
设 $U=\kappa_1,\ V=\kappa_2$，并令
$$
R(y)=\frac{U'(y)}{V'(y)}
    =c\,y\,Q(y),\qquad
Q(y)=\frac{\sum_{z>0}a_z z^n A(zy)}{\sum_{z>0}b_z z^n A(zy)},\qquad
c=\frac{S_2D_{n-2}}{(n-2) S_1D_{n-1}}>0.
$$
正质量层权非负且每通道至少有一正权时，$U,V>0$ 且 $U',V'<0$ 于 $y>0$。两核连续延至 $U(0)=V(0)=1$，并各自趋于 $0$ 于 $y\to\infty$。

## 单纯形核的严格对数凹性

将最小节点写成 $u>0$，其余节点为 $u+c_i$，其中 $c_i>0$。用其余节点的重心坐标 $s_1,\ldots,s_n$ 积分，密度为 $n!$，剩余坐标为 $1-\sum_i s_i$。取 $v_i=\log s_i$ 和 $s=\log x$，忽略零测度边界，得到
$$
e^{u e^s} A(e^s)
 =n!\int_{\sum_i e^{v_i}<1}
       \exp\!\left(\sum_i v_i-\sum_i c_i e^{s+v_i}\right)\,dv .
$$
$\{v:\sum_i e^{v_i}<1\}$ 为凸集，乘上其指示函数后，被积函数在 $(s,v)$ 联合对数凹。积分有限且严格正。Prékopa 边缘化给出 $\log A(e^s)+u e^s$ 凹。由于 $A$ 是紧支撑概率的拉普拉斯变换，左式光滑，故
$$
\frac{d^2}{ds^2}\log A(e^s)\le -u e^s<0 .
$$
最小节点的严格正性直接提供了严格性。[Prékopa 边缘化定理，Saumard 与 Wellner，定理 3.3](https://doi.org/10.1214/14-SS107)

设 $K_z=z^n A(zy)$，$H_z=y\,\partial_y\log K_z$。上式给出同一 $y>0$ 下 $H_z-H_{z'}\ge u y(z'-z)>0$ 对 $z<z'$ 成立。对 $Q$ 求导并按质量层配对，
$$
yQ'(y)=
\frac{\sum_{0<z<z'}(a_zb_{z'}-a_{z'}b_z)\,K_zK_{z'}(H_z-H_{z'})}
     {(\sum_{z>0}b_z K_z)^2}.
$$
在共同正权层上，$a_z/b_z$ 非增恰使各配对系数非负，因而 $Q'\ge0$。相同质量已经合并，重复的比值只使相应配对为零。至少一对比值不同时 $Q'>0$ 于全部 $y>0$。由交叉乘积式，同一充分条件也适用于各通道有零权的情形，只要两个 $S_j$ 都为正并且每对满足 $a_zb_{z'}\ge a_{z'}b_z$。在这些条件下，
$$
R'(y)=c[Q(y)+yQ'(y)]\ge c\,Q(y)>0.
$$
因此常比或单层时，$R$ 仍严格增。若 $a_z=k_1 w_z,\ b_z=k_2 w_z$，则 $Q=k_1/k_2$，恰与 $c$ 中的 $k_2/k_1$ 约去，恢复比例权的导数比。

## 严格凹图与总权锐区间

以 $x=V(y)$ 写 $\phi(x)=U(V^{-1}(x))$，则 $\phi'=R(y)>0$，$\phi''=R'(y)/V'(y)<0$。设 $r(y)=U(y)/V(y)$。因为两核在无穷处趋零，
$$
r(y)=\frac{\int_y^\infty R(s)(-V'(s))\,ds}{\int_y^\infty (-V'(s))\,ds}>R(y),
\qquad
r'(y)=\frac{V'(y)}{V(y)}(R(y)-r(y))>0 .
$$
严格不等式来自 $R$ 严格增且 $-V'$ 在整个尾区间为正。$r(0+)=1$。在任意 $y_0>0$ 之后有 $R(y)\ge c\,y Q(y_0)$，故 $r(y)\to\infty$。有限截止带上只用其两端的 $r$ 值。

写精确读数 $N=\widehat M_1,\ B=\widehat M_2$。正读数可行当且仅当 $\varrho=N/B\in[r(\ell),r(h)]$，因为 $\varrho$ 是 $r$ 在概率 $V\,d\nu/B$ 下的平均，且每个可行比值由 $y_*=r^{-1}(\varrho)$ 处单原子生成。以 $\Delta=V(\ell)U(h)-V(h)U(\ell)>0$ 记行列式，锐区间为
$$
\begin{aligned}
T_{\min}&=B/V(y_*),&
T_{\max}&=t_\ell+t_h,\\
t_\ell&=\frac{B U(h)-N V(h)}{\Delta},&
t_h&=\frac{N V(\ell)-B U(\ell)}{\Delta}.
\end{aligned}
$$
$t_\ell,t_h$ 非负，且恰在 $\varrho$ 位于开区间时同时为正。

对任一相容测度，令 $T=\nu([\ell,h])>0$ 及 $x=B/T$。在概率 $d\nu/T$ 下应用 Jensen，得 $\varrho x\le\phi(x)$。$\phi(x)/x=r(V^{-1}(x))$ 严格递减，所以 $x\le V(y_*)$，即 $T\ge T_{\min}$。凹图在端点弦 $u=\alpha x+\beta$ 上方，且 $\beta=\Delta/(V(\ell)-V(h))>0$，积分得 $N\ge\alpha B+\beta T$，即 $T\le T_{\max}$。严格凹性使 Jensen 取等唯一对应 $T_{\min}\delta_{y_*}$，弦界取等唯一对应 $t_\ell\delta_\ell+t_h\delta_h$。两测度作凸组合可保持读数并取遍全部中间总权。

当 $\varrho$ 等于任一带端比值时，唯一可行测度集中于该带端，两界相等。若带退化成一个点，直接检验两读数是否同倍于该点的核，并以该倍数给出总权。双零读数对应唯一零测度。仅一项为零、任何负读数、或正读数比值在带外时无解。若另有总权上限 $M$，锐区间与 $[0,M]$ 取交。

## 反序双层与极值互换

任意固定互异正节点和 $0<z_1<z_2$ 都允许用反序权造成曲率换号。有限指数除差给出
$$
A(x)=(-1)^n n! x^{-n}\sum_{i=0}^n
      \frac{e^{-t_i x}}{\prod_{k\ne i}(t_i-t_k)}
    =C x^{-n}e^{-u x}\bigl(1+O(e^{-\delta x})\bigr)
    \quad(x\to\infty),
$$
其中 $C>0$，$\delta$ 是第二小节点到 $u$ 的间隔，由同一有限和可逐项求导。因此 $H_{z_2}-H_{z_1}$ 渐近于 $-u(z_2-z_1)y$。令 $b_1=1$，固定 $0<q_1<q_2$ 并置 $a_i=q_i b_i$。选一个充分大的 $y_0$，取 $b_2=K_{z_1}(y_0)/K_{z_2}(y_0)$，使 $y_0$ 处 $Q$ 是 $q_1,q_2$ 的等权平均。此时
$$
R'(y_0)/c=(q_1+q_2)/2+(q_2-q_1)(H_{z_2}-H_{z_1})/4<0.
$$
固定这些权后，$y\downarrow0$ 时 $R'(y)/c\to Q(0)>0$。$y\to\infty$ 时，较重层在 $Q$ 中的份额指数趋零，$R'(y)/c\to q_1>0$。中间点的严格负号容许用正有理数逼近 $b_2$，取有理 $q_1,q_2$ 即给出有理反序权。连续性给出至少两次换号。这里图的二阶导数符号与 $R'$ 相反。

显式例取共同节点 $(1,2,3,4)$、平方质量 $(1,2)$、牛顿权 $(1,576)$、真空权 $(1,64)$。有限指数除差化为
$$
A(x)=e^{-x}\left(\frac{1-e^{-x}}{x}\right)^3,\quad
d(y)=64e^{-y}(1+e^{-y})^3,\quad p(y)=\frac{d(y)}{1+d(y)}.
$$
$p$ 是重层在 $Q$ 分母中的份额，故 $Q=1+8p$，且
$$
R'(y)/c=1+8p-8yp(1-p)\left(1+\frac{3e^{-y}}{1+e^{-y}}\right).
$$
复算从广义指数积分的原始除差独立计算两核的前两阶导数，在 $y=1,4,10$ 处分别验得 $R'$ 在 $(4.3864,4.3865),\,(-1.4786,-1.4785),\,(0.4022,0.4023)$。在 $y=4$ 处还有 $r(4)<R(4)$，故 $r'(4)<0$。

同一反例在 $[\ell,h]=[79/10,81/10]$ 上满足 $R'\in[-0.126351519668,-0.030748036794]$，由 200 个相接有理闭区间上的 Arb 包围给出。$r(\ell)-R(\ell)$ 包在 $[0.090111813975,0.090111813976]$。令 $W=U-VR$，则 $W'=-VR'>0$，所以 $W>0$ 于全带，并有 $r'=-V'W/V^2>0$。此时 $\phi''>0$，但 $\phi(x)/x$ 仍严格递减，弦截距仍为正。凸 Jensen 给 $T\le B/V(y_*)$，凸图的弦上界给 $T\ge t_\ell+t_h$。严格凸性的取等条件分别选出单原子与端点混合，凸组合填满区间。取精确读数 $(N,B)=(243/50000000000,1/1000000000)$，Arb 将最小总权包在 $[0.215543939784,0.215543939785]$，最大总权包在 $[0.216558845472,0.216558845473]$。原凹图公式若保留其极值方向，在这组正权上会给出颠倒的两端。

任意已知非负权也有通用的锐界表述。令 $r=U/V$、$g=1/V$。对 $B>0$ 有 $(N/B,T/B)=\int (r,g)\,d\mu$，其中 $d\mu=V\,d\nu/B$ 是概率，且反向构造 $d\nu=(B/V)\,d\mu$ 成立。因此把曲线 $(r(y),g(y))$ 取紧凸包，在第一坐标 $N/B$ 读出竖截面的上下端，即为 $T/B$ 的锐界。任一端属于某条支撑直线，凸表示中的原曲线点必须在该线上。取线上原曲线点的两极端即可表示该端，故每个总权极值至多需要两个截止原子。即使 $r$ 在截止带内折返，此表述也适用。

## Arb 复算

有序例取非等距节点 $(1,4/3,7/4,2)$，平方质量 $(1/4,1/2)$，合并权 $(a,b)=((2,1),(1,1))$。程序的输入把 $1/4$ 拆成两层，另含一个零质量层。截止带为 $[1,3/2]$，精确读数为 $(19/20,1/2)$。单原子位置在 $[1.234860106541,1.234860106542]$，总权下端在 $[1.124827211911,1.124827211912]$，总权上端在 $[1.135165730551,1.135165730552]$。

在复算文件所在目录运行。输出以 $10^{12}$ 为公共分母，每对整数给出向外取整的闭区间。复算使用 Python 3.12.13、python-flint 0.9.0 和 256 位 Arb。程序从 $H_j$ 出发，使用 $\partial_y[y^{-j}E_{j+1}(zty)]=-y^{-j-1}e^{-zty}$，并与单纯形公式核对导数比。[复算程序](ch39-ordered-newton-vacuum-weights.py)

~~~sh
python3 -B ch39-ordered-newton-vacuum-weights.py
~~~

程序 SHA-256 为 **05a4fbf5f4c4bdb06de0d17fe4369e812080fe52296147d0b6e5f9bbef5dd4a0**。默认标准输出含末行 LF 共 995 字节，SHA-256 为 **b1eccf4452df3ad2c3d7f27ef775150da1e02cb214e5cfc87945605f2464a607**。固定基线的脚本与标准输出也复算并匹配各自已公开的哈希。

本结论是有限已知谱、共同截止测度、共同节点、已标定的背景次数和两个精确归一化读数下的书面证明与 Arb 证书。物理第四问仍需由同一主联络给出质量层及两通道权、外部 $M_P$、共同移尺及背景模型，并导出对应的引力和真空读数。原四问仍开放。
