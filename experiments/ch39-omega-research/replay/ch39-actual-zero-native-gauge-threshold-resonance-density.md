# 实际黎曼零点上原生规范阈值共振的双尾密度

在标记五步环面、周期自旋和同一短味线诱导的标准模型中心联络下，记 $J$ 为下文定义的无量纲相对一圈阈值投影。对全部正非平凡零点的纵坐标按高度排序，每个零点按重数计。每个固定实阈值的严格超阈和低阈事件都有自然密度，分别等于相位环面上的 Haar 面积。记 $\delta_\pm(h)=\operatorname{dens}\{n:\pm J(\gamma_n)>h\}$。当 $h\to+\infty$，

$$
\delta_+(h)\sim K_+e^{-15\pi h/22},\qquad
\delta_-(h)\sim K_-e^{-30\pi h/67},\qquad 0<K_\pm<\infty .
$$

四个五阶点上的 $L$ 弱双重态给出正尾。六个恰九阶点上的 $u^c$ 弱单态给出负尾。结论是指定模型中的书面推导。使用固定的壳钟、内谱和同一联络处方。第 39 章原四问仍开放。[bbdcc460c 的壳钟](https://github.com/the-omega-institute/trureturing-experiments/commit/bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0) · [08fa82013 的 Dirac 对与一圈迹](https://github.com/the-omega-institute/trureturing-experiments/commit/08fa82013dca1abc23019ead0b823d2f8099ed48) · [短味线诱导的中心联络](ch39-hypercharge-from-native-short-flavor-line.md)

## 相对一圈读数

写 $z=(x,y)^{\mathsf T}\in\mathbb T^2=\mathbb R^2/\mathbb Z^2$，坐标以周为单位。原壳给出

$$
\theta_d=\arccos(1-d/1734),\qquad
\omega=(\theta_{724}-\theta_{244},\,\theta_{804}-\theta_{244}),\qquad
z(\gamma)=\gamma\,\omega/(2\pi)\pmod{\mathbb Z^2}.
$$

短磁线 $u=e^{12}$ 的饱和零平面周期格为 $N_u=\langle E_3,E_4\rangle_{\mathbb Z}$。补边 $d=E_3-E_4$ 的度量对偶为 $\ell=e^3-e^4$，短味线沿 $d$ 的和乐为 $\exp(2\pi i(x-y))$。拉回中心字符为 $\chi=(x-y)\ell$。一个六倍超荷 $q=6Y$、味符号 $\epsilon=\pm1$ 的不可约表示在 $N_u$ 上读出 $\epsilon z+q(x-y)(1,-1)^{\mathsf T}$。逐手征的对偶等谱允许去掉整体 $\epsilon$，故有效角为

$$
a_r=M_r z,\qquad M_r=I+r\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad r=\epsilon q.
$$

中心字符在长磁线 $v$ 的整个零周期格上消失。其和乐只差整体味反号，故五种表示共享同一长线正谱。满秩线 $w$ 的常曲率正谱对平坦修饰不变，平移基点可吸收该修饰。三个手征零模在每个正高度均计入低能基准。每个共用的正质量层都有整代群迹 $(2,2,2)$，因此 $v,w$ 两条线在相对阈值中逐层消去。中性场的规范迹为零。[零周期格及三重核](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数) · [共同正谱与一圈归一化](ch39-native-dirac-tower-gauge-threshold-projection.md#一圈迹与全部相对匹配)

令 $A_i=\alpha_i^{-1}$，三支顺序为 $(Y_{\rm GUT},SU(2)_L,SU(3)_c)$。标准模型一圈斜率参数为 $b=(41/10,-19/6,-7)$，其相邻差比为 $(b_2-b_3)/(b_1-b_2)=115/218$。取投影 $P=(115,-333,218)/30$，所以 $P b=P(1,1,1)^{\mathsf T}=0$。若用 $R=[218(A_2-A_3)-115(A_1-A_2)]/333$ 的尺度消元约定，则 $P A=-(111/10)R$。这个符号固定了两尾的方向。

对每个正平方本征值 $\lambda$，一侧内手征的一个态与另一侧配成一个四维 Dirac 模，质量为 $M\sqrt\lambda$。一个 Dirac 模给 $\Delta b_i=4T_i/3$，在相对质量匹配中给

$$
\frac{\Delta b_i}{2\pi}\log\frac{M\sqrt{\lambda}}{M\sqrt{\lambda_*}}
=\frac{T_i}{3\pi}\log\frac{\lambda}{\lambda_*}.
$$

这里 $g_1^2=(5/3)g_Y^2$，$T_1=(3/5)d_3d_2Y^2$。弱和色基表示的迹为 $1/2$，各乘另一群的表示维数。表中 $T=(T_1,T_2,T_3)^{\mathsf T}$，$c_j=PT(j)$。

| 场 $j$ | $6Y$ | $\epsilon$ | $r_j$ | $T(j)$ | $c_j$ |
| --- | ---: | ---: | ---: | --- | ---: |
| $Q$ | $1$ | $1$ | $1$ | $(1/10,3/2,1)$ | $-9$ |
| $U=u^c$ | $-4$ | $-1$ | $4$ | $(4/5,0,1/2)$ | $67/10$ |
| $D=d^c$ | $2$ | $-1$ | $-2$ | $(1/5,0,1/2)$ | $22/5$ |
| $L$ | $-3$ | $1$ | $-3$ | $(3/10,1/2,0)$ | $-22/5$ |
| $E=e^c$ | $6$ | $-1$ | $-6$ | $(3/5,0,0)$ | $23/10$ |

写 $D_{u,+}^2(a)$ 为短线平方算子的正手征块，并用 $\det^+$ 只取严格正谱。采用同一热核减法或等价的谱 $\zeta$ 正规化，

$$
J(z)=\frac{1}{3\pi}\sum_{j}c_j\,\log\det{}^+D_{u,+}^2(a_{r_j}).
$$

$\sum_j c_j=0$，所以可以在每个对数中减去同一个正规相位的行列式，并消去相位无关的共同减法。无额外零模时，各场的局域热系数相同，故共同质量单位也消去。若使用完整的双手征正谱，须把行列式对数除以二。下文的谱与重数已固定在单手征约定。[两枚实际零点的同一热核处方](ch39-two-actual-native-dirac-determinant-thresholds.py)

## 单手征谱与局部行列式

在 $(E_3,E_4)$ 的整基中，

$$
H=\tfrac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},\qquad
H^{-1}=\tfrac13\begin{pmatrix}4&1\\1&4\end{pmatrix},\qquad
\lambda_m(a)=4\pi^2(m+a)^{\mathsf T}H^{-1}(m+a),\quad m\in\mathbb Z^2 .
$$

沿 $N_u$ 作 Fourier 分解。每个扇区的商二环面磁线次数为 $\pm1$，故给一个磁基态。自旋分解使这个基态在两个四维内手征块中各出现一次。横向场强 $B=\|u\|_{G}=\sqrt3$。磁振子与自旋项使单手征在每个扇区的能级为 $\lambda_m+4\pi Bk$，$k=0$ 的重数为一，$k\ge1$ 的重数为二。于是无零模相位的单手征热迹为

$$
K(t,a)=\coth(2\pi B t)\,\Theta(t,a),\qquad
\Theta(t,a)=\sum_{m\in\mathbb Z^2}e^{-t\lambda_m(a)}.
$$

所有场的 Fourier 格都是同一个 $\mathbb Z^2$。更换实提升 $z\mapsto z+n$ 时 $M_r n\in\mathbb Z^2$，相应地只需平移 $m$ 的标签。$M_r$ 是相位环面上的整映射，谱仍在原饱和周期格的对偶上求和。坐标同时反号也只是重排 Fourier 格。交换两坐标保持 $H^{-1}$，而 $M_{-2}=S M_1$，$S$ 为交换矩阵，所以 $Q,D$ 的整个短线正谱完全相同。[零平面的完整 Gram 与 Fourier 分解](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#用零平面完整-gram-矩阵求精确最坏谱隙) · [磁基态的重数](ch39-native-dirac-tower-gauge-threshold-projection.md#哪种平坦-sm-和乐会劈开阈值)

取一个正规锚点 $a_*\not\equiv0$，写相对对数为 $F(a)=\log\det{}^+D_{u,+}^2(a)-\log\det{}^+D_{u,+}^2(a_*)$。在 $a\not\equiv0$，

$$
F(a)=-\int_0^\infty \bigl[K(t,a)-K(t,a_*)\bigr]\,\frac{dt}{t}.
$$

Poisson 求和将 $\Theta$ 写成

$$
\frac{\sqrt{\det H}}{4\pi t}
\sum_{n\in\mathbb Z^2}e^{-n^{\mathsf T}H n/(4t)}e^{2\pi i n\cdot a}.
$$

差中的 $n=0$ 项全消。$0<t\le1$ 上，剩余项连同任意相位导数由高斯格和控制，且在固定的小复邻域内仍可积。$t\ge1$ 上，在任意正规相位附近全谱一致有隙，故相对积分为实解析函数。靠近 $a\equiv0$ 时选定接近零的实提升 $a'$，仅有 $m=0$ 的磁基态趋零，其正手征平方本征值为

$$
\lambda(a')=4\pi^2 a'^{\mathsf T}H^{-1}a' .
$$

在 $t\ge1$ 的积分里单独抽出 $e^{-t\lambda(a')}$。其余分支有固定正隙，在足够小的复邻域内指数衰减。抽出的贡献 $-\int_1^\infty e^{-\lambda t}\,dt/t$ 等于 $\log\lambda$ 加上在 $\lambda=0$ 解析的函数，后者的常数项为欧拉常数。因此

$$
F(a)=\log\lambda(a')+R_u(a')
$$

且 $R_u$ 在原点的邻域实解析、有界。在原点取极限给出两个收敛积分

$$
R_u(0)=\gamma_{\rm E}
-\int_0^1 [K(t,0)-K(t,a_*)]\,\frac{dt}{t}
-\int_1^\infty [K(t,0)-K(t,a_*)-1]\,\frac{dt}{t}.
$$

这也是删除该分支后在 $a'=0$ 的相对 $\zeta$ 行列式。对去零谱做 Mellin 变换，小时间热迹差里多出 $-1$，故乘 $1/\Gamma(s)$ 前出现 $-1/s$，取 $-d/ds$ 于 $s=0$ 时正好给 $\gamma_{\rm E}$。更换角提升只需重标趋零分支和剩余 Fourier 格，因此系数和余项在单位格接缝处相同。

## 扭点与局部面积

$M_r$ 的实特征值在对角和反对角方向分别是 $1$ 和 $d_r=1+2r$。由于两行之和给 $x+y$，$M_r z=0$ 在环面上强制 $y=-x\bmod1$，余下条件为 $d_r x=0\bmod1$。五个 $d_r$ 依次为 $(3,9,-3,-5,-11)$。共同分母为 $495$，逐个检验 $0\le k<495$ 的 $(k,-k)/495$ 即覆盖全部可能扭点。按精确阶去重，得到 $23$ 个点。

| 精确阶 | 点数 | 同时趋零的场 | $c_\Sigma$ | $J$ 的局部行为 | 面积指数除以 $\pi$ |
| ---: | ---: | --- | ---: | --- | ---: |
| $1$ | $1$ | $Q,U,D,L,E$ | $0$ | 有界，方向极限不同 | |
| $3$ | $2$ | $Q,U,D$ | $21/10$ | $-\infty$ | $10/7$ |
| $5$ | $4$ | $L$ | $-22/5$ | $+\infty$ | $15/22$ |
| $9$ | $6$ | $U$ | $67/10$ | $-\infty$ | $30/67$ |
| $11$ | $10$ | $E$ | $23/10$ | $-\infty$ | $30/23$ |

设 $p$ 为表中一点，$\mathcal S(p)$ 为其趋零的场，$z=p+\rho v$，其中 $|v|=1$。记 $G_j=4\pi^2 M_{r_j}^{\mathsf T} H^{-1}M_{r_j}$。由上节，沿所有方向一致地有

$$
\begin{aligned}
J(p+\rho v)&=\frac{c_\Sigma}{3\pi}\log\rho^2+B_p(v)+O(\rho),\\
B_p(v)&=B_p+\frac{1}{3\pi}\sum_{j\in\mathcal S(p)}c_j\log(v^{\mathsf T}G_jv),\\
B_p&=\frac{c_\Sigma R_u(0)+\sum_{j\notin\mathcal S(p)}c_j F(M_{r_j}p)}{3\pi}.
\end{aligned}
$$

$O(\rho)$ 来自实解析余项。每个 $G_j$ 正定，故 $B_p(v)$ 光滑有界。原点的径向对数和共同常数都消去。沿单位对角方向的极限为 $0$，沿单位反对角方向的极限为

$$
\frac{2}{3\pi}\sum_j c_j\log|d_{r_j}|
=\frac{1}{15\pi}\log\!\left(\frac{3^{88}11^{23}}{5^{44}}\right)>0 .
$$

取 $c_\Sigma\ne0$。令 $\sigma=-\operatorname{sgn}(c_\Sigma)$，$b=|c_\Sigma|/(3\pi)$。沿每一方向，$\sigma J=-b\log\rho^2+\sigma B_p(v)+O(\rho)$，其径向导数为 $-2b/\rho+O(1)$，在足够小的统一邻域内为负。对充分大的 $h$，该点贡献 $\sigma J>h$ 的径向截面由唯一半径

$$
\rho_h(v)=e^{-h/(2b)}\,e^{\sigma B_p(v)/(2b)}
             \bigl(1+O(e^{-h/(2b)})\bigr)
$$

分界。误差在单位圆上一致。因相位以周为单位，局部 Haar 面积为欧氏面积。积分 $\rho_h(v)^2/2$ 给出该点的首项 $C_p e^{-h/b}$，其中

$$
C_p=\frac12\int_0^{2\pi} e^{\sigma B_p(v_\phi)/b}\,d\phi\in(0,\infty).
$$

对于单场扭点，积分化为椭圆面积

$$
C_p=\frac{\pi}{\sqrt{\det G_j}}\,
    \exp\!\left(-\frac{3\pi B_p}{c_j}\right),\qquad
\sqrt{\det G_j}=4\pi^2 |d_{r_j}|\sqrt{5/3}.
$$

因此首项常数由同一相对热核的有限值精确给出。令 $p_{k/m}=(k/m,-k/m)\bmod\mathbb Z^2$，则

$$
\begin{aligned}
K_+&=\frac{\sqrt{3/5}}{20\pi}\sum_{k=1}^{4}
        \exp\!\left(-\frac{3\pi B_{p_{k/5}}}{c_L}\right),\\
K_-&=\frac{\sqrt{3/5}}{36\pi}\sum_{k\in\{1,2,4,5,7,8\}}
        \exp\!\left(-\frac{3\pi B_{p_{k/9}}}{c_U}\right).
\end{aligned}
$$

整体反号给同样的 $B_p$，所以第一和式有两对相同项，第二和式有三对。锚点的改动会给 $F,R_u$ 加同一个常数，在每个 $B_p$ 中消去。上式保留精确积分表达。

在这些互不相交的局部圆盘之外，$J$ 有界。原点附近也有界。负尾余下两组的面积指数分别是 $30\pi/23$ 和 $10\pi/7$，均大于 $30\pi/67+15\pi/67$。因此除开头的等价式外，还得到

$$
\begin{aligned}
\delta_+(h)&=K_+e^{-15\pi h/22}\bigl(1+O(e^{-15\pi h/44})\bigr),\\
\delta_-(h)&=K_-e^{-30\pi h/67}\bigl(1+O(e^{-15\pi h/67})\bigr),\\
\lim_{h\to\infty}\frac{\log\delta_+(h)}{h}&=-15\pi/22,\qquad
\lim_{h\to\infty}\frac{\log\delta_-(h)}{h}=-30\pi/67 .
\end{aligned}
$$

## Haar 面积就是实际编号密度

为核对 Weyl 判据，取 $m\in\mathbb Z^2\setminus\{0\}$。三个原相位 $z_d=e^{i\theta_d}$ 的实部分子为 $(745,505,465)$，公分母 $867$。相应虚部的根号内整数为 $(196664,496664,535464)$。它们各自和两两乘积都非平方，且 $z_d+z_d^{-1}$ 是非整数有理数。因此三者属于不同虚二次域，且均为无限阶。若三个 $z_d$ 的整数幂相乘为一，在复合域上对 Galois 共轭按某一个二次特征加权取积，特征正交使另外两个相位精确消去。留下 $z_d$ 的一个幂等于一，故其原幂指数为零。取三个指数为 $(-m_1-m_2,m_1,m_2)$，得 $\lambda=|m\cdot\omega|>0$。还可推出任何 $\gamma>0$ 的 $z(\gamma)$ 都不是扭点。若两个相位坐标有理，则两个正实提升均为有理数，给出两频率的有理比。[双钟的频率分离和序列证书](ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件)

对固定 $\lambda>0$，取 $X=e^\lambda$。Landau 公式给按重数计的和 $\sum_{0<\gamma\le T}X^{\rho-1/2}=O_\lambda(T)$，即使 $X$ 恰为素数幂也成立。函数方程与共轭把同高的实部 $\beta$ 和 $1-\beta$ 配对，故从该和换到 $\sum e^{i\lambda\gamma}$ 的误差至多为 $\sum(\cosh(\lambda|\beta-1/2|)-1)$。Ford–Zaharescu 的零点偏移计数界为 $O(T\log T\,e^{-u\log T/4})$，其中 $u$ 是离开临界线的距离。按 $u$ 积分并用 $\lambda\sinh(\lambda u)\le \lambda^2 u e^{\lambda u}$，对固定 $\lambda$ 的误差为 $O_\lambda(T/\log T)$。除以 $N(T)\sim T\log T/(2\pi)$ 后，每个非平凡 Weyl 字符都趋于零。负频率由共轭处理。改为恰好取前 $N$ 枚时，同高末段至多相差 $O(\log T)$ 个重数项，由 $N(T+1)-N(T-1)$ 控制。于是原双钟在实际计重编号上无条件地二维 Haar 等分布。[逐字符的公开推导](ch39-six-magnetic-box-frequency.md#逐字符的零点平均) · [Landau 公式与零点偏移界](https://arxiv.org/pdf/math/0405459v2)

删去有限个扭点后的环面连通，$J$ 在其上实解析。五阶与九阶点附近的相反发散使 $J$ 非常数。任意实数 $h$ 的水平集 $\{J=h\}$ 是非恒零实解析函数的零集，面积为零。严格上、下阈事件的边界都包含于相应水平集与有限扭点的并。因此每个固定实阈值的事件示性函数都可用连续函数夹逼，实际编号频率等于相应 Haar 面积。这个等式覆盖临界值和等号可能被个别编号命中的情况。先按编号取极限，再升高 $h$，即可把局部面积渐近用到 $\delta_\pm(h)$。

## 各表示的轻模与参考高度

记 $\Theta=(\Delta(A_1-A_2),\Delta(A_2-A_3))$ 为同一相对匹配的两个分量。单场附近的发散项为 $(T_1-T_2,T_2-T_3)\log\lambda/(3\pi)$。在五阶点附近，新增的轻模是一个完整的 $L$ 弱双重态 Dirac 对，相邻差趋向 $(+\infty,-\infty)$。恰九阶点给一个带色的 $u^c$ 弱单态 Dirac 对，两差趋向 $(-\infty,+\infty)$。十一阶的 $e^c$ 同时为色、弱单态，只使第一差趋向 $-\infty$。恰三阶点上 $Q,U,D$ 一起变轻，合计的投影群迹为 $(-2/5,-1/2)$，两差都趋向 $+\infty$，而 $J$ 趋向 $-\infty$。所有这些轻模质量按 $M\sqrt{\lambda}$ 趋零。给定任何有限的低能解耦尺度，充分大的行列式读数可进入该尺度之下。真实的一圈或多圈规范交汇还要联立两个差，在实际质量顺序下匹配并验证耦合窗。

对任意固定有限 $h$，两个事件均有正面积，因而各有无限多枚实际正零点并达到任意高的参考纵坐标。若固定目标 $z_t$ 并用一枚可变参考零点 $z(\gamma_n)$，则相对读数 $J(z_t)-J(z(\gamma_n))$ 的取值在两侧无界，正负尾交换指数并按固定偏移改变常数。固定参考时，改变目标只平移读数。固定阈值的自然密度给出首枚存在性。定量首命中需要对落在指定事件内的一个正面积盒给出显式有限样本差异界，或直接对其高度原像作经过认证的零点计数。此处的极限及隐藏常数没有给出该编号或实际物理交点。它也不提供随样本长度收紧阈值的联合极限。[有限正零点普查的独立例子](ch39-six-magnetic-box-frequency.md#矩形误差与有限编号范围)

## 复算

在本目录执行下列命令。程序使用 Python 标准库，校验固定谱和联络输入的 SHA-256，复用原表示表，用精确分数推导 $c_j$，遍历模 $495$ 的全部反对角剩余类，并输出各阶扭点及以 $\pi$ 为单位的精确指数。十进制指数为显示近似。首项常数采用上面的精确积分式。[有限复算程序](ch39-actual-zero-native-gauge-threshold-resonance-density.py)

~~~sh
python3 -B ch39-actual-zero-native-gauge-threshold-resonance-density.py
~~~
