# 外支实际零点的精确规范交汇与角、半径二维稳定

在第 $2\,852\,211\,511$ 枚正零点，固定实际首钟联络和正差钟角 $d_*=93.415232595477\ldots$ 纳周。沿用五座味塔、原两档场表与三支 1 TeV 规范中心。已有严格规范流证书给出 $0.86198<y_t(1\,\mathrm{TeV})<0.86213$ 中一个值，使三支逆耦合在约 $4.8296\times10^{14}$ GeV 精确相等。现在添加一个中性、对原规范流无反作用的有效四形式扇区。在同一角、同一参考 KK 尺度，可以构造**角与紧化半径两方向的严格局部极小**，其能量可在给定非负带内预先指定。[实际双钟与精确规范交点](ch39-outer-actual-zero-exact-gauge.md) · [二维 Hessian 区间证书](ch39-outer-four-form-stable-crossing.json)

取 $x=\log(M/M_0)$，以 $M_0^4$ 为能量单位，$M_0=2\times10^{16}$ GeV。用十九态壳、单素数 $2$ 的实际相位和温比 $29/21$，记原物质绕行势和热势之和为 $B=U+W$。对电荷为 $1$、角耦合为 $\sin(2\pi d)$ 的四形式支，取有效势
$$
 V(x,d)=B(x,d)+a e^{4x}+b e^{8x}+c e^{12x}
       +\tfrac12 A e^{12x}[1-\sin(2\pi d)]^2 .
$$
幂次 $12$ 来自四紧维上纯外部四形式在固定电荷时的尺度律。允许任意 $0\le b\le10^{-15}$ 与指定的 $0\le V_0\le10^{-15}$。在 $(0,d_*)$ 令
$$
 A=\frac{B_d}{[1-\sin(2\pi d_*)]2\pi\cos(2\pi d_*)}.
$$
证书给 $1.4746\times10^{-8}<A<4.5530\times10^{-7}$，故 $A$ 可取正，角力恰好抵消。再以 $V=V_0$、$V_x=0$ 唯一解出两个有号系数 $a,c$，线性系统的行列式为 $8$。$A$ 由该角的物质与热力确定，所给区间是该数的包围。真空能来自这两项的标定。角耦合、固定电荷支、素数处方与无反作用假设都是本构造的新输入。[内角带的四形式排除及尺度律](ch39-off-stationary-prime-radial-strip.md)

## 对角与混合导数的共同检验

设 $P=(\partial_x-4)(\partial_x-12)$。四形式的 $e^{12x}$ 消去其径向 $P$ 项，而它的混合导数恰为自身角力的十二倍。在角力已抵消处，
$$
 V_{xx}=PB-16b-48V_0,\qquad V_{xd}=(\partial_x-12)B_d .
$$
三个局部项均与角无关。原物质角曲率满足 $4.2566196<U_{dd}<33.888472$。在零角处 $U_d=0$，这两个界沿正短弧积分也包围 $U_d(d_*)$。正质量物质核的全和给 $|PU|<1.1710\times10^{-14}$。为包围混合导数，$(\partial_x-12)U_d$ 只保留重档的质量导数核 $2\lambda^2 I_1$ 与角色导数，后者的绝对值至多 $12\pi|\ell|$。用 $I_1\le2(\pi^2q_*)^{-3}$。直径 $J=12$ 内用 $|\ell|\le J$，外部以
$$
 \sum_{j>J}(20j^3+10j)\,j(j^2/2)^{-3}
 \le160/J+80/(3J^3)
$$
覆盖。代入原 153 个重分量和 $1/(16\sqrt5)$ 因子给出 $|(\partial_x-12)U_d|<8.941\times10^{-13}$。[格和、正质量核与热核曲率](ch39-shell-statistics-radial-vacuum.md)

在参考点，各壳指数为 $k_j=\Re[(e^{2\pi i d}-1)2^{i\gamma}\omega^j]/(T\lambda)$，$Z=\sum_j(m_j/19)e^{k_j}$。指数在径向按 $e^x$ 伸缩，热势的前因子按 $e^{10x}$ 伸缩，$\tau=T\lambda^2$。在倾斜份额下直接得到
$$
 PW=\tau(12\log Z-5\langle k\rangle-\operatorname{Var} k),\quad
 W_{dd}=-\tau(\langle k_{dd}\rangle+\operatorname{Var} k_d),\quad
 (\partial_x-12)W_d=\tau(\langle k_d\rangle-\operatorname{Cov}(k,k_d)).
$$
实际编号给 $PW>1.5167\times10^{-13}$。四形式的角向二阶导数为 $A(2\pi)^2[\cos^2(2\pi d_*)+(1-\sin(2\pi d_*))\sin(2\pi d_*)]$。在上述全部 $b,V_0$ 上，区间运算给
$$
 V_{xx}>7.5964\times10^{-14},\qquad V_{dd}>4.25545,\qquad
 |V_{xd}|<3.04868\times10^{-7},\qquad \det D^2V>2.30317\times10^{-13}.
$$
二维 Hessian 正定，故所得驻点在两方向上是严格局部极小。首钟味联络、形状、其余场与标签都在此测试中固定。它们的联合变分和无拟合地确定 $A,a,c$ 属于尚未完成的动力学问题。[实际零点与全部 Hessian 项重放](ch39-outer-four-form-stable-crossing.py)

~~~sh
python3 -B ch39-outer-four-form-stable-crossing.py
~~~
