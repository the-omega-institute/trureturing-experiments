# 十九态双味盒外支的自由 Wilson 降能界

对于同时通过十九态双味盒及外支精确规范交汇的已认证编号族，原 609 势沿同一联络的 Wilson 短线严格向内降能。两个角号、整段 \(93.405\le10^9|d|\le93.423\) 的归一向外斜率均大于 \(3.56598\times10^{-7}\) 每周。同号试探角 \(|d|=71/1622946680\) 周的能量至少低 \(8.85388\times10^{-15}M_0^4\)。有限维非交换 Gibbs 项也有同一按绕行权归一的一阶力上界。总预算为两单位仍排除驻定。[同编号族][shell] · [原刚度][stiffness] · [有理证书][data]

## 固定同一联络和场表

外支采用原相邻步 Serre 族，\(u\in U_{0.005}=[0.005,0.495]\cup[0.505,0.995]\)。稳定纤维的固定行列式 HYM 联络光滑，物理取向下自对偶。平凡行列式、第二陈数三和等变 HYM 唯一性给出荷三 \(SU(2)\) 联络及保联络的 \(C_5\) 提升。原 Toeplitz 界因此逐点适用到整个稳定首钟窗。场表沿用五座 Dirac 味塔、两档共 168 个周期复标量分量、自旋 \(0011\)、零标量 VEV，参考尺度 \(M_0=2\times10^{16}\,\mathrm{GeV}\)。令 \(F_A\) 为除以 \(M_0^4\) 的原一圈相对物质势。只改平坦角色 \(d(0,0,1,-1)\)，固定该编号的 \(A=A(u_n)\)、尺度和源。两种角号均沿 \(d=\sigma r\)、\(r>0\) 作比较。\(F_A\) 偶，且 \(F_A'(r)>Kr\)，其中 \(K=359059/50000\)，在 \(0<r\le93.49\times10^{-9}\) 周成立。[稳定域和规范流][outer] · [Serre 构造和物理取向][serre] · [场表、Toeplitz 见证与全窗漂移][stiffness]

十九态读数分别用 \((29,443)\) 和 \((31,389)\)。每张核的对角为 \((1/24,1)\)，原 609 路由若取其对角占据，则读取 \((K_{11},K_{22})/\operatorname{Tr}K=(1/25,24/25)\)。三个高度的平移 \(c\) 和半宽 \(h\) 所控制的非对角相干 \(C_i\) 不进入这项作用。固定某一对的锚和素数相位，\(b=(z_p+24z_q)/25\)、\(z_j=e^{i\gamma_n\log j}\)，故 \(|b|\le1\)。同一估计适用于任意固定的凸混合 \(b\)。两张用于味读数的核本身不规定物理作用采用哪种混合。[核的构造][shell] · [原占据规则][density] · [原外支两枚的 609 力][old]

## 原 609 势及有限能差

令 \(\lambda=10^9\,\mathrm{GeV}/M_0=1/20000000\)、\(N=21\cdot609\)。原 29 汇的归一复荷 \(Y=N^{-1}\sum_a j_a Q_a\) 满足 \(|Y|\le1\)，因为 \(\sum_a j_a=N\) 且每个 \(Q_a\) 是单位复荷的平均。用固定正参考概率 \(\mathbb E_0\) 定义
\[
G(d)=-\frac{\lambda^2}{N}\log \mathbb E_0
 \exp\!\left(\frac{N}{\lambda}\Re\!\left[Yb(e^{2\pi i d}-1)\right]\right),
\qquad E_\sigma(r)=F_A(r)+G(\sigma r).
\]
求导后 Gibbs 平均内的每态导数绝对值至多 \(2\pi\lambda\)。取有理上界 \(P=2(355/113)\lambda=71/226000000\) 每周，定义 \(r_1=P/K=71/1622946680\) 周。对从 \(r_1\) 到任一外支点的整条自由短线，
\[
 E_\sigma'(s)>K(s-r_1),\qquad
 E_\sigma(r)-E_\sigma(r_1)>\tfrac12 K(r-r_1)^2 .
\]
代入闭窗下端 \(r_{\mathrm{lo}}=93405/10^{12}\) 得斜率 \(>3.56598\times10^{-7}\) 每周和能差 \(>8.85388\times10^{-15}\) 个 \(M_0^4\)，即 \(>1.41662\times10^{51}\,\mathrm{GeV}^4\)。\(d>0\) 时减小 \(d\) 降能，\(d<0\) 时增大 \(d\) 降能。比较固定同一 \(A(u_n)\) 和同一源，允许离开规范交汇集。若把规范等式作为硬约束，须另证允准的试探方向及约束内的能量排序。[原路由归一][route] · [精确比较角及能差][data]

## 非交换 Gibbs 项的绕行预算

在固定有限维空间上，取任意 Hermitian \(X_0\) 以及有限个指数谐波，令
\[
X(d)=X_0+\frac{N}{\lambda}\sum_{k\ne0}\Re(B_ke^{2\pi i k d}),
\quad
G(d)=-\frac{\lambda^2}{N}\log\!\left(\frac{1}{D}\operatorname{Tr}e^{X(d)}\right),
\quad \Re Z=(Z+Z^\dagger)/2 .
\]
这里 \(D\) 是维数，\(X\) 是 Gibbs 指数，采用物理 Hamiltonian 时把负号及逆温度吸收进 \(X\)。允许加任意与 \(d\) 无关的归一常数。Duhamel 导数给出
\[
\frac{d}{dd}\operatorname{Tr} e^{X(d)}
=\int_0^1\operatorname{Tr}\big(e^{(1-a)X(d)}X'(d)e^{aX(d)}\big)\,da
=\operatorname{Tr}(e^{X(d)}X'(d)).
\]
因此 \(G'(d)=-(\lambda^2/N)\operatorname{Tr}(\rho_d X'(d))\)，其中 \(\rho_d=e^{X(d)}/\operatorname{Tr}e^{X(d)}\) 正且迹一。用 \(|\operatorname{Tr}(\rho_d X')|\le\|X'\|_{\mathrm{op}}\) 得
\[
 |G'(d)|\le2\pi\lambda W,\qquad W=\sum_{k\ne0}|k|\|B_k\|_{\mathrm{op}}.
\]
这个约定对每项用 Hermitian 实部。若写成一对 \(C_ke^{2\pi i k d}+C_k^\dagger e^{-2\pi i k d}\)，对应 \(B_k=2C_k\)。原 609 是对角特例，\(B_1\) 的对角是各态 \(Yb\)，参考概率和减去的常数项并入 \(X_0\)。

这一力界适用于替代原统计项的单个 Gibbs 势，也适用于多个 Gibbs 势相加。相加时预算累加，每项按其导数相对于 \(2\pi\lambda\) 的实际单位计入。总预算 \(W\le1\) 保留原斜率及能差。若 \(W\le2\)，用 \(r_2=2P/K\) 比较，向外斜率仍 \(>4.24395\times10^{-8}\) 每周，且能差 \(>1.25405\times10^{-16}M_0^4\)。单个二次绕行或总共两个单位一阶绕行皆在此范围。若要驻定，必要条件为
\[
 W>\frac{K r_{\mathrm{lo}}}{P}
 =\frac{757956673227}{355000000000}>2.13508 .
\]
原 609 若已计一单位，附加一单位仍不足，附加两单位时总预算至多三，本界不判定驻定。

若其余自由参数的每个固定值都满足同一刚度、同一力预算，并且采用共同的角定义域和能量单位，则上述能差下界逐参数成立。对两边取同一参数集的下确界，有限的约化势仍保持统一正能差。这里可用低于精确有理下界的公开小数来保留严格不等号。若显式令 \(b=b(d)\)，则原 609 项的导数界须另加 \(\lambda |e^{2\pi i d}-1||b'(d)|\)。若约束使可行的其他参数集随角改变，也须重新检验可行性与比较。

## 算术编号与模型结论

已发表的四钟计重 Haar 证明和三处显式舍入阈值给出的充分判据集合，计重自然密度为 \(1.4112\times10^{-22}\)。本项排除作用于其中每个编号，顶初值和共同规范尺度沿用逐编号可选的量词。相同的力比较也覆盖整个 \(U_{0.005}\) 和两个外支角带；此前两枚的 609 结论只需逐点应用，较粗的壳统计界则用于独立的角向和径向检验。这里给出正密度双味族的同联络有限能差及非交换扰动预算。[正密度充分判据][shell] · [原六枚比较][old] · [原壳统计界][radial]

《OMEGA MATH》所引冻结 RH 给出经典 ζ 非平凡零点的临界线定位。高度舍入、相位闭盒和计重密度来自独立算术输入。以上能差的有理端点可用整数和有理数逐项核对，连续热迹与 Gibbs 导数用书面证明。物理作用仍需给出原源参数与顶输入的共同选择律，以及足以补足 Wilson 力的真实耦合，并完成径向和完整真空检验。[OMEGA MATH][omega] · [冻结声明][rh]

从复算目录或下载包根目录运行 Python 3。程序读取原双味盒 JSON，并以精确分数复算公开的斜率、能差和预算门槛。

~~~sh
set -o pipefail
python3 -B ch39-joint-shell-free-wilson.py | cmp - ch39-joint-shell-free-wilson.json
~~~

[复算程序][code] · [有理证书][data] · [下载包](../ch39-omega-math-replay.zip)

[shell]: ch39-three-height-shell-outer-gauge.md
[outer]: ch39-outer-actual-zero-exact-gauge.md
[serre]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[stiffness]: ch39-c5-winding-toeplitz.md
[density]: ch39-ckm-density-609.md
[old]: ch39-six-actual-gauge-flavor-closure.md
[route]: ch39-actual-phase-609-stiffness.md
[radial]: ch39-shell-statistics-radial-vacuum.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[code]: ch39-joint-shell-free-wilson.py
[data]: ch39-joint-shell-free-wilson.json
