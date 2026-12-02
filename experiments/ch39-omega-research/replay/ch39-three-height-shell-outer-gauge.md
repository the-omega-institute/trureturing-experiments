# 同一实际零点的十九态壳味盒与外支规范交汇

固定原十九态壳的三类重数 $(6,7,6)$、源强平方比 $1/24$、高度平移 $c=1216.2192923$、半宽 $h=702.5938195$，以及两组依次固定的素数对 $(29,443)$、$(31,389)$。存在无穷多个同一计重编号，按三点最近零点读取时，两套完整 1 TeV CKM 与平方质量差比盒同时通过，并可在该编号的固定 Wilson 角处选择顶初值和共同规范尺度，使三支规范量精确相等。满足这个充分判据的编号集合具有计重自然密度 $1.4112\times10^{-22}$。原两枚参考锚各自在连续高度下通过本对读数，实际三点舍入后各自越出质量比盒。 [原连续高度壳][shell] · [外支规范窗][outer] · [有向 JSON][certificate]

## 固定输入与同一编号的量词

写 $0<\gamma_1\le\gamma_2\le\cdots$，按解析重数编号。三个有理偏移 $\tau=(c-h,c,c+h)=(513.6254728,1216.2192923,1918.8131118)$。给定 $n$ 后，$k_j(n)$ 是离 $\gamma_n+\tau_j$ 最近的正零点编号，平局取较小编号。同高重数给出同一高度，三个 $k_j$ 对两种读数共同使用。对 $i=1,2$，定义
$$
L_i=\log(q_i/p_i),\qquad v_i(n)=\{\gamma_n L_i/(2\pi)\},\qquad
C_i(n)=\frac1{19}\sum_{j=1}^3 w_j e^{i L_i(\gamma_{k_j(n)}-\gamma_n)},\quad w=(6,7,6).
$$
消除 $p_i$ 的共同行相位后，源的两列为 $(\alpha_i^s,\beta_i^s)$，指数 $s=2,1,0$ 对应 PDG 行序，$\alpha_i=p_i^{-1/2}$、$\beta_i=q_i^{-1/2}e^{-2\pi i v_i}$。取 $K_i=\left(\begin{smallmatrix}1/24&C_i/\sqrt{24}\\\bar C_i/\sqrt{24}&1\end{smallmatrix}\right)$，从 $S_iK_iS_i^\dagger$ 读四角及两个正特征值的比 $\rho_i=\lambda_-/\lambda_+$。CKM 四角盒是 $[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]$，质量差比盒为 $[0.000396,0.000404]$。两读数各有一张质量矩阵。 [相位与谱读法][offsets]

连续高度相干量为 $C_i^*=\sum_j w_j e^{iL_i\tau_j}/19$。若三处最大舍入误差至多 $\epsilon$，则 $|C_i(n)-C_i^*|\le L_i\epsilon$。取 $\epsilon=10^{-5}$，相位闭盒为下列有理中心各加减 $10^{-6}$ 周。两个参考编号只用来给出各自的盒中心和连续高度检验。Arb 同时覆盖整个源相位闭盒与整个相干误差矩形 $\Re,\Im\in[-L_i\epsilon,L_i\epsilon]$。下表列出最靠近上壁的一项 CP 角及质量比，JSON 也给出其余角和全部壁距的严格正下界。

| 固定素数对 | 原参考编号 | 相位中心（周） | $\delta$ 有向外包 | $\rho_i$ 有向外包 |
| --- | ---: | ---: | ---: | ---: |
| $(29,443)$ | 9,246,927,185 | 0.935276843575203370 | [1.1275380700, 1.1318275410] | [0.000399944236, 0.000400055792] |
| $(31,389)$ | 17,407,131,733 | 0.981410922658814822 | [1.1597392186, 1.1618229189] | [0.000400798114, 0.000400930478] |

原两枚 $\gamma_{n_i}$ 各自的 $v_i(n_i)$ 严格位于对应盒内部。对未来编号，要求 $v_1(n)$ 与 $v_2(n)$ **同时**在各自闭盒。另取 $\theta_j=\arccos(1-j/1734)$、$A=\theta_{724}-\theta_{244}$、$B=\theta_{724}-\theta_{804}$，令 $u_n=\{A\gamma_n/(2\pi)\}$，$d_n$ 为 $B\gamma_n/(2\pi)$ 在 $[-1/2,1/2)$ 的代表。取
$$
u_n\in[0.005,0.495]\cup[0.505,0.995],\qquad 10^9|d_n|\in[93.405,93.423].
$$
沿用原五塔、两档共 168 个周期复标量、自旋 $0011$、零标量 VEV 和 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 的规范流。在上面的两个有号外支闭带，对每个固定 $(u_n,d_n)$ 及每个 $y\in[0.8573,0.8659]$，$D_{12}$ 在物理能窗内有唯一且连续依赖 $y$ 的根。两顶端点的 $D_{23}$ 在该根处严格异号。故输入一个满足闭盒和舍入条件的编号 $n$，两套味读数随即确定，且存在同一个 $y_n\in(0.8573,0.8659)$ 和 $\mu_n\in[10^{13},10^{15}]\,\mathrm{GeV}$ 使 $A_1=A_2=A_3$。这里允许 $y_n,\mu_n$ 随 $n$ 取值。 [完整规范角窗与有限格条件][outer]

## 每个足够高锚的三点舍入

冻结声明提供经典 RH。沿用 Simonič 的 Theorem 1 式 (10)，在 $t\ge 10^{2465}$ 时有
$$
 |S(t)|\le\left(0.759282+
 \frac{20.1911}{(\log t)^{0.285}\log\log t}\right)
 \frac{\log t}{\log\log t}.
$$
Brent–Platt–Trudgian 的式 (4)–(5) 及 Lemma 2 给出 $N(t)=F(t)+S(t)+R(t)$，其中 $F(t)=\frac{t}{2\pi}(\log (t/(2\pi))-1)+\frac78$，$|R(t)|\le1/(150t)$。在非零点高度应用两式，再分别取左、右极限，得到对 $N_-(t)=\#\{\gamma<t\}$ 和 $N_+(t)=\#\{\gamma\le t\}$ 的同一连续误差带。开区间 $(t,t+w)$ 的计重数恰为 $N_-(t+w)-N_+(t)$。 [冻结 RH][rh] · [Simonič 原式][simonic] · [Brent–Platt–Trudgian 原式][brent] · [既有有理计数框架][effective]

给任意 $0<\epsilon<1/2$，令 $w=2\epsilon$、$a=19/25$、$b=693/1000$、$P=7w/44$，并取
$$
m=\max\left\{140,\ 1+\left\lceil\frac{2a+1/100}{bP}\right\rceil\right\},
\qquad Y=b(m-1).
$$
设 $t\ge 2^{2^m-1}$。由 $\log 2>b$ 得 $x=\log t>2^{m-1}$、$\log x>Y>26$。因 $m\ge140$，有 $x>3\cdot2465$、$x^{0.285}>1400$，从而 Simonič 系数小于 $a$。使用 $2\pi<44/7$、$\log(2\pi)<2$ 与 $\log(t+w)<x+1$，计数差严格大于
$$
P(x-2)-a(2x+1)/Y-1
 > x(P-2a/Y)-2 .
$$
这里两端 $R$ 误差之和小于 $1$，且 $2P+a/Y+1<2$。定义的 $m$ 保证 $P-2a/Y\ge1/(100Y)$。因 $2^{m-1}\ge(m-1)^2$，最后一项大于 $(m-1)/(100b)-2>0$。取 $t=\gamma_n+\tau_j-\epsilon$ 时，每当 $\gamma_n\ge 2^{2^m}$，三处 $t$ 均满足起算条件。每一目标的开 $\epsilon$ 邻域遂有实际零点，最近距离严格小于 $\epsilon$。对本证书的 $\epsilon=10^{-5}$，$m=693879$、$Y=240428727/500$，系数 $P-2a/Y=1000099/48085745400000$。即使以较小的 $2^{38}$ 下界代入 $x$，开区间计重数也严格大于 5714。这是误差带推出的统一下界。舍入定理覆盖每个足够高的锚，味盒另需相位条件。 [有理核验][code]

## 四钟计重 Haar 与联合下界

若 $hA+kB+\ell_1 L_1+\ell_2 L_2=0$，令 $R=(443/29)^{\ell_1}(389/31)^{\ell_2}>0$。由于 $e^{iA},e^{iB}$ 为代数数，$R^{-i}=e^{i(hA+kB)}$ 也是代数数。若 $R\ne1$，Gelfond–Schneider 定理使这个以实对数定义的幂超越，故 $R=1$。四个不同素数的赋值迫使 $\ell_1=\ell_2=0$。壳的三个相位 $z_j=e^{i\theta_j}$ 属于虚二次域，虚部平方的分子为 $196664,496664,535464$，分母皆为 $867^2$。平方类各有独占奇赋值的素因子 $13,181,37$，所以在复合域内可逐个共轭。三个 $z_j+z_j^{-1}$ 为非整数有理数，所以每个 $z_j$ 具有无限阶。将 $z_{724}^{h+k}z_{244}^{-h}z_{804}^{-k}=1$ 与单独共轭 $z_{244}$、$z_{804}$ 后的等式对除，分别给出 $h=k=0$。 [既有双钟证明][clocks] · [两组素数频率][offsets] · [判定素数幂共振的方法][kernel]

进一步，设任意非零字符频率 $\lambda=hA+kB+\ell_1L_1+\ell_2L_2$ 满足 $e^{|\lambda|}=r^j$ 为素数幂。那么 $e^{hA+kB}=r^{j\operatorname{sgn}(\lambda)}/R$ 是正有理数。若此比值异于一，Gelfond–Schneider 使它的 $i$ 次幂超越，与 $e^{i(hA+kB)}$ 的代数性矛盾。若此比值为一，则 $hA+kB=0$，而 $R$ 的任一非零素数对指数至少留下两个非零素数赋值，亦无法等于单素数幂。故每个固定非恒定字符均无兰道线性主项。经典固定 $x=e^{|\lambda|}$ 的兰道公式在 RH 下给 $\sum_{0<\gamma\le T}e^{i\lambda\gamma}=O_\lambda(\log T)$，负频率取共轭。除以 $N(T)\sim T\log T/(2\pi)$ 后趋零。若按编号截断，最多切过一个同高重数块，跳跃由两侧计数带控制为 $O(\log T)$，故同一极限成立。Weyl 判据给出四维 Haar，闭盒边界为零测。 [兰道固定频率原式][landau] · [原计重密度推导][landau-note]

相位盒面积为 $4\times10^{-12}$，规范窗的面积为 $\frac{49}{50}\,2(93.423-93.405)10^{-9}=3.528\times10^{-11}$。删去舍入门槛以下的有限前缀后，四钟闭盒仍具有计重自然密度
$$
\frac{441}{3125000000000000000000000}=1.4112\times10^{-22}.
$$
这给出同一编号两套味读数与精确规范交汇的自然下密度。它保证任意晚的合格编号存在。算术证书保留具体联合命中编号为未知，显式高度门槛只保证近邻舍入。 [闭盒与密度数据][certificate]

## 原两锚的读数范围

已公布的全带计重证书给出六个最近点和各自的有号误差。有理见证在两枚原锚舍入后的本对质量比分别约为 $0.000383142704$ 与 $0.000511962578$，均越出盒壁。本节沿用该证书的近邻高度区间。 [六个最近点的全带计重与原味谱][nearest]

交叉用另一对素数时，两枚原锚的连续、舍入谱比也都严格超过 $0.000404$。两枚的首钟分别约为 $0.683222518,0.735381132$ 周，均稳定。差钟分别约为 $-6.815134002,-2.221624330$ 纳周，均在本文外支闭带之外。 [交叉相位、质量比与有向差钟][certificate]

固定上述两枚原锚并把 $c$ 改为 $1216.2192923+jN$ 的结果已有单独证明。该构造使各自的读数通过，保留两个不同锚和各自源矩阵。本文的同编号结果固定原来的 $c$。 [共同高度平移的量词][translation]

## 模型输入与复算

$(6,7,6)$ 由平方半径 867 的十九态壳置换轨道、两个自由轨道的置换奇偶规则所预先规定。共同 $c,h$ 是此前以味盒为目标在实高度上选出的有理参数。味谱与规范流各自沿用固定模型，规范交汇还允许逐编号选择顶初值。仍需同一物理作用给出偏移、源强、素数角色及 Wilson 角的选择律，并验证半周 Wilson 与径向真空稳定。冻结 RH 提供零点定位，显式计数与区间读数提供这里的算术证据。 [十九态壳的构造][shell] · [OMEGA MATH 的证据边界][omega]

在复算目录或下载包解压根使用 Python 3.12、python-flint 0.9.0 和 FLINT 3.6.0。JSON 向外端点除以 $10^{18}$，带 exact 的端点和计数参数为精确有理数。程序重算两组味矩阵、交叉读数及高度门槛，核对已公布的原锚舍入数据、规范角窗闭格覆盖和符号。

~~~sh
set -o pipefail
python3 -B ch39-three-height-shell-outer-gauge.py | cmp - ch39-three-height-shell-outer-gauge.json
~~~

[复算程序][code] · [有向证书][certificate] · [下载复算包](../ch39-omega-math-replay.zip)

[shell]: ch39-common-three-height-shell.md
[outer]: ch39-outer-actual-zero-exact-gauge.md
[offsets]: ch39-fixed-height-offset-joint-ckm.md
[kernel]: ch39-fixed-kernel-exact-gauge-flavor.md
[clocks]: ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[effective]: ch39-effective-local-flavor-tail.md
[anchors]: ch39-adjacent-zero-coherent-kernel.md
[nearest]: ch39-common-three-height-nearest.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[simonic]: https://arxiv.org/pdf/2010.13307v2#page=3
[brent]: https://arxiv.org/pdf/2009.13791#page=4
[landau]: https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/8-landau-form.pdf#page=1
[landau-note]: ch39-landau-ordinate-density-correction.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[code]: ch39-three-height-shell-outer-gauge.py
[certificate]: ch39-three-height-shell-outer-gauge.json

[translation]: ch39-fixed-anchor-actual-zero-translation.md
