# 两臂 Wilson 干涉的低能权与同编号素数幂偏差

固定整数 $m\ge2$、非零整数 $\ell$ 及零预偏相。取 $\theta_s=\arccos(1-s/1734)$，$\beta=\theta_{724}-\theta_{804}$，$d(t)=\beta t/(2\pi)\bmod 1$。两条等幅反号路径给出的无量纲干涉读数为

$$
U(t)=\Re\!\left[m^{it}(1-e^{2\pi i\ell d(t)})\right]
     =\cos x(t)-\cos y(t),
\qquad x(t)=t\log m,\quad y(t)=x(t)+\ell\beta t .
$$

将全部正非平凡 ζ 零点的高度 $\gamma_n$ 按升序和解析重数编号，$N(T)=\#\{n:\gamma_n\le T\}$ 取右连续值。$g_n$ 取 $1+\vartheta(g_n)/\pi=n-\tfrac12$ 的上升支解，$\vartheta$ 为黎曼–西格尔 theta 函数。对预先固定的任意实多项式 $P$，记 $F(t)=P(U(t))$，并定义

$$
D_{m,\ell,T}(P)=\frac{1}{T}\sum_{n\le N(T)}[F(\gamma_n)-F(g_n)],
\qquad G(x)=\int_0^{2\pi}P(\cos x-\cos y)\,\frac{dy}{2\pi}.
$$

令 $r=m^{-1/2}$、$\mathcal P_r(x)=(1-r^2)/(1-2r\cos x+r^2)$。则 $D_{m,\ell,T}(P)=D_m(P)+O_{m,\ell,P}(\log T/T)$，其中

$$
D_m(P)=
\begin{cases}
-\dfrac{\log p}{2\pi}
\displaystyle\int_0^{2\pi}G(x)\bigl(\mathcal P_r(x)-1\bigr)\,\dfrac{dx}{2\pi},
   &m=p^a,\quad p\ \text{素数},\quad a\ge1,\\[4pt]
0, &m\ \text{有至少两个不同质因子}.
\end{cases}
$$

只要 $P$ 在 $[-2,2]$ 上严格递减，素数幂支的 $D_m(P)$ 就严格为正。因此，给低 $U$ 较大权重的预定多项式，在每个固定素数幂通道对实际高度给出更大的总权重，差为 $T D_m(P)+O_{m,\ell,P}(\log T)$。这里的算术输入是《OMEGA MATH》采用的冻结经典 RH，以及固定频率的 Landau 公式。两臂读数的选取来自已公开的干涉模型。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [原两臂作用][action]

## 固定谐波与同编号减项

写 $P(\cos x-\cos y)=\sum_{h,k} b_{h,k}e^{i(hx+ky)}$，有限支集满足 $|h|+|k|\le\deg P$。第 $(h,k)$ 项的时间频率为

$$
\lambda_{h,k}=(h+k)\log m+k\ell\beta.
$$

$e^{i\beta}$ 是代数数，因为 $e^{i\theta_s}=(1-s/1734)+i\sqrt{1-(1-s/1734)^2}$。若 $k\ne0$ 且 $\lambda_{h,k}=0$ 或 $\lambda_{h,k}=\pm\log(p^b)$，则 $q=e^{\lambda_{h,k}}/m^{h+k}=e^{k\ell\beta}$ 是正有理数。$\beta\ne0$、$k\ell\ne0$ 给出 $q\ne1$。取实对数定义 $q^i$，Gelfond–Schneider 定理给出它超越，然而 $q^i=(e^{i\beta})^{k\ell}$ 是代数数，矛盾。故 $k\ne0$ 时既无零频也无素数幂共振。$k=0$ 时，零频恰为 $h=0$，而 $h\ne0$ 对应 $e^{|\lambda_{h,0}|}=m^{|h|}$。当且仅当 $m=p^a$ 才有共振，且共振权是 $\log p$，与 $a|h|$ 无关。[双钟与素数相位的频率分类][clocks] · [Gelfond–Schneider 定理][gs]

对非零 $\lambda$，冻结声明 $\mathtt{riemannHypothesis}:\mathtt{RiemannHypothesis}$ 给出 $\rho=1/2+i\gamma$。在固定 $q=e^{|\lambda|}$ 的 Landau 公式中除以 $\sqrt q$，对负频取共轭，得到

$$
\sum_{\gamma_n\le T} e^{i\lambda\gamma_n}
=-\frac{\Lambda(e^{|\lambda|})}{2\pi e^{|\lambda|/2}}T+O_\lambda(\log T),
$$

其中实变量 $\Lambda$ 仅在整数素数幂处非零。含上端点的计重约定保留该误差阶。对同编号平滑和，已有估计给 $\sum_{n\le N(T)}e^{i\lambda g_n}=O_\lambda(\log T)$。其依据是 $g_{N(T)+1}\sim T$，相邻间隔最终单调递减且量级为 $1/\log g_n$。对 $\lambda>0$，令 $\eta_n=\lambda(g_{n+1}-g_n)$，分部求和中 $(e^{i\eta_n}-1)^{-1}=-\tfrac12-\tfrac i2\cot(\eta_n/2)$ 的端项与总变差皆为 $O_\lambda(\log T)$。负频取共轭。零频在两边都恰为 $b_{0,0}N(T)$，整个常项精确抵消，包括其 $T\log T$ 和 $T$ 贡献。[Landau 原式][landau] · [固定频率的平滑估计与端点][smooth]

$G(x)=\sum_h b_{h,0}e^{ihx}$，且 $\mathcal P_r(x)=\sum_{h\in\mathbb Z}r^{|h|}e^{ihx}$。在素数幂支，剩下的有限和为 $-(\log p)/(2\pi)\sum_{h\ne0}b_{h,0}r^{|h|}$，恰为上式的 Poisson 积分。$P$、$m$ 与 $\ell$ 固定，故有限多个频率的误差相加仍是 $O_{m,\ell,P}(\log T)$。改变 $\ell$ 不改变积分，只改变有限截止误差。本式是固定频率显式公式对两臂读数的应用。素数幂原子及圆上的傅里叶偏差已有文献，已公开的 KK 全塔工作也给出了同编号减项。本页的增量是两臂多项式的 Poisson 配对、整个严格递减类的符号，以及可用整数及有理数复算的低能权系数。[Ford–Zaharescu 定理 1][ford] · [KK 全塔的同编号残差][tower]

高度位移本身也给出同一个 $T$ 级系数。记 $\Delta_n=\gamma_n-g_n$，沿用已有的 $\sum_{n\le N(T)}\Delta_n^2=O(T\log\log T/\log T)$。$F''$ 由固定有限个谐波给出全局上界，逐项 Taylor 余项之和至多 $\tfrac12\|F''\|_\infty\sum\Delta_n^2$。因此

$$
\frac1T\sum_{n\le N(T)}\Delta_n F'(g_n)
=D_m(P)+O_{m,\ell,P}\!\left(\frac{\log\log T}{\log T}\right).
$$

完整差与线性位移和各自有上述误差阶。两项均使用按编号匹配的高度。[高度均方与一阶位移][smooth]

## 严格符号与计数归一

令 $X,Y$ 独立且按归一圆周 Haar 分布，$C=\cos X$。函数 $g(c)=\mathbb E[P(c-\cos Y)]$ 严格递减，因为对任意 $c_1<c_2$ 和每个 $Y$，两个自变量均在 $[-2,2]$ 内且严格有序。$K(c)=(1-r^2)/(1-2rc+r^2)$ 严格递增，$\mathbb E K(C)=1$。取独立同分布的 $C'$，则

$$
\int G(x)(\mathcal P_r(x)-1)\,\frac{dx}{2\pi}
=\operatorname{Cov}(g(C),K(C))
=\tfrac12\mathbb E[(g(C)-g(C'))(K(C)-K(C'))]<0 .
$$

$C$ 没有原子，故乘积几乎处处严格为负。外部系数 $-(\log p)/(2\pi)$ 保证差为正。

全 Haar 矩可独立计算。$V=\cos X-\cos Y$ 的所有奇数阶矩为零。二项展开加中央二项恒等式给出

$$
\mathbb E[V^{2s}]
=4^{-s}\sum_{a=0}^s\binom{2s}{2a}\binom{2a}{a}\binom{2s-2a}{s-a}
=4^{-s}\binom{2s}{s}^{2}.
$$

最后一步用 $\sum_a\binom{s}{a}^2=\binom{2s}{s}$。写 $\mu(P)=\mathbb E[P(V)]=b_{0,0}$，实际和与平滑和分别为

$$
S_{\rm act}=\mu(P)N(T)+T D_m(P)+O_{m,\ell,P}(\log T),
\qquad
S_{\rm sm}=\mu(P)N(T)+O_{m,\ell,P}(\log T).
$$

由于 $N(T)=T\log T/(2\pi)+O(T)$，按编号数平均的差为 $2\pi D_m(P)/\log T+O_{m,\ell,P}((\log T)^{-2})$。若 $\mu(P)\ne0$，总权重比为

$$
\frac{S_{\rm act}}{S_{\rm sm}}
=1+\frac{2\pi D_m(P)}{\mu(P)\log T}
 +O_{m,\ell,P}\bigl((\log T)^{-2}\bigr).
$$

混合质因子时该比值有更紧的 $1+O_{m,\ell,P}(1/T)$。正的 $D_m(P)$ 保证充分大截止时低能权的顺序，上述误差未给定可复算的起算高度。

## 任意有限阶的有理复算

取 $P_j(u)=[(2-u)/4]^j$，$j\ge1$。令 $A(x)=(1-\cos x)/2$、$B(y)=(1+\cos y)/2$，于是 $P_j(\cos x-\cos y)=[(A(x)+B(y))/2]^j$。$A(x)^a$ 的第 $h$ 个 Laurent 系数为 $(-1)^h\binom{2a}{a+h}/4^a$，由 $(1-e^{ix})^a(1-e^{-ix})^a/4^a$ 展开即得。$\int B(y)^b\,dy/(2\pi)=\binom{2b}{b}/4^b$。因此

$$
c_h=b_{h,0}
=\frac{(-1)^h}{8^j}
\sum_{a=h}^j\binom{j}{a}\binom{2a}{a+h}\binom{2(j-a)}{j-a},
\qquad 0\le h\le j .
$$

$c_{-h}=c_h$。另一条复算路径先展开 $(2+\cos y-\cos x)^j/4^j$，以中央二项矩消去 $y$，再从 $\cos^a x$ 取 $e^{ihx}$ 系数。脚本逐项比较两条路径，并用上节全 Haar 矩独立检查 $c_0=\mu(P_j)$。在素数幂支，记

$$
R_{j,m}=-2\sum_{h=1}^j c_h r^h=L+Hr,\quad r=1/\sqrt m,\qquad
D_m(P_j)=\frac{\log p}{2\pi} R_{j,m}.
$$

偶次项用 $r^2=1/m$ 收入 $L$，奇次项收入 $H$，两者均为精确分数。表中 $m=6$ 的列给出完整极限，素数幂两列给出除以共同正因子 $\log 2/(2\pi)$ 的极限。脚本将异号有理项移项再平方比较，直接核对严格正号。

| $j$ | $\mu(P_j)$ | $R_{j,2}$ | $R_{j,4}$ | $D_6(P_j)$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | $1/2$ | $1/(4\sqrt 2)>0$ | $1/8>0$ | $0$ |
| 2 | $5/16$ | $-1/64+1/(4\sqrt 2)>0$ | $15/128>0$ | $0$ |
| 5 | $269/2048$ | $-485/16384+11651/(65536\sqrt 2)>0$ | $38141/524288>0$ | $0$ |

以 $j=1$ 手算，$G(x)=1/2-\cos x/4$，Poisson 配对为 $-r/4$，故 $D_{p^a}(P_1)=(\log p)/(8\pi\sqrt m)$。例如 $m=4$ 的极限是 $\log 2/(16\pi)$。程序使用 Python 3 标准库，从公开实验的 replay 目录或复算包解压目录执行。输出中的 A、B 对应上述 $L,H$，非素数幂支的 $p$ 用 $0$ 表示。[复算程序][replay]

~~~sh
python3 -B ch39-two-arm-prime-power-energy-bias.py
python3 -B ch39-two-arm-prime-power-energy-bias.py --orders 3 8 13 --carriers 3 8 9 12 25
~~~

冻结 RH 提供全体零点在临界线上的位置。这里的整数与分数复算验证固定读数的系数和极限符号。两臂作用进入实际真空问题还需要从共同作用给出其物理耦合、其他场的能量及稳定性，并在同一背景与尺度验证规范匹配。低能权总和的偏差只确定这一预定微观读数的取样偏向。[原两臂模型与六枚有限编号][action] · [统一问题][roadmap]

[replay]: ch39-two-arm-prime-power-energy-bias.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/f51a78fbb423af7291fa48658130768baf4ceb59/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-prime-clock-cross-action.md
[clocks]: https://github.com/the-omega-institute/trureturing-experiments/blob/780d5a1096efec76d6c7abdb77d83ea8dbdef8c1/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[landau]: https://doi.org/10.1007/BF01456808
[smooth]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-prime-power-smooth-residual.md
[ford]: https://arxiv.org/pdf/math/0405459v2
[tower]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff37c276518baf473721434c9b15efa2303062a7/experiments/ch39-omega-research/replay/ch39-kk-scalar-prime-power-residual.md
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
