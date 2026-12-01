# 平滑零点高度与 Wilson 磁指数的密度一一致性

取原十九站贝伦德双钟和有限维 Hermitian Wilson 核。对任意固定有限非零整数绕数集 $J$ 与有限整数倍角集 $K$，实际零点和同编号光滑高度同时给出整组相同、有定义的磁指数，其编号集的自然密度为一。在 RH 下，连续高度上的变差给出双倍高窗内 $O_{H,J,K}(1/\log\log T)$ 的异常比例。结合全谱计数与 Selberg 的辐角均方界，可无条件加强为 $O_{H,J,K}((\log\log T)^{1/3}/(\log T)^{2/3})$。全谱按解析重数纳入所有非平凡零点的正纵坐标。原四问仍开放。

## 对象与量词

令 $N(t)=\#\{n:0<\gamma_n\le t\}$ 为右连续计数，$N(t-)$ 为严格计数。取

$$
 \bar N(t)=1+\vartheta(t)/\pi,\qquad
 \vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi,\qquad
 \bar N(g_n)=n-\tfrac12 .
$$

$g_n$ 取正导数支。有限初段可以单列，此后 $G(t)=\#\{n:g_n\le t\}=\lfloor\bar N(t)+1/2\rfloor$。原相位以周为单位，令 $\omega_d=\arccos(1-d/1734)-\arccos(1-244/1734)$、$s=(\omega_{724},\omega_{804})/(2\pi)$，并写 $x(t)=ts\bmod\mathbb Z^2$。两项差频的有理独立性来自原弧角的整数换基。 [原频率证据](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch01-behrend-shell-and-frequencies.md#sec-ou-1-2)

$H(x)$ 的大小、质量及改边地址固定。矩阵元为 $z_i=e^{2\pi i x_i}$ 的 Laurent 多项式，反向边取共轭。故 $P(x)=\det H(x)$ 是实值有限三角多项式。原 $13^4$ 周期格、闭合五链及质量 $139/40$ 在 $x=0$ 的自由隙严格大于 $1/10$，所以 $P(0)\ne0$。令 $Z=\{x:P(x)=0\}$，在补集上用 $I(x)=n_-(H(x))-n_-(H(0))$，等于原 Schur 读数 $n_-(G_{\rm free}^{-1}+D(x))-518$。令 $I=\bot$ 记录奇异点。对所有 $n$，比较向量 $(I(hk x(\gamma_n)))_{h\in J,k\in K}$ 与 $(I(hk x(g_n)))_{h\in J,k\in K}$。任一分量为 $\bot$ 或任一整数分量不同，都计为异常。$k=0$ 时分量恒为自由指数零。 [自由隙、消元和合同证书](ch39-free-reference-candidate-magnetic-index.md)

## RH 下的高度差与密度一

离开零点时 $N(t)=\bar N(t)+S(t)$。零点处以 $S(t\pm)=N(t\pm)-\bar N(t)$ 记两侧极限。对同高重数中的任一编号，$N(\gamma_n-)<n\le N(\gamma_n)$，于是 $n-1/2$ 被同高的两个计数夹住。RH 下 Littlewood 的界对两侧极限同样成立，得

$$
 \big|\bar N(\gamma_n)-(n-\tfrac12)\big|
       \ll \log\gamma_n/\log\log\gamma_n .
$$

由计数主项、$\bar N'(t)\sim\log(t/(2\pi))/(2\pi)$ 及中值定理，对所有充分大的 $n$ 有 $|\gamma_n-g_n|\ll 1/\log\log\gamma_n$。此式无条件的点态版本由 $S(t)=O(\log t)$ 给出 $O(1)$。 [Littlewood 界的显式渐近版，Carneiro–Chandee–Milinovich，定理 1](https://arxiv.org/pdf/1503.00955#page=2)

对 $m\ne0$，乘 $m$ 的环面同态满射且保持 Haar 测度，所以 $m^{-1}Z$ 为闭零测集。这里使用非恒零实解析函数的零集零测。也可沿一轴作三角多项式展开，对几乎所有另一轴坐标至少一个系数非零，再逐轴积分。原双钟 $x(\gamma_n)$ 按编号等分布。令 $B=\bigcup_{h,k:hk\ne0}(hk)^{-1}Z$。进入 $B$ 的闭 $\delta$ 邻域的编号上密度至多为邻域面积。若实际点到 $B$ 的距离大于 $\|s\|_\infty|\gamma_n-g_n|$，整条高度段避开 $B$，Hermitian 惯性沿段恒定。固定 $\delta>0$ 先取编号极限，再令 $\delta\downarrow0$。端点奇异也包含在异常界内。 [正零点的联合等分布，§2.3](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch02-quaternion-clocks-and-haar-zeros.md#sec-ou-2-3)

## 连续高度交点给出的定量界

固定核与 $K$，令 $f_k(t)=P(kx(t))$。合并同频并删去零系数后，写成 $\sum_{\nu=1}^r c_\nu e^{i\lambda_\nu t}$，其中 $\lambda_\nu$ 为互异实数。它在实轴实值，且 $f_k(0)=P(0)\ne0$。每个单位区间内的实根数一致有界，即使有相切或重根。设 $V_{j\nu}=(i\lambda_\nu)^j$，$0\le j<r$，并令 $a=\max_\nu|c_\nu|/\|V^{-1}\|_\infty>0$。在每个实 $t$，至少一个 $|f_k^{(j)}(t)|\ge a$。所有 $j<r$ 的下一阶导数都由 $A=\max_{1\le j\le r}\sum_\nu |c_\nu||\lambda_\nu|^j$ 界住。以各小段左端选导数，在长度至多 $a/(2A)$ 的段内它保留严格符号。Rolle 定理逐段给出至多 $r-1$ 个根，重数也计入。常值情形直接给出零个根。此常数可由有限 Fourier 数据和频率分离求出。

$f_k(ht)$ 在任一长度 $1$ 的高度区间内至多有 $O_{H,k}(1+|h|)$ 个根。负 $h$ 只改变方向。对固定 $J$ 定义 $A_J=\sum_{h\in J}(1+|h|)$。把各 $h,k$ 的根合并后，任一固定长度的高度段有 $O_{H,K}(A_J)$ 个不同根。若允许 $1\le |h|\le M$，用 $O(M^2)$ 代替 $A_J$。每个异常编号必有根落在从 $g_n$ 到 $\gamma_n$ 的**闭段**内，因为整段可逆便保持惯性。设 $L=\log T$、$\ell=\log\log T$，在 $T<\gamma_n\le 2T$ 内计数。RH 下每个根只能影响距它 $O(1/\ell)$ 内的 $g_n$，由 $\bar N'\asymp L$ 知至多 $O(1+L/\ell)$ 个编号。扩张窗内有 $O_{H,K}(TA_J)$ 个根，除以 $N(2T)-N(T)\asymp TL$，得到 $O_{H,K}(A_J/\ell)$。

无条件时，闭段含固定根 $b$ 的编号数至多

$$
 (G(b)-N(b-))_++(N(b)-G(b-))_+
 \ \le\ 2+|S(b-)|+|S(b+)|.
$$

两个正部对应两种端点顺序，允许重数和双端点相等。所有相关 $b$ 均在 $[T-C,2T+C]$，因为无条件高度差一致有界。写 $v_b=\max(|S(b-)|,|S(b+)|)$。取达到 $v_b$ 的一侧值。若值为正，利用 $t>b$ 时 $N(t)\ge N(b\pm)$，得 $S(t)\ge v_b/2$ 于右侧长度 $c v_b/L$ 的开段，略去零点高度。若值为负，用左侧的 $N(t)\le N(b\pm)$ 得 $S(t)\le-v_b/2$。常数 $c>0$ 由 $\bar N'\ll L$ 取定。由无条件 $v_b\ll L$，这些段长度一致有界，重叠度至多 $O_{H,K}(A_J)$。每段有 $\int |S|^2\gg v_b^3/L$。Selberg 无条件均方界 $\int_0^{3T}|S(t)|^2\,dt\ll T\ell$ 给出

$$
 \sum_b v_b^3\ll_{H,K} T A_J L\ell,\qquad
 \sum_b (1+v_b)\ll_{H,K} T A_J(L\ell)^{1/3}.
$$

第二式用根数界及 Hölder 不等式。于是窗内异常比例至多 $O_{H,K}(A_J\,\ell^{1/3}/L^{2/3})$。两个上界都可取与平凡界 $1$ 的最小值。固定 $J,K$ 时，将 $T^{1/2}$ 以下的零点作可忽略初段，再对余下双倍窗求和，得到同阶前缀比例。若前缀截在同高重数内部，分子用包含该高度的前缀上界，分母用该高度以下的计数下界，两种计数渐近等价。 [Selberg（1946）定理 6，经 Chirre–Quesada-Herrera 式 (1.4) 引述](https://arxiv.org/pdf/2006.08503v2#page=2)

无条件交点法用的是纵坐标计数和实高度上的 $S(t)$ 均方。也可先证明大多数编号的高度差趋零，再用等分布。将两列投影到 $[T-C,2T+C]$ 后，有序高度匹配满足 $\sum_n |g_n^{\rm clip}-\gamma_n^{\rm clip}|=\int_{T-C}^{2T+C}|G-N|\,dt$。对任一截面，跨越它的所有编号方向相同。选 $C$ 包含窗内编号的两个端点，均方与 Cauchy–Schwarz 给出窗内平均高度差 $O(\sqrt\ell/L)$。用于等分布的 Selberg **偏轴零点密度界**控制 $\sum_{\gamma\le T}(\Re\rho-1/2)^2$，用同高反射配对把固定 Landau 模态的带权和转成无权纵坐标和，再用 Weyl 判据。该偏轴界允许大量零点偏离临界线 $O(1/\log T)$。若仅对临界线上的零点重新编号，与 $\bar N$ 的比较需要另行证明。 [Landau 转移及偏轴密度，Ford–Zaharescu 引理 2 与 §3](https://arxiv.org/pdf/math/0405459v2)

## 变化绕数与统一量词

令 $h_n$ 为任意非零整数，保持 $K$ 与核固定。在已乘绕数的角 $y_n=h_n x(\gamma_n)$ 中，奇异边界始终是同一个 $B_K=\bigcup_{k\in K\setminus\{0\}}k^{-1}Z$。对任一 $\delta>0$，异常只可能来自下列两个条件之一。

- $|h_n|\,\|s\|_\infty|\gamma_n-g_n|>\delta$。
- $\operatorname{dist}_\infty(y_n,B_K)\le\delta$。

第一项比例对每个 $\delta$ 趋零，且第二项比例的上极限随 $\delta\downarrow0$ 趋零，足以推出密度一。RH 下 $h_n=o(\log\log\gamma_n)$ 足以满足第一项。若窗内 $|h_n|\le M(T)=o(L/\sqrt{\ell})$，上述平均高度差无条件推出第一项比例趋零。第二项只要求避开变薄的固定边界，可以直接数盒。若已知 $y_n$ 等分布也足够。

对任意选取的 $1\le|h_n|\le M(T)$，交点法直接给出异常比例 $O_{H,K}(M(T)^2/\ell)$（RH），或 $O_{H,K}(M(T)^2\ell^{1/3}/L^{2/3})$（无条件）。因而 $M(T)=o(\sqrt{\ell})$ 或分别 $M(T)=o(L^{1/3}/\ell^{1/6})$ 就够。各窗假设在所有充分大的双倍高窗成立时，前缀的比例也趋零。

对逐样本绕数主张统一 Haar 等分布一般为假，即使要求 $h_n\to\infty$ 且给出任意趋于无穷的上限 $M_n$。令 $Q=\lfloor M_n^{1/3}\rfloor$。把 $0\le j\le Q^2$ 的 $Q^2+1$ 个点 $jQx$ 放入 $Q^2$ 个等尺寸方盒。差给 $1\le q\le Q^2$ 且 $\|qQx\|_{\mathbb T^2,\infty}\le1/Q$。对每个 $x=x(\gamma_n)$ 选择这个 $q$，便有 $Q\le h_n=qQ\le M_n$ 而 $y_n\to0$。固定整数倍保持 Haar，以及对每个固定绕数的 Weyl 极限，均只给出逐个固定绕数的结论。对随 $T$ 变化的整行绕数求统一差异界，需要额外的频率和尺度估计。

## 可执行的闭盒 $\varepsilon$ 估计

在基本方形取同层闭二进方盒 $Q$，按环面处理接缝。给定整数倍角集 $K$、角距离上界 $\delta\ge0$ 和面积预算 $\varepsilon>0$。在盒中心 $c$ 对每个 $k\ne0$ 取原 Schur 矩阵 $A_k=G_{\rm free}^{-1}+D(kc)$。程序以 Arb 反演包围 $A_k^{-1}$，用最大绝对行和的上界 $U_k$ 界其算子范数。对所有到 $Q$ 的环面距离至多 $\delta$ 的点，按改边 $e=(p_e,q_e)$ 将其相位变化界 $2\pi |p_e u+q_e v|$ 加到两个端点行。取站点行和的最大值并取矩形顶点最大值，得到变化上界 $V_k$。这里 $|u|,|v|\le |k|(\operatorname{side}(Q)/2+\delta)$，跃迁块范数至多一。若每个 $k$ 都满足 $U_k V_k<1$，Neumann 引理排除整个扩张盒上的奇异。反演失败或严格不等式未获证时保留盒，再细分到指定深度。剩余闭盒覆盖 $B_K$ 的闭 $\delta$ 邻域，总面积至多 $q\,4^{-d}$，其中 $q$ 为深度 $d$ 的剩余盒数。程序输出实际面积上界和 $\varepsilon$ 是否达到。

靠近自由点时，程序也可直接使用完整核的自由隙下界 $1/10$。将每个站点关联改边的 $|p_e|+|q_e|$ 相加，最大值为 18。因而只要整个倍角扩张盒到原点的最大距离乘 $2(355/113)\cdot18$ 小于 $1/10$，Weyl 不等式便给出整盒可逆。 [自由隙和改边行和的原证书](ch39-free-torus-magnetic-cover.py)

任给 $\varepsilon>0$，取开邻域 $O$ 包含 $B_K$ 且面积小于 $\varepsilon$，再取较小开邻域 $U$，使 $B_K\subset U\subset\overline U\subset O$。在 $U$ 的闭补集上逆范数有统一界。取足够小的 $\delta$ 和盒尺度，中心在该补集的盒均有严格反演余量，中心在 $U$ 的盒均包含于 $O$。对所取有限网格，提高精度可得到这些可逆中心的逆范数上界，有限 Arb 输入和反演在那里收敛。有限预算的每次运行以返回面积为准。上述存在性给不出实用的最坏网格规模。

对任一实测的 $R$ 个编号，记 $E_\delta$ 为第一项超阈比例，$D_R$ 为 $y_n$ 样本对任意闭轴平行盒的最大频率差。若回放获得 $q$ 个剩余盒，异常比例满足

$$
 \frac{\#\text{异常}}{R}
 \ \le\ \min\{1,\ E_\delta + q4^{-d}+qD_R\}.
$$

可直接计数落入闭盒并集的样本，替换面积和差异两项。若输入角只有区间包围，将每个无法排除与闭盒相交的样本计入上界。接缝和真奇异点都保留。固定 $J,K$ 可用 $x$ 作采样相位，取所有乘积 $hk$ 为倍角，变化 $h_n$ 则用 $y_n$ 和 $K$。盒回放独立于 RH。有限 $E_\delta,D_R$ 需要同一批编号的高度和相位数据。

## 第 36 枚与最终逐号一致的条件

原证书用有限素数 Euler–Maclaurin 和、Hardy 实函数符号、两端全带计数确定 $\gamma_{36}$ 和 $\gamma_{35}$，再用 Arb 合同给 $h=75$ 的两组正谱隙。按 $k=1,2,3,4$，实零点给 $(3,3,0,1)$，光滑中点给 $(3,0,3,0)$。偏移严格落在 $(-0.075044094826687631,-0.075044094826687630)$。$k=2,3,4$ 各自的闭高段内至少有一个奇异点，两端本身均可逆。 [第 36 枚原始区间证书](ch39-zero36-prime-smooth-winding.md)

若要求每个充分大的编号都一致且有定义，一项充分条件是，从某个 $n_0$ 起逐号认证 $\operatorname{dist}(y_n,B_K)>\|s\|_\infty |h_n|\,|\gamma_n-g_n|$。也可比较实际核隙与该段的算子范数变化上界。更一般地，在两端可逆时，整组一致等价于各分量沿对应高度段的净谱流为零，允许中间的反向越界互抵。若 $B_K\ne\varnothing$，固定非零绕数的 Haar 等分布使任一正固定边界裕量无限次失效，所以适用的裕量应逐号比较。第 36 枚排除了全编号一致。充分大编号逐号一致所需的边界控制或净谱流消去仍待证明。

## 复算

在本书工作树根，用已有的 17 行证书输出。回放核对整个 SHA-256、端点计数、偏移包围和八个正 Wilson 隙。

~~~sh
replay=.cache/ch39-experiments-public/experiments/ch39-omega-research/replay
python3 -B "$replay/ch39-rh-smoothing-wilson-density.py" witness \
  .cache/ch39-sshx30-1796064143087/last-seven-smooth-nine-dec1-smooth.out
~~~

在公开复算包中，运行 ch39-zero36-prime-smooth-winding.py 可生成同一输入。盒覆盖使用 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0 和 NumPy 2.5.4。下例在 $[0,2^{-14}]^2$ 上给出半径 $2^{-17}$ 的边界邻域面积上界 0。省去起始盒参数便覆盖整个环面。未达面积预算时，返回的剩余盒仍构成上界。

~~~sh
python3 -B "$replay/ch39-rh-smoothing-wilson-density.py" cover \
  --multiples 1 -2 0 --cell 14 0 0 --depth 14 \
  --radius 1/131072 --epsilon 1/1073741824
~~~

[复算程序](ch39-rh-smoothing-wilson-density.py)
