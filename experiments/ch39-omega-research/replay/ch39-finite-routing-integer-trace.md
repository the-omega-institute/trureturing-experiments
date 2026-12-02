# 有限路由的整数迹与十九态单温势的严格差异

七个坐标循环轨道的字反转给出 21 个源和 29 个汇。固定每源 $M\ge1$ 个有标号的独立等概路由，给每汇 $M$ 份独立十九态壳，并取同步源的最优对齐相位。全部路由与壳态一次取归一迹。每个有限 $M$ 的配分可由非负整数系数多项式给出。其无量纲力即使匹配原十九态势在零点的一阶导数，也有严格为正的二阶导数差。[反转字计数][word] · [独立源与均衡输运][independent] · [有限路由制备][routing]

## 完整迹的整数计数

记 $s=21$、$r=29$、$N=sM$、$p=7/19$。本页 $M$ 是整数预算，记物理 KK 半径参数为 $\mathcal M$。谱幅 $a(t)=2\lambda\sin(\pi t)$，其中 $t=|d|$，$\lambda=m/\mathcal M$，微观温标 $\tau_0=\lambda^2$。写 $x=a/\tau_0$。每个汇壳有七个能量为 $-a$ 的低态和十二个能量为 $a/2$ 的高态。每个标号把一份预算的 $1/M$ 送入所接汇的每份壳。同一汇的所有标号共用该汇的壳构型。

设接到汇 $a_0$ 的标号数为 $n_{a_0}$，其 $M$ 份壳中低态数为 $K_{a_0}$。则
$$
 J=\sum_{a_0=1}^r n_{a_0}K_{a_0},\qquad
 Y=\frac{3J}{2M}-\frac N2,\qquad u=e^{3x/(2M)}.
$$
在均匀计数下，$(n_1,\dots,n_r)$ 服从 $N$ 次、各类概率 $1/r$ 的多项分布。$K_{a_0}$ 独立服从 $\operatorname{Bin}(M,p)$，且与路由独立。每个微观构型的权为 $e^{xY}$。故
$$
 Z_M(x)=\mathbb E e^{xY}=e^{-Nx/2}P_M(u),\qquad P_M(u)=\mathbb E u^J.
$$
令 $Q_M=r^N19^{rM}P_M$。对固定的列占用，给一个汇的每份壳求迹得到 $12+7u^{n_{a_0}}$，给该列所有壳求迹得到其 $M$ 次方。全路由的两种等价计数为
$$
\begin{aligned}
 Q_M(u)
 &=\sum_{\substack{n_1,\dots,n_r\ge0\\\sum n_{a_0}=N}}
   \binom{N}{n_1,\dots,n_r}\prod_{a_0=1}^r (12+7u^{n_{a_0}})^M\\
 &=N![z^N]\left(\sum_{n=0}^N(12+7u^n)^M\frac{z^n}{n!}\right)^r .
\end{aligned}
$$
第一式的各因子有非负整数系数。每项的最高次数为 $\sum_{a_0}Mn_{a_0}=NM$，且最高项系数为正。$Q_M(1)=r^N19^{rM}$，$Q_M(0)>0$。当 $M=609$，$N=12789$，次数为 $7{,}788{,}501$。

每源每预算单位的壳自由能为 $-\tau_0\log Z_M/N$。对应力的无量纲因子是
$$
 R_M(x)=\frac1N\frac{d}{dx}\log Z_M(x)
       =\frac12\left(\frac{3uQ'_M(u)}{NM Q_M(u)}-1\right).
$$
给定正有理数 $u=A/B$，在标号数为 $n$ 的汇因子乘 $B^{Mn}$，得到整数 $(12B^n+7A^n)^M$。同一倍数乘该因子的 Euler 导数，得到整数 $7MnA^n(12B^n+7A^n)^{M-1}$。按标号数递推汇的卷积，合并 $k$ 个已有标号与 $n-k$ 个新标号时乘 $\binom{n}{k}$，导数按乘积法则递推。最终两个整数共用因子 $B^{NM}$，在力的比值中消去。这给出有理输入下的精确读数，运行成本取决于标号数与有理端点位长。

## 任意开区间上的单温排除

令 $\kappa_j$ 为 $J$ 在零场均匀计数下的第 $j$ 阶累积量。给定路由占用，条件均值恒为 $NMp$。由全方差公式，以及以相同的条件均值为中心的三阶中心矩，得到
$$
 \kappa_2=Mp(1-p)\,\mathbb E\sum_{a_0}n_{a_0}^2,\qquad
 \kappa_3=Mp(1-p)(1-2p)\,\mathbb E\sum_{a_0}n_{a_0}^3 .
$$
从 $N$ 个有标号的标记等概率选一个，其汇的占用为 $ML_*$。给定占用时，选中汇 $a_0$ 的概率为 $n_{a_0}/N$。给定该标号的目的汇，另外 $N-1$ 个标号各以概率 $1/r$ 进入该汇。因此
$$
 L_*=\frac{1+\operatorname{Bin}(N-1,1/r)}M,\qquad
 \beta=\mathbb E L_*=\frac{N+r-1}{rM},\qquad
 v=\operatorname{Var}(L_*)=\frac{(N-1)(r-1)}{r^2M^2}.
$$
具体地，$\mathbb E\sum_{a_0}n_{a_0}^{j+1}=NM^j\mathbb E L_*^j$。由 $Y$ 的累积量与 $\log Z_M$ 的导数关系，
$$
 R_M(0)=\frac1{19},\qquad
 R'_M(0)=\frac94p(1-p)\beta,\qquad
 R''_M(0)=\frac{27}{8}p(1-p)(1-2p)(\beta^2+v).
$$

原温比 $T>0$ 的单壳自由能为
$$
 -T\tau_0\log\left(\frac{7e^{x/T}+12e^{-x/(2T)}}{19}\right).
$$
其力为 $R_{\rm shell}(x/T)$，其中 $R_{\rm shell}(z)=(7e^{3z/2}-6)/(7e^{3z/2}+12)$。同一 $p$ 下，单壳的一阶、二阶力导数分别带因子 $1/T$、$1/T^2$。匹配一阶固定 $T_{\rm lin}=1/\beta$。在该温比处，有限路由的二阶力导数减去单壳的二阶力导数正好为
$$
 \frac{27}{8}p(1-p)(1-2p)v>0 .
$$
这里 $p<1/2$、$r>1$ 且 $N\ge21$。两个响应都是全实轴上的实解析函数，因为各自的指数分母恒正。若两势在任一开区间相等至多差一个常数，则两力在该区间相等，由实解析恒等定理延至零点，这与二阶差矛盾。角坐标 $t\in(0,1/2)$ 上 $a(t)$ 严格递增，故结论也适用于此处任一开角区间，且两势可以加回相同物质背景。

$M=609$ 给出 $T_{\rm lin}=2523/1831$，二阶力差为 $1150920/4851240379$。$T_{\rm lin}=29M/(21M+28)$ 随 $M$ 递增到 $29/21$，第一次进入原单壳全顶通过窗 $[1.377061,1.383547]$ 是 $M=472$，此时 $T_{\rm lin}=3422/2485$。该比较只匹配零点一阶导数。原规范通过条件需要在有限路由势自己的角盒上验证。已有有限路由自由能值收敛界适用于原谱宽条件，且本页的局部导数差随 $M$ 增大趋零。对每个有限预算，上述严格差仍成立。[原全温角窗与规范流][arc] · [有限路由值误差][routing]

## 用有理端点包围有限路由的弧角

加回原每源物质相对势 $F(t)$，设 $b(t)=2\pi\lambda\cos(\pi t)$。有限路由势的角导数为
$$
 H'_M(t)=F'(t)-b(t)R_M(a(t)/\tau_0).
$$
$R'_M(x)=\operatorname{Var}_x(Y)/N>0$，其中方差取 $e^{xY}$ 倾斜后的分布。于是只需将 $u(t)$ 夹在正有理数 $u_-$、$u_+$ 之间，就可用两个有理力值 $R_-$、$R_+$ 包围该项。在正半角，若 $F'(t)\in[f_-,f_+]$、$b(t)\in[b_-,b_+]$ 且 $b_-\ge0$，可把 $u_-$ 下界截在 1，从而 $R_-\ge1/19$，并认证
$$
 f_- - b_+R_+\ \le H'_M(t)\le\ f_+ - b_-R_- .
$$
在两个角端点认证异号便给出盒内至少一个临界点。若要证盒内唯一，或把盒外的真空排除，则还需对相应范围核对斜率或能量。进一步用 $(u\partial_u)^2Q_M$ 可精确计算有理输入处的倾斜方差。

在原固定 $\lambda=5\times10^{-8}$ 的指定平坦壁，或满足原恢复力界的固定邻壁联络上，已有界给出一个适用于每个 $M$ 的粗角盒。零角有 $F'(0)=0$ 且 $R_M(0)=1/19$，所以右导数为负。有限构型有 $Y\le N$，且支持含 $Y<N$，故在正角 $R_M(x)<1$ 且 $H_M(t)\ge F(t)-a(t)$。在原 $r_0=93.49\times10^{-9}$ 到 $r_1=4\times10^{-5}$ 的区间，$F'>2\pi\lambda$，所以 $H'_M>0$。在 $[r_1,1/2]$，原远区证明给出 $F(t)-a(t)>0$，而零角附近已有负势值。故所有全圆极小的绝对角均在 $(0,r_0)$，至少有一个内点极小。这个盒宽于原规范通过角带。针对 $M=609$，同分支另有直接对有限迹做区间卷积的证书，其固定联络的全圆极小绝对角在 $(6.899,6.8995)$ 纳周，并在给定原五塔的规范流上复算了共同能标。[原近区、远区与联络界][arc] · [609 份的窄角与规范流证书][finite-arc]

## 复算与适用范围

在本目录或下载包解压目录，运行 Python 3 标准库复算。

~~~sh
python3 -B ch39-finite-routing-integer-trace.py
~~~

六组小 $(r,s,M)$ 独立逐个枚举标号路由与每份壳的二值谱类，使用 7、12 的整数权保留所有十九态微观重数。对四个正有理 $u$，比较逐系数求值与整数卷积求值、Euler 导数及严格单调的力包围，并用原始前三阶矩复算零场累积量。两组退化对照的二阶差为零。大参数检查核对次数、两项有理数及温比窗端点，适用全有限预算的恒等式和严格性见上面的书面推导。[程序][replay] · [复算包][zip]

冻结经典 RH 定理 $D5/S3/Zeros/GRH.\mathrm{riemannHypothesis}$ 给出非平凡零点的临界线位置。这里的有限迹在连续对齐相位上计算，推导只用有限路由计数。使用真实零点须另认证相位与角。原双钟的两素数精确对齐排除及固定高度前缀由各自证书给出。将该制备放进原五塔、168 个周期复标量和自旋 $0011$ 的统一模型，仍需有限预算窄角盒、相应规范流核验，以及从主联络推出路由、壳份数和温标。共享传播场、径向变分和离散真空的判断还有独立输入。[OMEGA MATH][omega] · [冻结 RH][rh] · [两素数排除][phase] · [有限前缀][prefix] · [第 39 章统一问题][book]

[word]: https://github.com/the-omega-institute/trureturing-experiments/blob/717c4132b0409a9e05c809bc839a7bf48db07de0/experiments/ch39-omega-research/replay/ch39-berend-c3-orbit-word-gibbs.md
[independent]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffda6149757cf1a501eb725e8e0cb18a1c7b874c/experiments/ch39-omega-research/replay/ch39-independent-source-word-gibbs.md
[routing]: ch39-free-source-routing.md
[arc]: ch39-berend-c3-all-temperature.md
[replay]: ch39-finite-routing-integer-trace.py
[zip]: ../ch39-omega-math-replay.zip
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[phase]: ch39-c3-actual-zero-prime-phase-exclusion.md
[prefix]: ch39-signed-wilson-zero-prefix.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[finite-arc]: ch39-finite-routed-wilson-trace.md
