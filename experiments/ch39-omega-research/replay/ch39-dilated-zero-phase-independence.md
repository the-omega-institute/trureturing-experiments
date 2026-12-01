# 编号伸缩产生十九站双钟的乘积 Haar 极限

令 $\gamma_n$ 为黎曼 $\zeta$ 函数全部正非平凡零点的纵坐标，按高度递增，每个零点按重数计。记 $\mathbb T=\mathbb R/(2\pi\mathbb Z)$，$\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$。对每个固定的 $s\ge1$ 和两两不同的正实数 $r_1,\ldots,r_s$，
$$
  \bigl(\omega\gamma_{\lfloor r_1n\rfloor},\ldots,
        \omega\gamma_{\lfloor r_sn\rfloor}\bigr)\pmod{2\pi}
$$
在 $(\mathbb T^2)^s$ 上无条件地乘积 Haar 等分布。略去任何含编号零的有限前缀。取 $(1,2)$ 或 $(1,2,3)$ 就分别得到四角或六角的乘积规律。这里的独立性是对编号作经验平均的极限。每个固定边界 Haar 零测的相位盒，命中频率为其 Haar 体积，故正体积盒可在任意高编号后命中。

固定版本的公开研究已有单枚双钟、相邻编号、固定参考塔的密度和同编号高度均方。引用的外部近邻结果考察按导数大小筛选的零点。本文的样本是同一 $n$ 对应的多个固定倍率编号。[单枚双钟与固定塔](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-joint-gauge-yukawa-rh-density.md) · [相邻编号](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-consecutive-zeros-joint-gauge-yukawa.md) · [同编号高度均方](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-gram-scale-height-variance.md) · [Çiçek 与 Gonek](https://doi.org/10.1017/S0305004124000045)

## 双钟字符频率

记 $z_d=e^{i\theta_d}=(a_d+\sqrt{-D_d})/867$，其中 $(a_{244},a_{724},a_{804})=(745,505,465)$，$D_d=867^2-a_d^2$。三个 $D_d$ 依次为 $196664,496664,535464$。它们的两两乘积的整数平方根下取整依次为 $312531,324509,515699$，三处均为严格下界。因此 $\mathbb Q(\sqrt{-D_d})$ 两两不同。$z_d+z_d^{-1}=2a_d/867$ 都是非整数有理数。若 $z_d$ 是单位根，此和应为代数整数，矛盾。

在三域的复合域 $K$ 中，记 $\chi_d:\operatorname{Gal}(K/\mathbb Q)\to\{\pm1\}$ 为作用于 $\sqrt{-D_d}$ 的符号。三特征两两不同，且 $\sigma z_d=z_d^{\chi_d(\sigma)}$。若 $\prod_d z_d^{v_d}=1$，对每个 $\sigma$ 施加 $\sigma$ 并把各等式按 $\chi_e(\sigma)$ 取幂相乘。字符正交性给 $z_e^{|\operatorname{Gal}(K/\mathbb Q)| v_e}=1$，所以每个 $v_e=0$。这也证明 $h\cdot\omega\ne0$ 对所有非零 $h\in\mathbb Z^2$ 成立，因为 $h_1\omega_1+h_2\omega_2=0$ 会给出幂指数 $(-h_1-h_2,h_1,h_2)$ 的乘积关系。书库锁另有同频率的定量分离声明 `D5.S3.Fourier.Asymptotics.TwoClockFrequencySeparation.frequency_separation`。上面的代数论证只需非零性，可独立核算。[公开的弧频率方法](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-零点与标准模型规范群积分.md)

## 逆计数的导数与字符和

设 $M(t)=1+\vartheta(t)/\pi$，其中 $\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi$ 在正实轴上连续定支。取上升支定义 $M(g(x))=x-\tfrac12$。充分大时令 $H(x)=g(x+11/8)$、$L=\log(H(x)/(2\pi))$，由 Stirling 公式有
$$
 x=e^L(L-1)+R(L),\qquad R^{(m)}(L)=O_m(e^{-L})\quad(m\ge0).
$$
这里的导数界可由复 Stirling 公式得到。把 $\Im\log\Gamma(1/4+it/2)$ 延拓为两支 $\log\Gamma(1/4\pm it/2)$ 的差除以 $2i$。两条辐角均在避开负实轴的固定扇区里。在一个绕正 $t$ 轴的小扇区中减去 $t(\log(t/(2\pi))-1)/2-\pi/8$，余项全纯且为 $O(1/|t|)$。令 $t=2\pi e^L$ 后，余项在实 $L$ 附近固定半径的圆盘上一致为 $O(e^{-L})$，Cauchy 估计即得全部固定阶导数界。[DLMF，Gamma 函数的 Stirling 展开](https://dlmf.nist.gov/5.11)

令 $D=x\,d/dx$。上式同时给 $L(x)\sim\log x$、$H(x)\sim2\pi x/\log x$，以及
$$
 H'(x)=\frac{2\pi}{L+e^{-L}R'(L)}
       =\frac{2\pi}{L}+O(e^{-2L}),\qquad
 D=\frac{L-1+e^{-L}R(L)}{L+e^{-L}R'(L)}\,\partial_L
  =\bigl(1-1/L+O(e^{-2L})\bigr)\partial_L.
$$
两项中的指数小余差在每个固定阶 $L$ 导数下仍为 $O_m(e^{-2L})$，由乘积及商求导得出。于是对每个固定 $k\ge0$，
$$
 D^k H'(x)=2\pi(-1)^k k! L(x)^{-k-1}+O_k(L(x)^{-k-2}). \tag{1}
$$
具体地，$(1-1/L)\partial_L$ 迭代作用于 $1/L$，每轮的最低幂指数增加一，系数乘以当前指数的负数。其余为更高次的 $1/L$ 有限项，含指数小系数的项及其所需导数仍为指数小量。普通导数也由 $H^{(m+1)}=x^{-m}D(D-1)\cdots(D-m+1)H'$ 得出。对 $m\ge1$，其首项为 $2\pi(-1)^m(m-1)!/(x^m L^2)$，余差为 $O_m(x^{-m}L^{-3})$。

固定非平凡 Weyl 字符 $(h_1,\ldots,h_s)\in(\mathbb Z^2)^s$。令 $u_j=h_j\cdot\omega$、$b_j=r_j u_j$、$a_j=\log r_j$。向量 $b$ 非零。定义 $B_k=\sum_j b_j a_j^k$，令 $q$ 为 $B_q\ne0$ 的最低阶。因 $a_j$ 两两不同，阶 $0,\ldots,s-1$ 的 Vandermonde 方阵可逆，故 $q\le s-1$。设 $F(x)=\sum_j u_j H(r_jx)$。对 $p=0,1$，
$$
 \sum_j b_j (D^pH')(r_jx)
   =\frac{B_q}{q!}D^{q+p}H'(x)+O_{r,h}(L^{-q-p-2}). \tag{2}
$$
在变量 $\log x$ 上把 $D^pH'$ 向各固定的 $a_j$ 作 $q$ 阶 Taylor 展开。所有低阶项精确消去。余项用 (1) 的 $q+p+1$ 阶界，且 $D L=1+O(1/L)$ 使各固定移位区间上的 $L$ 与起点只差 $O_r(1)$。左边在 $p=0,1$ 时分别是 $F'(x)$ 和 $xF''(x)$。因此
$$
 \begin{aligned}
 F'(x)&=2\pi(-1)^q B_q L^{-q-1}+O_{r,h}(L^{-q-2}),\\
 xF''(x)&=2\pi(-1)^{q+1}(q+1)B_q L^{-q-2}
                                   +O_{r,h}(L^{-q-3}).
 \end{aligned} \tag{3}
$$
两行分别定号，系数异号。若 $B_0=0$，用 $B_1$ 或更后的首个非零矩即可。例如 $r=(1,2,4)$ 配单钟权 $(4,-4,1)$，前两矩都恰好消去，第二矩为 $8\omega_1(\log2)^2$。

式 (3) 给从固定大起点至 $N$ 的相邻增量 $\Delta_n=F(n+1)-F(n)$ 单调同号，模长介于 $c_{r,h}(\log N)^{-q-1}$ 与 $1$。令 $z_n=e^{iF(n)}$，写 $z_n=(z_{n+1}-z_n)/(e^{i\Delta_n}-1)$。倒数的实部恒为 $-1/2$，虚部为 $-\cot(\Delta_n/2)/2$，沿此段单调。离散分部求和由两个端点和总变差给
$$
 \left|\sum_{n\le N}e^{iF(n)}\right|\ll_{r,h}(\log N)^{q+1}.
$$
有限起始项进入常数。最后 $g(\lfloor r_jn\rfloor)=H(\lfloor r_jn\rfloor-11/8)$，自变量距 $r_jn$ 有界。用 $H'=O(1/\log n)$ 得到逐项 $O_r(1/\log n)$ 的取整与平移误差。换回同编号中点的字符平均仍趋于零。

## 无条件换成实际纵坐标

唯一需要的计数均方输入是
$$
 \int_T^{2T} S(t)^2\,dt \ll T\log\log T,\qquad S(t)=\pi^{-1}\arg\zeta(1/2+it).
$$
可从 Selberg 的短素数和近似直接得出。Simonič、Trudgian 和 Turnage-Butterbaugh 定理 5 的式 (16) 取 $k=1$、固定 $0<\varepsilon\le1/88$，其零点密度条件由引理 1 无条件提供。设 $Y=T^{3\varepsilon}$，近似误差的平方积分为 $O_\varepsilon(T)$。短和的对角项为 $O(T\sum_{p\le Y}1/p)$，和频与差频的非对角项总量为 $O(Y^2)$，因为 $|\log(p/q)|\ge1/Y$ 且 $\sum_{p\le Y}p^{-1/2}\ll\sqrt Y$。Mertens 界完成核对。[原论文，定理 5 与引理 1](https://arxiv.org/pdf/2010.10675v1)

下述短推导给出本任务所需离散上界。依次记 $A(t)=\#\{n:\gamma_n\le t\}$，$B(t)=\#\{n:g(n)\le t\}$。远离跳点时 $A=M+S$、$B=\lfloor M+\tfrac12\rfloor$。由经典 $S(t)=O(\log t)$，每个 $\gamma_n$ 左右计数的两个极限把 $n$ 夹在 $M(\gamma_n)+O(\log\gamma_n)$ 内。先反演主项，再用 $M'(t)\asymp\log t$，得 $\gamma_n,g(n)\sim2\pi n/\log n$ 及 $|\gamma_n-g(n)|\le K$，其中 $K$ 可涵盖初始有限项。重复高度的所有编号都被这两个极限夹住。

在 $n\in[X,2X]$ 上令 $J_n$ 为 $\gamma_n$ 和 $g(n)$ 之间的区间。该块的 $J_n$ 都落在 $t\asymp X/\log X$ 的有界比值高度窗内。用积分 $\int_{J_n}2|t-g(n)|\,dt=|\gamma_n-g(n)|^2$ 交换求和。跨过 $t$ 的编号正是两计数之间的整数。写 $d=A-B$、$\rho=M+\tfrac12-B$，这些编号的计数距离 $|M(t)-n+\tfrac12|$ 对 $d\ge0$ 是 $1-\rho,\ldots,d-\rho$，对 $d=-m<0$ 是 $\rho,\ldots,\rho+m-1$。两式的和均为
$$
 \tfrac12d^2+d(\tfrac12-\rho)
   =\tfrac12\bigl(S(t)^2-(\rho-\tfrac12)^2\bigr)\le S(t)^2/2 .
$$
只取块内编号时可用此和作上界。每条 $J_n$ 上有 $M'\gg\log X$，故块内平方和至多为 $O((\log X)^{-1}\int_{t\asymp X/\log X}S^2\,dt)$，即 $O(X\log\log X/(\log X)^2)$。从 $\sqrt N$ 到 $N$ 按二倍块相加，前 $\sqrt N$ 项用 $K$，得到
$$
 \sum_{n\le N}|\gamma_n-g(n)|^2\ll N\frac{\log\log N}{(\log N)^2}. \tag{4}
$$
已有公开研究证明了该式的渐近首项，右边除去隐含常数后的系数为 $2$。[连续到离散的公开均方推导](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-gram-scale-height-variance.md)

对每个固定 $r>0$，一个整数至多被 $n\mapsto\lfloor rn\rfloor$ 命中 $\lceil1/r\rceil$ 次。将 (4) 上限取为 $\lfloor rN\rfloor$，得伸缩子列同阶的归一化均方。取 $\eta_N=\log\log N/\log N$，在前 $N$ 枚起号中，至少一个坐标的高度误差超过 $\eta_N$ 的比例是 $O_r(1/\log\log N)$。去掉这些编号后，每个固定边界零测盒内仍有原来的极限比例。任意正密度筛选一般会改变该比例，此处只剔除零密度例外。

字符的替换率还可直接用 Cauchy–Schwarz。由于 $|e^{iv}-e^{iw}|\le|v-w|$，每个固定非平凡字符在实际高度上的归一化和为
$$
 O_{r,h}\!\left(\frac{(\log N)^{q+1}}{N}
                   +\frac{\sqrt{\log\log N}}{\log N}\right).
$$
由 Weyl 判据得到整个序列的乘积 Haar 极限。这个估计依赖固定字符，未给增长频带或收缩相位盒的有效阈值。

若采用书库所引的已冻结经典临界线定理，Littlewood 的估计 $S(t)=O(\log t/\log\log t)$ 可用，同样的左右计数和反演给 $|\gamma_n-g(n)|=O(1/\log\log n)$ 的逐点替换。上面的无条件证明直接作用在全部计重纵坐标，使用的均方是对连续 $t$ 的，并不需要关于相邻零点间距的假说。[经典临界线冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [Littlewood 估计及显式版本](https://doi.org/10.1007/s00208-012-0876-z)

## 乘编号与乘相位

若先取一枚高度并把所有输出改成从实数提升得到的 $r_j\omega\gamma_n$，对有理 $r_j$ 写 $r_j=c\,p_j$，其中 $c>0$、$p_j$ 是互素成组的正整数。替代序列的极限为子环面
$$
 \{(p_1x,\ldots,p_sx):x\in\mathbb T^2\}
$$
上的 Haar 测度。单块频率 $c\omega$ 仍通过同一个 Weyl 证明，且上式是其 Haar 推前。子环面的消灭子为 $\sum_j p_jh_j=0$，Bézout 恒等式保证映射单射，因此维数为二。对 $(1,2)$ 与 $(1,2,3)$ 分别是 $(x,2x)$ 和 $(x,2x,3x)$。这些字符在乘相位方案中恒等于 $1$。实际编号的每个非平凡字符平均趋于 $0$，包括这个消灭子中的非平凡字符。对非整数有理倍率，上式使用同一实提升，直接乘已取模的角一般没有定义。

高度的相对线性近似仍然正确。对任意固定 $r\ne1$，在式 (3) 取两项高度权 $(-r,1)$ 和倍率 $(1,r)$，再积分，得到
$$
 \gamma_{\lfloor rn\rfloor}-r\gamma_n
 \sim -2\pi r\log(r)\frac{n}{(\log n)^2}.
$$
这里用 $\int^n(\log x)^{-2}\,dx\sim n/(\log n)^2$，以及实际高度替换的一致 $O_r(1)$ 误差。绝对偏移的模长趋于无穷，相对偏移趋于零，故相对高度近似本身无法控制取模角。

## 冻结高度的区间复算

输入是固定公开提交 `973b695f73c74a1054f7028162c58b9b63ee5950` 的前 72152 枚零点表。每条是 12 字节大端无符号码 $b_j$，原证书包围真实高度在 $(b_j\pm1/2)/2^{80}$。复算读入并核对整个表的 SHA-256，独立重算 13 个编号的 Arb 零点包围，并核对 $N(56000)=72152$。从同一源表取 $1\le n\le18038$，比较预先由 $\sum_jr_jw_j=0$ 选出的八个字符。对每个整数高度和 $\sum_j w_jb_{r_jn}$，加上 $\sum_j|w_j|/2$ 的定点码误差，再乘以区间弧差频率并求三角函数。以下均值端点是程序向外取整的有理数。[高度源表](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-prime-two-zero-heights.u96be) · [源表认证程序](https://github.com/the-omega-institute/trureturing-experiments/blob/973b695f73c74a1054f7028162c58b9b63ee5950/experiments/ch39-omega-research/replay/ch39-prime-two-integer-input.py)

| 倍率 | 整数权 | 单钟或钟差 | 实际字符均值的实部 | 实际字符均值的虚部 |
| --- | --- | --- | --- | --- |
| $(1,2)$ | $(-2,1)$ | $\omega_1$ | $[-0.001139613452,-0.001139613451]$ | $[0.000297986867,0.000297986868]$ |
| $(1,2)$ | $(-2,1)$ | $\omega_2$ | $[-0.000692991048,-0.000692991047]$ | $[-0.001132048454,-0.001132048453]$ |
| $(1,2)$ | $(-2,1)$ | $\omega_2-\omega_1$ | $[-0.009642056738,-0.009642056737]$ | $[0.000066876653,0.000066876654]$ |
| $(1,2,3)$ | $(1,-2,1)$ | $\omega_1$ | $[0.000573098798,0.000573098799]$ | $[-0.004037176708,-0.004037176707]$ |
| $(1,2,3)$ | $(1,-2,1)$ | $\omega_2$ | $[-0.000802405774,-0.000802405773]$ | $[0.002989191378,0.002989191379]$ |
| $(1,2,3)$ | $(1,-2,1)$ | $\omega_2-\omega_1$ | $[-0.013638388048,-0.013638388047]$ | $[-0.037041083575,-0.037041083574]$ |
| $(1,2,3)$ | $(14,-19,8)$ | $\omega_1$ | $[-0.003809566559,-0.003809566558]$ | $[0.004301174126,0.004301174127]$ |
| $(1,2,4)$ | $(4,-4,1)$ | $\omega_1$ | $[0.002648087126,0.002648087127]$ | $[-0.004301761107,-0.004301761106]$ |

最后两行分别检验第一对数矩很小的 $24\log3-38\log2$ 和第一对数矩严格为零。八行线性化的均值都精确等于 $1+0i$。逐样本也可严格分离，所有八行每个样本的 $1-\Re\chi$ 均大于 $10^{-9}$。有限复算的选择与误差以冻结表为限。无条件证明属于书面推导，限于算术相位规律。第 39 章四个原问题仍开放，物质作用、质量、阈值及选择定则须有各自的证据。

在实验仓库根目录使用 Python 3 和 python-flint 0.9.0 复算。零点表 SHA-256 为 `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef`。[区间复算程序](ch39-dilated-zero-phase-independence.py)

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.py
~~~
