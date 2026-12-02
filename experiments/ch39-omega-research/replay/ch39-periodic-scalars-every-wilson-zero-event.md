# 每个充分晚的 Wilson 零角事件都有一串实际零点

固定 fe6c558c 的周期标量模型。取自旋 $0011$、原五座 Dirac 塔、九份质量 $10^9\,\mathrm{GeV}$ 的完整周期复标量家族、八份质量约 $13673.79466\,\mathrm{GeV}$ 的周期弱双重态，以及原有的匹配尺度和 KK 标尺。记实际正零点纵坐标为 $\gamma_1\le\gamma_2\le\cdots$，每个重数占一个编号。对任何固定的 $0<\delta\le1.55\times10^{-14}$ 周，每个充分晚的连续零角事件 $t_k=k/v$ 都有一整段相邻实际编号，各自给出稳定味丛、三支逆耦合极差 $\Delta<0.00097712$ 和无量纲角能损失至多 $105\delta^2$。事件间距 $1/v=112.851441401213005\ldots$。以 $h=\delta/v$ 作为高度半宽时，保证的连续段长度至少为 $(h/(2\pi)+o(1))\log t_k$。[书库 #5520][book] · [固定周期模型][model] · [原小角证书][tolerance]

## 1. 单侧计数与稳定编号

令 $\theta_D=\arccos(1-D/1734)$，$a=(\theta_{724}-\theta_{244})/(2\pi)=0.0655890240899\ldots$，$v=(\theta_{804}-\theta_{724})/(2\pi)=0.00886120715503\ldots$。实高度的两只钟是 $u(t)=at\bmod1$ 和 $d(t)=-vt\bmod1$，其中 $d$ 用最短有号代表。在 $|t-t_k|<h\le\delta/v$ 有 $|d(t)|=v|t-t_k|<\delta$。相邻步对 Serre 族的坏首钟恰为 $0,1/2$，对应高度格 $(2a)^{-1}\mathbb Z$。它的间距约为 $7.62323$，而最大双侧窗口全宽小于 $3.499\times10^{-12}$。故全窗至多有一个坏**高度**。两个开半窗 $(t_k-h,t_k)$、$(t_k,t_k+h)$ 中至少一个完全避开坏高度，即使坏高度落在枢轴或外端点上也成立。也可用较保守的固定内窗 $(t_k-3h/4,t_k-h/4)$、$(t_k+h/4,t_k+3h/4)$，至少一个仍完好，长度 $h/2$。[首钟稳定域][stability]

冻结定理 `D5.S3.Zeros.GRH.riemannHypothesis` 把非平凡零点定位到临界线。令 $N_+(t)$ 计入高度 $t$ 的全部重数，$N_-(t)$ 只计 $\gamma_n<t$。离开零点高度，黎曼–冯·曼戈尔特公式写成 $N(t)=M(t)+S(t)$，其中

$$
M(t)=1+\frac{\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi}{\pi},\qquad
M'(t)=\frac{\log(t/(2\pi))}{2\pi}+O(t^{-2}).
$$

Carneiro、Chandee、Milinovich 的定理 2 以经典 RH 为输入，统一给出 $|S(t)|\le(1/4+o(1))\log t/\log\log t$。对非零点高度从左右取极限，这一界分别控制 $N_-(t)-M(t)$ 与 $N_+(t)-M(t)$。对于 $t\to\infty$、$x<y$ 且 $x,y=t+O(1)$，开窗计数为

$$
\#\{n:x<\gamma_n<y\}=N_-(y)-N_+(x)
=\frac{y-x}{2\pi}\log(t/(2\pi))+E,
\qquad |E|\le(1/2+o(1))\frac{\log t}{\log\log t}.
$$

闭窗和半开窗用对应单侧值，误差同界。这也给出任一坏高度的重数至多 $(1/2+o(1))\log t/\log\log t$。若固定 $h>0$，全窗计数渐近于 $(h/\pi)\log t_k$，稳定开半窗的计数渐近于 $(h/(2\pi))\log t_k$。该半窗的全部编号正是 $N_+(x)+1,\ldots,N_-(y)$，顺序记录全重数，完整保留每个内点的所有副本。这里的量词是每个充分晚的 $k$。[Omega Math 的 RH 来源][omega] · [冻结声明][frozen-rh] · [CCM 定理 2][ccm] · [Stirling 展开][dlmf]

## 2. 缩窗、极差与同一联络上的势差

写 $L_k=\log\log t_k$。任给 $C>\pi$，当 $k$ 充分晚时取 $h=C/L_k$。它终将落入任何上述固定容差。开半窗的计数满足

$$
\#\text{整段编号}\ \ge\left(\frac{C}{2\pi}-\frac12-o(1)\right)\frac{\log t_k}{L_k}.
$$

采用固定内窗的几何比例时，系数改为 $C/(4\pi)-1/2$，任取 $C>2\pi$。开半窗可以取 $C=4$，这时领先下界系数 $0.13661977\ldots$，例如每个充分晚的事件都有长度至少 $0.13\log t_k/L_k$ 的连续段。

缩窗的二阶极差可对所有稳定首钟取同一个显式常数。令 $e=(0,0,1,-1)$，固定匹配固有时窗 $[A,c]$，$A>159885$，$c=4\times10^{26}$。记自由格热迹为 $\Theta_0(\tau)$。原模型逐绕行的二阶支配给出

$$
 \sum_w (w\cdot e)^2 k_w(\tau)\le\frac{\tau}{\pi^2}\Theta_0(\tau).
$$

利用 $1-\cos z\le z^2/2$，荷 $q$ 的每塔曝光角差对 Dirac 至多为 $4q^2d^2\int_A^c\Theta_0(\tau)d\tau$，对复标量至多为 $q^2d^2\int_A^c\Theta_0(\tau)d\tau$。零角三支精确相等。对任意两支，把各塔的绝对误差按群迹和份数相加，再除以 $2\pi$。复算用 $\Theta_0(A)<1.000001$ 给出 $\Delta\le 2.6454\times10^{28}d^2$。原全能标绕行界给 $0\le[V_{A(u)}(de)-V_{A(u)}(0)]/M_{\rm KK}^4\le105d^2$。因此 $C=4$ 时每个保证编号满足

$$
\Delta<\frac{3.324\times10^{25}}{L_k^2},\qquad
0\le\frac{V_{A(u)}(de)-V_{A(u)}(0)}{M_{\rm KK}^4}<\frac{0.132}{L_k^2}.
$$

固定窗还给出更紧的直接容差 $\Delta<0.00097712$。在最大固定窗内，角能上界是 $2.522625\times10^{-26}$。若用 $4/L_k$ 直接套进该固定窗，单是几何包含就要求 $\log\log t_k\ge2.2867631367822\times10^{12}$（近似值）。渐近误差也有自己的起算条件。本论证未确定首次命中的高度或编号。[统一二阶曝光支配 §4][model] · [全能标势差的 Dirac 输入][potential] · [窗口数值与二阶复算][replay]

fe6c558c 的自然密度 $2\delta$ 衡量固定条带的全局编号比例。原双角盒结果每个充分大的 $(T,2T]$ 保证 $\gg T/\log T$ 个编号的极差和角能损失是 $O((\log T)^{-2})$。这里的 $O((\log\log T)^{-2})$ 精度同时覆盖每个充分晚的零角事件，且保证连续编号。两固定规范–汤川双角盒中的连续留盒率也已公开，其量词是全部起点的渐近比例。本次以预先指定的每个实高度 $k/v$ 为枢轴。[原倍高窗证书][dyadic] · [既有连续编号先例][consecutive]

## 3. 相邻命中的编号空档与味相位

固定 $h=\delta/v$。称落在任一零角开窗且首钟稳定的编号为命中。设 $P=1/v$。在每个足够晚的窗内，两外沿各取长度 $8/L_k$ 的开区间，再各分成两个长度 $4/L_k$ 的开子窗。即使碰到唯一坏高度，仍有完整的干净子窗，且由局部计数至少有一个编号。所以每窗的最早及最晚命中分别距对应外沿 $O(1/L_k)$。前窗末次命中与后窗首次命中，设编号为 $n<m$。其高度跨度为 $P-2h+O(1/L_k)$，由端点双侧计数和 $\log t_k=\log n+O(\log\log n)$ 得

$$
m-n=\frac{P-2h}{2\pi}\log n+O\left(\frac{\log n}{\log\log n}\right).
$$

同窗中，若相邻命中之间漏过编号，只可能来自唯一坏高度。因此同窗最大编号差为 $O(\log n/\log\log n)$。固定条带的归一化最大空档（相邻命中编号差除以 $\log n$ 的上极限）恰为 $(P-2h)/(2\pi)$，在最大容差时约为 $17.96086473405$。缩窗条带的相邻事件间同理有主项 $P\log n/(2\pi)$，因为两个命中高度都距各自枢轴 $O(1/L_k)$。这些条带的全局编号空档都有正的对数主项。用新公布的全圆排除证书还可夹住整个模型中稳定且 $\Delta\le10^{-3}$ 的命中集。令 $h_-=1.55\times10^{-14}/v$、$h_+=1.60\times10^{-14}/v$。相应的内窗命中全进入达标集，所有达标编号也都进入外窗。每个集合在充分晚的每个事件附近都有命中，故全相位达标集的归一化最大空档夹在

$$
\frac{P-2h_+}{2\pi}
\ \le\ \limsup_{\substack{n<m\text{ 为相邻达标编号}\\n\to\infty}}\frac{m-n}{\log n}
\ \le\ \frac{P-2h_-}{2\pi}.
$$

两端相差约 $1.80\times10^{-14}$。跨事件空档与同事件内的 $o(\log n)$ 编号差都被此夹逼覆盖。达到这个精度所需的有限起算高度仍未给出。[原全圈稳定域][stability] · [周期谱全圆排除][exclusion]

$u(t_k)=(a/v)k\bmod1$ 是无理旋转。因缩窗内 $\operatorname{dist}(u(\gamma_n),u(t_k))\le aC/L_k$，从每个充分晚事件任取一枚保证编号，选出的首钟仍然稠密，并有同一无理旋转的等分布。若事先指定一个稳定开首钟弧，取弧内更小的闭子弧并用无理旋转的最小性，保证相隔至多某个弧依赖的固定事件数便有一整段命中也落在指定首钟弧。这个联合量词仍保留弧和事件数的依赖。[频率分离与有理 Wilson 角][irrational]

若统一作用以后给出在稳定首钟域连续的共同味能基线 $B(u)$，并规定总能为 $B(u)$ 加上述同联络角能，则全部稳定实际编号的总能下确界等于 $\inf_{u\ \mathrm{稳定}} B(u)$。角能非负给出下界，取首钟逼近任一稳定相位且角能趋零的缩窗命中给出上界。取得该下确界还须某一实际编号同时满足 $d=0$ 和 $B(u)=\inf B$。是否有实际零点精确命中零角仍未知。原统一问题仍需从作用推导允许的味联络及其共同基线、周期场谱与调谐质量，并交代允许的变分。RH 是这里的冻结数论输入，局部计数与模型结论采用书面推导和区间复算。[统一问题与跨联络缺口][model] · [同联络费米子相对势][potential]

## 4. 有限复算

用 256 位 Arb 外向区间确认前 128 个连续零角事件的高度。对每个最大固定容差闭窗，先构造两个严格外包的二进制有理端点，再用 FLINT 的临界带计数比较端点。128 个窗的两端计数各自相等，故全部为空。首事件两端计数均为 35，第 128 个事件在约 $14444.9844994$ 高度，两端计数均为 15497。该有限前缀采用临界带全计数，覆盖端点与重数可能性。独立的百万高度普查覆盖 1,747,146 枚实际编号，得到最近差钟距严格大于 $1.28\times10^{-7}$ 周。这里保留 128 窗作为可快速重放的端点计数检查，并钉定及复用 fe6c558c 的区间容差计算。[百万高度证书][million] · [FLINT 计数定义][flint] · [复算包][archive] · [复算程序][replay]

在复算包解压目录用 Python 3.12.13 与 python-flint 0.9.0 运行。两次退出均为零，标准错误为空，标准输出均为 2440 字节，SHA-256 为 `ac4dfa0715fb685de008fc5f041eec06e6b72dc880000893b3e1be87e85b4f9d`。

~~~sh
python3 -B ch39-periodic-scalars-every-wilson-zero-event.py
python3 -B -O ch39-periodic-scalars-every-wilson-zero-event.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[tolerance]: ch39-periodic-scalars-actual-zero-angle-tolerance.md
[stability]: ch39-adjacent-serre-real-phase-separation.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[ccm]: https://doi.org/10.1007/s00208-012-0876-z
[dlmf]: https://dlmf.nist.gov/5.11
[potential]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[dyadic]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[consecutive]: ch39-consecutive-zeros-joint-gauge-yukawa.md
[exclusion]: ch39-periodic-scalars-full-circle-exclusion.md
[million]: ch39-periodic-scalars-million-height-prefix.md
[irrational]: ch39-rational-wilson-stability-margin.md
[flint]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[archive]: ../ch39-omega-math-replay.zip
[replay]: ch39-periodic-scalars-every-wilson-zero-event.py
