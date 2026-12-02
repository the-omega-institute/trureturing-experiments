# 同一实际零点上的精确规范交汇与固定核味盒

固定原五座 Dirac 塔、两档共 168 个周期复标量分量、自旋 $0011$、零标量 VEV、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$ 及三支规范 1 TeV 中心。对按解析重数编号的正 $\zeta$ 零点 $\gamma_n$，首钟取 $U=[0.005,0.495]\cup[0.505,0.995]$。下表每行的零点同时给出对应的稳定 Serre 味联络、Wilson 短线角与自然素数相位。中支沿用标定编号 $9{,}246{,}927{,}185$ 所定的精确核 $K$ 和 $(29,443)$，低支沿用 $17{,}407{,}131{,}733$ 所定的 $K$ 和 $(31,389)$。[精确规范角窗][gauge] · [固定核整圆味盒][arcs]

| 支路 | 固定 $(p,q)$ | 新闭窗 $10^9\lvert d\rvert$ | 匹配尺度的有向 GeV 区间 | 计重自然密度有理包围，乘 $10^{-30}$ |
| --- | --- | --- | --- | --- |
| 中 | $(29,443)$ | $[6.824,6.826]$ | $[375197532671872,375265401856128]$ | $[4213843584231345,4213843584231355]$ |
| 低 | $(31,389)$ | $[2.235,2.236]$ | $[365486041087872,365543351296128]$ | $[493561284224457,493561284224462]$ |

两种角号进入同一有号素数相位闭弧。表中的密度是这个认证准则在全部正编号中的精确极限比例的包围，也是物理模型联合可行编号的下密度下界。两支所用的 $|d|$ 窗互斥，原两支合计的下密度至少为 $4707404868455803/10^{30}$。写 $H(N)$ 为前 $N$ 个计重编号中满足任一支认证准则的个数，则 $H(N)=\delta N+o(N)$，其中
\[
\delta\in 10^{-30}[4707404868455803,4707404868455817].
\]
特别地，充分大的 $N$ 上至少有 $\lfloor 4.70\times10^{-15}N\rfloor$ 个编号满足准则。单支也分别有渐近下界 $4.2138\times10^{-15}N+o(N)$ 和 $4.9356\times10^{-16}N+o(N)$。这些量使用按重数的全列作分母。若给单个固定核开放两档新角窗，$(29,443)$ 的密度包围为 $10^{-30}[6320765376347018,6320765376347032]$，$(31,389)$ 为 $10^{-30}[1480683852673372,1480683852673386]$。这两个扩大事件共用角窗，合并时必须另计相交。[有理界和尺度数据][data]

## 同一编号的两个读数

先固定 $n$，使 $u_n\in U$、$|d_n|$ 在相应新角窗。沿用共同固有时热权两圈规范流和一圈顶反馈。写 $t=\log(\mu/1\,\mathrm{TeV})$、$D_{ij}=4\pi/g_i^2-4\pi/g_j^2$。对每个 $y=y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]$，物理能窗内 $D_{12}$ 严格递减且恰有一根 $t_{12}(y)$。该根连续依赖 $y$。在原区间积分的时间管内，低、中两支在 $y=0.8573$ 时 $D_{23}(t_{12})$ 的下界分别为 $516417/10^{10}$、$427986/10^{10}$，在 $y=0.8659$ 时的上界分别为 $-488120/10^{10}$、$-384720/10^{10}$。介值定理给每个这样的编号一个内部 $y$，并在同一 $t_{12}(y)$ 使两个规范差严格为零。连续谱结论覆盖原固定模型。对足够细的原有限五步格同样成立，格距门槛仍由已有一致热权收敛保证。[角窗、完整谱尾及有限格证书][gauge]

在同一 $\gamma_n$ 上构造两列 $(p^{-j/2-ij\gamma_n},q^{-j/2-ij\gamma_n})$，指数行按 $j=2,1,0$ 排列。消去共同的首素数行相位后，得到固定核所用的 $S_n=(p^{-j/2},q^{-j/2}e^{ij\phi_n})$，其中 $\phi_n=-\gamma_n\log(q/p)\bmod 2\pi$。若 $f_n=\phi_n/(2\pi)$ 处在该核的真闭弧 $F_{p,q}$，由 $S_n K S_n^*$ 的谱和有号三边积读取下型平方质量差比及四项 CKM，全部进入原 1 TeV 五项盒。共同平方质量基线和谱宽也沿用原固定核模型。扩大到两档角窗时，仍使用同一枚核和同一条相位弧。逐窗口重新构造 $K$ 的模型允许改变 Gram 算子，本判据从标定点起固定 $K$、两个素数与行序。规范交汇另取同一编号允许的 $y$ 和 $\mu$。[五项盒和有号相位证明][arcs] · [固定核和质量输入][old-return]

## 零点频率与有理外包

设 $\theta_s=\arccos(1-s/1734)$，$\alpha=\theta_{724}-\theta_{244}$，$\beta=\theta_{724}-\theta_{804}$。三个钟为 $u_n=\alpha\gamma_n/(2\pi)$、$d_n=\beta\gamma_n/(2\pi)$、$f_n=-\gamma_n\log(q/p)/(2\pi)$，各按模一读取。$d_n$ 取 $[-1/2,1/2)$ 代表。整数特征 $(h,j,\ell)$ 的频率为
\[
\lambda=h\alpha+j\beta-\ell\log(q/p).
\]
当 $\ell=0$ 时，原双钟的虚二次域特征分离给出 $h\alpha+j\beta=0$ 只在 $(h,j)=(0,0)$ 成立。当 $\ell\ne0$ 时，若频率为零，则 $((q/p)^\ell)^i=e^{i(h\alpha+j\beta)}$。正有理底数与实对数确定左侧的幂值，Gelfond–Schneider 定理给出超越性。右侧是三个代数数 $e^{i\theta_s}$ 的整数幂积。故全部非平凡字符频率都非零。进一步，若 $e^{|\lambda|}$ 等于素数幂 $r^a$，则
\[
e^{h\alpha+j\beta}=r^{a\operatorname{sgn}(\lambda)}(q/p)^\ell
\]
为正有理数。若该有理数异于一，相同的超越性论证给出矛盾。若等于一，双钟分离给出 $h=j=0$，而唯一分解排除 $(q/p)^{-\ell}$ 或其倒数为单素数幂。这个分类适用于相对相位的字符。[双钟分离][two-clocks] · [固定核三钟等分布][haar] · [Gelfond–Schneider][gs]

冻结的经典 RH 声明将正零点写成 $1/2+i\gamma_n$。对每个固定非平凡字符取 $x=e^{|\lambda|}$，Landau 式除以 $\sqrt{x}$ 给出 $O_x(\log T)$，负频用共轭。除以 $N(T)\sim T\log T/(2\pi)$ 后趋零。改按编号截断至多跨过一个同高重数块，共 $O(\log T)$ 项。Weyl 判据于是给出每支三个钟的乘积 Haar 极限。闭首钟门、反射角窗及单条闭味弧的乘积边界都包含在有限个坐标面中，Haar 测度为零，端点按闭盒计数。[冻结 RH][rh] · [Landau 式 (1.1)][landau] · [OMEGA MATH 的证据分级][omega]

若 $[A,B]$ 为某支绝对差钟闭窗（单位为周），相位半角真端点为 $a_*,b_*$，则所认证集合的 Haar 体积为
\[
\frac{49}{50}\cdot 2(B-A)\cdot
\frac{\arctan b_*-\arctan a_*}{\pi}.
\]
固定核的有理内弧完全落在味盒内，外弧包住整个味盒相位集。程序分别对四个有理端点使用 24、25 项交错级数，取内弧的正宽下界和外弧的宽上界。分母用 Machin 公式所给的有理 $\pi$ 界。按 $10^{-30}$ 向外取整后得到上表。程序同时与原固定核证书采用的反正切差公式核对相位宽。双支求和使用两支不相交的规范角窗，单核求并集使用两档角窗宽之和。[复算程序][replay] · [原有理半角端点][arcs]

## 有限编号排除

完整普查覆盖 $0<\gamma_n\le10^8$ 的前 $248{,}008{,}025$ 个计重正编号，其中 $|d|\le5.78\times10^{-8}$ 的全部候选只有 17 个。精确交汇角窗证书按这 17 个实际编号，使用原二进高度护栏、整带计数差一与 Hardy 异号，重算其有号差钟。将有向角区间与新闭窗相交，最短分离下界为 $0.3616596435$ 纳周。该前缀的认证联合命中数为零。两枚标定的 $10^9|d|$ 分别约为 $6.8151340$、$2.2216243$，也都严格在两条新闭角窗之外。旧首返证书的较长前缀仅覆盖旧角窗，适用的闭窗见其原表。[全前缀普查][census] · [17 个实际编号的护栏复算][gauge] · [旧角窗首返][old-return]

编号的具体命中、首个命中和固定中心 $y=0.8616$ 的精确交汇仍待定位。现用场表、固定核、角角色和顶带均为模型输入。原统一问题还需要同一作用给出这些输入的选择律及约束真空的动力学证据。[研究图谱][map]

## 复算

在本目录或公开复算包解压根，用 Python 3.12 与 python-flint 0.9.0 执行。前两行分别复算完整规范角窗及固定核相位闭弧。第三行核对旧窗的 Haar 数据。最后一行生成本页证书。新 Haar 计算使用有理数。可用每条输出的退出状态与相应 JSON 比较。

~~~sh
set -o pipefail
python3 -B -O ch39-fixed-angle-top-exact-gauge-density.py | cmp - ch39-fixed-angle-top-exact-gauge-density.json
python3 -B ch39-frozen-two-prime-ckm-phase-arcs.py | cmp - ch39-frozen-two-prime-ckm-phase-arcs.json
python3 -B ch39-frozen-kernel-wilson-density.py | cmp - ch39-frozen-kernel-wilson-density.json
python3 -B ch39-fixed-kernel-exact-gauge-flavor.py | cmp - ch39-fixed-kernel-exact-gauge-flavor.json
~~~

[下载复算包](../ch39-omega-math-replay.zip)

[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/09d295045b94a8d01b1042f1caa4a277a28944d9/experiments/ch39-omega-research/replay/ch39-fixed-angle-top-exact-gauge-density.md
[arcs]: https://github.com/the-omega-institute/trureturing-experiments/blob/111349981505983fde8a7d32141ce15d60f774c8/experiments/ch39-omega-research/replay/ch39-frozen-two-prime-ckm-phase-arcs.md
[haar]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e1cd74f93e1643710203a03a3e0ed1ed933b2ca/experiments/ch39-omega-research/replay/ch39-frozen-kernel-wilson-density.md
[old-return]: ch39-frozen-natural-coherent-kernel-first-return.md
[two-clocks]: ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件
[gs]: https://mathworld.wolfram.com/GelfondsTheorem.html
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[landau]: https://arxiv.org/pdf/math/0405459v2
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[census]: ch39-periodic-scalars-hundred-million-nearest.md
[map]: ../README.md#统一问题研究图谱
[replay]: ch39-fixed-kernel-exact-gauge-flavor.py
[data]: ch39-fixed-kernel-exact-gauge-flavor.json
