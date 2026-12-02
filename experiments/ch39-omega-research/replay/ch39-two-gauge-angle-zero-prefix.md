# 高度 \(10^8\) 内的两支 Wilson 选角盒

原双钟的正非平凡 \(\zeta\) 零点纵坐标，在 \(0<\gamma\le 10^8\) 内没有一枚进入 \(T=29/21\) 或 \(T=29/15\) 的原选角闭盒。两支的正负反射共四个角盒，端点都计入。FLINT 给出全临界带精确计重数 \(N(10^8)=248\,008\,025\)，所以排除覆盖前 \(248\,008\,025\) 个计重编号。 [分段证书][certificate] · [原选角证书][angles]

| 温比 \(T\) | \(10^9|d|\) 的闭区间 | 负角命中 | 正角命中 |
| --- | --- | ---: | ---: |
| \(29/21\) | \([6.790266,6.790273]\) | 0 | 0 |
| \(29/15\) | \([2.281899,2.281901]\) | 0 | 0 |

## 从闭角盒到有限高度窗

令 \(\theta_s=\arccos(1-s/1734)\) 和 \(v=(\theta_{804}-\theta_{724})/(2\pi)>0\)。原差钟以周为单位，取 \(-v\gamma\bmod1\) 的近零代表 \(d=k-v\gamma\)。在所用窄盒中 \(|d|<1/2\)，对应的整数 \(k\) 唯一。每个有号闭角段 \([a,b]\) 的完整逆像是
\[
I_k(a,b)=\big[(k-b)/v,(k-a)/v\big].
\]
令 \(H=10^8,\ M=6.790273\times10^{-9}\)。Arb 严格认证 \(886120+M<vH<886121-M\)。由 \(k=v\gamma+d\) 和 \(|d|\le M\) 得 \(-1<k<886121\)。\(1\le k\le886120\) 的四个闭窗全部在 \((0,H)\)。在 \(k=0\)，只有两个负角窗对应正高度，程序用 \([0,M/v]\) 包住这两窗。若同时考虑负高度，\(\zeta(\bar s)=\overline{\zeta(s)}\) 把正高度的两个角符号互换，从而同样排除 \(-H\le\gamma<0\) 的相应反射窗。 [原双钟][clock] · [区间复算][replay]

程序以十进有理端点构造向外包围，按 \(k\) 先对包含所有相关窗的宽盒 \([(k-M)/v,(k+M)/v]\) 试算，\(k=0\) 取上面的正半盒。若无法认证，就分别对原闭窄盒试算。每次用整个高度球求 \(\zeta(1/2+it)\) 的复球包围，并要求包围有限且其模球严格大于零。于是高度窗内每一点都非零，端点及任意重数的零点都被排除。若判断不出，程序记录该角窗为未决并返回非零退出码。此运行共通过 780,558 个宽盒，另外 105,563 个宽盒转入窄盒，422,252 次窄盒测试全部通过。全部 \(4\cdot886121-2=3\,544\,482\) 个非空有号窗覆盖完整。运算只用原差钟和 \(\zeta\)，无素数筛选或首钟预筛。 [区间复算][replay] · [分段证书][certificate]

区间计算排除的是临界线上的零点。《OMEGA MATH》引用的冻结经典 RH 定理 \(\texttt{riemannHypothesis}\) 将每个非平凡零点定位在 \(\Re s=1/2\)。这一步将整盒排除推广到全临界带。FLINT 的 \(\texttt{arb.zeta\_nzeros}\) 给出正高度全带的计重数。公开普查还核对了 \(H\pm2^{-72}\) 两侧的计数均为同一个精确整数。本次排除覆盖偶重零点，无需用 Hardy \(Z\) 变号猜测是否有遗漏。 [《OMEGA MATH》第十五章][omega] · [冻结声明][rh] · [FLINT 计数接口][flint-count] · [公开普查][census]

## 物理适用范围

两组闭盒来自指定整周平坦首钟壁及满足原 \(C^2\) 条件的邻近固定稳定首钟。模型取十九点贝伦德壳的两臂 Gibbs 作用、\(C_3\) 重数 \((7,6,6)\)、\(\lambda=m/M_0=5\times10^{-8}\)、原五塔、自旋 \(0011\) 与两档 168 个周期复标量分量。这样的连续选角可在既定两圈热权规范流中满足 \(\Delta<0.001\)。有限算术结论适用于任何额外首钟限制，包括同时限制多个首钟且共同要求同一个原差钟落在这两个选角盒的情形。其物理含义是这两个连续选角盒在该前缀中缺少实际零点纵坐标。 [原模型与尺度][angles]

排除范围仅为两个原选角盒的正负反射。两支各自更宽的规范容差角域仍可通过。例如全顶带的中支充分闭角域为 \([6.718,6.90]\) 纳周。已有中支编号 \(8\,533\,062\,591\) 的绝对角约为 \(6.812834\) 纳周，以及低支编号 \(11\,261\,467\,729\) 的绝对角约为 \(2.210682\) 纳周。二者在各自尺度上都通过全顶带规范容差，位于本证书所排前缀之后。更高编号是否命中这两个原窄盒须由其他证据判定。在原双钟已证的 Haar 等分布下，任取正宽的稳定首钟子区间，窄盒内部也具有正计重自然密度。再限制别的首钟时需核对相应联合分布与相容性。长期问题仍需从同一物理作用选出温比、实现所需首钟与角并控制跨联络的共同能量、阈值和真空稳定性。 [中支宽容差][wider] · [低、中支实际编号][witnesses] · [双钟等分布][haar] · [统一问题地图][map]

独立公开复算已将 \(29/21\) 一支的两个有号窗排除到 \(1.1\times10^8\)。该证书复核先前宽窗普查的 17 枚候选，并补扫一亿以上的高度段。本页对两支统一做完整逐盒扫描至 \(10^8\)。 [\(29/21\) 的更高高度证书][higher]

## 32 段重放

分段号 \(s\) 从 1 至 32，令 \(i=s-1\)。各段闭绕数界是
\[
\left[\left\lfloor\frac{i\cdot886121}{32}\right\rfloor,
\left\lfloor\frac{(i+1)\cdot886121}{32}\right\rfloor-1\right].
\]
边界相邻且无重叠，绕数 \(k\) 与 ζ 零点的计重编号 \(n\) 含义不同。每个段记录覆盖范围、宽盒、拆分、窄盒与未决项。拆分摘要是将需拆分的 \(k\) 按升序写成 ASCII 十进整数，每行 LF 结尾，再取 SHA-256。第 19 段 \([498443,526133]\) 的 3,692 个拆分及其摘要与独立记录相符。第 27 段 \([719973,747663]\) 通过 23,456 个宽盒，4,235 个拆分生成的 16,940 个窄盒全部通过，拆分摘要为 \(\texttt{35c97f79ec02c554245a79e8fd148eb9dd0884f1bdb23fe928de8980dc4e34f8}\)。其余 30 段的闭界、拆分计数、排除计数和零残余结论均与批处理摘要一致。 [分段证书][certificate]

在复算目录或 ZIP 解包根使用 Python 3.12 和 python-flint 0.9.0（FLINT 3.6.0）。可在命令行先安装 \(\texttt{python-flint==0.9.0}\)。程序以 112 位 Arb 重做全窗排除和上端计数，JSON 写标准输出，退出 0 表示所选范围全部通过。加 \(\texttt{--compare}\) 会同时核对公开 JSON 中的重算字段。程序独立生成这些字段，\(\texttt{source\_audit}\) 记录此前资料的摘要与对照数据。每个数值进程使用一条 FLINT 线程，指定 \(\texttt{--jobs}\) 时命令在前台等全部数值进程结束再输出。 [复算脚本][replay] · [分段证书][certificate] · [ZIP][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-prefix.py --compare ch39-two-gauge-angle-zero-prefix.json
python3 -B ch39-two-gauge-angle-zero-prefix.py --jobs 8 --compare ch39-two-gauge-angle-zero-prefix.json
python3 -B ch39-two-gauge-angle-zero-prefix.py --segment 27 --compare ch39-two-gauge-angle-zero-prefix.json
~~~

[angles]: https://github.com/the-omega-institute/trureturing-experiments/blob/bb1c7346640f933f10fadc6e2b84e48ad68ffb8c/experiments/ch39-omega-research/replay/ch39-berend-c3-minimum-count-temperature.md
[clock]: ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[flint-count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[census]: ch39-periodic-scalars-hundred-million-nearest.md
[wider]: ch39-c5-wall-angle-all-scale.md#与中支达标区的分界
[witnesses]: ch39-three-scale-reflected-zero-pairs.md
[haar]: ch39-two-clocks-prime-phases.md
[map]: ../README.md#统一问题研究图谱
[replay]: ch39-two-gauge-angle-zero-prefix.py
[certificate]: ch39-two-gauge-angle-zero-prefix.json
[zip]: ../ch39-omega-math-replay.zip
[higher]: ch39-signed-wilson-zero-prefix.md
