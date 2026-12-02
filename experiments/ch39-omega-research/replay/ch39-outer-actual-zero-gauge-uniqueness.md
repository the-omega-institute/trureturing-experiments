# 第 2,852,211,511 枚 ζ 零点的规范交汇唯一性

固定这枚零点所给的首钟 \(u=0.66082244122865\ldots\) 与差钟 \(10^9d=+93.4152325954\ldots\)。沿原共同热权的两圈规范流和一圈顶流，在 \(y=y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)、\(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 的直积闭窗中，恰有一个 \((y_*,\mu_*)\) 满足 \(A_1=A_2=A_3\)。固定原五座 Dirac 塔、自旋 \(0011\)、两档 168 个周期复标量分量、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 1 TeV 三规范中心 \(g=(0.467453,0.63811,1.0583)\)。[场表与原存在性][existence] · [有向证书][data]

记 \(t=\log(\mu/(1\,\mathrm{TeV}))\)、\(A_i=4\pi/g_i^2\)、\(D_{ij}=A_i-A_j\)。每个 \(y\) 的第一条差在整个物理窗严格下降，并有唯一零点 \(t_{12}(y)\)。令 \(R(y)=D_{23}(t_{12}(y),y)\)。向外取整的结果如下。[逐项区间][data]

| 计算量 | 认证区间 |
| --- | --- |
| \(R'\) 在完整顶初值带上 | \([-0.021753364495554,-0.020650490002625]\) |
| 唯一交汇的 \(y_*\) | \((0.8621062783,\,0.8621062787)\) |
| 唯一交汇的 \(\mu_*/\mathrm{GeV}\) | \([482961602543786,\,482961602545080]\) |
| \(R(0.8616)\) | \([1.0739697312,\,1.0739697425]\times10^{-5}\) |
| \(y_*-0.8616\) | \((0.0005062783,\,0.0005062787)\) |

## 沿第一条差的零曲线求导

状态取 \(X=(A_1,A_2,A_3,D_{12},D_{23},z)\)，其中 \(z=2\log y_t\)。对固定背景、角和质量，记完整方程为 \(X'=f(t,X)\)。对顶初值求导得 \(s'=D_X f(t,X)s\)，\(s(0)=(0,0,0,0,0,2/y)\)。程序积分初值末项为 1 的变分，再乘 \(2/y\)。初始规范量及其差均由原三规范中心固定。隐函数公式给出
\[
t_{12}'(y)=-\frac{s_{12}}{\partial_tD_{12}},\qquad
R'(y)=s_{23}-\frac{\partial_tD_{23}}{\partial_tD_{12}}s_{12},
\]
其中右边都在 \((t_{12}(y),y)\) 求值。全带有 \(s_{12}>0\)、\(\partial_tD_{12}<0\) 和 \(R'<0\)。前者使 \(t_{12}\) 严格递增，后者把相反的端点符号提升为全带唯一性。用两端点的时间下、上界分别给出共同能标的下、上界。原中心在全物理窗无法达到三规范精确交汇。[变分与时间面读数][data]

## 分别控制完整流与变分的热核尾项

规范行及其差行的每个热权乘子可写为 \(-b_r-\sum_j B_{rj}/A_j\)，同一零点上的各塔热权只依赖 \(t\) 和固定背景。取状态雅可比时，遗漏权重直接乘 \(B_{rj}/A_j^2\)。顶行没有该遗漏项。用原谱隙在本角域给出的逐 Dirac 塔 \(1.1\times10^{-20}\) 和逐标量行 \(8.4\times10^{-172}\) 上界，在 \(A_j>10\) 上分别求和
\[
\sum_r \delta_r\!\left(|b_r|+\sum_j |B_{rj}|/10\right)<10^{-18},
\qquad
\sum_{r,j}\delta_r|B_{rj}|/100<10^{-19}.
\]
因此归一化变分的直接尾误差不超过 \(8\cdot10^{-19}\)，这里 \(8\) 是程序核验的变分管绝对上界。若固定有限格的逐热权误差至多 \(10^{-17}\)，同一行和计算给两项另加 \(10^{-14}\) 和 \(10^{-15}\)。全带导数和时间根符号用这组较大的误差核验。结合原较宽顶区间的异号结果，每个满足热权条件的格也各有唯一交汇。表中的精细顶值、能标和原中心残差使用连续塔界。[原谱尾][tail] · [有限格存在性][existence] · [复算][replay]

对零层流和其归一化变分一起作带余项的区间 Taylor 推进。倒数、顶指数及热权用其幂级数递推，热权满足 \(w'=2xw,\ x'=-2x\)。在跳步之前用首次退出检验确认完整流与截断流都在同一时间管内。截断增广流逐行 Lipschitz 上界为 2，在验证域 \(A_j>10,\ z<0,\ \|s/(2/y)\|_\infty<8\) 上由倒数、指数和各行绝对系数和直接界定。增广流每步的完整塔扰动半径取 \(\varepsilon h e^{2h}\)，其中 \(\varepsilon\) 是原方程和变分直接误差的较大者。程序以 \(h\le 1/64\) 覆盖完整时间窗，变分用五阶，三个连续模型点值用八阶。在根附近取有理中心 \(c\) 和宽度各 \(0.0003\) 的两时间面，再逐次收紧 \(c\) 到根之间的时间和状态管。若 \(\bar p,\bar q\) 是这个时间段内两差的平均速度，则
\[
t_{12}=c-D_{12}(c)/\bar p,\qquad
R=D_{23}(c)-D_{12}(c)\bar q/\bar p.
\]
端点残差用覆盖整个路径的两速度区间，\(R'\) 则用覆盖实际根处的状态变分和瞬时速度区间。[复算][replay]

《OMEGA MATH》引用的冻结 RH 定位非平凡零点的实部。本枚编号、二进高度护栏和双钟由 Arb 的全临界带计数及 Hardy \(Z\) 异号复算。上表的顶初值是固定模型中由精确交汇反求的输入。由共同作用选择顶初值、味背景、Wilson 角及径向真空，以及同一重整化方案中的实际有质量阈值和质子条件，仍属统一问题。[《OMEGA MATH》证据分级][omega] · [冻结 RH][rh] · [原味核及真空排除][closure]

## 复算

在本目录或下载包解压根，用 Python 3.12 与 python-flint 0.9.0。原存在性程序和新程序分别与存档 JSON 逐字节比较。[下载包][archive]

~~~sh
python3 -B -O ch39-outer-actual-zero-exact-gauge.py > existence-recomputed.json
cmp ch39-outer-actual-zero-exact-gauge.json existence-recomputed.json
python3 -B -O ch39-outer-actual-zero-gauge-uniqueness.py > uniqueness-recomputed.json
cmp ch39-outer-actual-zero-gauge-uniqueness.json uniqueness-recomputed.json
~~~

[existence]: ch39-outer-actual-zero-exact-gauge.md
[tail]: ch39-two-fixed-mass-all-scale-low-angle.md
[closure]: ch39-six-actual-gauge-flavor-closure.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[data]: ch39-outer-actual-zero-gauge-uniqueness.json
[replay]: ch39-outer-actual-zero-gauge-uniqueness.py
[archive]: ../ch39-omega-math-replay.zip
