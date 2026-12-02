# 任意有限循环格上的周期标量半周角序

给定整数格距参数 \(L\ge2\)、\(N\ge2\)，令
\[
 A_{N-1}(L)=\{n\in(\mathbb Z/L)^N:\ \sum_{j=1}^N n_j=0\bmod L\}.
\]
在任意 \(r\le\lfloor N/2\rfloor\) 个互不相交的坐标对上施加扭转 \((x_i,-x_i)\)，其余扭转为零。写 \(\delta=(x_1,-x_1,\ldots,x_r,-x_r,0,\ldots,0)\)，采用局部余弦色散和共同质量平方 \(h\ge0\)
\[
 \lambda_{h,\mathbf x}(n)=h+\sum_{j=1}^N 2\left[1-\cos\left(\frac{2\pi(n_j+\delta_j)}{L}\right)\right],
 \qquad
 K_{L,h}(t,\mathbf x)=L^{1-N}\sum_{n\in A_{N-1}(L)}e^{-t\lambda_{h,\mathbf x}(n)} .
\]
对每个 \(t>0\)，固定其余角在闭半周内的任意位置，\(K_{L,h}\) 在每个 \(0\le x_i\le1/2\) 上严格递减。有限行列式的角序覆盖 \(L=2\) 和每个更大的整数 \(L\)。取 \(N=5\)，所得角序与连续 \(A_4\) 根格已证的角序一致。[连续根格的半周角序][continuous]

## 零和投影

置 \(\zeta=e^{2\pi i/L}\)，定义一个坐标的字符
\[
 S_{x,k}=\frac1L\sum_{n=0}^{L-1}\zeta^{kn}
                    \exp\!\left(2t\cos\frac{2\pi(n+x)}{L}\right)
 \qquad (0\le k<L).
\]
零和指标是 \(L^{-1}\sum_k\zeta^{k\sum_j n_j}\)。换指标 \(n\mapsto-n\) 给出 \(S_{-x,k}=\overline{S_{x,k}}\)。由于零和格有 \(L^{N-1}\) 个点，归一热迹恰为
\[
 K_{L,h}(t,\mathbf x)
   =e^{-(h+2N)t}\sum_{k=0}^{L-1}
      S_{0,k}^{\,N-2r}\prod_{i=1}^r |S_{x_i,k}|^2 .
\]
指数为零时，未扭转坐标的因子为空积。傅里叶展开及同余抽取给出
\[
 e^{t(w+w^{-1})}=\sum_{\ell\in\mathbb Z} I_{\ell}(2t)w^\ell,\qquad
 S_{x,k}=e^{-2\pi ikx/L}\sum_{j\in\mathbb Z}I_{Lj-k}(2t)e^{2\pi ijx}.
\]
这里 \(I_{\ell}(2t)=\sum_{a\ge0}t^{2a+|\ell|}/(a!(a+|\ell|)!)>0\)。全部系数的和是 \(e^{2t}\)，故同余抽取可逐项进行。特别地，\(S_{0,k}>0\)。另外，换号可交换一对坐标，\(x_i\mapsto x_i+1\) 可把该对的格点平移 \((-1,1)\) 重标。因此每个实角都可按 \(\operatorname{dist}(x_i,\mathbb Z)\) 折到闭半周。

## 有限多项式与任意格距

令 \(a=t/m>0\)，取有限 Laurent 多项式
\[
 P_m(w)=[(1+aw)(1+aw^{-1})]^m=\sum_{\ell=-m}^m b_\ell w^\ell .
\]
移位后的 \(w^m P_m(w)=(1+aw)^m(w+a)^m\) 系数为正，根是 \(-a,-1/a\)，按重数计。Aissen、Schoenberg、Whitney 的有限序列定理适用于有限支撑的非负实系数列，平移到从零次开始后写成非零多项式。它的生成多项式有且仅有非正实根，当且仅当双无限 Toeplitz 矩阵的所有有限子式均非负。此处根的重数可以任意。正的常数项排除零根，常数多项式对应空根集。[Aissen、Schoenberg 与 Whitney，J. Analyse Math. 2 (1952), 93–103][asw]

因此 \(B=(b_{i-j})_{i,j\in\mathbb Z}\) 全非负。正向也可直接看出。有限 Toeplitz 因子对应 \(1+aw\) 或 \(1+aw^{-1}\)，都是具有非负条目的双对角矩阵。每个子式全非负，有限带宽使乘积上的每个 Cauchy–Binet 和都有限。现在固定任意 \(k\) 并写 \(c_j=b_{Lj-k}\)。对于任何递增的行、列号 \(i_p,j_q\)，矩阵 \((c_{i_p-j_q})\) 就是 \(B\) 取行 \(L i_p\)、列 \(L j_q+k\) 所得的子矩阵。该列同样有限支撑且全非负。

若同余列为空，对应字符为零。否则，把首个非零指数 \(j_0\) 移到零，得
\[
 Q(z)=\sum_{j}c_j z^{j-j_0}=C\prod_{\nu=1}^d(z+\rho_\nu),
 \qquad C>0,\quad \rho_\nu>0 .
\]
这里用 ASW 的逆向，移位只重排 Toeplitz 列。\(C\) 是正的首项系数，\(d=0\) 也适用。令 \(z=e^{2\pi ix}\)、\(y=1+\cos(2\pi x)\)。将 \(P_m\) 代入原字符并取模平方，移项的相位消失，结果为
\[
 |Q(z)|^2=C^2\prod_{\nu=1}^d\big[(1-\rho_\nu)^2+2\rho_\nu y\big].
\]
每个因子的截距与斜率均非负，故它在 \(y\in[0,2]\) 上非减。\(y\) 自零角到半周严格下降，故每个截断字符的模平方非增。\(P_m\) 在单位圆上一致趋于 \(e^{t(w+w^{-1})}\)，因为两个二项式因子分别一致趋于 \(e^{tw}\) 与 \(e^{tw^{-1}}\)。有限采样及取模平方保留一致收敛，极限字符的模平方非增。

严格性来自极限字符。在 \(x=0\) 时各项同相。在 \(x=1/2\) 时记 \(E,O\) 为 \(j\) 偶、奇两列的系数总和，两者均严格为正。因此 \(|S_{0,k}|=E+O>|E-O|=|S_{1/2,k}|\)。\(|S_{x,k}|^2\) 是实解析函数，由原定义的有限角采样可见。非增函数若在两个不同点值相同，便在两点间恒定，实解析性使其在全周恒定，与端点严格差矛盾。因此每个字符的模平方都严格递减，半周端点为零也可纳入。同一投影式中各项随单角非增。\(k=0\) 项的其余字符均是正实平均，故这一项本身严格下降，已经足以保证热迹严格。

## 有限行列式与共同质量

记 \(\mathbf a,\mathbf b\) 为按坐标排序的半周角，即每一项 \(a_i\le b_i\)，至少一项严格。令 \(D(t)=L^{N-1}[K_{L,0}(t,\mathbf a)-K_{L,0}(t,\mathbf b)]\)，则每个 \(t>0\) 上 \(D(t)>0\)。对两个正定有限谱，以远角减近角定义
\[
 \Delta_L(h)=\log\det\lambda_{h,\mathbf b}-\log\det\lambda_{h,\mathbf a}
             =\int_0^\infty e^{-ht}D(t)\,\frac{dt}{t}.
\]
这里 \(\det\lambda\) 表示全部 \(L^{N-1}\) 个本征值的乘积。等式来自正数对的恒等式 \(\log B-\log A=\int_0^\infty(e^{-t A}-e^{-t B})\,dt/t\)。有限等维谱给出 \(D(t)=O(t)\) 于 \(t\downarrow0\)。两边正谱隙给出指数红外控制，故
\[
 (-1)^j\partial_h^j\Delta_L(h)
   =\int_0^\infty e^{-ht}t^{j-1}D(t)\,dt>0\qquad(j=0,1,2,\ldots).
\]
任意有限正重数、固定非负底质量平方和共同质量平方移位可逐行相加。若以同一正系数乘整条运动色散，热时作正比例替换，比较仍成立。在同一外部欧氏动量处，动量平方也可作为共同移位。

恰在 \(h=0\) 且所有折叠角为零时，每个标量有一个零模，代表为零角上的 \(n=0\)。从正 \(h\) 接近该点时，内部对数行列式含 \(\log h\)，需单列其核。若使用去核行列式，须另外说明去核，因为此时使用的两个谱维数有别。若两边在 \(h=0\) 仍有隙，公式在 \(h=0\) 给出全部右导数。

## 两个实际零点与第 39 章

原双钟差以周计，\(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(\theta_s=\arccos(1-s/1734)\)，\(k\) 是最近整数。Arb 复算以全临界带计数差一和 Hardy 变号分别隔离两枚简单临界线零点，并在二分后的高度盒上得到有符号差钟。[固定两档体质量的编号与复算][actual]

| 正零点编号 | 最近整数 \(k\) | 有符号差钟的严格区间（周） |
| ---: | ---: | ---: |
| 1665780304 | 5336817 | \((-9.33795355399,-9.33795355397)\times10^{-8}\) |
| 2852211511 | 8877903 | \((9.34152325953,9.34152325955)\times10^{-8}\) |

在指定的两个体质量档，令各行荷 \(q=6Y\)，扭转为 \(qd\) 乘原短根。两枚的绝对差钟盒严格分离，且 \(6\max|d|<1/2\)。因此每一带荷分量在后一个编号的折叠角都更大。标量是味单态，首钟选出的味联络无须进入这项有限色散。以规范表示维数乘场份数计，153 个复分量的体质量为 \(10^9\) GeV，15 个复分量的体质量为零。对每个 \(L\ge2\)，全部 **168 个带荷周期标量的有限内部对数行列式**逐分量有严格次序，后一个编号较大。两枚均有角隙，故共同质量平方移位取零时也成立。另在零角、零共同移位，15 个无质量复分量各留一个核。[固定场表与角盒][actual] · [有理复算][replay]

\(L=2\) 时每坐标色散等于 \(2-2(-1)^{n_j}\cos(\pi\delta_j)\)，约束为偶宇称，正是这一公式族的二元格。固定低动量代表元时，余弦色散在小参数 \(2\pi(n_j+\delta_j)/L\) 的二次项取 \((2\pi/L)^2\sum_j(n_j+\delta_j)^2\)。\(N=5\) 下，连续零和整数格可用四个自由坐标和第五个负和坐标表示，诱导四维二次型为 \(I_4+\mathbf1\mathbf1^{\mathsf T}\)。这里得到的是二元格、所有中间整数 \(L\) 和连续格各自的角序。不同 \(L\) 对连续行列式及四维势数值的误差、把局部格色散和标尺与原拉氏量相连的匹配、以及绝对 \(\Lambda,G\) 所需的反项与归一化均待确定。[连续格比较][continuous] · [原非零绕行径向项及其条件][radial]

《OMEGA MATH》所引冻结 \(\texttt{riemannHypothesis}\) 提供经典 ζ 零点的全局临界线输入。这里两枚实际编号及其角盒有各自的有限算术证书，有限格角序由上面的书面证明给出。第 39 章的真空选择仍需由同一物理作用给出标量色散、味联络与其余场的势差，并对角与半径的允许变分检验稳定性。精确命中目标 Wilson 角也需要独立的算术输入。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [实际编号][actual]

## 独立有限阶核验

复算用二项系数的整数自相关构造 \(q^{2m}b_\ell\)，其中 \(t/m=p/q\)。直接对各同余多项式做有理 Sturm 变差计算。在 \(-\infty\) 取首项符号乘次数奇偶，在 \(0\) 取常数项符号。每次用变差差核对负实根的不同根数，再以最后一个非零余式递归核对重数。模平方系数另由自相关及 \(T_j(y-1)\) 的整数递推独立计算。\(m=12\) 时覆盖 8 个 \(L\) 和 3 个正有理参数，共 231 个字符，其中 123 个多项式非恒定，96 个为常数，12 个空列。核验 381 个按重数计的负根，最大次数为 12。实际角盒的有理端点另逐行核对次序、闭半周条件和总重数。[有理复算][replay]

在本目录用 Python 3.12 重放。证书只依赖标准库，两种模式均执行严格检查。

~~~sh
python3 -B ch39-all-finite-cyclic-a4-grids-scalar-angle-order.py
python3 -B -O ch39-all-finite-cyclic-a4-grids-scalar-angle-order.py
~~~

[replay]: ch39-all-finite-cyclic-a4-grids-scalar-angle-order.py
[continuous]: ch39-full-half-root-theta-order-for-disjoint-wilson-angles.md
[actual]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[asw]: https://doi.org/10.1007/BF02786970
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
