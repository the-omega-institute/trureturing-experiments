# §24.3.1 黄金自指的四个侧面

## 射影迭代

取 \(F_0=0,F_1=1\)，\(x_{n+1}=1+1/x_n\)，\(x_0>0\)。矩阵 \(A=(1,1,1,0)\) 作用于 \((x,1)^T\)。递推给出 \(A^n=(F_{n+1},F_n,F_n,F_{n-1})\) 和 \(x_n=(F_{n+1}x_0+F_n)/(F_nx_0+F_{n-1})\)（\(n\ge1\)）。取行列式得 Cassini 恒等式，乘 \(A^{-n}A^m\) 并比较矩阵元可得 d’Ocagne 公式。

记 \(\varphi=(1+\sqrt5)/2\)。向量 \((\varphi,1)^T\) 的特征值为 \(\varphi\)。两射影像的差由行列式给出
\[
x_n-\varphi=\frac{(-1)^n(x_0-\varphi)}{\varphi^n(F_nx_0+F_{n-1})}.
\]
一步和两步的有符号误差比依次为 \(-1/(\varphi x_n)\) 和 \(1/(\varphi^2(x_n+1))\)，取比值时要求 \(x_0\ne\varphi\)。乘回误差后的等式也适用于固定点初值。每步交错，两步保号。对所有正初值，\(n\ge1\) 时两步因子小于 \(1/(2\varphi^2)\)。种子 \(1\) 的迭代在 \(n\ge1\) 时位于 \([3/2,2]\)，两步因子至多 \(2/(5\varphi^2)\)，在 \(n=2\) 取等。一步因子的绝对值收敛至 \(\varphi^{-2}\)。

令 \(y_0=1/x_0\)、\(y_{n+1}=1/(1+y_n)\)。倒数共轭给出 \(y_n=1/x_n=x_{n+1}-1\)，因此 **\(y_n-\varphi^{-1}=x_{n+1}-\varphi\)**。认领任务中公式右侧的负号在 \(x_0=1,n=1\) 已被反例排除。此时 \(y_1=1/2\)、\(x_2=3/2\)，两边都等于 \(3/2-\varphi\)。

精确套件检查矩阵幂和 Cassini 的 \(n=1,\ldots,20\)、d’Ocagne 的 136 对 \(0\le n\le m\le15\)，以及有理函数域与五个种子 \(1,1/2,3,5/2,7/4\) 在 \(n=1,\ldots,14\) 的恒等式。种子 \(1\) 在 \(n=0,\ldots,16\) 的精确分数是 \(F_{n+2}/F_{n+1}\)。

## 平衡三元分式

对 \((a,b,c,d)\in\{-1,0,1\}^4\) 计算 \(\det=ad-bc\)、不动点系数 \((c,d-a,-b)\) 和 \(\Delta=(d-a)^2+4bc=(a+d)^2-4\det\)。按仿射多项式给命运标签。零多项式是 empty，非零常数是 dead，\(\Delta<0\) 是 elliptic。剩余情形按 \(\Delta\) 为完全平方数或正非平方数分成 collapse 和 live。dead 在实射影直线上的无穷远点有不动点，只在有限仿射坐标中没有根。奇异矩阵的标签只归类形式通分方程，解释为部分分式时须另外排除 \(cx+d=0\)。

81 个矩阵包含 33 个奇异矩阵。40 个非零模符号类中，24 个给出非退化射影变换。五种命运（按 empty、dead、collapse、elliptic、live 顺序）的全体矩阵计数为 \(3,6,46,14,12\)，非退化矩阵计数为 \(2,4,16,14,12\)，非退化射影类计数为 \(1,2,8,7,6\)。非退化时选首个非零项为 \(+1\) 的代表。

elliptic 的极小射影阶按 \(2,3,4\) 分别为 \(1,4,2\) 个类。用 \(M^k\) 为非零标量矩阵确定最小 \(k\)。四个 \(\Delta=5\) 类均有 \(\det=-1\)，两个 \(\Delta=8\) 类均有 \(\det=-2\)。限制 \(|\det|=1\) 后，正非平方判别式唯一为 \(5\)。除去多项式整体因子，黄金族为 \(x^2-x-1\) 或 \(x^2+x-1\)，银比族为 \(x^2-2x-1\) 或 \(x^2+2x-1\)。黄金的两式由 \(x=y-1\) 相连，银比的两式由平移 2 相连。

## 黄金比与银比的逼近屏障

对 \(\alpha=\varphi,1+\sqrt2,\sqrt2-1\) 分别令 \(\alpha'\) 为其共轭，\(L=\alpha-\alpha'\)。黄金情形 \(L=\sqrt5\)，银比及其斜率 \(L=2\sqrt2\)。当 \(r=p/q\) 为约分数且 \(q\ge1\) 时，整系数首一最小多项式给出
\[
q^2|r-\alpha|\,|r-\alpha'|=|N(p-q\alpha)|\ge1.
\]
三个范数二次型分别为 \(p^2-pq-q^2,\ (p-q)^2-2q^2,\ (p+q)^2-2q^2\)。若 \(\alpha'<r<\alpha\)，则 \(|r-\alpha'|<L\)，从而 \(q^2|r-\alpha|>1/L\)。若 \(r<\alpha'\)，则 \(|r-\alpha|>L\)，同样成立。

对 \(C>L\)，若 \(q^2|r-\alpha|<1/C\)，则
\[
1\le q^2|r-\alpha|\,|r-\alpha'|< L/C+1/(C^2q^2),
\qquad q<\frac1{\sqrt{C(C-L)}}.
\]
黄金 \(C=5/2\) 时上限约 \(1.231073\)，全体例外为 \(2/1\)。\(C=3\) 时上限约 \(0.660560\)，无例外。银比两版在 \(C=3\) 的上限约 \(1.393847\)，检查整数后无例外。\(C=7/2\) 的上限约 \(0.652258\)，无例外。

Fibonacci 收敛分数 \(F_{n+1}/F_n\) 的范数为 \((-1)^n\)，Pell 分数由 \(Q_n+P_n\sqrt2=(1+\sqrt2)^n\) 定义，范数也为 \((-1)^n\)。相应缩放误差精确为 \(1/(F_{n+1}/F_n-\varphi')\) 和 \(P_n/(Q_n+\sqrt2P_n)\)。偶数指标从上方逼近且严格低于临界误差，奇数指标从下方逼近且严格高于临界误差。其极限分别为 \(1/\sqrt5\) 与 \(1/(2\sqrt2)\)。若借助 Legendre 的收敛分数判据，可从 \(1/L<1/2\) 把严格过线的分数进一步限定为收敛分数。银比与银比斜率相差整数 2，误差列表由分子平移 \(2q\) 对齐。

三个扫描区间各有 19,025 个约分数。黄金区间 \([1,2]\) 有 11,758 个在下方、7,267 个在上方。六个严格过线分数为 \(2/1,5/3,13/8,34/21,89/55,233/144\)。银比 \([2,3]\) 和斜率 \([0,1]\) 各有 7,879 个在下方、11,146 个在上方。银比三个分数为 \(5/2,29/12,169/70\)，斜率三个为 \(1/2,5/12,29/70\)。三组均无触线或下侧过线，最小绝对范数均为 1。

## 五角切比雪夫与展开度

用 \(T_5(x)=16x^5-20x^3+5x\)、\(U_4(x)=16x^4-12x^2+1\)。在整数多项式环逐系数核对
\[
T_5(x)+1=(x+1)(4x^2-2x-1)^2,\qquad
T_5(x)-1=(x-1)(4x^2+2x-1)^2,
\]
\[
U_4(x)=(4x^2-2x-1)(4x^2+2x-1),\qquad
1-T_5(x)^2=(1-x^2)U_4(x)^2.
\]
取 \(s=1-x^2\) 得 \(U_4(x)=16s^2-20s+5\) 和 \(S_5(s)=s(16s^2-20s+5)^2\)。由 \(T_5(\cos\theta)=\cos(5\theta)\) 可得 \(S_5(\sin^2\theta)=\sin^2(5\theta)\)。五角余弦由两支因式分别在 \((1/2,1)\) 和 \((0,1/2)\) 唯一确定。于是 \(x_1=\cos(\pi/5)=\varphi/2\)，\(x_2=\cos(2\pi/5)=(\varphi-1)/2\)。代入 \(2x\) 可读出黄金族的两个不动点多项式。

写 \(s_i=1-x_i^2\)，则 \(s_1=(3-\varphi)/4=(5-\sqrt5)/8\)，\(s_2=(2+\varphi)/4=(5+\sqrt5)/8\)。两根的和为 \(5/4\)，积为 \(5/16\)，比值 \(s_2/s_1=\varphi+1=\varphi^2\)。二倍角读数 \(1-2s_1=x_2\)、\(1-2s_2=-x_1\)。展开度二次因式的判别式为 \(80=16\cdot5\)。Arb 同时核对根式与独立计算的四个三角函数区间，等式由因式分解和角区间确定。

## 可直接对照的冻结声明

上游 D5/S3/CompletionDynamics/GoldenMobius/GoldenCrossRatioLinearization 中的 golden_mobius_sub_golden 给出单步差公式，golden_cross_ratio_iterate 给出正初值的射影交比乘子幂。D5/S3/CompletionDynamics/GoldenMobius/GoldenMobiusMap 中的 golden_projective_multiplier_eq_neg_conjugate_sq 给出乘子的闭式。D5/S1/Depth/GoldenHurwitzBound.golden_hurwitz_bound 给出所有约分有理数的下界 \(1/(\sqrt5 q^2+q)\)。D5/S3/AnalyticClosure/GoldenApproximationConstant.golden_fibonacci_approximation_constant_tendsto 给出黄金缩放误差的极限。正文已有二元分类与五角余弦的冻结引用。上述相关声明在此次查看的上游 dev 提交 ec7708e2c2877589b75b6b7665bab28a23b8323e 中可见。独立 Lean 文件核验的对象是有限整数和系数计算，证据由 Gist 提供。

## 文献出处

- A. Hurwitz，*Ueber die angenäherte Darstellung der Irrationalzahlen durch rationale Brüche*，*Mathematische Annalen* 39（1891），279–284。原件的 Satz I 在 p. 279，Satz II 在 p. 280，黄金连分数与较强常数下有限性见 p. 282，后续精化见 pp. 283–284。裸 DOI 为 10.1007/BF01206656。指定的 10.1007/BF01199469 登记的是 Hurwitz 的黎曼曲面论文。 [出版记录](https://doi.org/10.1007/BF01206656) · [原刊扫描](https://archive.org/download/crossref-pre-1909-scholarly-works/10.1007%252F978-1-349-10358-4.zip/10.1007%252Fbf01206656.pdf)
- Paul Erdős、János Surányi，*Topics in the Theory of Numbers*（2003），第 3 章 “Rational and Irrational Numbers. Approximation of Numbers by Rational Numbers (Diophantine Approximation)”，pp. 85–107。裸 DOI 为 10.1007/978-1-4613-0015-1_3。 [出版记录](https://doi.org/10.1007/978-1-4613-0015-1_3)
- J. C. Mason、D. C. Handscomb，*Chebyshev Polynomials*，第 1 版（2002），第 2 章 “Basic Properties and Formulae”，pp. 35–56。全书裸 DOI 为 10.1201/9781420036114，章 DOI 为 10.1201/9781420036114-4。三角表示可对照 NIST DLMF §18.5(i) 的 (18.5.1)–(18.5.2)。 [专著](https://doi.org/10.1201/9781420036114) · [第 2 章](https://doi.org/10.1201/9781420036114-4) · [DLMF](https://dlmf.nist.gov/18.5#i)
- N. J. Wildberger，*A Rational Approach to Trigonometry*，*Math Horizons* 15(2)（2007），16–20。核对了作者存档版 §3 “Lines and spreads”（pp. 3–4）与 §6 “Rational trigonometry in action”（p. 9 的 spread polynomial 例）。裸 DOI 为 10.1080/10724117.2007.11974738。 [期刊记录](https://doi.org/10.1080/10724117.2007.11974738) · [作者稿](https://web.maths.unsw.edu.au/~norman/papers/RationalTrig.pdf)
- Johann Cigler、Hans-Christian Herbig，*Factorization of spread polynomials*，*Ars Combinatoria* 166（2026），3–13。§1 的 (1)、(3) 定义展开度多项式并给出 Lucas 表达，§2 的 (7) 与 Chebyshev 相连，使用原刊的 pp. 3–5。裸 DOI 为 10.61091/ars166-01。 [原刊](https://doi.org/10.61091/ars166-01)
- Alan F. Beardon，*The Geometry of Discrete Groups*（1983），第 4 章 “Complex Möbius Transformations”，pp. 56–82，§4.2 “Representation by Matrices” 始于 p. 60，§4.3 “Fixed Points and Conjugacy Classes” 始于 p. 64。全书裸 DOI 为 10.1007/978-1-4612-1146-4，章 DOI 为 10.1007/978-1-4612-1146-4_4。 [专著](https://doi.org/10.1007/978-1-4612-1146-4) · [第 4 章](https://doi.org/10.1007/978-1-4612-1146-4_4) · [出版方目录](https://link.springer.com/content/pdf/bfm:978-1-4612-1146-4/1)

上述各条裸 DOI 均经 Crossref works 和 DOI Handle API 实时核对。DOI 登记信息与原件或出版社目录交叉用于定位。平衡三元矩阵的具体计数由穷举证据提供。
