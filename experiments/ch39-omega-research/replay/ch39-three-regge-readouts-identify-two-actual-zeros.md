# 第三项 Regge 读数区分两枚实际 ζ 零点的完整周期标量塔

给定七行周期复标量谱和两组 Regge 探针，比较第 \(1665780304\) 和第 \(2852211511\) 枚正非平凡 ζ 零点。令 \(a_i\) 为第 \(i\) 枚的外四球等边格距，\(s_i=(10^9\,\mathrm{GeV}\,a_i)^2\)。对任意 \(s_1\in[10^{-5},10]\)，28 胞原格距读数唯一锁定一个 \(s_2>0\) 与之完全匹配。原格距的 24 胞读数和各自格距乘 \(\sqrt{2}\) 后的 28 胞读数，至少一项的对数差绝对值严格大于 \(2.13\times10^{-17}\)。第二枚的初始格距在比较前可取任意正值。[复算脚本][replay] · [已知的两处双读数交点][collisions]

设唯一匹配尺度为 \(s_2=t(s_1)\)。记 \(D_{24}=\Phi_{24}(s_2,d_2)-\Phi_{24}(s_1,d_1)\)，\(D_{28}^{(2)}=\Phi_{28}(2s_2,d_2)-\Phi_{28}(2s_1,d_1)\)，符号统一为第二枚减第一枚。第三次使用同一 28 胞几何。给每枚各自的格距施加同一个已知倍率 \(\sqrt{2}\)，即把两个无量纲尺度都乘 2。

| 第一枚的 \(s_1\) 闭区间 | 完整塔的严格余量 | 认证子区间数 |
| --- | --- | ---: |
| \([10^{-5},0.0843]\) | \(D_{24}<-2.13\times10^{-17}\) | 1,651 |
| \([0.0843,0.0860]\) | \(D_{28}^{(2)}>+1.68\times10^{-7}\) | 7 |
| \([0.0860,0.2582]\) | \(D_{24}>+2.13\times10^{-17}\) | 12,567 |
| \([0.2582,0.2618]\) | \(D_{28}^{(2)}<-8.92\times10^{-9}\) | 32 |
| \([0.2618,10]\) | \(D_{24}<-2.13\times10^{-17}\) | 221,060 |

\(D_{24}\) 连续。两窗的端点分别异号，故两项原格距读数在每窗内至少有一个精确交点。有限域里的双读数交点全部落在这两个开窗。以第二窗为例，两项原格距读数即使恰好相同，第三次测得的第二枚对数权比仍比第一枚小逾 \(8.92\times10^{-9}\)。

## 算术输入与标量谱

取 \(\theta_j=\arccos(1-j/1734)\)，差钟 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(\gamma\) 为 ζ 零点纵坐标，\(k\) 取最近整数。重放沿用公开证书的精确二进有理高度切口。外切口的计重累计数 \(N(t)\) 分别从 \(n-1\) 增至 \(n\)，内切口的 Hardy \(Z\) 异号。二者合用给出实际编号和简单性。细化后的整个高度区间传播到 \(d\)，并检查最近整数和第一钟稳定性。[两个实际编号及规范匹配][zeros] · [复用的几何与算术源码][geometry]

| \(i\) | 实际编号 \(n\) | \(k\) | \(d_i\) 近似值（周） |
| ---: | ---: | ---: | ---: |
| 1 | 1665780304 | 5336817 | \(-9.33795355398359120\times10^{-8}\) |
| 2 | 2852211511 | 8877903 | \(+9.34152325954770750\times10^{-8}\) |

《OMEGA MATH》引用的 `D5/S3/Zeros/GRH.riemannHypothesis` 给出经典 ζ 函数非平凡零点的全局临界线结论。上述逐枚编号另有有限的计数和异号证书。周期场、质量、外几何与它们的高斯耦合取自给定模型。[《OMEGA MATH》][omega] · [冻结 RH 声明][rh]

设 \(M_*=10^9\,\mathrm{GeV}\)，\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，\(q=6Y\)。按下表取七个表示与体质量条目，每行的 \(N\) 已乘弱维数、色维数和副本数，共计 168 个复分量。取 \(e=(0,0,1,-1)\)，\(Q(w)=\sum_jw_j^2+(\sum_jw_j)^2\)。周期内动量 \(v\in\mathbb Z^4\) 给出
\[
x_{i,v}(s)=s\left(\frac{m^2}{M_*^2}+
\left(\frac{M_{\rm KK}}{M_*}\right)^2 Q(v+qd_i e)\right).
\]
当 \(v=0\) 时，写 \(x_{i,0}(s)=sE_i\)，其中 \(B_i=2(10^9|d_i|/50)^2\)，\(E_i=m^2/M_*^2+q^2 B_i\)。区间计算给出 \(0<B_1<B_2\)，约为 \(6.9757901261\) 和 \(6.9811245447\)。[固定场表][zeros] · [全圆径向证书与内动量规范][radial]

| \(q\) | 1 | \(-4\) | 2 | \(-3\) | 6 | 1 | \(-4\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(m/M_*\) | 1 | 1 | 1 | 1 | 1 | 0 | 0 |
| \(N\) | 60 | 27 | 27 | 30 | 9 | 12 | 3 |

## 对数读数与完整 KK 余项

24 胞和 28 胞各有一对等铰链阶数的四球。每对在同一等边格距下的总体积与积分曲率相同，裸宇宙项和 Newton 项在每对的权比中抵消。重放复用 c60b1b29 的母球、细分和整数特征多项式。对偶图拉普拉斯为 \(L=5I-\mathrm{Adj}\)。按第一球、第二球顺序约去 \(\det(L+xI)\) 的共同因子，所得首一多项式记作 \(p_g(x),r_g(x)\)，\(g\in\{24,28\}\)。第二球对第一球的一个复标量配分权比为 \(p_g/r_g\)，两个实分量各贡献半个对数。[几何构造与权比方向][geometry]

\[
f_g(x)=\log\frac{p_g(x)}{r_g(x)},\qquad
\Phi_g(s,d_i)=\sum_{\text{七行}}N\sum_{v\in\mathbb Z^4}f_g(x_{i,v}(s)).
\]

脚本检查 \(r_g,p_g,p_g-r_g\) 系数全正，\(C_g r_g-x^6(p_g-r_g)\) 系数非负，其中 \(C_{24}=42,\ C_{28}=36\)。由 \(\log(1+u)\le u\) 得 \(0<f_g(x)\le C_g/x^6\)（\(x>0\)）。对 \(v\ne0\)，令 \(j=\|v\|_\infty\)。因 \(|qd_i|<10^{-6}\)，有 \(Q(v+qd_i e)\ge(0.999999j)^2\)。第 \(j\) 壳有 \((2j+1)^4-(2j-1)^4=64j^3+16j\) 个格点，故 \(\sum_{j\ge1}(64j^3+16j)/j^{12}\le 80(1+\int_1^\infty t^{-9}\,dt)=90\)。第 \(i\) 枚的非零动量和 \(R_{g,i}(s)\) 满足
\[
0<R_{g,i}(s)\le T_g(s)
=\frac{168\,C_g\,90}{0.999999^{12}(4\times10^{14}s)^6}.
\]
差的误差包围使用 \(T_g(s_1)+T_g(s_2)\)。完整傅里叶格上的复模全部计入这项界。尾和在每个正尺度闭区间上一致收敛，因而 \(\Phi_g\) 连续。[全塔权比和尾界的公开推导][collisions]

## 唯一配对与区间覆盖

\(W_g=p_g r_g'-p_g'r_g\)，所以 \(-f'_g=W_g/(p_g r_g)\)。脚本重建并检查 \(W_{28}\) 系数全正。两枚的各模 \(x\) 都随尺度严格上升，因此各自完整的 \(\Phi_{28}\) 严格下降。若 \(s\downarrow0\)，任意有限个模各趋于 \(f_{28}(0)>0\)，其余贡献非负，故全塔趋于正无穷。全部主层能量为正，主层与 \(T_{28}\) 一起在 \(s\to\infty\) 趋于零。由此每个正 \(s_1\) 的 28 胞读数都有唯一正 \(s_2=t(s_1)\)，且 \(t\) 连续。

令 \(s=s_1,\ \Delta B=B_2-B_1>0\)，用 \(\rho=(1-s_2/s)/\Delta B\) 表示配对参数，和行列式分母 \(r_g\) 区别开。每行主层的参数增量恰为 \(x_{2,0}-x_{1,0}=s\Delta B(q^2-\rho E_2)\)。令 \(I_g\) 为 \(-f'_g\) 沿这两个参数间的均值，端点相等时取该点的值。\(I_{28}\) 为正。第一项匹配等价于
\[
\rho=0.13+
\frac{\sum N I_{28}(q^2-0.13 E_2)+\epsilon}
     {\sum N I_{28}E_2},\qquad
\epsilon=\frac{R_{28,1}(s)-R_{28,2}(s_2)}{s\Delta B}.
\]

以精确有理端点二分 \(s\)。在每个接受的子区间上，先用整个 \(\rho\in[0.11,0.16]\) 包围等式右边，并检查其严格落入该区间内部。归一化的 28 胞差等于正分母乘 \(\rho\) 与该右边之差，两端严格异号。随后迭代求右边的包围，与当前 \(\rho\) 区间取交集，共计算右边四次，始终保留匹配值。

均值包围用中点 \(z=(x_{1,0}+x_{2,0})/2\) 的 \(-f'_g(z)\)。泰勒线性项在平均时抵消，余量至多 \(|x_{2,0}-x_{1,0}|^2/24\) 乘两端之间 \(|(-f'_g)''|\) 的上界。代码用精确多项式导数及 Arb 外向包围求此上界。对另一探针用同一 \(\rho\) 和同样的均值公式，加上相应的非零动量误差。第三次测量把两边的 \(s\) 同乘 2，\(\rho\) 继续取原格距匹配时的值。每个接受的子区间均严格通过表中的一项余量检查。

## 第 39 章的适用范围

有限窗 \([10^{-5},10]\) 约对应第一枚的 \(a_1^{-1}\) 从 \(3.16\times10^8\) 到 \(3.16\times10^{11}\,\mathrm{GeV}\)。格距窗与共同的已知倍尺度操作都是读数证书的条件。变换 \(v\mapsto-v\) 表明整塔对 \(d\mapsto-d\) 不变。此处可辨识的是 \(|d|\) 相异的两个指定输入。两枚实际角在另一项全塔规范流实验中分别通过固定能标的有限容差。要从统一作用导出格距、Wilson 角及唯一真空，还需角选择动力学和共同减除下的真空能。绝对 Newton 常数需要独立的引力传播与源归一化输入，此处的几何组内比已消去裸 Newton 项。[全塔规范流、势代价与模型缺口][zeros] · [第 39 章统一问题][chapter]

## 复算

从此公开分支的检出根目录运行以下命令，使用 Python 3.12 与 `python-flint==0.9.0`。脚本在同一目录加载并核对 c60b1b29 的固定源码，在单线程 192 位 Arb 下重建零点输入、几何和全窗证书。[复用源码][geometry]

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-three-regge-readouts-identify-two-actual-zeros.py
~~~

[replay]: ch39-three-regge-readouts-identify-two-actual-zeros.py
[collisions]: https://github.com/the-omega-institute/trureturing-experiments/blob/1f33aea4bc65da3449e33ced13121eac0f0ab2c7/experiments/ch39-omega-research/replay/ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/c60b1b291532f1ddca7710243a572bfc20682735/experiments/ch39-omega-research/replay/ch39-two-fixed-actual-zeros-regge-crossover.py
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[chapter]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md
