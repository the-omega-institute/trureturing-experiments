# 两个非实频率的 TT 读数与无质量极点的锐精度

固定第十章的源归一化、镜面和横向动量。在秩二的横向无迹（TT）空间 \(\operatorname{ran}P\) 上工作，记其单位矩阵为 \(I\)。设原转移谱 \(\nu\) 为有限的半正定矩阵测度，\(G(w)=\gamma E(-1+\gamma w)\) 的反射偶接触项至多仿射。对 \(u>0\)，假设质量坐标 \(x=(1-u)/(\gamma u)\) 的谱支撑在 \(\{0\}\cup[g,\infty)\)，其中已独立给定 \(g>0\) 且 \(x\) 只取有限实值。以下 \(R_1,R_2\) 均为附录 H 的滤波实读数，算子范数是在这个 TT 空间上取的。证明对任意有限维的厄米矩阵成立，秩二结论取 TT 维数二。 [原探针与接触约定][filter] · [守恒源树级归一化][source]

## 滤波与留数

令 \(L\) 为 \(G\) 在 \(\pm3i\) 的仿射插值。\(1/(x+w)\) 的同点插值是 \((x-w)/(x^2+9)\)，且
\[
\frac{1}{x+w}-\frac{x-w}{x^2+9}
=\frac{w^2+9}{(x^2+9)(x+w)}.
\]
因此 \((G-L)/(w^2+9)=H=\int d\rho(x)/(x+w)\)，其中 \(\rho\) 是用 \(1/[u(x^2+9)]\) 加权后推到 \(x\) 的谱。原仿射项和 \(u=0\) 的常数 \(\gamma\nu(\{0\})\) 都在 \(G-L\) 中消去。反之，任一有限原子滤波权 \(W\) 可用 \(u=(1+\gamma x)^{-1}\) 处的转移权 \(u(x^2+9)W\) 实现。

写 \(-isH(-is)=R_s+iI_s\)，则
\[
R_s=\int\frac{s^2}{x^2+s^2}\,d\rho(x),\qquad
I_s=-\int\frac{sx}{x^2+s^2}\,d\rho(x).
\]
\(K=\rho(\{0\})\) 是 \(H\) 的零质量留数。质量隙和 \(\rho\) 的有限性使有质量部分在 \(|w|<g\) 解析。由 \(G=(w^2+9)H+L\)，原交换 \(G\) 的 \(1/w\) 系数为 \(9K\)，这也是 \(E\) 的 \(1/(z+1)\) 系数。树级 TT 目标 \(20P/w\) 的实读数均为 \(bI\)，其中 \(b=20/9\)。 [原滤波公式][filter] · [长波传播子][source]

## 给定两个实读数时的全部留数

记
\[
D=R_2-R_1,\qquad Z=R_1-K,\qquad
a=\frac{3g^2}{4+g^2}.
\]
与数据相容的原交换留数恰为 \(9K\)，其中厄米矩阵 \(K\) 满足
\[
K\succeq0,\qquad Z\succeq0,\qquad aZ\preceq D\preceq3Z,
\qquad \ker(3Z-D)=\ker Z.
\]

**必要性。** 将有质量测度归一为 \(dM=d\rho/(1+x^2)\)。它的总权为 \(Z\)，且 \(D=\int r(x)\,dM(x)\)，其中 \(r(x)=3x^2/(4+x^2)\) 在 \([g,\infty)\) 上严格递增，值域为 \([a,3)\)。若 \(v\) 满足 \(v^*(3Z-D)v=0\)，则正函数 \(3-r(x)\) 对非负标量测度 \(v^*dM v\) 的积分为零。该测度为零，故 \(Zv=0\)。反向包含关系由 \(0\preceq 3Z-D\preceq(3-a)Z\) 得到。

**充分性。** 当 \(Z=0\) 时，\(D=0\)，直接取零质量原子 \(K\delta_0\)。当 \(Z\ne0\) 时，在 \(S=\operatorname{ran}Z\) 上作合同 \(B=Z^{-1/2}DZ^{-1/2}\)。\(D\) 在 \(S^\perp\) 上为零。矩阵序给出 \(B\succeq aI_S\)，核条件给出 \(3I_S-B\succ0\)。写谱分解 \(B=\sum_j r_j E_j\)，在 \(x_j=\sqrt{4r_j/(3-r_j)}\ge g\) 处放置 \(M\) 权 \(Z^{1/2}E_jZ^{1/2}\)。这些半正定权的总和为 \(Z\)，以 \(r_j\) 加权的总和为 \(D\)。将各权乘 \(1+x_j^2\) 并加入 \(K\delta_0\)，就恢复 \(\rho\)。合同允许 \(Z,D\) 任意不对易。

也可统一只用两个有质量位置。选择 \(\max(a,\lambda_{\max}(B))<t<3\)，在 \(x=g\) 与 \(x=\sqrt{4t/(3-t)}\) 分别放置 \(M\) 权
\[
\frac{tZ-D}{t-a},\qquad\frac{D-aZ}{t-a}.
\]
两个权分别半正定，且同样重现两项矩。若 \(Z\ne0\)，单个有质量位置可行当且仅当 \(D=rZ\) 对某个 \(r\in[a,3)\) 成立。\(D=3Z\ne0\) 可以由把固定 \(M\) 权移往越来越大的 \(x\) 来逼近。核条件排除把 \(x=\infty\) 当作一枚可用原子，这与原 \(u=0\) 项在滤波中消去一致。

## 锐误差半径

设两条约束分别为 \(\|R_s-bI\|_{\rm op}\le\varepsilon\)，\(s=1,2\)，其中 \(\varepsilon\ge0\)。由于 \(R_1\succeq(b-\varepsilon)I\)、\(D\preceq2\varepsilon I\) 且 \(Z\preceq D/a\)，有
\[
9K\succeq
9\max\!\left(0,b-\Bigl(1+\frac2a\Bigr)\varepsilon\right) I.
\]
右端给出所有相容谱中 \(\lambda_{\min}(9K)\) 的最小值。令
\[
\varepsilon_*=\frac{ba}{a+2}
=b\frac{3g^2}{8+5g^2},\qquad
\delta=\min(\varepsilon,\varepsilon_*).
\]
取互补的一维正交投影 \(Q\) 和 \(I-Q\)。在零质量处放权
\[
K=b(I-Q)+\left[b-\left(1+\frac2a\right)\delta\right]Q
\]
并在 \(x=g\) 处放 \(\rho\) 权 \((1+g^2)(2\delta/a)Q\)。这给出 \(R_1=bI-\delta Q\) 和 \(R_2=bI+\delta Q\)，所以达到下界。故两条闭误差约束强制双偏振秩二极点，当且仅当 \(\varepsilon<\varepsilon_*\)。在 \(\varepsilon=\varepsilon_*\) 时，此谱只有 \(I-Q\) 偏振保留零质量原子。若让两个偏振都按 \(Q\) 方向的同一标量谱变化，临界值也容许纯有质量谱。对于缺少共同正质量隙的谱类，令同一构造的正质量位置趋零即可使秩一反例任意接近目标。零误差时 \(D=0\)，正核迫使所有 TT 权都在零质量处。

\(g=1\) 时，\(a=3/5\)，绝对容差临界值为 \(20/39\)，相对每条目标读数为 \(3/13\)，约 \(23.08\%\)。锐最小原留数为 \(\max(0,20-39\varepsilon)\)。例如 \(\varepsilon=1/3\) 时两偏振的原留数均至少为 \(7\)。在临界见证的缺失方向上，\(R_1=200/117\)、\(R_2=320/117\)，在 \(x=1\) 的滤波原子权为 \(400/117\)。另一方向的原留数仍为 \(20\)。

## 适用范围与复算

质量隙是这个无量纲质量坐标的独立谱输入，所需下界属于 TT 谱本身。在固定参照动量模 \(M\) 的平直 Stieltjes 实现中，若 \(m^2=\gamma M^2 x\)，它约束的是有质量支的 \(m^2\ge\gamma M^2g\)。本证明使用两条滤波实读数及其绝对算子范数误差。对虚读数、静态读数或更强的联合约束，上述阈值见证只保证这里列出的两条误差约束。所得秩是固定 TT 源空间的秩。第四问中同一相互作用配分函数的正谱、质量隙、洛伦兹协变性、顶角和绝对标定仍需独立建立。 [第四问][q4]

此前的七点反例在两套正谱之间匹配六个非实原探针和一个静态读数。两套谱都有正质量权，共同数据满足 \(D\succ0\) 于 TT 空间。本实验考察纯爱因斯坦饱和点周围的误差盒。第十章的另一算例包含横向迹通道，用附加虚读数的正核饱和辨认谱。这里的相容集与锐半径适用于两条 TT 实读数。 [七点反例][prior] · [原迹通道算例][source]

用 Python 3 标准库复算。脚本从原转移核在 \(\pm3i,-i,-2i\) 的矩阵值独立构造仿射扣除，与直接滤波矩求和逐项比较。它核对非对易重构、奇异支撑、有限端点排除、接触项消去、无隙极限的有限见证，以及多组间隙与容差下的锐界见证。输出中的数值全为整数或有理数。 [复算程序][script] · [有理输出][certificate]

~~~sh
python3 -B ch39-tt-mass-gap-probes.py | diff - ch39-tt-mass-gap-probes.json
~~~

[filter]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-h-regge-edge-norm.md#ou-regge-tt-nonreal-bound
[source]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch10-regge-gravity-and-spin2.md#sec-ch10-propagator-slices
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/3fe22eea6099225a20ea2fc370eff51c66c4ae90/experiments/ch39-omega-research/replay/ch39-seven-frequency-gravity-spectra.md
[script]: ch39-tt-mass-gap-probes.py
[certificate]: ch39-tt-mass-gap-probes.json
