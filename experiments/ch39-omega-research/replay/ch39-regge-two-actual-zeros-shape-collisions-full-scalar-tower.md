# 两枚实际 ζ 零点的完整周期标量塔有两处 Regge 双读数交点

固定周期标量场表和内部尺度 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)。第 \(1665780304\) 和第 \(2852211511\) 枚正非平凡 ζ 零点各自给出短线 Wilson 角 \(d_1,d_2\)。让两枚候选分别取自己的外格距 \(a_i\)，并记 \(s_i=(10^9\,\mathrm{GeV}\,a_i)^2\)。完整周期复标量 KK 塔的两条曲线 \(s_i\mapsto(\Phi_{24}(s_i,d_i),\Phi_{28}(s_i,d_i))\) 至少有两个不同的公共点。每行至少有一对格距产生完全相同的两项读数。[复算](ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.py)

| 第一枚的 \(s_1\) | 对应第二枚的 \(s_2\) |
| --- | --- |
| \((0.0843,0.0860)\) | \((0.0842157,0.085957)\) |
| \((0.2582,0.2618)\) | \((0.2579418,0.2616691)\) |

两个根窗全段都满足 \(0.999s_1<s_2<0.9995s_1\)。同一候选的两项读数使用同一个外格距。两枚候选的外格距严格不同。若外格距未知，仅凭这两项读数无法在这两个交点识别零点编号，即使计入给定标量场的全部 KK 模式。

## 实际零点与物理谱

用 \(\theta_j=\arccos(1-j/1734)\)，差钟为 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(k\) 是最近整数，\(\gamma\) 是 ζ 零点纵坐标。Arb 在下表的精确二进有理切口核对全临界带的计重累计数 \(N(t)\) 是 \(n-1,n\)，且 Hardy \(Z(t)\) 异号。这两条有限判据共同隔离各自编号的简单临界线零点。随后在各切口内作 86 次严格符号二分，整盒传播到 \(d\)。[公开的两个编号与固定场表][zeros] · [原独立规范流复算][flow]

| \(n\) | 高度切口 | \(Z\) 号 | \(k\) | \(d\) 约值（周） |
| ---: | --- | :---: | ---: | ---: |
| 1665780304 | \((602267490.9375,602267490.953125)\) | \(+,-\) | 5336817 | \(-9.33795355398359\times10^{-8}\) |
| 2852211511 | \((1001884150.15625,1001884150.1875)\) | \(-,+\) | 8877903 | \(+9.34152325954771\times10^{-8}\) |

冻结 RH 给出经典 ζ 零点的全局临界线结论。这里两枚实际编号由上述有限计数与变号独立认证。周期场、KK 度量、Regge 探针及其高斯作用是选定模型的输入。这里的两个交点属于连续外格距参数化的读数曲线。[《OMEGA MATH》的 RH 依据][omega] · [冻结 RH 声明][rh]

场表按 \((q,\dim r_2,\dim r_3,N,m/\mathrm{GeV})\) 排列，\(q=6Y\)。七行依次是
\[
(1,2,3,10,10^9),\quad(-4,1,3,9,10^9),\quad(2,1,3,9,10^9),\quad
(-3,2,1,15,10^9),\quad(6,1,1,9,10^9),\quad(1,2,3,2,0),\quad(-4,1,3,1,0).
\]
权重 \(N\dim r_2\dim r_3\) 依次为 \(60,27,27,30,9,12,3\)，总计 168 个复分量。周期一内坐标的度量为 \((2\pi/M_{\rm KK})^2(I_4-\mathbf1\mathbf1^{\mathsf T}/5)\)，故动量平方型来自其无量纲逆矩阵 \(I_4+\mathbf1\mathbf1^{\mathsf T}\)。令 \(e=(0,0,1,-1)\)，每行的全谱为
\[
M_v^2=m^2+M_{\rm KK}^2 Q(v+qde),\qquad
Q(w)=\sum_{j=1}^4 w_j^2+\left(\sum_{j=1}^4 w_j\right)^2,\qquad v\in\mathbb Z^4.
\]
于是 \(v=0\) 的 \(Q(qde)=2q^2d^2\)。求和包括整个 \(\mathbb Z^4\) 上的周期复场傅里叶系数。原五座 Dirac 味塔属于另一部分物质作用，在此标量读数中权重为零。径向非零绕行的势证书使用同一内部动量规范。[两档标量场][zeros] · [全圆径向证书与内度量][radial]

## 两个正读数与无穷尾界

24 胞与 28 胞各有一对四球。每对内部的等边总体积、铰链阶数多重集及逐铰链几何作用都相同。相应铰链阶数计数为 \(\{3:33,4:21,5:3,6:7\}\) 与 \(\{3:37,4:24,5:9,7:4\}\)。复跑从 \(1\to5,2\to4,1\to5\) 的共同母球和公开的后续细分重建四个对偶图，直接计算 \(L_T+xI\) 的整数行列式，其中 \(L_T=5I-\operatorname{Adj}_T\)、\(x=M_v^2 a^2\)。各对按公开顺序约去公因子，得到首一多项式 \(p_g,r_g\)。第二球对第一球的高斯配分权取对数，一个复标量给 \(f_g(x)=\log(p_g(x)/r_g(x))\)。实标量积分的指数为 \(-1/2\)，复标量的两个实分量合成 \(-1\)。同一对球的公共动能系数也精确抵消。[两对四球与行列式方向][geometry]

逐系数检查表明 \(p_g,r_g,p_g-r_g\) 系数全正，\(C_g r_g-x^6(p_g-r_g)\) 系数非负，其中 \(C_{24}=42,C_{28}=36\)。因此
\[
0<f_g(x)=\log\left(1+\frac{p_g(x)-r_g(x)}{r_g(x)}\right)\le\frac{C_g}{x^6}
\quad(x>0),\qquad f_g(0)>0.
\]
对任何 \(v\ne0\)，设 \(j=\lVert v\rVert_\infty\ge1\)。两枚角的所有荷都满足 \(|qd|<10^{-6}\)，所以
\[
Q(v+qde)\ \ge\ \lVert v+qde\rVert_\infty^2
\ \ge\ (j-|qd|)^2
\ \ge\ (0.999999j)^2.
\]
第 \(j\) 壳有 \((2j+1)^4-(2j-1)^4=64j^3+16j\) 个格点。用积分判别，
\[
\sum_{j\ge1}\frac{64j^3+16j}{j^{12}}
\le80\zeta(9)\le80\left(1+\int_1^\infty t^{-9}\,dt\right)=90.
\]
写 \(F_g\) 为所有 \(v=0\) 项之和，定义 \(T_g\) 后得到定向误差界
\[
0<\Phi_g(s,d)-F_g(s,d)\le T_g(s)
=\frac{168\,C_g\,90}{0.999999^{12}(4\times10^{14}s)^6}.
\]
这个界对两枚角各自成立。主层以外的模式全部包含在此界内。任意正尺度闭区间上的一致收敛给出 \(\Phi_g\) 连续。两枚角的每个主层平方质量都严格为正，因此随着 \(s\to\infty\)，主层和这项尾界一同趋于零。

## 唯一配对尺度与两次变号

整数多项式 \(W_{28}=p_{28}r'_{28}-p'_{28}r_{28}\) 的系数全正。于是 \(f'_{28}=-W_{28}/(p_{28}r_{28})<0\)，每个模随 \(s\) 严格下降。所有模均同向，且至少一项严格下降，故全塔也严格下降。任取同一塔的前 \(N\) 个模式，每项随 \(s\downarrow0\) 趋向 \(f_{28}(0)>0\)，其余项为正。让 \(N\) 任意大即得全塔在该端趋向 \(+\infty\)。因此每个 \(s_1>0\) 有唯一连续配对
\[
s_2=t(s_1)=\Phi_{28}(\,\cdot\,,d_2)^{-1}\bigl(\Phi_{28}(s_1,d_1)\bigr).
\]

在 \(0.08\le s_1\le0.30\) 上，直接用两枚 \(d\) 的区间计算各行主层的 \(\lambda_i=M_0^2/(10^9\,\mathrm{GeV})^2\)，这里 \(M_0\) 是该行的 \(v=0\) 质量。每行都有 \(\lambda_1-0.999\lambda_2>10^{-3}\) 以及 \(0.9995\lambda_2-\lambda_1>10^{-3}\)。故试取 \(s_2=0.999s_1\) 时全部主层对 \(\Phi_{28}(s_2,d_2)-\Phi_{28}(s_1,d_1)\) 作正贡献，试取 \(0.9995s_1\) 时全作负贡献。只取 \(q=1\) 的一个零体质量分量，其两个参数 \(x\) 始终在 \([0,3]\)。其导数绝对值在该段至少为 \(W_{28}(0)/(p_{28}(3)r_{28}(3))\)，乘参数间距的下界 \(0.08\times10^{-3}\) 后大于 \(3.39\times10^{-19}\)。这超过所有试验尺度上每塔的余项上界 \(6\times10^{-76}\)，因而整段保有 \(0.999s_1<t(s_1)<0.9995s_1\)。

对每个检查点，先用 \(F_{28}(s_2,d_2)-F_{28}(s_1,d_1)+[0,T_{28}(s_2)]-[0,T_{28}(s_1)]\) 的严格符号二分出 \(t(s_1)\) 的有理括区。再把整个括区代入 \(F_{24}\)，加第二枚的正余项区间并减第一枚的正余项区间。用括区左端的 \(T_{24}\) 包住第二枚的尾。表中 \(s_2\) 保留约值，\(\Delta_{24}=\Phi_{24}(t(s_1),d_2)-\Phi_{24}(s_1,d_1)\) 给出向外取整的区间。小数检查点按精确有理数使用。

| \(s_1\) | \(t(s_1)\) 约值 | \(\Delta_{24}\) 严格区间 |
| ---: | ---: | ---: |
| 0.08 | 0.079944450262135 | \((-2.890,-2.888)\times10^{-8}\) |
| 0.0843 | 0.084241531874680 | \((-4.197,-4.194)\times10^{-9}\) |
| 0.0860 | 0.085940377689503 | \((3.899,3.902)\times10^{-9}\) |
| 0.09 | 0.089937661009516 | \((1.977,1.980)\times10^{-8}\) |
| 0.25 | 0.249828121726539 | \((1.766,1.769)\times10^{-9}\) |
| 0.2582 | 0.258022478644259 | \((4.466,4.469)\times10^{-10}\) |
| 0.2618 | 0.261620000637390 | \((-7.005,-7.002)\times10^{-11}\) |
| 0.30 | 0.299793687282246 | \((-3.704,-3.701)\times10^{-9}\) |

两组相反端点符号把连续的 \(\Delta_{24}\) 各夹出至少一个零点。此时 \(\Phi_{28}\) 已精确配对。第一枚的 \(\Phi_{28}\) 严格下降，两段 \(s_1\) 互不相交，故得到两个不同的共同读数组。结论给出交点数下界，使用各候选自己的外格距。固定相同外格距的辨识属于另一个问题。原规范匹配仍是给定输入下的有限容差结果，真实真空选择需要完整物质作用及独立确定 Wilson 角与内外尺度的动力学。[两枚角的规范匹配与势代价][zeros] · [同一主联络的统一问题][roadmap]

## 复跑

脚本只需 Python 3 和 python-flint，实测 python-flint 0.9.0。它独立复核两个 ζ 零点、整数行列式、整窗格距界和八个端点。不读同目录其他输入，也无需下载研究档案。在脚本所在目录运行以下两条命令，各自执行所有检查。

~~~sh
python3 -B ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.py
python3 -B -O ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.py
~~~

[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.py
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/f14ea75a66d34b3fcf54fe8c1e1591dfb5e77d17/experiments/ch39-omega-research/replay/ch39-regge-independent-shape-ratios.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
