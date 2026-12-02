# 两个门户参数同时实现临界四次耦合与有限阈值和为零

固定两档体质量、五座 Dirac 味塔和自旋 \(0011\)，取 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 及 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。在 \(|d|\in[9.334,9.349]\times10^{-8}\)、\(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\)、\(\lambda(173.34\,\mathrm{GeV})\in[0.125,0.128]\) 内固定一条轨道及弱尺度四次初值。下文指定的圈阶截断给出唯一一对 \(p_0,k_0\)，满足
\[
 -0.00007550<p_0<-0.00007306,\qquad
 0.0315<k_0<0.054,\qquad C(p_0,k_0)=0,\qquad \lambda(\mu_*;p_0,k_0)=0.
\]
其中 \(C\) 是各标量在各自质量尺度的 \(\overline{\rm MS}\) 一圈有限二次项的带符号代数和。固定 \(t_*=\log(\mu_*/(1\,\mathrm{TeV}))=26.90320645\)，对应 \(482963273787050<\mu_*/\mathrm{GeV}<482963273787051\)。[固定轨道算法][orbit] · [Arb 复算][replay]

实际零点编号 \(1665780304\)、\(2852211511\) 的有号差钟分别约为 \(-9.33795355398359\times10^{-8}\)、\(+9.34152325954771\times10^{-8}\)。既有有限证书用临界带计数与 Hardy 变号隔离这两个编号，并检查首钟稳定性及两个实际角的规范容差。本文重放覆盖整个绝对角窗口内的门户与四次耦合，规范容差引用两枚实际角的结果。《OMEGA MATH》所引用的冻结 RH 声明确立经典 ζ 零点的全局临界线结论。有限编号、规范轨道、门户模型和阈值和均另有明确输入。[有限编号与规范流][zeros] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 门户与质量阈值

令 \(\mu_0=1\,\mathrm{TeV}\)、\(t=\log(\mu/\mu_0)\)、\(L=16\pi^2\)。复标量表沿用两档输入。表中 \(q=6Y\)，配对数是进入配对的复分量数。

| \(q\) | 弱维数 | 色维数 | 副本数 | 体质量 / GeV | 复分量数 | 配对数 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 3 | 10 | \(10^9\) | 60 | 60 |
| −4 | 1 | 3 | 9 | \(10^9\) | 27 | 24 |
| 2 | 1 | 3 | 9 | \(10^9\) | 27 | 24 |
| −3 | 2 | 1 | 15 | \(10^9\) | 30 | 28 |
| 6 | 1 | 1 | 9 | \(10^9\) | 9 | 8 |
| 1 | 2 | 3 | 2 | 0 | 12 | 12 |
| −4 | 1 | 3 | 1 | 0 | 3 | 0 |
| | | | | 合计 | 168 | 156 |

在每行中，按副本顺序两两配对。对每副本的所有色、弱分量在 \(t=0\) 加 \(p\)，对一对中的第一个副本再加 \(k\)，第二个再加 \(-k\)。每行落单的副本只加 \(p\)。固定 Higgs 方向后，把同一行的每个弱本征分量记为 \(r\)，其重数 \(n_r\) 包含色维数和全部副本。质量与阈值为
\[
 M_r^2=m_r^2+2(q_r M_{\rm KK}d)^2,\qquad t_r=\log(M_r/\mu_0).
\]
每对具有相同的 \(M_r\)、热权和再生量。两弱分量可以有不同的再生量。设 \(w_r\) 为该表示的正标量全塔热权，零动量项为 \(\exp(-M_r^2/\mu^2)\)。在仅保留独立规范源的门户方程中，
\[
 G_r(t)=\frac1L\int_0^t w_r(s) B_r(s)\,ds,\qquad \chi_r(t)=p+G_r(t)+\sigma k,\qquad \sigma\in\{-1,0,1\}.
\]
在 \(g_Y^2=(3/5)4\pi/A_1\)、\(g_2^2=4\pi/A_2\) 下，弱单态的 \(B_r=3Y_r^2g_Y^4\)，弱双态的两个 \(B_r=3Y_r^2g_Y^4+\tfrac94g_2^4\pm3Y_rg_Y^2g_2^2\)。用 \(Q_\phi^{ab}=g_ag_b\phi^\dagger\{T^a,T^b\}\phi\) 表示背景 \(\phi\) 给规范玻色子的质量平方矩阵，从 \(3\,\mathrm{tr}(Q_H Q_S)\) 取 \(H^\dagger H\,S^\dagger S\) 系数得到上述三项。双态也可写成 \(3(Y_rg_Y^2\pm g_2^2/2)^2+\tfrac32g_2^4\)。因此 \(B_r>0\)，且前提 \(A_i>10\) 给出全部 \(B_r<6\)。这里把热权乘在该规范源上，舍去门户的齐次跑动、自耦合及其它源。[规范迹的同超荷特例][trace] · [时间管与塔谱][orbit]

对一个复分量，令 \(x=H^\dagger H\)。其一圈势为 \((M_r^2+\chi_r x)^2[\log((M_r^2+\chi_r x)/\mu^2)-3/2]/(32\pi^2)\)。在 \(\mu=M_r\) 取 \(x\) 的一次系数，得到 \(-M_r^2\chi_r(t_r)/L\)。在 168 个最低 KK 模复分量上相加，每对的 \(\sigma k\) 严格相消。因此
\[
 C=-\frac1L\sum_r n_r M_r^2[p+G_r(t_r)],\qquad
 p_0=-\frac{\sum_r n_r M_r^2G_r(t_r)}{\sum_r n_r M_r^2}.
\]
分母严格为正，故 \(p_0\) 唯一。该公式给出固定轨道上的第一个参数。

## 阈前暴露量与 \(p_0\) 区间

零动量热权在 \(t\in[0,t_r]\) 的积分严格小于 \(E_1(1)/2\)。代换 \(u=M_r^2/\mu^2\) 后，上界为 \(\tfrac12\int_1^\infty e^{-u}du/u\)，Arb 给 \(E_1(1)/2<0.11\)。

以 \(a=(M_{\rm KK}/\mu)^2\)、\(a_r=(M_{\rm KK}/M_r)^2\) 记 KK 热变量。两档的每个实际阈值都满足 \(a_r>10^{12}\)。用移位格满足 \(Q[n+q_rde]\ge0.99Q[n]\ge0.99\|n\|_1\)（\(n\ne0\)），上界取
\[
 T(b)=\frac{8e^{-b}(1+e^{-2b})}{(1-e^{-b})^4},\qquad b=0.99a.
\]
在 \(a\ge a_r\) 时，\(T(0.99a)\le e^{-0.99(a-a_r)}T(0.99a_r)\)。所以高层的阈前积分至多是 \(T(0.99a_r)/(2\cdot0.99a_r)\)。全阈前热曝光小于 \(0.111\)，逐分量有 \(0<G_r(t_r)<6(0.111)/L<0.0043\)。于是 \(-0.0043<p_0<0\)。[两档余项与移位格证书][orbit] · [Arb 复算][replay]

复算再逐格积分 \(w_r B_r/L\)。每格对移动的 \(t_r\) 用截断长度 \(\max(0,\min(h,t_r-t_{\rm left}))\)，将长度盒乘以格内完整源盒。用这些积分盒带入质量加权式，得到更紧的 \((-0.00007550,-0.00007306)\)。脚本在两个相接的顶输入闭区间上复用原规范与顶方程的首离开时间管，分割点为 \(0.8616\)。高段取步长 \(1/256\)，末格恰到 \(t_*\)。低段沿用原归一网格 \(1/512\)。规范流纳入五座 Dirac 塔和标量高动量层的严格向量场余项，标量门户使用每行零动量热权的下界与加上 \(T(0.99a)\) 的上界。[时间管算法][orbit] · [Arb 复算][replay]

## 临界四次耦合

从 \(173.34\,\mathrm{GeV}\) 到 \(1\,\mathrm{TeV}\) 沿用已公开的 SM 四次方程及规范场余项。自 \(1\,\mathrm{TeV}\) 起，在同一方程右端加 \(\sum_r w_r \sum_{\rm copies,colors}\chi_r^2/L\)。令 \(m_r^{\rm pair}\) 为进入配对的复分量数，式子化为
\[
 \lambda'=\frac{24}{L}\lambda^2+b(t)\lambda+c(t)
 +\frac1L\sum_r w_r(t)
   \bigl[n_r(p+G_r(t))^2+m_r^{\rm pair}k^2\bigr].
\]
\(b,c\) 沿用原 top-only 一圈四次方程。交叉项在每对内相消，而平方项相加。复算对整个 \(p\in[-0.0043,0]\) 给出以下严格界，并通过整格首离开不等式覆盖 \(k\in[0.0315,0.054]\) 的有限解。[原方程][orbit] · [Arb 复算][replay]

| \(k\) | \(\lambda(\mu_*)\) |
| --- | --- |
| \(0.0315\) | \(<-0.0007861\) |
| \(0.054\) | \(>+0.0005241\) |

在固定轨道、弱初值及 \(p\) 上，解对 \(k\) 连续。令 \(W(t)=L^{-1}\sum_r m_r^{\rm pair}w_r(t)>0\)。对 \(k_2>k_1>0\)，相应两解之差 \(D=\lambda_2-\lambda_1\) 满足
\[
 D'=\bigl[24(\lambda_1+\lambda_2)/L+b(t)\bigr]D+(k_2^2-k_1^2)W(t),\qquad D(0)=0.
\]
积分因子给出 \(D(t)>0\) 对一切 \(t>0\) 成立。故可在 \(p=p_0\) 上以异号端点二分唯一正根 \(k_0\)。负的 \(k\) 只交换一对中两个副本的符号。

## 质量精度与适用范围

在同一轨道上，改变 \(p\) 使 \(C\) 恰改变 \(-(\sum_r n_r M_r^2)\delta p/L\)。精确的体质量与荷平方重数给出
\[
 \sum_r n_r M_r^2=153\times10^{18}\,\mathrm{GeV}^2+2(1254)(M_{\rm KK}d)^2.
\]
使 \(|\delta C|<125^2/2\,\mathrm{GeV}^2\) 的充要条件是
\[
 |\delta p|<\frac{(125\,\mathrm{GeV})^2L}{2\sum_r n_r M_r^2}.
\]
该门槛在角窗口内约从 \(1.38286318\times10^{-16}\) 到 \(1.38723483\times10^{-16}\)，统一充分的绝对误差是 \(1.3828\times10^{-16}\)。上面的 \(p_0\) 区间包围的是各轨道的根。公式按固定轨道求 \(p_0\)，现有区间没有认证一组跨全窗通用的初值。即便规范轨道固定，改变弱尺度四次初值也会因标量方程保序而严格改变 \(k_0\)。[Arb 复算][replay]

有限项在各自的 \(\mu=M_r\) 读出。要推导低能电弱尺度，还需在同一减除方案下将各阈值的二次项跑到共同尺度、指定树级二次边界并计算完整两圈匹配。原五塔与两档自由标量的一圈径向势在全短线圆上的驻点至多为径向极大。该结果针对自由二次算子及非零绕行势。含门户作用的角与半径选择，以及从同一主联络推出场表与两个门户初值，仍是第 39 章统一问题的开放输入。[全圆径向证书][radial] · [两枚实际角的势差][zeros]

## 重放

在本目录用 Python 3.12 与 python-flint 0.9.0 运行。相邻轨道脚本使用 \(7b1420c5\) 中的公开版本。严格检查在优化模式中也执行。

~~~sh
python3 -B -O ch39-simultaneous-critical-quartic-and-zero-finite-threshold.py
~~~

[replay]: ch39-simultaneous-critical-quartic-and-zero-finite-threshold.py
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/7b1420c5d10d8acb62522e30b64c571cfee4ec2f/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-higgs-weak-critical-quartic.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/7b1420c5d10d8acb62522e30b64c571cfee4ec2f/experiments/ch39-omega-research/replay/ch39-chiral-gauge-portal-mass.py
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
