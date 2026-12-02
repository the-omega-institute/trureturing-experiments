# 两枚实际 ζ 零点的全塔标量 Newton 项与真空能差

固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、两档裸质量和同一个四维外部背景。比较第 \(2\,852\,211\,511\) 枚与第 \(1\,665\,780\,304\) 枚正非平凡 ζ 零点给出的两枚 Wilson 角。168 个周期复标量分量的完整一圈 KK 行列式给出下列严格区间。所有差值均取第二枚减第一枚。[实际零点及固定场表][zeros] · [独立复算][replay]

| 标量一圈系数之差 | 严格区间 |
| --- | --- |
| \(\Delta H\)，逆 Newton 系数，\(\mathrm{GeV}^2\) | \((-9.907278950874,-9.907278950872)\times10^{18}\) |
| \(\Delta V\)，平坦背景真空能密度，\(\mathrm{GeV}^4\) | \((1.0159715924356,1.0159715924360)\times10^{49}\) |

## 有限算术证书与模型输入

取 \(\theta_s=\arccos(1-s/1734)\) 及 \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\)，其中 \(\gamma\) 为实际 ζ 零点纵坐标，\(k\) 取最近整数。复算在精确二进有理切口认证全临界带按重数计的累计零点数 \(N(t)\) 与 Hardy \(Z(t)\) 的严格异号。每盒恰有一个简单临界线零点。再作 86 次严格符号二分，将整个区间传播至 \(d\)。[公开的算术证书][zeros] · [独立复算][replay]

| 编号 \(n\) | 切口 | \(N\) | \(Z\) 号 | \(k\) | \(d\) 约值（周） |
| ---: | --- | --- | :---: | ---: | ---: |
| 1665780304 | \((602267490.9375,602267490.953125)\) | \((n-1,n)\) | \(+,-\) | 5336817 | \(-9.3379535539835912\times10^{-8}\) |
| 2852211511 | \((1001884150.15625,1001884150.1875)\) | \((n-1,n)\) | \(-,+\) | 8877903 | \(9.3415232595477075\times10^{-8}\) |

《OMEGA MATH》引用的冻结 RH 声明给出全局临界线结论。这里的实际编号和角度由上述有限证书给出。周期标量、内度量、荷、质量与极小曲率耦合均为物理模型输入。原五座 Dirac 塔各自依赖的首钟留在它们自己的扇区。周期标量场表按 \((q,\dim r_2,\dim r_3,N_r,m/\mathrm{GeV})\) 排列，\(q=6Y\)。[OMEGA MATH][omega] · [冻结 RH][rh] · [固定场表][zeros]

| \(q\) | \(\dim r_2\) | \(\dim r_3\) | \(N_r\) | \(m/\mathrm{GeV}\) | 复分量 \(g_r=N_r\dim r_2\dim r_3\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 3 | 10 | \(10^9\) | 60 |
| -4 | 1 | 3 | 9 | \(10^9\) | 27 |
| 2 | 1 | 3 | 9 | \(10^9\) | 27 |
| -3 | 2 | 1 | 15 | \(10^9\) | 30 |
| 6 | 1 | 1 | 9 | \(10^9\) | 9 |
| 1 | 2 | 3 | 2 | 0 | 12 |
| -4 | 1 | 3 | 1 | 0 | 3 |

令 \(e=(0,0,1,-1)\)、\(A=I_4+\mathbf1\mathbf1^{\mathsf T}\)，周期一内坐标的度量为 \((2\pi/M_{\rm KK})^2 A^{-1}\)。每个复分量的平方质量是 \(M_{\rm KK}^2[\beta_r^2+Q(v+qd e)]\)，其中 \(v\in\mathbb Z^4\)、\(\beta_r=m_r/M_{\rm KK}\)、\(Q(x)=x^{\mathsf T}Ax\)。周期复场的傅里叶系数遍历整座直格。重编号 \(v\mapsto-v\) 给出该标量谱关于 \(d\) 的偶性。[同一内度量与全塔场表][regge] · [全圆绕行证书][radial]

## 行列式与曲率投影

对一个复分量，欧氏高斯配分函数为 \((\det L)^{-1}\)，故一圈有效作用为 \(+\operatorname{Tr}\log L\)。将复场实化时，实迹是复迹的两倍，与实高斯积分的 \(1/2\) 相消。复迹已经遍历所有内动量。取 \(L=-\nabla_4^2+M_v^2\)，零阶和线性曲率阶的四维体热核是 \((4\pi t)^{-2}(1+tR/6)\)，曲率符号取圆四维球面的 \(R>0\)。平坦密度给零阶项，同一光滑四维背景的体热核给局部 \(R\) 项。写 \(z=M_{\rm KK}^2t\) 并定义

\[
K_d(z)=\sum_r g_r e^{-\beta_r^2 z}
       \sum_{v\in\mathbb Z^4} e^{-zQ(v+q_r d e)},\qquad
\Delta K=K_{d_2}-K_{d_1}.
\]

由对数行列式的 proper-time 表示，差作用密度的零阶项是 \(-M_{\rm KK}^4\int_0^\infty z^{-3}\Delta K(z)\,dz/(16\pi^2)\)，线性项是 \(-RM_{\rm KK}^2\int_0^\infty z^{-2}\Delta K(z)\,dz/(96\pi^2)\)。投影到 \(V-HR/(16\pi)\) 得

\[
\Delta V=-\frac{M_{\rm KK}^4}{16\pi^2}\int_0^\infty \frac{\Delta K(z)}{z^3}\,dz,\qquad
\Delta H=\frac{M_{\rm KK}^2}{6\pi}\int_0^\infty \frac{\Delta K(z)}{z^2}\,dz.
\]

## 全积分的有界复算

在 \(z=\pi\) 换用两套求和。高 \(z\) 直接积分每个直格项，记 \(X=\beta_r^2+Q(v+qd e)>0\) 和 \(I_p(X;L)=\int_L^\infty z^{-p}e^{-Xz}\,dz\)。积分分部给出

\[
I_2(X;L)=\frac{e^{-LX}}{L}+X\,\operatorname{Ei}(-LX),\qquad
I_3(X;L)=\frac12\left(\frac{e^{-LX}}{L^2}-XI_2(X;L)\right).
\]

低 \(z\) 对内格作 Poisson 求和。\(\det A=5\)、\(A^{-1}=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，因此

\[
\sum_v e^{-zQ(v+qd e)}
=\frac{\pi^2}{\sqrt5\,z^2}\sum_{w\in\mathbb Z^4}
e^{-\pi^2 Q^*(w)/z}\cos(2\pi qd(w_3-w_4)),\qquad
Q^*(w)=\sum_i w_i^2-\frac{(\sum_i w_i)^2}{5}.
\]

每行的 \(w=0\) 在两个角之间逐项精确消去，质量因子相同。余项在 \(z\downarrow0\) 指数衰减，故相对作用紫外有限。两端各行的最轻模均有严格正的平方质量，故高 \(z\) 也收敛。令 \(c=\pi^2 Q^*(w)>0\)，低段的质量夹逼为 \(e^{-\pi\beta_r^2}\le e^{-\beta_r^2z}\le1\)。为收紧区间，代码使用 \(0\le e^{-t}-(1-t)\le t^2/2\) 的正余项，\(t=\beta_r^2z\)。各项由下式积分。

\[
J_p(c)=\int_0^\pi z^{-p-2}e^{-c/z}\,dz
=\frac{e^{-c/\pi}}{c^{p+1}}\sum_{k=0}^{p}\frac{p!}{k!}(c/\pi)^k .
\]

因此含质量的 \(J_p\) 夹在 \(J_p-\beta_r^2J_{p-1}\) 与再加 \(\beta_r^4J_{p-2}/2\) 的两端。脚本在乘带符号的余弦差之前加入这个区间。

- 直格保留 \(j=\lVert v\rVert_\infty\le5\)。第 \(j\) 壳有 \((2j+1)^4-(2j-1)^4=64j^3+16j\) 点。因 \(|qd|<6(9.35\times10^{-8})\)，两端的 \(Q(v+qd e)\) 均大于 \(0.99j^2\)（\(j\ge1\)）。对 \(p=2,3\)，每个复分量被省略的高段差积分可用 \(160\pi^{-1}\sum_{j\ge6}j^3e^{-0.99\pi j^2}\) 围住，严格小于 \(10^{-44}\)。
- 对偶格保留 \(j=\max(0,w_i)-\min(0,w_i)\le8\)。把五个坐标 \((0,w)\) 同移至最小值 0，得到在 \([0,j]\) 中同时取到 0 和 \(j\) 的唯一代表。第 \(j\) 壳有 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\) 点。\(Q^*\) 是这五数到均值的平方离差和，两个极端贡献至少 \(j^2/2\)。以 \(u=\pi/z\) 代换并用 \(u^p\le e^{p(u-1)}\)，得到 \(J_p(c)\le\pi^{-p-1}e^{-c/\pi}/(c/\pi-p)\le e^{-c/\pi}\)（\(c/\pi\ge4\)、\(p=2,3\)）。余弦差的绝对值至多 2，低段每个复分量的尾严格小于 \(10^{-49}\)，由 \((60\pi^2/\sqrt5)\sum_{j\ge9}j^3e^{-\pi j^2/2}\) 围住。

两条尾和均以首项和递减的相邻项比构成等比上界。Arb 将两个角、解析积分、质量余项、全塔尾与物理单位因子一同传入区间。上表给出向外放宽的十进制端点。

## 零角归一与有限尺度比较

在共同标量模型中，\(d=0\) 提供同一个平坦密度归一。每个非零绕行的 \(\cos(2\pi qd(w_3-w_4))-1\le0\)，在两枚角各有严格负项，故两者的标量 \(V(d_i)-V(0)\) 均严格为正。表中的两个标量真空能于是可直接比较，第一枚的标量一圈贡献较低。原五座 Dirac 塔的已公开零角归一分别使用各自的首钟味联络。要比较两个完整真空，还需共同归一的零角基线和各扇区的差作用。[各自味联络的零角参考][zeros]

另取 proper-time 下限 \(L=(M_{\rm KK}/\mu_*)^2\)，其中 \(\mu_*=10^3 e^{26.90320645}\,\mathrm{GeV}\approx4.82963273787\times10^{14}\,\mathrm{GeV}\)。仅积分 \(z\ge L\) 时，上述同一 \(R\) 投影给出 \(\Delta H_{\mu_*}\in(-7.473369119846,-7.473369119845)\times10^{18}\,\mathrm{GeV}^2\)。这个读数依赖指定的有限尺度方案。上表的 \(\Delta H,\Delta V\) 涵盖整个 \(0<z<\infty\)。

在相同背景、相同裸参数下，平坦和乐间同一套局域反项在差中消去。绝对 \(G\) 与 \(\Lambda\) 仍依赖裸引力项、共同的减除条件、原五座 Dirac 塔和其他扇区。确定实际真空还需共同的完整相互作用势与动力学，并检验候选是否是稳定极小。这里比较的是固定尺度下两枚算术候选在同一外背景上的标量一圈系数。第 39 章第四问仍开放。[统一问题与开放路线][roadmap]

## 复算

使用 Python 3.12 与 python-flint 0.9.0。脚本独立重做零点计数、角度传播、壳数检查和三个区间断言，只需该脚本与所列依赖。

~~~sh
python3 -B ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py
python3 -B -O ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py
~~~

[replay]: ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/7f4c9b98acecfca2941363d08aa7847fdd52ad91/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/1f33aea4bc65da3449e33ced13121eac0f0ab2c7/experiments/ch39-omega-research/replay/ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
