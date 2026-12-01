# 轻体希格斯的高能尖阈值交汇需要至少 207644613272 条短磁线

在原五步环面的分裂连续 Dirac 模型中，取共同几何标尺 \(M=M_{\rm KK}>0\)，保留原长磁线 \(v\) 与原满秩磁线 \(w\)，并允许有限条 \(N\) 曲率为 \(\pm u\) 的短磁线，\(N\) 包含原短线。每条短线可有独立平坦味角，五个标准模型带荷表示共享费米子自旋结构。规范外场取标准模型零模。物质谱包含三代净手征费米子、所有额外 Dirac 层，以及同一几何上一个周期味中性复体希格斯双重态的全部带荷动量层。若该标量的最低几何质量 \(h\le130\,\mathrm{GeV}\)，在下述 \(1\,\mathrm{TeV}\) 固定边界和一圈尖阈值处方下，\(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\) 内任一正三支交点都满足
\[
\boxed{N\ge207\,644\,613\,272,\qquad \frac{\mu}{M}<0.7303.}
\]
所以至少需要 \(207\,644\,613\,271\) 条新增短线。结论覆盖全部钟角、全部共同自旋结构、相位上成对的额外零模，以及任意正的共同标尺。短线数是必要下界，达到它的交点仍待构造。原谱中的所有层均纳入尖阈值账本，交点处哪些层能开启由不等式决定。[固定原谱 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [共同边界 c93ba236](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

## 有限边界和全谱计数

令 \(\mu_0=1000\,\mathrm{GeV}\)、\(t=\log(\mu/\mu_0)\)、\(A_i=4\pi/g_i^2\)、\(B=2\pi A\)，其中 \(g_1=\sqrt{5/3}\,g_Y\)。在 \(\mu_0\) 固定三个 \(g_i\) 的闭盒
\[
[0.467426,0.467480]\times[0.63808,0.63814]\times[1.0553,1.0613].
\]
这些是表 2 的独立边际区间，作为确定性输入域使用。定义 \(b_{\mathrm{SM}}=(41/10,-19/6,-7)\)，重复层的和按重数计。运行是
\[
 B(\mu)=B^0-b_{\mathrm{SM}}t
          -\sum_{\mathrm{Dirac}\ a} b_a W(m_a)
          -b_H\sum_{n\ne0}W(m_{H,n}),\qquad
 W(m)=\left[\log\frac{\mu}{\max\{m,\mu_0\}}\right]_+ .
\]
对 \(m>0\)，\(W\) 等于 \([\log(\mu/m)]_+-[\log(\mu_0/m)]_+\)，即在同一层对 \(1\,\mathrm{TeV}\) 端点相减。\(W=t\) 也适用于零质量和亚 TeV 的额外态。最低希格斯层和满秩线的三代净手征零模已包含在 \(b_{\mathrm{SM}}\) 内。额外费米零模成对时按一个 Dirac 层计。给定 \(M>0\)，每条线只有有限层有 \(W>0\)。[原输入盒](ch39-rank-five-input-box-two-doublets.md#输入盒的精确极值) · [表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

未破缺规范零模的顶角对内部味模作恒等作用。对表示 \((d_3,d_2)_Y\)，超荷指标 \(T_1=(3/5)Y^2d_3d_2\)，色、弱基本指标各为 \(1/2\)，再乘旁观维数。每个 Dirac 层给 \(b_a=4T(a)/3\)，一个复标量双重态给 \(b_H=T(H)/3=(1/10,1/6,0)\)。\(Q,L\) 各按一个完整弱多重态计，其弱权和颜色已进入指标。标量 Fourier 系数是复双重态，独立的格点各计一次，格点反号时仍有各自的系数。共轭场已包含在每个复双重态的一圈系数内。令 \(p=(5,-9,4)\)。场表给出

| 表示 | \(Q\) | \(U=u^c\) | \(D=d^c\) | \(L\) | \(E=e^c\) | \(H\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(d_3,d_2,6Y\) | \(3,2,1\) | \(3,1,-4\) | \(3,1,2\) | \(1,2,-3\) | \(1,1,6\) | \(1,2,3\) |
| \(b_2\) | \(2\) | \(0\) | \(0\) | \(2/3\) | \(0\) | \(1/6\) |
| \(p\cdot b\) | \(-12\) | \(8\) | \(4\) | \(-4\) | \(4\) | \(-1\) |

五种费米表示的 \(b\) 之和是 \((8/3,8/3,8/3)\)。可选的 \(N^c\) 三支指标为零。\(v\) 的零格基为 \(E_1-E_2,\,3E_1+E_3+E_4\)，共同超荷角色 \(\chi=d(e^3-e^4)\)、\(d=x-y\bmod1\) 在两者上为零。反转味联络给同一质量谱，共同半整数自旋角色保持这一等谱关系。\(w\) 上任意平坦扭转可由磁平移吸收，曲率及其对偶也等谱。因此两线逐层给出等谱完整家族。它们在 \(p\) 中消去，在弱支的正性约束中仍须计入。[原谱的长线和满秩线](ch39-two-actual-native-dirac-determinant-thresholds.md#热迹与行列式) · [零模顶角与规范迹](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

## 满秩线迫使 \(\mu/M<3.18\)

记 \(r=\mu/M\)，\(\beta_u=\sqrt3/\pi\)、\(\beta_v=\sqrt{15}/\pi\)。满秩线 \(w\) 每表示的额外 Dirac 层有平方质量
\[
 m_{k,l}^2=M^2(\beta_uk+\beta_v l),\qquad k,l\ge0,\quad k+l>0 .
\]
按 \(u=e^{12}\)、\(v=\sqrt5\,\star_{G_0}u\)、\(w=-u-v\) 和 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)，两正交磁平面的通量强度绝对值为 \(\sqrt3,\sqrt{15}\)，两通量同号且 \(|\operatorname{Pf}(w)|=3\)。协变升降算子的两个平方步长在 \(M_{\rm KK}\) 单位中分别为 \(\beta_u,\beta_v\)。固定正内手征后，两种自旋组合的振子起点分别是 \((0,0)\) 和 \((1,1)\)。前者的共同基态由满秩指标给三重，后者的自旋平移使用同一标量磁振子。因为每个升降算子在正占据层与下面一层之间给同构，任一振子占据数的轨道重数仍为三。正能量的另一手征由内 Dirac 算子配对。于是两个正半轴每个 \((k,l)\) 计三个 Dirac 层，内部每个 \((k,l)\) 计六个。零点 \((0,0)\) 的三重净手征层属于 SM。[原磁强度与内手征](ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核) · [满秩线磁谱](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

对任意 \(\mu\) 在给定窗内，正弱逆耦合要求全部额外物质的弱支开销严格小于
\[
 C_2(g_2,t)=8\pi^2/g_2^2+(19/6)t
 \le C_{2,\max}<296.00881 .
\]
固定 \(\mu\)，比较 \(M=\mu/3.18\)。满秩线最轻额外层 \(M\sqrt{\beta_u}\) 已高于 \(\mu_0\)，所以比较点的 \(1\,\mathrm{TeV}\) 截断可用 \(W=\log(3.18/\sqrt{\beta_u k+\beta_v l})\) 对所有开启层直接计算。只有 \(0\le k\le18,\ 0\le l\le8\) 需枚举，严格开启的八十八个正能量占据数组合给每个表示 450 个 Dirac 层。乘完整家族弱系数 \(8/3\) 后，单取 \(w\) 就花费 \(299.79945110\ldots\)。进一步减小 \(M\) 时，\(W(m)\) 随 \(m\) 下降而不减，直至在 \(\mu_0\) 处饱和。其他物质的 \(b_2\) 均非负，从而 \(r\ge3.18\) 的全部正交点被排除。这一步允许初始 \(M\) 任意小。

## 整格配对与弱支预算

短线零格上的倒格为 \(G=\frac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)\)，记 \(G[a]=a^{\mathsf T}Ga\)，\(e=(1,-1)\)，则 \(G\succeq I\) 且 \(Ge=e\)。取 \(j\) 为 \(3d\) 的任一最近整数，\(\xi=3d-j\)。标量倒格是 \(G_4=I_4+\mathbf1\mathbf1^{\mathsf T}\)。在格平移后，其全部质量是
\[
 m_{H,n}=M\|n+s_H\|_{G_4},\qquad
 s_H=(0,0,\xi,-\xi),\qquad h=M\|s_H\|_{G_4}=\sqrt2 M|\xi|.
\]
\(n=0\) 为一个最轻层，因为逐坐标已取最近整数且坐标和为零。在 \(r<3.18\) 的候选区间，\(h/M\le130(3.18)/10^{13}<1/2\)，故最轻层唯一。[轻体希格斯质量和整格配对](ch39-light-higgs-minimal-lepton-pair-count.md#局域汤川项与质量配对)

在每条短线上，记味角为 \(f\)，共同半整数自旋限制为 \(s\)。第 \(a\) 种费米表示的角色是 \(\epsilon_a f+q_a d e+s\)，其中 \(q_a=6Y_a\)，\(\epsilon=(+,-,-,+,-)\)。整体乘 \(\epsilon_a\) 可重标每个整数动量，且 \(\epsilon_as\equiv s\bmod\mathbb Z^2\)。重标后有共同角 \(f+s\)，五个超荷系数是 \(\epsilon_a q_a=(1,4,-2,-3,-6)\)。\(U-Q,\ D-Q,\ E-L\) 的系数差分别为 \(3,-3,-3\)。因此在每个磁激发 \(k\) 上，用整数平移 \(\pm je\) 使伙伴的动量向量与 \(Q\) 或 \(L\) 的向量仅差 \(\pm\xi e\)。这些平移是双射。质量公式为 \(m^2=M^2(G[n+a]+\beta_u k)\)，每个 \((n,k)\) 磁重数为 \(1\)（\(k=0\)）或 \(2\)（\(k\ge1\)），配对保持磁重数。把质量看作动量与固定磁分量的直和范数，反三角不等式逐层给出
\[
 |m_U-m_Q|,\quad |m_D-m_Q|,\quad |m_E-m_L|\le h .
\]
曲率反号只改变味角及内自旋标记。这一比较适用于任意各线味角和任意格点简并。[原短线全谱与重数](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

用 \(Q,L\) 作各配对组的基准，\(p\cdot B(\mu)=0\) 的必要条件写成
\[
 \begin{split}
 21t-p\cdot B^0 &= \mathcal D + H_+, \qquad H_+=\sum_{n\ne0}W(m_{H,n}),\\
 \mathcal D &= \sum_{\rm short}\bigl[8(W_Q-W_U)+4(W_Q-W_D)+4(W_L-W_E)\bigr].
 \end{split}
\]
求和包括每条短线的全部配对动量和磁层重数。\(p\cdot b_{\mathrm{SM}}=21\)，额外复标量给 \(p\cdot b_H=-1\)，所以 \(H_+\) 带正号。\(21t-p\cdot B^0\) 的下界由 \(\mu=10^{13}\,\mathrm{GeV}\) 与最大化 \(p\cdot B^0\) 的盒角 \((0.467426,0.63814,1.0553)\) 给出。记此下界为 \(D_{\min}=138.0683965923677901\ldots\)。

对活跃基准层 \(m<\mu\)，令 \(z=W(m)\)。伙伴质量不超过 \(m+h\)，故曝光差上界为 \(\log(1+(h/\mu)e^z)\)。事实上，把 \(m\) 截到 \(\mu_0\) 时，伙伴的截后质量至多多出 \(h\)。若伙伴跨过 \(\mu\)，截到 \(\mu\) 还会减小曝光差。基准层 \(m\ge\mu\) 的曝光差至多为零，可从上界中略去。函数 \(z\mapsto\log(1+(h/\mu)e^z)\) 在 \([0,t]\) 上凸，于是
\[
 W(m)-W(m_{\rm partner})
 \le \delta_\mu+\frac{W(m)}{t}(\delta_0-\delta_\mu),
 \qquad \delta_\mu=\log(1+h/\mu),\quad \delta_0=\log(1+h/\mu_0).
\]
记 \(K_Q,K_L\) 为活跃 \(Q,L\) 基准层总数，含磁重数。配对项的 \(W\) 系数为 \(12\) 与 \(4\)，恰为两种表示弱支系数的六倍。用正弱耦合的总预算，得
\[
 \mathcal D \le (12K_Q+4K_L)\delta_\mu
            +6\,\frac{C_2(g_2,t)}{t}(\delta_0-\delta_\mu)
          \le (12K_Q+4K_L)\Delta + C ,
\]
其中 \(\mu_{\min}=10^{13}\,\mathrm{GeV}\)、\(t_{\min}=\log(\mu_{\min}/\mu_0)\)，
\[
 \Delta=\log(1+130\,\mathrm{GeV}/\mu_{\min}),\qquad
 C=6\left[\frac{8\pi^2}{(0.63808)^2t_{\min}}+\frac{19}{6}\right]\log(1.13)
  =8.4981579116943122\ldots <8.49816 .
\]
这里利用 \(C_2/t\) 对 \(t\) 递减。以上界可直接使用任意 \(\mu\) 和 \(h\) 的局部 \(\delta_\mu,\delta_0,C_2\)。

## 标量的完整有限枚举给出第一轮重数

\(r<3.18\) 蕴含 \(h/M\le a=130(3.18)/10^{13}\)。若 \(n\ne0\) 的标量层活跃，令 \(L_n=\|n\|_{G_4}^2=\sum_i n_i^2+(\sum_i n_i)^2\)，则 \(\sqrt{L_n}<3.18+a\)。整数 \(L_n\) 为偶数，\((3.18+a)^2<11\)，每个坐标因 \(\sum_i n_i^2\le L_n\) 落在 \([-3,3]\)。完整枚举如下。

| \(L_n\) | \(2\) | \(4\) | \(6\) | \(8\) | \(10\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 重数 \(d_{L_n}\) | \(20\) | \(30\) | \(60\) | \(60\) | \(120\) |

由 \(m_{H,n}/M\ge\sqrt{L_n}-a\)，每个候选层的曝光量至多为 \(\log(3.18/(\sqrt{L_n}-a))\)，这些上界均为正。即使只有部分格点实际活跃，累加全部上界仍给
\[
 H_+\le H_{\rm bd}:=\sum_{L=2,4,6,8,10}d_L\log\frac{3.18}{\sqrt L-a}
 =53.4785239450905556\ldots <53.48.
\]

短线上的任一活跃基准动量满足 \(|n_i+a_i|<r\)，因此每坐标至多七个整数，\(k\le18\) 因为 \(19\beta_u>3.18^2\)。按重数计，任一条短线每种基准表示至多 \(7^2(1+2\cdot18)=1813\) 层。代入交点必要条件，得到
\[
 N\ \ge\ \frac{D_{\min}-C-H_{\rm bd}}{16\cdot1813\,\Delta}
 \ >\ 201\,779\,123.89\ >\ 200\,000\,000.
\]

## 二维格覆盖把比例压到 0.7303

在 \(G\) 范数下，把一个单位方格沿连接 \((1,0)\) 与 \((0,1)\) 的对角线切成两个三角形。第一个三角形的顶点 \((0,0),(1,0),(0,1)\) 到 \(c=(2/5,2/5)\) 的平方距离全为 \(8/15\)，第二个三角形由中心反射得到。若 \(a=\sum_i\lambda_i v_i\) 是一个三角形内的点，\(\lambda_i\) 为非负且和为一的重心系数，则
\[
 \sum_i\lambda_i\|a-v_i\|_G^2=\frac{8}{15}-\|a-c\|_G^2\le\frac{8}{15}
\]
在第一个三角形成立，反射后同理。故任意平坦角到某格点的距离至多 \(R=\sqrt{8/15}\)。

每条短线的磁基态至少有一个 \(Q\) 动量质量不超过 \(RM\)。假如 \(r\ge r_1=0.7303>R\)，则 \(m_Q\le R\mu/r_1<\mu\)，而比较质量 \(R\mu/r_1>\mu_0\) 在整个能窗成立。即使实际 \(m_Q\) 低于 \(1\,\mathrm{TeV}\)，截断后仍有 \(W_Q\ge\log(r_1/R)>0\)。用 \(b_{2,Q}=2\) 和第一轮重数，短线本身的弱支开销已超过
\[
 2(200\,000\,000)\log(0.7303/R)
   =1783.742045637\ldots>296.00881 .
\]
所以正交点满足 \(r<0.7303\)。

现在 \(r_1^2<\beta_u\)，短线正磁激发全未开启。对任意 \(n\ne0\)，\(m_{H,n}\ge\sqrt2\,M-h>\mu\)，因为 \(r_1(1+130\,\mathrm{GeV}/\mu_{\min})<\sqrt2\)。于是 \(H_+=0\)。对每种基准表示，如果数个格点在以该相位为中心的 \(G\) 球内，则两两距离小于 \(2r_1<2\)。由于 \(G\succeq I\)，各坐标只能占最多两个相邻整数。若有四点，就会包含整个单位格方形及差向量 \((1,1)\) 的一对，其 \(G\) 距离为 \(\sqrt{10/3}>2r_1\)。所以每种表示每条线最多三个，且每个有一个 Dirac 层。由此 \(K_Q,K_L\le3N\)。最后
\[
 N\ \ge\ \frac{D_{\min}-C}{48\Delta}
 =207\,644\,613\,271.659750699\ldots .
\]
整数取上整得到正文下界。特别地，若 \(h=0\)，则 \(\mathcal D=0\)。在第一个比例界下标量修正已小于 \(D_{\min}\)，因而精确无质量的几何希格斯在整个高能窗排除正交点，与 \(N\) 无关。

## 复算与适用范围

在本文所在的 replay 目录运行下面的命令。程序读取固定源文件，核对 SHA-256，从源脚本取 \(6Y\)、味符号和参考尺度，用有理数计算规范迹、磁通不变量和格几何，枚举满秩磁谱与四维标量壳。单线程 192 位 Arb 以有向球验证弱支不等式和最终整数取整。解析论证给出连续相位及无限格的有限截取范围。[复算程序](ch39-all-kk-high-window-light-higgs-multiplicity.py)

~~~sh
python3 -B ch39-all-kk-high-window-light-higgs-multiplicity.py
~~~

本次以 python-flint 0.9.0 运行，退出码为 0。最终取整前的下界由 Arb 严格夹在 \(207\,644\,613\,271\) 与 \(207\,644\,613\,272\) 之间。同期复跑既有短线计数证书也通过。它在连续相位中用 \(48\,000\,000\,000\,003\) 对新增对偶短线构造了 \(h=100\,\mathrm{GeV}\)、\(\mu=10^{14}\,\mathrm{GeV}\) 的正交点，表明允许任意线数时确有模型内交点。[已有大量短线的交点及其复算](ch39-light-higgs-minimal-lepton-pair-count.md#任意线数时的尖阈值反例)

本结论以固定的三支 \(1\,\mathrm{TeV}\) 逆耦合及连续尖阈值运行式为前提。\(p\) 投影会消去共同位移，但弱支预算使用绝对的已固定边界。自由匹配常数或独立局域跑动项会改变该预算或投影方程，需要由相应作用量与校准独立确定。有限类空减除的相对塔结论采用另一种核，其公共紫外校准另需输入。实测希格斯极点质量允许裸二次项等贡献抵消大的几何质量。若只限制极点质量，本证明所需的 \(h\) 上界须另行建立。证明只使用交点处逆耦合的正性，无需对耦合大小或微扰可靠性提出额外假设。适用的模型条件还包括共同质量单位、未破缺最小耦合谱和一个味中性周期体双重态。若加入其他带荷物质、规范 KK、自相互作用诱导的混合或高圈项，须用相应谱与运行方程重新计算。原第 39 章四问仍开放。[固定边界的相对与绝对校准](ch39-relative-dirac-boundary-scheme.md#共同参考绝对校准与全塔求和) · [原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》四问总账](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)
