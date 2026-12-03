# 接地十九点壳的正谱作用真空下界

**证据级别为模型条件下的书面证明，有限壳谱与算例可用整数及有理数复算。** 取闭合四维黎曼自旋流形，使用完整四分量复 Dirac 旋量。有限内空间维数为 \(N\)。设 \(D=D_A+\gamma_5\mu\sqrt B\)，其中 \(D_A\) 是扭曲 Dirac 算子，\(B\ge0\) 且协变常数。于是 \(D^2=D_A^2+Q\)，\(Q=\mu^2B\) 与 \(D_A^2\) 对易。十九点 Behrend 球壳的单位边图有 135 条无向边。接地指从原图拉普拉斯删除极点 \((17,17,17)\) 的行列，保留原图度数。极点连向其余 18 站，故 \(B=I+L_{\rm ind}\ge I\)，其中 \(L_{\rm ind}\) 是剩余站点诱导子图的拉普拉斯。此处使用固定图的单位边权。[固定十九点壳与边集](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py#L35)

## 对内部质量保持精确

取总系数 \(C>0\)、尺度 \(M>0\) 和谱作用 \(C\operatorname{Tr}F(D^2/M^2)\)，其中
\[
 F(s)=\int_{(0,\infty)}e^{-st}d\nu(t),\qquad \nu((0,\infty))=1,
 \qquad \int t^{-2}d\nu(t)<\infty .
\]
这里 \(\nu\) 是正概率测度，可以有位于正固有时的原子。令 \(h(t)=\operatorname{tr}_{\rm int}e^{-tQ/M^2}\)，\(m_j=\int t^{-j}h(t)d\nu(t)\)。按 \(Q\) 的本征空间分解，每个本征值 \(q\) 精确乘上 \(e^{-tq/M^2}\)。以下把物理固有时记作 \(u=t/M^2\)。

取四维球面标量曲率为正的约定。Lichnerowicz 公式写成 \(D_A^2=\nabla^*\nabla+R/4+\mathcal F_A\)，其中扭曲曲率项 \(\mathcal F_A\) 在旋量上无迹。在热核约定 \(P=-(\nabla^\alpha\nabla_\alpha+E)\) 中，每个内部态的两个自旋迹系数为 \(a_0=4\) 和 \(a_2=4(R/6-R/4)=-R/3\)，共同因子为 \((4\pi u)^{-2}\)，其中 \(a_2\) 另乘 \(u\)。[热核手册式 (4.26)–(4.27)](https://arxiv.org/abs/hep-th/0306138)

独立核对可用半径 \(a\) 的四维球面。Dirac 本征值为 \(\pm k/a\)，\(k=n+2\)，每个符号的重数为 \(4\binom{n+3}{3}\)。两种符号合计，热迹为 \(\frac43\sum_{k\ge1}(k^3-k)e^{-wk^2}\)，其中 \(w=u/a^2\)，\(k=1\) 的项为零。Euler–Maclaurin 展开给出两项积分 \(1/(2w^2)\) 与 \(1/(2w)\)。例如，令 \(y=\sqrt w\,k\) 后分别对 \(y^3e^{-y^2}\) 和 \(ye^{-y^2}\) 展开，前者的零点处函数值和一阶导数均为零，后者的函数值为零，所以求和与积分之差至多为 \(O(1)\)。由此得到 \(\frac23(w^{-2}-w^{-1})+O(1)\)。用体积 \(8\pi^2a^4/3\) 和 \(R=12/a^2\) 还原局部系数，也得到 \(4\) 与 \(-R/3\)。[Camporesi–Higuchi 式 (3.44)](https://arxiv.org/abs/gr-qc/9505009)

按作用密度 \(V-KR+\sum_i F_i^2/(4g_i^2)+\cdots\) 读取前两项，
\[
 V=\frac{C M^4m_2}{4\pi^2},\qquad
 K=\frac{C M^2m_1}{48\pi^2}.
\]
可将低曲率展开具体实现为把外部度量乘 \(L^2\)，固定扭曲连接、内部质量和截断。于是每个内部块的外部热迹使用固有时 \(u/L^2\)，而质量权 \(e^{-uq}\) 保持原值。减去每块的前两项后，余量在小固有时为 \(O(1)\)，在较大固有时也有界，因为非负平方算子的热迹随时间不增。故概率积分后得到 \(L^4 V\operatorname{Vol}(g)-L^2K\int R\,d{\rm vol}_g+O(1)\)。这一系数提取对任意有限 \(\mu/M\) 成立。

按 \(K=(16\pi G)^{-1}\) 归一，变分 \(\int(V-KR)d{\rm vol}_g\) 给出 \(R_{\alpha\beta}-\tfrac12Rg_{\alpha\beta}+(V/2K)g_{\alpha\beta}=0\)。因此 \(\Lambda_{\rm cos}=V/(2K)\)，并有
\[
 \boxed{\displaystyle
 \Lambda_{\rm cos}G=\frac{18\pi}{C}\frac{m_2}{m_1^2}
 \ \ge\ \frac{18\pi}{C m_0}
 \ \ge\ \frac{18\pi}{C N}.}
\]
第一步是在 \(h\,d\nu\) 上对 \(1\) 与 \(t^{-1}\) 用 Cauchy–Schwarz，第二步来自 \(0<h(t)\le N\)。更具体地，\(m_2/m_1^2=(1+\mathrm{Var}_{h\,d\nu/m_0}(t^{-1})/\mathbb E_{h\,d\nu/m_0}[t^{-1}]^2)/m_0\)，不同固有时的混合会产生该方差项。

## 尖锐性与范围

对任意有限 \(N>0\)，末端等号同时要求 \(Q=0\) 和 \(\nu\) 集中于单个正固有时。若至少一个内部质量非零，有限 \(M>0\) 下严格大于 \(18\pi/(CN)\)。固定正质量与 \(M\)，在所有允许的截断中令单一固有时 \(t_*\downarrow0\) 仍可逼近该下确界，因为此时 \(m_2/m_1^2=1/h(t_*)\to1/N\)。沿这条序列 \(K\) 发散。若指定 \(t\ge t_0>0\)，固定质量下的尖锐下界是 \(18\pi/(C h(t_0))\)，在 \(\nu=\delta_{t_0}\) 取到。对于 \(N=18,\ C=1\)，通用下确界为 \(\pi\)，而 \(B\ge I\) 使所有 \(\mu>0\) 的值严格超过 \(\pi\)。在 \(c=\hbar=1\) 的单位中 \(\ell_P^2=G\)。

结论约束同一正迹给出的两个裸系数。独立常数项 \(\delta V\int d{\rm vol}_g\)、独立 Einstein–Hilbert 项 \(-\delta K\int R\,d{\rm vol}_g\)、希格斯树势的真空值或其他物质贡献，会改变用于计算 \(\Lambda_{\rm cos}G\) 的系数。带符号的谱权可消掉正迹界所需的矩。例如无质量时用归一符号权 \((4/3)\delta_1-(1/3)\delta_{1/2}\)，有 \(m_2=0\) 而 \(m_1=2N/3>0\)。玻色与费米贡献的带符号组合、相对行列式的参考减法、允许独立局部项的重整化作用和无需完全单调的截断函数，也须按各自系数另行检验。即便总系数 \(C\) 可以自由选择，单靠整体放大让该界降至 \(10^{-122}\)，在秩 18 也至少需要 \(C\ge\pi\,10^{122}\)。同一质量谱的四次质量展开与物质一圈共用截止是不同计算，后者的玻色减费米权和牛顿权可以逐种不同。[四次质量项的先例](https://github.com/the-omega-institute/trureturing-experiments/blob/989eee8362a8466e8d0af2e6808fb2427f43fc30/experiments/ch39-omega-research/replay/ch39-shell-gw-quartic-spectral-action.py) · [相对行列式](https://github.com/the-omega-institute/trureturing-experiments/blob/f9fd88dd35f2fe6a258b74e7a36352d68b5eb284/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [有物质符号权的一圈模型](https://github.com/the-omega-institute/trureturing-experiments/blob/44481dfcbbee9ad4bde236e8db2956602b13f1b5/experiments/ch39-omega-research/replay/ch39-joint-positive-cutoff.md)

对原第四问，这排除了单位归一、纯正 Dirac 谱作用的裸系数直接给出观测量级。仍须从共同微观作用导出四维洛伦兹连续极限和无质量螺旋度 \(\pm2\)、绝对 \(G\)，以及含物质与真空项的总有效曲率。黎曼零点与 Omega 主联络到上述产品 Dirac 算子、谱观测量和归一化的映射仍待推导。第一问的规范阈值、第二问的手征三代和第三问的味谱与质子稳定性也各自需要该同一作用的推导。[原四问](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19)

## 复算

在本目录运行以下命令。

~~~sh
python3 -B ch39-mass-resummed-positive-vacuum-bound.py
~~~

程序只需要 Python 标准库。它从整数球壳重新生成 \(B\)，验证特征多项式和迹幂 \(18,252,3930,64164,1079442\)，核对四维球面的系数换算，并用有理 Taylor 余项夹住代表性质量下的精确热迹。例中 \(C=1,\ \mu^2/M^2=1/16\)，单原子 \(t=1\) 给出 \(\Lambda_{\rm cos}G/\pi\simeq2.2851503\)，等权混合 \(t=1,2\) 给出约 \(3.3060775\)。普适不等式由上面的书面证明给出。
