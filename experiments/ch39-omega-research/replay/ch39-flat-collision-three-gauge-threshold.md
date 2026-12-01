# 平坦碰撞端点的完整费米子塔排除三支一圈交汇

在实际的 \(j=1\) 平坦碰撞端点，取固定的 1 TeV 标准模型边界，并加入五种带荷表示的完整正谱。对每个短线相位 \(d\in\mathbb R/\mathbb Z\)、全部 16 种自旋结构和每个共同有限固有时窗 \(0<a\le b<\infty\)，标准模型消尺度组合的塔修正满足
\[
 |\Delta J|<6.62,\qquad J=J_0+\Delta J<-33.96,\qquad
 \max_i A_i-\min_i A_i>3.059 .
\]
中心值约为 \(J_0=-40.58190070\)。因此，在这一圈匹配下，完整正费米子塔无法使三支逆耦合交汇。同一结论覆盖任意正的共同 KK 标尺。靠近整数钟相位的光滑内点也有一个对尺度一致的排除邻域。下文的上界不依赖于选择某个实际零点。[实际碰撞证明][collision] · [端点谱及收敛][spectrum] · [复算][replay]

## 1. 实际端点、场表和归一化

在周期一的 \(X=\mathbb R^4/\mathbb Z^4\) 上，用度量 \(G_0=I_4-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\)。其行列式为 \(1/5\)，倒格平方范数为
\[
 Q[x]=G_0^{-1}[x]=\sum_{i=1}^4 x_i^2+\Big(\sum_{i=1}^4 x_i\Big)^2 .
\]
公开的整周浓缩证明给原点的泡荷三。平坦双对偶证明计算了两条平坦线的标记和乐，正是 \(\pm p\)，\(p=\boldsymbol 1/5\)。取 \(e=(0,0,1,-1)\)、\(q=(1,-4,2,-3,6)\) 和 \(\sigma\in\{0,1/2\}^4\)。对表示 \(r\)，两条分支的角是 \(z_{r,\epsilon}=\sigma+q_rde+\epsilon p\)，\(\epsilon=\pm1\)。每个 \((\epsilon,n)\) 的平方质量为 \(M_{\rm KK}^2 Q[n+z_{r,\epsilon}]\)，其中 \(n\in\mathbb Z^4\)，每项有两根负手征旋量，故计作两个四维 Dirac 层。\(M_{\rm KK}=2\pi M\)，若源内部 Dirac 本征值的绝对值为 \(|\lambda|\)，则物理质量为 \(M|\lambda|\)。下面固定每个表示的这份谱计数。表示的基本味块与对偶味块通过 \(SU(2)\) 行列式张量保持联络地等价。规范外腿取四维零模，味谱上的顶角为恒等。无荷单态的规范权重为零。[曲率浓缩 §4–5][collision] · [平坦双对偶 §4][flat] · [端点谱 §3、§6][spectrum]

令 \(A_i=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)，\(b^{\rm SM}=(41/10,-19/6,-7)\)。固定中心输入 \(g(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\)。置 \(b_{ij}=b_i^{\rm SM}-b_j^{\rm SM}\)，\(w=(b_{23},-b_{12}-b_{23},b_{12})=(23/6,-111/10,109/15)\)。则
\[
 J=w\cdot A=b_{23}(A_1-A_2)-b_{12}(A_2-A_3)
\]
消去标准模型一圈尺度方向及三支共同的位移。计算中的轻场跑动和低能匹配均用这组标准模型输入。平坦体块的 Dirac 指标为零，泡荷属于带缺陷的极限数据。光滑内点的三代净手征核已计入指定的标准模型基线。[输入表 2][input] · [源边界及 Dirac 归一化][source] · [端点谱 §5–6][spectrum]

每层的 Dynkin 指标 \(T_i(r)\) 已含旁观群维数，其中 \(T_1=(3/5)(q_r/6)^2d_3d_2\)。在 \((Q,u^c,d^c,L,e^c)\) 顺序，四维 Dirac 一圈系数 \(b^r=(4/3)T(r)\) 如下。

| \(r\) | \(q_r\) | \(b^r\) | \(c_r=w\cdot T(r)\) |
| --- | ---: | --- | ---: |
| \(Q\) | \(1\) | \((2/15,2,4/3)\) | \(-9\) |
| \(u^c\) | \(-4\) | \((16/15,0,2/3)\) | \(67/10\) |
| \(d^c\) | \(2\) | \((4/15,0,2/3)\) | \(22/5\) |
| \(L\) | \(-3\) | \((2/5,2/3,0)\) | \(-22/5\) |
| \(e^c\) | \(6\) | \((4/5,0,0)\) | \(23/10\) |

写无量纲固有时 \(t=s M_{\rm KK}^2\)。采用源文 \(W_{\rm pt}=\frac12\int_a^b e^{-t m^2/M_{\rm KK}^2}\,dt/t\) 的约定，每层给
\[
 \delta A_i=-\frac{b_i^r}{2\pi}W_{\rm pt}
 =-\frac{b_i^r}{4\pi}\int_a^b e^{-t m^2/M_{\rm KK}^2}\,\frac{dt}{t}.
\]
特别地，物理窗 \(a=(M_{\rm KK}/\mu)^2,\ b=(M_{\rm KK}/\mu_0)^2\) 中 \(W_{\rm pt}(0)=\log(\mu/\mu_0)\)，复得无质量 Dirac 层的符号和系数。设
\[
 \Theta_z(t)=\sum_{n\in\mathbb Z^4}e^{-tQ[n+z]},\qquad
 K_r(t)=2\sum_{\epsilon=\pm1}\Theta_{z_{r,\epsilon}}(t),\qquad
 \Phi(t)=\sum_r c_r K_r(t).
\]
则
\[
 \Delta J=-\frac{1}{4\pi}\int_a^b\sum_r(w\cdot b^r)K_r(t)\,\frac{dt}{t}
          =-\frac{1}{3\pi}\int_a^b\Phi(t)\,\frac{dt}{t}.
\]
有 \(\sum_r c_r=0\)，\(S=\sum_{c_r>0}c_r=-\sum_{c_r<0}c_r=67/5\)，\(\sum_r|c_r|=2S\)。因此每个 \(t\) 上，关闭短线角色后的共同参考热迹从此投影中精确消去。在 \(d=0\) 时 \(\Phi\) 恒为零。以下直接界 \((3\pi)^{-1}\int_0^\infty|\Phi(t)|\,dt/t\)，这样同时控制任意子窗和端点极限。

## 2. 紫外端的倒格高斯和

取分割点 \(T=7\)。高斯 Fourier 变换给
\[
 \Theta_z(t)=\frac{\pi^2}{\sqrt5\,t^2}
 \sum_{k\in\mathbb Z^4}e^{-p_k/t}e^{2\pi i k\cdot z},
 \qquad p_k=\pi^2G_0[k].
\]
在 \(\Phi\) 中，频率 \(k\) 的系数除去 \(\pi^2/(\sqrt5\,t^2)\) 后为
\[
 4e^{2\pi i k\cdot \sigma}\cos(2\pi k\cdot p)
 \sum_r c_r e^{2\pi i q_r d(k_3-k_4)} .
\]
所有 \(k_3=k_4\) 的项都消去，含 \(k=0\)。对每个保留项以 \(2S\) 界五个荷的和。因此
\[
 \frac1{3\pi}\int_0^T|\Phi(t)|\frac{dt}{t}
 \le \frac{8\pi S}{3\sqrt5}
 \sum_{k_3\ne k_4}|\cos(2\pi\textstyle\sum_i k_i/5)|\,I_T(p_k),
 \qquad I_T(p)=\frac{(1+p/T)e^{-p/T}}{p^2}.
\]
这里 \(I_T(p)=\int_0^T t^{-3}e^{-p/t}\,dt\)，由 \(u=p/t\) 得出，并随 \(p\) 递减。有限和取 \(\|k\|_\infty\le2\)，含 500 个保留格点。余弦绝对值按 \(\sum_i k_i\bmod 5\) 为 \(1,(\sqrt5-1)/4,(\sqrt5+1)/4,(\sqrt5+1)/4,(\sqrt5-1)/4\)。

余项按 \(m=\|k\|_\infty\ge3\) 求和。把 \(k_5=0\) 添入，\(G_0[k]=\sum_{i=1}^5(k_i-\bar k)^2\)。坐标 \(0\) 与绝对值为 \(m\) 的一对就给出至少 \(m^2/2\)。因此 \(p_k\ge\eta m^2\)，取 \(\eta=49/10<\pi^2/2\)。整个格壳有 \(64m^3+16m\) 点，并且
\[
 (64m^3+16m)I_T(\eta m^2)
 \le (64+16/9)\left(\frac1{9\eta^2}+\frac1{T\eta}\right)
 m e^{-\eta m^2/T}.
\]
由 \(m^2\ge9+7(m-3)\)，求和只需 \(e^{-9\eta/T}[3/(1-\rho)+\rho/(1-\rho)^2]\)，其中 \(\rho=e^{-7\eta/T}\)。全壳余项约束包含被消去的点，证书还将其余弦绝对值上界取为一。乘回整体因子后，全部遗漏项的上界为 \(0.62072989\)。紫外积分的证书上界为 \(3.63839723\)。

## 3. 红外端的原格和

对每个移位和格点都有 \(Q[n+z]\ge g=7/40\)。可用源证书直接复算，也可将 \(x=n+z\)、\(v=x_3+x_4\) 代入
\[
 Q[x]\ge x_1^2+x_2^2+\tfrac12 v^2+(x_1+x_2+v)^2 .
\]
反演把 \(-p\) 分支化为 \(+p\) 分支而保留自旋角色集。两根不受短线扭转影响的坐标，在可能低于 \(7/40\) 的格点上分别只需取 \(1/5\) 或 \(-3/10\)，由对应的自旋位决定。其他候选的单坐标平方已大于 \(7/40\)。若最后两自旋位的和为偶数或奇数，\(v\) 分别位于 \(2/5+\mathbb Z\) 或 \(-1/10+\mathbb Z\)。对上述前两坐标，比较离二次式极小点 \(-2(x_1+x_2)/3\) 最近的 \(v\)，按前两位中半周期的数目 \(0,1,2\) 得到两列最小值 \((12,7),(12,7),(12,27)\)，单位 \(1/40\)。每个非零整数 \(q_r\) 允许 \(q_rd\) 覆盖全圆，且这一全角下界也覆盖五种表示共用同一个 \(d\) 的情形。[端点谱 §4][spectrum]

逐坐标取 \(z\in[-1/2,1/2]^4\)。提出原格的 \(n=0\) 项，用 \(Q\ge|\cdot|^2\) 界其余项。同一坐标上的 \(\pm j\) 两格距分别至少为 \(j-1/2\) 和 \(j\)，依 \(z\) 的符号交换。令
\[
 B(t)=\sum_{j\ge1}\big(e^{-t(j-1/2)^2}+e^{-tj^2}\big)
 \le H e^{-t/4},\qquad
 H=1+e^{-3T/4}+\frac{e^{-2T}}{1-e^{-4T}}+\frac{e^{-15T/4}}{1-e^{-5T}}
 \quad(t\ge T).
\]
在 \(j\ge2\) 两串平方的相邻差分别至少为 \(4\) 和 \(5\)，给出两个几何级数。将 \(n=0\) 以 \(e^{-gt}\) 界住后，非零格点的欧氏高斯和至多 \((1+B(t))^4-1\)。所以
\[
 0\le K_r(t)\le4\left[e^{-gt}+(1+H e^{-t/4})^4-1\right] .
\]
正、负 \(c_r\) 加权的两个非负和分别以 \(S\) 倍同一个上界控制，故其差的绝对值也以 \(S\) 倍该上界控制。记 \(E_1(x)=\int_x^\infty e^{-y}\,dy/y\)，得到
\[
 \frac1{3\pi}\int_T^\infty|\Phi(t)|\frac{dt}{t}
 \le\frac{4S}{3\pi}
 \left[E_1(Tg)+\sum_{\ell=1}^4\binom{4}{\ell}H^\ell E_1(\ell T/4)\right]
 \le2.97298274.
\]
证书给两段合计上界 \(6.61137996\)。又因 \(\sum_i w_i=0\)，有 \(|w\cdot A|\le (b_{12}+b_{23})(\max A_i-\min A_i)\)。结合 \(J_0<-40.58190070\) 就得到开头的符号和极差界。

## 4. 光滑内点的转移与尺度量词

用 \(u\) 记 Serre 族距整数的有号钟相位，\(K_{u,r}\) 是对应正质量塔。公开谱收敛证明给每个固定序号本征值对紧角色集的一致收敛，并以秩四的标量热迹支配高能尾。于是 \(K_{u,r}\to K_r\) 在每个紧热时间区间 \([a,b]\subset(0,\infty)\) 上一致于 \(d,\sigma\)。这足以把严格余量转移到任一固定有限窗。为选择对尺度一致的一个邻域，还需控制趋近 \(0\) 和 \(\infty\) 的窗口。[端点谱 §2、§6][spectrum] · [整周极限的全序列量词][collision]

小热时间可直接用覆盖空间。对内点和端点，负手征平方算子均是秩四酉联络的粗 Laplace 算子，曲率 Clifford 项为零。将短线扭转和自旋角色放入 \(\mathbb R^4\) 覆盖上的格平移求和。将未扭转的覆盖热核从 \(x\) 到 \(x+k\) 的纤维映射与格平移识别复合，取同一纤维上的迹，再在一格胞内积分，记为 \(C_{u,k}(t)\)。覆盖热核受标量高斯核逐点支配，故
\[
 |C_{u,k}(t)|\le\frac{4\pi^2}{\sqrt5\,t^2}\exp(-\pi^2G_0[k]/t).
\]
时间为 \(t/(4\pi^2)\)，格胞体积为 \(1/\sqrt5\)。格平移求和绝对收敛，给商空间上满足扭转边界条件的热核。于是 \(\Phi_u=\sum_r c_r K_{u,r}\) 中每个 \(k\) 的系数为 \(C_{u,k}e^{2\pi i k\cdot\sigma}\sum_r c_r e^{2\pi i q_r d(k_3-k_4)}\)。因此 \(k_3=k_4\) 继续逐点消去。该高斯界与联络曲率大小无关，给所有这些角的一致可积紫外包络。具体地，\(0<t\le1\) 时，对非零 \(k\) 留半个指数作格和，另半由 \(\min_{k\ne0}G_0[k]>0\) 给指数衰减，故 \(|\Phi_u|/t\le C t^{-3}e^{-c/t}\)，其中 \(c>0\)。[Kato 型热核支配][kato] · [粗 Laplace 算子与谱尾][spectrum]

大热时间用紧角色集上的最低本征值收敛。充分靠近整数时，全部带荷内点谱满足 \(m^2/M_{\rm KK}^2\ge 7/80\)。由秩四标量热迹支配，\(K_{u,r}(1)\le C_1=4\sum_n e^{-Q[n]}\)，所以 \(K_{u,r}(t)\le C_1e^{-(t-1)7/80}\) 对 \(t\ge1\) 成立。结合紧热时窗收敛，先让两端共同包络的积分任意小，再在中间紧区间取极限，得到
\[
 \lim_{u\to0}\ \sup_{d,\sigma}\ \frac1{3\pi}
 \int_0^\infty|\Phi_u(t)-\Phi(t)|\,\frac{dt}{t}=0 .
\]
故存在 \(\delta>0\)，对 \(0<\operatorname{dist}(u,\mathbb Z)<\delta\) 同时有 \(|\Delta J_u|<7.62\) 和 \(J_u<-32.96\)。这个邻域对全部 \(0<a\le b<\infty\)、全部正的 \(M_{\rm KK}\) 及短线相位和自旋一致。这里的 \(\delta\) 由收敛给出，宽度尚无显式数值。每条合格且趋近整数的实际零点子序列最终落入邻域。

## 5. 共同权函数与类空减除

同一绝对积分界适用于任意在各表示与各层共用的可测权 \(0\le\omega(t)\le1\)，其单层 \(W=\tfrac12\int_0^\infty\omega(t)e^{-tm^2/M_{\rm KK}^2}\,dt/t\)，整体投影先组合热迹。类空真空极化在共同 \(Q_0>0\) 处减除后，\(Q\ge Q_0\) 的这一权为
\[
 \omega(t)=\mathbb E_X\left[
 e^{-tX(1-X)Q_0^2/M_{\rm KK}^2}
 -e^{-tX(1-X)Q^2/M_{\rm KK}^2}\right],
 \qquad d\mathbb P_X=6x(1-x)\,dx .
\]
Frullani 公式给单层的 \(W\) 等于 \(\frac12\mathbb E_X\log[(m^2+X(1-X)Q^2)/(m^2+X(1-X)Q_0^2)]\)。该权介于零和一，故用共同参考和相同的 \(J_0\) 匹配时，端点以及上述一致内点邻域沿用相同的排除界。相对投影的紫外收敛来自逐热时的共同项消去。单支绝对逆耦合的重整化仍需固定共同匹配。本文范围是给定标准模型一圈基线加指定正费米子谱的修正。两圈跑动、非普适有限匹配、额外场和点缺陷的动力学是其他输入。原 §33.9 的四项开放问题，按同一主联络无事后拟合的标准仍为 \(0/4\)。[类空 Dirac 极化及归一化][spacelike] · [《量子计算的几何直觉》§33.9][book] · [《Omega 统一》四问总账][omega]

## 6. 复算与误差

在本 replay 目录执行

~~~sh
python3 -B ch39-flat-collision-three-gauge-threshold.py
~~~

程序核对固定源文件摘要，并复用原谱证书的有理最短层计算。其有限和及比较只用有理数。Machin 公式与反正切交错级数把 \(\pi\) 夹在固定的两个十进制有理数之间，有理端点平方夹住 \(5\)。对 \(x\ge0\)，用 \(e^{-x}\le(\sum_{j=0}^{64}x^j/j!)^{-1}\)，再向上舍入到 \(10^{-16}\) 格点。每个 \(E_1\) 积分在 \([x,x+4]\) 上用步长 \(1/8\) 的左端点上和，尾段至多 \(e^{-(x+4)}/(x+4)\)。倒格的有限项用 \(\pi\) 下界替换 \(p_k\)，利用 \(I_T\) 的单调性，外部因子取上界。直接格分母中的 \(\pi\) 取下界，指数项进入的各有理函数都按增大的方向取界。打印的正上界再向上舍入到八位小数。格点截断和积分尾均计入上界。

Python 3.12.13 实际复算退出 0，标准错误为空。含末行换行的标准输出为 326 字节，SHA-256 为 `27c2a102dfcea167dc9fb97ba191078e73d2eb9e7fec43e3ce112e54f7aaa360`。中心输入的有理夹界为 \(-40.581900702<J_0<-40.58190070\)。[本篇复算][replay] · [原谱复算][spectrum-py]

[collision]: https://github.com/the-omega-institute/trureturing-experiments/blob/919d1d912cff0c70cf909897497a3a806d2e40c6/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[flat]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[spectrum-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.py
[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[input]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[kato]: https://doi.org/10.4310/jdg/1214435380
[spacelike]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-af-gut-arc-field-grand-unification
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
[replay]: ch39-flat-collision-three-gauge-threshold.py
