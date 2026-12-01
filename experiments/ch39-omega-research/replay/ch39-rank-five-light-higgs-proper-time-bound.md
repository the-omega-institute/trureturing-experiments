# 轻体希格斯下秩五模型的有限固有时全相位排除

在秩五短磁线模型上给一个周期、味中性、最小耦合的复希格斯双重态 \(H=(1,2)_{1/2}\) 取整数超荷 \(q_H=3\)。记共同 KK 质量单位为 \(M=M_{\rm KK}\)。对整个钟角环面中满足 \(m_{H,\mathrm{geom}}=M\sqrt2\,\operatorname{dist}(3(x-y),\mathbb Z)\le130\,\mathrm{GeV}\) 的相位，以及所有 \(M\ge10^{16}\,\mathrm{GeV}\)、\(10^3\le\mu/\mathrm{GeV}\le10^{15}\)，有限固有时一圈投影增量满足

\[
\boxed{\Delta J<37.648463,\qquad J(\mu)<-2.4115454.}
\]

共同的 1 TeV 输入盒内，三支交汇至少要求 \(\Delta J>40.06000838\)。三支逆耦合的极差始终大于 \(0.21725\)。这些界覆盖完整相对 Dirac 塔、同一个希格斯轻模及其全部正质量 KK 模，也覆盖额外 Dirac 模恰好无质量的相位。\(M\) 无需上界。[b4268aef0 的秩五源模型](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [源复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 的相对谱与输入盒](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

## 共同边界与投影

令 \(\mu_0=10^3\,\mathrm{GeV}\)、\(t=\log(\mu/\mu_0)\)、\(A_i=4\pi/g_i^2\)，且 \(g_1=\sqrt{5/3}\,g_Y\)。把文献表 2 的 1 TeV 独立边际矩形固定为本方案的边界，

\[
(g_1,g_2,g_3)=(0.467453\pm0.000027,\ 0.63811\pm0.00003,\ 1.0583\pm0.0030).
\]

基线 \(b_{\rm SM}=(41/10,-19/6,-7)\) 包含三个净手征族、四维规范零模及一个无质量近似的希格斯双重态。取

\[
w=(23/6,-111/10,109/15),\qquad J=w\cdot A .
\]

因 \(w\cdot b_{\rm SM}=w\cdot(1,1,1)=0\)，\(J\) 消去基线跑动及共同逆耦合。交汇要求 \(J=0\)。由 \(g_i^{-2}\) 的单调性，\(-J(\mu_0)\) 的最小值在 \(g_1,g_3\) 各自下端与 \(g_2\) 上端取得，等于 \(40.06000838261947\ldots\)。若 \(R=\max_i A_i-\min_i A_i\)，则 \(|J|\le(111/10)R\)。[Antusch、Hinze、Saad 表 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [共同固有时边界](ch39-global-finite-energy-dirac-threshold-window.md#有限一圈方案和共同低能匹配) · [c93ba236 的有限转换讨论](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

沿用 c93ba236 的相对谱与输入角点。对质量 \(m\ge0\)，使用由物理能标给定固定积分端点的核

\[
W_\mu(m)=\frac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-sm^2}\frac{ds}{s},
\qquad W_\mu(0)=t,\qquad 0\le W_\mu(m)\le t .
\]

额外四维 Dirac 模的逆耦合贡献是 \(-2T_i W_\mu(m)/(3\pi)\)，其中 \(T_i\) 已含旁观表示维数。五个带荷表示按 \((Q,U,D,L,E)\) 排列，源表的 \(q=(1,-4,2,-3,6)\)、味符号 \(\epsilon=(+,-,-,+,-)\)。计算 \(T_1=q^2d_3d_2/60\) 及通常的非阿贝尔指标，得

\[
(c_Q,c_U,c_D,c_L,c_E)=(-9,67/10,22/5,-22/5,23/10),\qquad c_r=w\cdot T(r),\quad \sum_r c_r=0 .
\]

关掉短线超荷和乐的参考谱在五表示间等谱，每层的 \(\sum_r T(r)=(2,2,2)\)，所以其投影逐层为零。原长磁线 \(v\) 的自由方向读不到该和乐，满秩磁线 \(w\) 可由平移吸收该扭转。二者正谱在参考与物理背景逐层抵消，净手征零模由基线计入。三条短线的额外零模若成对出现，按一个 \(m=0\) 的 Dirac 层应用同一核。所有塔和积分取有限正下端，以下热迹包络保证绝对收敛。[原短线拉回与长线首谱](ch39-hypercharge-from-native-short-flavor-line.md) · [共同参考与正谱计数](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

## 三条短线的整格配对

记 \(\xi=(x,y)\)、\(d=x-y\)、\(v_2=(1,-1)\)。三条线的 \((\sigma,\kappa)\) 依次为 \((+,0)\)、\((+,(1/6,1/3))\)、\((-,(1/6,1/3))\)。把整个格乘以 \(\epsilon_r\) 保持谱，归一化的相位变为

\[
\bar a_r=\sigma(\xi+\kappa)+r_r d v_2,\qquad r_r=\epsilon_r q_r=(1,4,-2,-3,-6)_r .
\]

每条线的质量平方是 \(M^2(G[n+\bar a_r]+jh)\)，其中 \(G=\tfrac13\left(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\right)\)、\(h=\sqrt3/\pi\)、\(n\in\mathbb Z^2\)。\(j=0\) 的重数为一，\(j\ge1\) 的重数为二。各表示的 \(h\) 与重数相同。\(G\succeq I_2\) 且 \(G[v_2]=2\)。[秩五短线角](ch39-three-chiral-vectorlike-resonance-extension.md#线共轭和原三代) · [精确磁层与重数](ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影)

在 \((Q,U),(Q,D),(L,E)\) 三对中，后者减前者的 \(r_r\) 分别为 \(3,-3,-3\)。取使 \(|3d-k|\) 最小的整数 \(k\)。对每条线分别将 \(Q,L\) 的一个最近格向量设为 \(u_Q,u_L\)，作为各自 \(n=0\) 的代表。对任一上述配对，设 \(\varsigma=(r_{\rm 后}-r_{\rm 前})/3\)。将后者的整数指标再平移 \(-\varsigma k v_2\)，得到一一对应的整塔向量

\[
u+n,\qquad u+n+\eta,\qquad \eta=\varsigma(3d-k)v_2,\qquad
\|\eta\|_G=m_{H,\rm geom}/M .
\]

同一 \(j\) 下的质量是向量 \(M(u+n,\sqrt{jh})\) 在直和度量 \(G\oplus1\) 的范数。反三角不等式给每一对质量差至多 \(M\|\eta\|_G=m_{H,\rm geom}\)，与 \(n,j\) 及线的符号无关。对 \(n\ne0\)，最近代表满足 \(\|u\|_G\le\|u+n\|_G\)，故 \(\|u+n\|_G\ge\|n\|_G/2\ge1/2\)。其余表示在对应 \(n\ne0\) 的范数至少 \(1/2-m_{H,\rm geom}/M\)。这样每个表示只有 \(n=0,j=0\) 可能低于该重隙。最近点并列或配对后最近点换位时，这一结论仍成立，因为别的指标已由同一个重隙包住。

以 \(X_r\) 记一条线上的整塔曝光量 \(\sum W_\mu(m_r)\)，或其中一个子谱的曝光量。\(Q,U,D\) 共用其配对的指标选择，\(L,E\) 共用另一配对。该线对 \(J\) 的贡献为 \(2/(3\pi)\) 乘

\[
-\sum_r c_r X_r
=\frac{21}{10}(X_L-X_Q)
+\frac{67}{10}(X_Q-X_U)
+\frac{22}{5}(X_Q-X_D)
+\frac{23}{10}(X_L-X_E).
\]

三个配对项的权和是 \(67/5=13.4\)。首项留下 \(21/10=2.1\) 的组间权。此恒等式对最轻指标、其余磁基态和全部正磁层分别成立。

## 最轻指标的曝光量差

对 \(m>0\)，微分得到

\[
|W'_\mu(m)|=\frac{e^{-(m/\mu)^2}-e^{-(m/\mu_0)^2}}{m}
\le \frac{1-e^{-p^2}}{\mu_0 p},\qquad p=m/\mu_0 .
\]

右端在 \(p=0\) 连续为零。函数 \(f(p)=(1-e^{-p^2})/p\) 的唯一正临界点 \(p=\sqrt{u_*}\) 满足 \(e^{u_*}=1+2u_*\)。严格凸的 \(e^u-1-2u\) 从零开始下降，最终为正，且 \(e^{5/4}<7/2\)，故 \(u_*>5/4\)。在最大点 \(f=2\sqrt{u_*}/(1+2u_*)\)，该表达式在 \(u>1/2\) 递减。因此各配对在最轻指标上满足

\[
|W_\mu(m)-W_\mu(m')|\le
\frac{2\sqrt5}{7}\frac{m_{H,\rm geom}}{\mu_0}
\le 0.083053953449993=:\Delta W_{\max}.
\]

这个界同时覆盖 \(m=0\) 和 \(m<\mu_0\)。在 \(\mu=10^{15}\,\mathrm{GeV}\) 时用 \(m=1055\,\mathrm{GeV}\)、\(m'=1185\,\mathrm{GeV}\) 直接算核得到 \(0.0828919508571\ldots\)，可单独复核核的量级。两组最轻曝光量都在 \([0,t]\)。所以三线最轻指标的合计投影至多为

\[
3\frac{2}{3\pi}\left(2.1\,t+13.4\,\Delta W_{\max}\right).
\]

在窗上端 \(t=12\log10\)，两项的上界分别约为 \(36.93995418\) 和 \(0.70850877\)。这里允许三线独立取各自的上界。

## 全部远动量与磁激发

置 \(\tau=sM^2\)、\(a=(M/\mu)^2\ge100\)、\(b=(M/\mu_0)^2\)。均匀包络 \(H(\tau)\le C e^{-g(\tau-1)}\) 给相应谱曝光量

\[
\frac12\int_a^b H(\tau)\frac{d\tau}{\tau}
\le B(C,g;a):=\frac{C}{2ag}e^{-g(a-1)}.
\]

当 \(\tau=1\)，将任意格角各坐标重标到 \([-1/2,1/2]\)。每个方向的欧氏高斯和不超过

\[
1+2\sum_{j\ge1}e^{-(j-1/2)^2}
\le 1+\frac{2e^{-1/4}}{1-e^{-2}}.
\]

相邻平方差至少为 2，且 \(G\succeq I_2\)，所以该数的平方小于 8，是每个表示二维磁基态热迹的上界。对配对后所有 \(n\ne0\)，平方隙大于 \(g=249/1000\)，因为 \((1/2-130/10^{16})^2>249/1000\)。磁基态的远动量曝光量至多 \(B(8,249/1000;a)\)。正磁层热迹在 \(\tau=1\) 乘的因子为 \(2/(e^h-1)<4\)，且每个正磁层的平方隙至少 \(h>1/2\)。包含所有格点的正磁层曝光量至多 \(B(32,1/2;a)\)。这些估计对配对后的指标全集成立，并给出逐表示曝光量求和的绝对收敛。

在任一上述子谱中，令每个 \(X_r\in[0,B]\)，两项之差的绝对值仍至多 \(B\)。系数恒等式因而给三线合计的绝对值上界 \((2/\pi)(2.1+13.4)B\)。分别在 \(a=100\) 求值得远动量上界 \(3.1210\times10^{-11}\) 与正磁层上界 \(1.005\times10^{-21}\)。随 \(a\) 增大，两界均按显式的 \(a^{-1}e^{-g(a-1)}\) 衰减。

## 希格斯轻模与正质量 KK 模

一份最小耦合的复双重态，四维一圈系数为 \(b_H=T(H)/3=(1/10,1/6,0)\)。因此正质量标量层的贡献为 \(-b_H W_\mu(m)/(2\pi)\)，其 \(J\) 权为 \(+11/(15\pi)\)。这个向量在三支逆耦合间有差异，且投影权为同表示 Dirac 模的 \(1/4\)。单个轻模已在 \(b_{\rm SM}\) 中按 \(t\) 计入。如要用几何质量求该轻模的有限核，只加

\[
\delta J_{H,\rm light}=\frac{11}{15\pi}\big(W_\mu(m_{H,\rm geom})-t\big)\le0 .
\]

由 \(1-e^{-z}\le z\)，减量的绝对值至多 \((11/(15\pi))m_{H,\rm geom}^2/(2\mu_0^2)<0.001973\)。保留标准模型中该轻模的无质量近似也给出相同的单侧上界。 [复标量的一圈系数与有限匹配](ch39-relative-dirac-boundary-scheme.md)

按纯平坦最小标量算子给正 KK 谱。重新定中心后，令 \(v_4=(0,0,1,-1)\)、\(u_H=(3d-k)v_4\)，倒格度量 \(G_4=I_4+\mathbf 1\mathbf 1^{\mathsf T}\)。每枚 \(n\in\mathbb Z^4\) 配一个复双重态且质量为 \(M\|n+u_H\|_{G_4}\)。\(n=0\) 是唯一轻模，给出题设的几何质量。对 \(n\ne0\)，\(\|n\|_{G_4}^2=\|n\|_2^2+(\sum_i n_i)^2\) 为正偶数，故

\[
\|n+u_H\|_{G_4}^2
\ge(\sqrt2-m_{H,\rm geom}/M)^2>199/100 .
\]

由 \(G_4\succeq I_4\)，四维高斯热迹在 \(\tau=1\) 至多为上述一维界的四次方，小于 64。正 KK 的投影增量在 \(0\) 与 \((11/(15\pi))B(64,199/100;a)\) 之间，后者在 \(a=100\) 小于 \(1.04\times10^{-87}\)。在 \(\mu>\mu_0\) 时增量严格为正。例如 \(n=\pm e_1,\pm e_2\) 四层的平方质量均为 \(2M^2+m_{H,\rm geom}^2\)，这四层已经给出下界 \(4(11/(15\pi))W_\mu(\sqrt{2M^2+m_{H,\rm geom}^2})\)。若另与关闭超荷的标量正 KK 谱作差，两个正曝光量都在 \([0,B(64,199/100;a)]\)，故差的绝对值也受同一包络约束。[平坦希格斯和乐与原度量](ch39-rank-five-higgs-adjoint-representation.md#扩群后的平坦和乐仍约束希格斯模式)

## 复算与适用范围

| 投影预算 | 证书包络的近似值或向外界 |
| --- | ---: |
| 三条短线的最轻指标组间项 | \(36.93995418352316\ldots\) |
| 三条短线的最轻指标配对项 | \(0.70850877179013\ldots\) |
| 全部远动量磁基态绝对值 | \(<3.1210\times10^{-11}\) |
| 全部正磁层绝对值 | \(<1.005\times10^{-21}\) |
| 正质量标量 KK 的增量 | \(<1.04\times10^{-87}\) |
| 用有限质量替换基线轻标量的投影变化 | \(-0.001973<\delta J_{H,\rm light}\le0\) |
| 合计 \(\Delta J\) 的严格上界 | \(37.648463\) |
| 输入盒所需 \(\Delta J\) 的最小值 | \(40.06000838261947\ldots\) |

以上使用固定 1 TeV 匹配、规范零模顶角、给定的一圈固有时核及一份纯平坦最小复标量塔。源模型的原六阶共振盒满足 \(3(x-y)\) 接近半整数，其 \(m_{H,\rm geom}\) 约为 \(M/\sqrt2\)，位于本报告轻希格斯条件之外。重新拟合存在轻带荷态时的 1 TeV 数据、改变有限反项、引入其他伴随场或调整希格斯的平坦联络，均需要对应的新输入。几何轻质量是本报告前提。规范阈值与电弱标定、相互作用格点外尔三代、味谱与重子算符、洛伦兹引力与绝对尺度的原书四问仍开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录用 Python 和 python-flint 0.9.0 运行下列命令。程序核对本工作树内源文件的 SHA-256，复用原模型的相位函数与固定边界证书，用有理数检查配对和平移，并以单线程 192 位 Arb 验证指数包络与严格不等式。此次运行退出码为 0，输出合计上包络 \(37.64846295534449\ldots\) 与最小缺口的下包络 \(2.41154542727498\ldots\)。全域覆盖来自上面的整格配对和解析界。[复算程序](ch39-rank-five-light-higgs-proper-time-bound.py)

~~~sh
python3 -B ch39-rank-five-light-higgs-proper-time-bound.py
~~~
