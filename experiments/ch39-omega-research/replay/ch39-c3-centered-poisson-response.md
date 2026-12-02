# 居中 Poisson 制备在原十九点壳上的控源响应

在原十九点贝伦德壳上，用半宽 \(a=1/2\) 的居中 Poisson 制备抽取按重数计的全部正 \(\zeta\) 零点高度。保留 \(C_3\) 重数 \(7,6,6\)，两臂使用 \(p=2,3\)，各权 \(\lambda/2\)，沿用原差钟且各素数附加旋转为零。以 \(s\) 乘两臂振幅时，壳自由能的归一化源斜率均值约为 \(-0.01466612924455276448\)。在编号权重乘以 \(e^{-h(B+M^4G_s)}\) 的取样中，\(\mathbb E X_3\) 对 \(h,s\) 的原点混合导数除以 \(M^4\lambda\) 约为 \(-0.00512066667267394597\)。这是指定制备下可测量的控源线性系数。 [居中泊松制备][prep] · [原十九点取迹][shell] · [Arb 复算][replay]

## 两个温度与壳迹

设 \(\theta_k=\arccos(1-k/1734)\)、\(\beta=\theta_{724}-\theta_{804}<0\)，\(d=\gamma\beta/(2\pi)\bmod 1\)。在同一条实际高度记录上，两枚素数钟的相位分别为 \(e^{i\gamma\log 2}\) 和 \(e^{i\gamma\log 3}\)。由原两臂的反号，
\[
W(\gamma)=\frac{\lambda}{2}(1-e^{i\gamma\beta})
         \big(e^{i\gamma\log 2}+e^{i\gamma\log 3}\big).
\]
用 \(P(x,y,z)=(y,z,x)\) 表示原壳的置换，令 \(\omega=e^{2\pi i/3}\)。一个固定点和六个三循环给出 \(7,6,6\)，所以 \(\operatorname{tr}P=7+6\omega+6\bar\omega=1\)。取 \(K=(WP+\bar W P^\dagger)/2\)、\(Z_{\rm sh}(sW)=\operatorname{tr}e^{-sK/\tau}/19\) 及 \(G_s=-\tau\log Z_{\rm sh}(sW)\)。对任意固定 \(\tau>0\)，\(G_0=0\)，且
\[
G'_0=\frac{\operatorname{tr}K}{19}
=\frac{\Re W}{19}
=\frac{\lambda}{38}\sum_{p=2,3}
   [\cos(\gamma\log p)-\cos(\gamma(\log p+\beta))].
\]
这里 \(s\) 是诊断源。第一条臂为正、含差钟的第二条臂为负。设 \(T=\tau/\lambda^2\) 为壳内的统计温比，可采用原模型的 \(29/21\)。外层零点编号的温度另记为 \(\Theta=1/h\)。上式的斜率不含 \(\tau\)，所以测到它也无法反推 \(T\)。 [原壳作用与温比][shell] · [原差钟约定][clock]

设 \(\mathbb E_0\) 按上述正高度制备取均值，\(X_p=\cos(\gamma\log p)\)，并在固定 \(M,\lambda>0\) 下定义
\[
\mathbb E_{h,s}X_3
=\frac{\mathbb E_0[X_3 e^{-h(B+M^4G_s)}]}
       {\mathbb E_0[e^{-h(B+M^4G_s)}]} .
\]
允许 \(B(\gamma)\) 有界且与 \(s\) 无关。由 \(|W|\le 2\lambda\)，各 \(\gamma\) 上有 \(|G_s|\le 2\lambda|s|\)、\(|\partial_sG_s|\le 2\lambda\)。这允许在原点附近将微分移入期望。对 \(h\) 求导并在 \(h=0\) 取值，得到 \(-\operatorname{Cov}_0(X_3,B+M^4 G_s)\)。再对 \(s\) 求导得到
\[
\left.\frac{\partial_h\partial_s\mathbb E_{h,s}X_3}{M^4\lambda}\right|_{0,0}
=-\frac{\operatorname{Cov}_0(X_3,G'_0)}{\lambda}.
\]
\(G'_0\) 越大，正的 \(h,s\) 给该编号的相对取样权重越小。原点的负混合导数量化了这种反馈对 \(X_3\) 的影响。

## 从固定书稿到有限算术证书

冻结经典 RH 给出每个非平凡零点 \(\rho=1/2+i\gamma\)。中心为零、半宽为 \(1/2\) 时，\(Z=1+(\gamma_{\rm E}-\log(4\pi))/2\) 是正高度权重 \((1/4+\gamma^2)^{-1}\) 的总和。书中的带符号核在每侧取半权，两侧逐对相加正好还原这里的正高度权重。故实偶函数 \(C(t)=\mathbb E_0\cos(\gamma t)\) 就是书中的实读数。 [《OMEGA MATH》][omega] · [冻结 RH 声明][rh] · [原半宽与归一][formula]

用 \(x=e^{|t|}>1\)，固定书稿给出以下有限和。
\[
\begin{aligned}
Z C(t)&=\frac{E(x)}{4\sqrt x}+\frac{1}{2\sqrt x}
                 \sum_{2\le n\le x}\Lambda(n)(x/n-1),\\
E(x)&=(x-1)\log(x-1)-(x+1)\log(x+1)-2(x-1)\log x\\
    &\qquad+2x(1+\gamma_{\rm E})+2-2\log(2\pi).
\end{aligned}
\]
核对符号时，把正延迟的显式公式乘以 \(-Z\)，使左侧成为 \((\partial_t^2-1/4)(ZC)\)。原公式括号内的原子有负号，于是这个二阶算子下的原子质量为正，等于 \(\Lambda(n)/(2\sqrt n)\)。零初值的连续响应在跳点左侧为零，右侧为 \(\Lambda(n)\sinh((t-\log n)/2)/\sqrt n\)，化简即上式的正和。直接微分 \(E(e^t)/(4e^{t/2})\) 得到平滑项 \(-\cosh(t/2)+e^{t/2}/(4\sinh t)\)。它与书中 \(ZC(t)\) 在零处的常数项和 \(t\log t,t\) 项相同，所以扣去有限和后的齐次差为 \(o(t)\)，两个齐次系数均为零。读点落在素数幂上时，新项恰为零。\(C(0)=1\)。 [锁定书稿的有限和][formula] · [正延迟显式公式][distribution]

将上式用于 \(\log p\) 和 \(\log p+\beta\) 得到源斜率均值。用
\(\mathbb E_0[X_3\cos(\gamma a)]=[C(a+\log3)+C(a-\log3)]/2\)
并扣去均值乘积，得到以下严格区间。

| 量 | 严格区间 |
| --- | --- |
| \(\mathbb E_0G'_0/\lambda\) | \((-0.014666129244552765,-0.014666129244552764)\) |
| \(\operatorname{Cov}_0(X_3,G'_0)/\lambda\) | \((0.005120666672673945,0.005120666672673947)\) |
| \(\operatorname{Cov}_0(X_2,X_3)\) | \((0.033032780194268210,0.033032780194268213)\) |

按高度和重数做自然计数时，联合 Haar 极限下差钟相位与两个素数相位相互独立。写 \(X_p=\cos x_p\)、\(\gamma\beta=\delta\bmod 2\pi\)。对 \(\delta\) 积分使两项移位余弦消失，未移位的 \(X_3^2\) 给 \(1/2\)，所以 \(\mathbb E_{\rm Haar}G'_0=0\)、\(\operatorname{Cov}_{\rm Haar}(X_3,G'_0)/\lambda=1/76\)。自然计数 Haar 下 \(X_2,X_3\) 的协方差为零，单独用 \(e^{X_2/2}\) 倾斜时 \(X_3\) 均值也为零。居中 Poisson 制备是原书给出的高度加权，保留了这组实相关。 [实际零点的联合 Haar][clock]

作一项独立的有限倾斜校准。只用 \(e^{X_2/2}\) 重加权，分母与分子分别计算 \(\mathbb E_0 e^{X_2/2}\) 和 \(\mathbb E_0(X_3 e^{X_2/2})\)。将指数展开至八阶，把 \(X_2^k\) 写成 \(\cos(m\gamma\log 2)\) 的二项式组合，\(0\le m\le8\)。与 \(X_3\) 相乘后，最大指数化延迟为 \(3\cdot2^8=768\)。标量 Taylor 余项的绝对值统一小于 \(e^{1/2}/(2^9\,9!)<8.874\times10^{-9}\)，分子乘 \(|X_3|\le1\) 后仍用同一界。Arb 对分子、正分母分别加上该半径，再作区间除法，得到
\[
-0.438876186<\frac{\mathbb E_0[X_3 e^{X_2/2}]}{\mathbb E_0[e^{X_2/2}]}<-0.438876156.
\]
此处的 \(1/2\) 是单独校准的指数系数。证书枚举至 768 的 158 个素数幂。借助全谱显式公式，这个有限截点约束的是算术和的输入，期望仍覆盖全部正编号。 [Arb 复算][replay]

## 适用范围与重放

有限证书给出实际正零点制备的控源响应预测。将它落实为实验读数，需要制备对应的编号权重，并在 \(h=s=0\) 附近比较两种可控参数。\(s=1\) 及有限 \(\Theta\) 时的完整期望还需确定 \(B\)、\(M,\tau\) 和两臂全迹的加权读数或严格余项。施加规范过滤后需要另给过滤集合的定义与 Poisson 质量，重算其条件协方差。角度或真空选择及严格规范统一仍需要同一物理作用下的比较与稳定性判据。冻结 RH 提供临界线位置，显式公式提供谱平均的算术表示，192 位 Arb 核对有限区间。 [第 39 章统一问题][book] · [研究图谱][roadmap]

在复算目录或 ZIP 解包根目录，用 Python 3.12 和 python-flint 0.9.0 运行。

~~~sh
python3 -B -O ch39-c3-centered-poisson-response.py
~~~

[prep]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch03-s04-poisson-preparations-and-clock-readouts.md#L5-L13
[formula]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch03-s04-s06-periodic-probes-and-rotation-axes.md#L378-L425
[distribution]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch03-s04-s07-clocked-rectangles-and-observer-readouts.md#clock-ou-native-rectangle-prime-slopes
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/de8d3946cfab91e5d5daf183bd9fee05f9372d5e/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[shell]: ch39-berend-c3-all-temperature.md
[clock]: ch39-c3-actual-zero-prime-phase-exclusion.md
[replay]: ch39-c3-centered-poisson-response.py
[roadmap]: ../README.md#统一问题研究图谱
