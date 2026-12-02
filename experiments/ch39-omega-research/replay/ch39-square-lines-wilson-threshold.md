# 六种方线赛程的 Wilson 角锐利整数阈值

第 39 章的六场辅助模型固定参考平坦四环面、共同自旋 `0011`、每线单位磁度数、一份每条方线的无额外体质量复 Dirac 塔，以及每条三角线上相同的整数重数 \(N\)。在这个模型中，**\(N=24\) 是六种赛程各自的锐利阈值**。在四维共同平移商上，每个赛程的四种末角模板各有两支离散提升。\(N\ge24\) 时这八个驻点的 20 维角 Hessian 均正定。\(0\le N\le23\) 时，每个指定驻点都有严格下降方向。旧充分数为 \(200\,000\,000\,000\)。[固定读出与旧界][base]

## 热核曲率的区间证书

对核周期 Gram \(G\) 和记入自旋的总角色 \(a\)，令
\[
 \Theta_{G,a}(t)=\sum_{u\in\mathbb Z^2}\exp\bigl(-tG^{-1}[u+a]\bigr).
\]
按原模型单塔势的归一化，除去整体 \(M^4\) 后，角 Hessian 为
\[
 D_{ij}(G,a)=\frac1{8\pi^2}
 \int_0^\infty \frac{\coth(\beta t)}{t^3}
       \,\partial_{a_i}\partial_{a_j}\Theta_{G,a}(t)\,dt.
\]
三角用 \(G=\frac15\bigl(\begin{smallmatrix}4&-1\\-1&4\end{smallmatrix}\bigr)\) 和 \(\beta=\sqrt3/(2\pi)\)，方线用 \(G=\frac15\bigl(\begin{smallmatrix}4&-2\\-2&6\end{smallmatrix}\bigr)\) 和 \(\beta=1/\pi\)。两种展开都在下述区间一致绝对可积。角点的 Fourier 正弦逐项为零，因此所有指定驻点都可用二阶变分判定。[三角源公式][triangle] · [方形源公式][base]

短热时 \(0<t\le4\) 使用 Poisson 公式。令 \(L=\pi^2G[w]\) 和 \(\sigma_w=(-1)^{2 w\cdot a}\)，则该段的 Hessian 为
\[
 -\frac{\pi\sqrt{\det G}}2\sum_{w\ne0}\sigma_w w_iw_j
     \int_0^4 \frac{e^{-L/t}}{t^4}\coth(\beta t)\,dt.
\]
长热时 \(t\ge4\) 直接在动量格上微分。对 \(z=u+a\)、\(q=G^{-1}[z]\)、\(b=G^{-1}z\)，热迹的每项二阶微分为 \((4t^2 b_i b_j-2t G^{-1}_{ij}) e^{-tq}\)。程序按相同有理二次型分组合并系数，在 \([1/32,4]\) 和 \([4,512]\) 上对格点方框 \([-9,9]^2\) 的有限和用 Arb 复球积分包围。积分核的复延拓用 \(\coth(\beta t)=(1+e^{-2\beta t})/(1-e^{-2\beta t})\)，分母含零时返回非有限球交给积分器分割。矩阵计算使用有理数。

对每个条目，删去的部分按下列绝对误差计入。

1. 在短热时，\(G\succ I/2\)、\(\sqrt{\det G}<1\)、\(3<\pi<7/2\)、\(\beta>1/4\)。用 \(\coth(\beta t)\le8/t\)。在壳 \(r=\|w\|_\infty\ge1\) 有 \(8r\) 点，\(|w_iw_j|\le r^2\)，且 \(L>9r^2/2\)。将 \(e^{-L/t}\) 平分成两个因子，对其中一个积分得到 \(\int_0^\infty t^{-5}e^{-L/(2t)}dt=6(2/L)^4\)。保留另一因子在 \(0<t\le b\) 上的界。壳贡献小于 \(28r^{-5}e^{-9r^2/(4b)}\)，因为 \(112\cdot6(4/9)^4<28\)。因此遗漏的 \(t<1/32\) 段小于 \(28e^{-72}/(1-e^{-72})\)。在 \(t\le4\) 时，遗漏的 \(r\ge10\) 段小于 \(28e^{-225/4}/(1-e^{-45/4})\)，其中 \((10+k)^2\ge100+20k\)。
2. 在长热时，\(I/2\prec G^{-1}\prec2I\)。对未计算的壳 \(r=\|u\|_\infty\ge10\)，有 \(q\ge(r-1/2)^2/2\ge r^2/4\)，\(4|b_i b_j|\le 16\|z\|^2<36r^2\) 和 \(2|G^{-1}_{ij}|<4\)。另有 \(\coth(\beta t)\le2\)。故每壳在 \([4,\infty)\) 上的绝对积分小于 \(16r e^{-r^2}\)，由 \(8r\) 乘以 \((r^2/4+1/144)(4/r^2)e^{-r^2}\) 即得。外壳和小于 \(160e^{-100}/(1-e^{-20})^2\)。
3. 对保留的动量壳，按同一 \(q\) 合并的一阶幂系数和常数记为 \(A_q=\sum 4b_i b_j\) 和 \(B_q=\sum(-2G^{-1}_{ij})\)。所有 \(q>0\)。令 \(E=512\)，未积分的大热时段的绝对值至多为
\[
 \frac1{4\pi^2}\sum_q \left(\frac{|A_q|}{E}+\frac{|B_q|}{E^2}\right)
        \frac{e^{-Eq}}q .
\]
三项误差之和逐条目严格小于 \(10^{-20}\)。下面所有端点均为整数乘 \(10^{-10}\)，向外包围 Arb 积分和解析尾误差。

| 核角与条目 | 下端 | 上端 |
| --- | ---: | ---: |
| 三角 \((1/2,1/2)\) 的 \(D_{11}=D_{22}\) | 122112104 | 122112108 |
| 三角的 \(D_{12}\) | -28671005 | -28671001 |
| 三角的对称方向特征值 | 93441100 | 93441104 |
| 三角的反对称方向特征值 | 150783108 | 150783112 |
| 方形 \((0,1/2)\) 的 \(D_{22}\) | 82451776 | 82451780 |
| 方形 \((0,1/2)\) 的 \(\Gamma\) | -148489682 | -148489678 |
| 方形首角 \(1/2\) 的 \(D_{22}\) | 431193 | 431197 |
| 方形首角 \(1/2\) 的 \(\Gamma\) | -2652891294 | -2652891290 |

三角周期互换保持 \(G\) 和目标角色，故两条对角曲率相等。方核的整格反射 \(d_p\mapsto d_p,\ s=d_i+d_j\mapsto-d_p-s\) 保持 \(G\)。它在角色上作用为 \((a_1,a_2)\mapsto(a_1,-a_1-a_2)\)，交换 \((1/2,0)\) 与 \((1/2,1/2)\)。将 \(D\) 写作 \((D_{11},D_{12},D_{22})\)，另一点的条目由 \((D_{11}-2D_{12}+D_{22},D_{22}-D_{12},D_{22})\) 给出。因此末角曲率及 \(\Gamma=D_{11}-D_{12}^2/D_{22}\) 同时严格相等。方线只需两种 \(\Gamma\)。

## 15 个独立三角方向和 5 个末角方向

程序复用旧证书的整数读出。设 \(T\) 为 \(20\times24\) 三角读出，\(X\) 和 \(B\) 分别为五条方线的首角和末角读出。对六种赛程分别核对 \(\operatorname{rank}T=15\)、\(\ker T\subseteq\ker X\)，且 \(B|_{\ker T}\) 秩为 5。\(U\) 取自 \(T\) 的 RREF 枢轴列在 24 维坐标空间的对应单位向量。对位于四维共同平移商上的切向量，可以独立指定 \(z\in\mathbb R^{15}\) 和 \(y\in\mathbb R^5\)，令三角读出等于 \(TU z\)，末角读出等于 \(y\)。此时首角读出必为 \(x=XU z\)。

写 \(H_\triangle\) 为带十个相同 \(2\times2\) 三角 Hessian 分块的矩阵，总二次型为
\[
 z^{\mathsf T}
 \left(N (TU)^{\mathsf T}H_\triangle(TU)
     +(XU)^{\mathsf T}\operatorname{diag}(\Gamma_p)(XU)\right)z
 +\sum_p D_{p,22}\left(y_p+D_{p,12}x_p/D_{p,22}\right)^2 .
\]
这里 \(\Gamma_p\) 仅随缺席点的自旋位变动。自旋五位为 \(0,0,1,1,0\)。首角为零的三条线末角固定取 \(1/2\)，另外两条各可取 \(0\) 或 \(1/2\)。Smith 证书逐赛程核对两支离散提升，同一模板的两支有相同的角 Hessian。

对 \(N=24\)，将三角两个特征值和方线 \(\Gamma_p\) 分别换为各自的有理下端，所得矩阵按半正定序在真实的 15 维矩阵之下。六个下界矩阵逐个用有理对称消元，15 个枢轴均严格大于 \(1/10000\)。这是一组消元枢轴界，大小随选用的基而变。五个方线末角的平方系数均严格正，因此总 Hessian 在 20 维商上严格正定。

对 \(N=23\)，将上述矩阵中的特征值和 \(\Gamma_p\) 换为有理上端。用每个上界矩阵的首个负枢轴构造方向，把前 15 个坐标舍入到 \(1/10000\) 后重新核验负号。对每个末角模板再把 \(y_p=-D_{p,12}x_p/D_{p,22}\) 附近的值取成分母 \(10000\) 的有理数，按 \(D_{ij}\) 的有理端点及乘数符号给出完整二次型上界。24 个方向的上界均严格小于 \(-1/1000000\)。程序逐模板输出前 15 个坐标和五个末角坐标的分子。每个方向都由 \(B|_{\ker T}\) 的满射性实现，并适用于相应模板的两支提升。三角 Hessian 半正定，减少 \(N\) 只会继续降低这些方向的曲率，增加 \(N\) 则保持 \(N=24\) 的正定性。

## 模型边界与复算

阈值适用于固定形状和正 KK 尺度下的辅助角势。三角和方线共同使用六个中性 \(U(1)\) 联络，重数最小时共 \(10\cdot24+5=245\) 份中性复 Dirac 塔。保留原五塔及其质量、荷与规范流定义。将新增物种纳入整个场表的动力学时，还需重新计算量子形状应力、局部匹配项、尺度与引力方程，以及与原塔角势的联合竞争。上述 Hessian 判定涵盖给定的局部驻点，其他真空及真实零点的比较仍待定。[原场表边界与 Maxwell 应力][base]

冻结 RH 为第 39 章实际零点的临界线步骤提供依据。这里的整数格与矩阵证书属于有限算术，热核区间属于给定物理模型的分析输入。复算不读取零点数据或 RH 渐近估计。Omega 数学的证据口径同样适用，有限证书按其实际重放范围陈述。[Omega 数学][omega] · [冻结 RH][rh]

在本目录或复算 ZIP 的解包根目录使用 Python 3、python-flint 0.9.0 和 SymPy 1.14。程序输出有理端点、六个赛程的检查及 24 个下降向量。任何读出、包围或符号检查失败都会抛出异常并返回非零状态。

~~~sh
python3 -B ch39-square-lines-wilson-threshold.py
python3 -B -O ch39-square-lines-wilson-threshold.py
~~~

[base]: https://github.com/the-omega-institute/trureturing-experiments/blob/59f962024d0aa3b18ff6ba70dc9bdaed9674a200/experiments/ch39-omega-research/replay/ch39-square-lines-wilson-isolation.md
[triangle]: https://github.com/the-omega-institute/trureturing-experiments/blob/4be79c4a7b57e6589dad923893f87e4696713c17/experiments/ch39-omega-research/replay/ch39-neutral-short-line-half-character.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
