# 四维 \(A_4\) 有限内谱的相对真空与 Newton 系数细化

固定 [16cb3767 的标量模型][reference]。取 \(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)，使用同一四维光滑外部背景、同一极小曲率耦合、同一周期标量场表和同一内度量。相对系数取第 \(2\,852\,211\,511\) 枚实际正 ζ 零点的 Wilson 角对应系数减去第 \(1\,665\,780\,304\) 枚的对应系数。两个角按周计，分别为
\[
d_1\simeq-9.3379535539835912\times10^{-8},\qquad
d_2\simeq+9.3415232595477075\times10^{-8}.
\]
这两个有限算术输入由全临界带计重的端点计数和 Hardy \(Z\) 严格异号隔离，随后作 86 次严格二分。下文使用整个角区间，尤其有 \(0<|d_i|<9.35\times10^{-8}\) 及 \(|d_1|<|d_2|\)。[有限编号证书][zeros] · [《OMEGA MATH》的冻结 RH 引用][omega] · [冻结声明][rh]

令 \(e=(0,0,1,-1)\)、\(A=I_4+\mathbf1\mathbf1^{\mathsf T}\)、\(Q(x)=x^{\mathsf T}Ax\)。写 \(x_5=-\sum_{i=1}^4x_i\)，于是 \(Q(x)=\sum_{i=1}^5x_i^2\)。有限网格的每边有 \(L\) 个动量，\(n\in(\mathbb Z/L\mathbb Z)^4\)，取
\[
\varepsilon_L(n+\delta)=\left(\frac L\pi\right)^2
  \sum_{i=1}^5\sin^2\!\left(\frac{\pi(n+\delta)_i}{L}\right),
  \qquad \delta=q d e.
\]
每个复标量分量对所有 \(L^4\) 个模计数一次。取第五坐标为前四个的实际负和，正弦平方允许任意整数代表。该归一令固定动量的有限谱趋于 \(Q\)。有限与连续热迹的体质量因子均为 \(\exp(-z\beta_r^2)\)，其中 \(z=M^2t\)、\(\beta_r=m_r/M\)。

场表按 \((q_r,g_r,m_r/\mathrm{GeV})\) 排列，其中 \(q_r=6Y_r\)，\(g_r\) 是复分量数。七行是 \((1,60,10^9),(-4,27,10^9),(2,27,10^9),(-3,30,10^9),(6,9,10^9),(1,12,0),(-4,3,0)\)。有限热迹定义为
\[
K_{L,d}(z)=\sum_r g_r e^{-z\beta_r^2}\sum_{n\bmod L}
                e^{-z\varepsilon_L(n+q_rd e)},\qquad
\Delta K_L=K_{L,d_2}-K_{L,d_1}.
\]
\(K_{\infty,d}\) 用完整 \(n\in\mathbb Z^4\) 和 \(Q\)。在作用密度 \(V-HR/(16\pi)\) 的约定下，四维外部热核的体项为 \((4\pi t)^{-2}(1+t R/6)\)。对一个极小耦合复标量，一圈作用是 \(+\operatorname{Tr}\log\)；对两个角作差，得到
\[
\Delta V_L=-\frac{M^4}{16\pi^2}\int_0^\infty z^{-3}\Delta K_L(z)\,dz,\qquad
\Delta H_L=\frac{M^2}{6\pi}\int_0^\infty z^{-2}\Delta K_L(z)\,dz.
\]
\(\Delta H\) 的单位为 \(\mathrm{GeV}^2\)，\(\Delta V\) 的单位为 \(\mathrm{GeV}^4\)。\(H\) 取有效作用的局部线性 \(R\) 系数，\(V\) 取平坦外背景的密度。[四维行列式与曲率约定][reference]

**细化定理。** 上述相对积分在每个整数 \(L\ge3\) 绝对收敛。以 \(\Delta K_\infty\) 定义的相对积分也绝对收敛，等于 16cb3767 的完整 Ewald 值。对每个实数 \(0<\alpha<2\)，
\[
|\Delta V_L-\Delta V_\infty|\le C_{V,\alpha}L^{-\alpha},
\qquad
|\Delta H_L-\Delta H_\infty|\le C_{H,\alpha}L^{-\alpha}
\]
在充分大的整数 \(L\) 成立。常数依赖 \(\alpha\)、固定模型场表和角，以及相应的物理单位因子。

## 小时间的一致相对热迹界

先固定一行标量并省去共同的质量因子。对前四个相位 \(p_i\in[-\pi,\pi]\)，取 \(p_5=-\sum_{i=1}^4p_i\)。令
\[
F(p)=\sum_{i=1}^5(1-\cos p_i),\qquad
a=\frac{zL^2}{2\pi^2},\qquad f_a(p)=e^{-aF(p)}.
\]
此处 \(z\varepsilon_L(n+\delta)=aF(2\pi(n+\delta)/L)\)。用 \(\widehat f_a(k)=(2\pi)^{-4}\int_{[-\pi,\pi]^4} f_a(p)e^{-ik\cdot p}\,dp\)，四维有限 Poisson 求和给出
\[
\sum_{n\bmod L} f_a(2\pi(n+\delta)/L)
  = L^4\sum_{w\in\mathbb Z^4}\widehat f_a(Lw)e^{2\pi i w\cdot\delta}.
\]
对两个角作差，共同的 \(w=0\) 项精确消去。

当 \(a\ge1\)，前四个余弦项给 \(F(p)\ge2|p|^2/\pi^2\)。每个方向的 \(\partial_jF\) 为 \(O(|p|)\)，其余固定阶的导数有界。对 \(\partial_j^m f_a\) 作链式法展开，一项有 \(\ell\) 个 \(F\) 的导数因子，其中 \(r\) 个是一阶，总阶数 \(m\ge2\ell-r\)。该项由 \(C_m e^{-c a|p|^2}a^\ell |p|^r\) 控制。四维高斯积分界为 \(C_m a^{\ell-r/2-2}\le C_m a^{m/2-2}\)。所以 \(\|\partial_j^m f_a\|_1\le C_m a^{m/2-2}\)。对每个 \(w\ne0\) 沿 \(|w_j|=\|w\|_\infty\) 的坐标分部 \(m\) 次，周期边界项消去，得
\[
|\widehat f_a(Lw)|\le
  C_m (L\|w\|_\infty)^{-m}a^{m/2-2}.
\]
\(m>4\) 时可绝对求和。乘以 \(L^4\) 后，\(L\) 的幂完全相消，故差迹由 \(C_m z^{m/2-2}\) 控制。

当 \(a\le1\)，写 \(f_a=e^{-5a}\sum_{k\ge0}a^k B^k/k!\)，其中 \(B=\sum_{i=1}^5\cos p_i\)。\(B\) 的 Fourier 支撑为四个单位向量及 \((1,1,1,1)\) 的正负像。\(B^k\) 的支撑满足 \(\|u\|_\infty\le k\)。所以 \(k<L\) 的各项在两个角的网格和中相同。用 \(|B|\le5\) 得差迹的绝对界。对 \(a\le1\)，尾和的比值给出
\[
2L^4 e^{-5a}\sum_{k\ge L}\frac{(5a)^k}{k!}
 \le 2e^5 L^4\frac{5^L a^L}{L!}.
\]
最后一步用 \((L+h)!\ge L!\,h!\)。对任何整数 \(P\ge3\) 和 \(L\ge P\)，有 \(a^L\le a^P\)，且 \(\sup_{L\ge P}L^{4+2P}5^L/L!<\infty\)。取 \(m=2P+4\) 合并两段，乘回共同质量因子并按场表求和，有
\[
|\Delta K_L(z)|\le C_P z^P\qquad(0<z\le1,\ L\ge P).
\]
取 \(P=3\) 已足以证明有限端的紫外绝对收敛。对连续端，高斯 Poisson 恒等式给每行的差迹
\[
\frac{\pi^2}{\sqrt5\,z^2}\sum_{w\ne0}
 e^{-\pi^2 w^{\mathsf T}A^{-1}w/z}
 \bigl(e^{2\pi i w\cdot qd_2 e}-e^{2\pi i w\cdot qd_1 e}\bigr)
\]
再乘共同质量因子。因 \(w^{\mathsf T}A^{-1}w\ge |w|^2/5\)，可取出一个因子 \(e^{-\pi^2/(10z)}\)，其余高斯和在 \(0<z\le1\) 有界。故 \(|\Delta K_\infty(z)|\le C_P z^P\) 对每个 \(P\) 成立。[连续 Ewald 公式和尾界][reference]

## 单角细化误差与大时间尾

固定任一实际角及一行标量。在每个有限余类取唯一代表，使四个独立的实坐标 \(x_i=n_i+\delta_i\) 位于 \([-L/2,L/2)\)。置 \(j=\|n\|_\infty\)。每个 \(x_i\) 的绝对值至多常数倍 \(1+j\)，第五坐标同样如此。由 \(|\sin u|\le |u|\) 及 \(0\le u^2-\sin^2u\le C u^4\) 对所有实数 \(u\) 成立，
\[
0\le Q(x)-\varepsilon_L(x)\le C L^{-2}(1+j)^4 .
\]
\(j\ge1\) 时有 \(\max_{1\le i\le4}|x_i|\ge j-\|\delta\|_\infty\ge j/2\)。对四个居中坐标用 \(|\sin u|\ge 2|u|/\pi\)（\(|u|\le\pi/2\)），得 \(\varepsilon_L(x)\ge c j^2\)。同一下界也适用于所有连续的 \(j\ge1\) 模。\(j=0\) 是共同保留的模，\(\varepsilon_L(\delta)\ge 8(qd)^2/\pi^2>0\)，\(Q(\delta)=2(qd)^2\)。取七行和两角中的最小正隙，便有与 \(L\) 无关的红外指数界。所有体质量平方都非负。

用 \(|e^{-z\varepsilon_L}-e^{-zQ}|\le z(Q-\varepsilon_L)e^{-z\varepsilon_L}\) 比较保留项。\(j\ge1\) 的第 \(j\) 壳至多 \(64j^3+16j\) 项。于是 \(0<z\le1\) 上，保留项误差（含 \(j=0\)）至多 \(C L^{-2}\bigl(z+z\sum_{j\ge1} j^7 e^{-czj^2}\bigr)\le C L^{-2}z^{-3}\)。任何缺失的连续模有 \(j\ge L/2-\|\delta\|_\infty\ge L/3\)。用 \(1\le9j^2/L^2\)，这部分误差至多 \(CL^{-2}\sum_{j\ge1} j^5e^{-czj^2}\le CL^{-2}z^{-3}\)。两个高斯和界由积分比较得到，对 \(x\in[j-1,j]\) 用 \(j^k\le(x+1)^k\)、\(e^{-czj^2}\le e^{-czx^2}\)，再置 \(y=\sqrt z\,x\)。

在 \(z\ge1\) 上，对 \(j\ge1\) 的高斯因子用 \(e^{-czj^2}\le e^{-cz/2}e^{-cj^2/2}\)，对 \(j=0\) 用上面的固定正隙。故单角误差至多 \(CL^{-2}(1+z)e^{-\gamma z}\)，某个固定 \(\gamma>0\)。乘入共同质量和重数以后，这些误差界也适用于 \(\Delta K_L-\Delta K_\infty\)。上述正隙与壳和也直接给出各热迹在大时间端的指数衰减。

## 积分速率

对权 \(z^{-s}\)（\(s=3\) 对应真空能，\(s=2\) 对应 \(H\)），将绝对误差积分分在 \((0,\tau),[\tau,1],[1,\infty)\)。取任意整数 \(P\ge3\)、\(L\ge P\)，三段分别由小时间相对界、单角细化界和大时间界控制，合计
\[
C_P\bigl(\tau^{P-s+1}+L^{-2}\tau^{-s-2}+L^{-2}\bigr).
\]
取 \(\tau=L^{-2/(P+3)}\)。真空能的指数是 \(2-10/(P+3)\)，Newton 项的是 \(2-8/(P+3)\)。选 \(P\) 使较小的指数大于等于给定的 \(\alpha<2\)，即得两式。此处常数的存在来自导数、壳计数与固定正隙。下表对具体 \(L\) 的数值由区间运算逐档认证。

## 有限谱的物理量复算

每一行、每个 \(L\ge3\)，令 \(X_n=\beta^2+\varepsilon_L(n+qd_1 e)\)，\(Y_n=\beta^2+\varepsilon_L(n+qd_2 e)\)。两个谱都有 \(L^4\) 项。由于上述 \(B^k\) 的 Fourier 支撑，\(k=1,2\) 的网格和也与角无关。又 \(X_n,Y_n\) 都是对应 \(B\) 的仿射函数，所以 \(\sum_n(Y_n-X_n)=\sum_n(Y_n^2-X_n^2)=0\)。利用这两项消去，对相对积分分部并用
\(\int_0^\infty(e^{-xz}-e^{-yz})\,dz/z=\log(y/x)\)（\(x,y>0\)），得到
\[
\begin{aligned}
\Delta V_L
 &=\frac{M^4}{32\pi^2}\sum_r g_r\sum_n
       (Y_n^2\log Y_n-X_n^2\log X_n),\\
\Delta H_L
 &=\frac{M^2}{6\pi}\sum_r g_r\sum_n
       (Y_n\log Y_n-X_n\log X_n).
\end{aligned}
\]
这里 \(X_n,Y_n\) 是以 \(M^2\) 归一的无量纲平方质量。有限端无需 proper-time 积分截断。实现将三个未扭转相位按剩余类及排列重数合并，计回 \(L^4\) 项，检查正隙与两项谱矩的区间包含零。利用正弦差公式和 \(\log(1+(Y_n-X_n)/X_n)\) 直接传递小角差，再以 Arb 检查下表的严格端点。

| 每边格数 \(L\) | \(\Delta V_L\)（\(10^{49}\,\mathrm{GeV}^4\)） | \(\Delta H_L\)（\(10^{18}\,\mathrm{GeV}^2\)） |
| ---: | ---: | ---: |
| 3 | \((5.98983,5.98985)\) | \((-10.38942,-10.38940)\) |
| 4 | \((2.60577,2.60579)\) | \((-10.11424,-10.11422)\) |
| 6 | \((1.35140,1.35142)\) | \((-9.96721,-9.96719)\) |
| 12 | \((1.0710,1.0712)\) | \((-9.91907,-9.91904)\) |
| 完整连续塔 | \((1.0159715924356,1.0159715924360)\) | \((-9.907278950874,-9.907278950872)\) |

四档有限网格的 \(\Delta V_L\) 严格高于连续值，\(\Delta H_L\) 严格低于连续值，两种绝对误差在所列四档严格递减。\(L=12\) 的真空差约比连续值高 \(5.4\%\)，而 Newton 项差的绝对值约高 \(0.12\%\)。这四档的符号与误差分别由复算检查。[有限谱复算][replay] · [连续谱区间复算][ewald]

## 与统一问题的关系

冻结 RH 给出全局临界线结论，两枚编号及其角由有限算术证书独立固定。细化定理是给定 \(A_4\) 周期标量模型的书面证明。它将四维真空密度与线性曲率读数同时接到同一个完整 KK 极限。比较两枚候选的完整物理真空仍需要原五座 Dirac 塔在各自首钟联络下的共同基线、全部扇区的相互作用势和真空选择动力学。绝对 \(G\) 与 \(\Lambda\) 还需要微观裸引力项和共同减除条件。[完整物理问题][roadmap] · [原场表与两角匹配][zeros]

## 重放

使用 Python 3.12 和 python-flint 0.9.0，在本目录运行。有限程序复用连续证书模块的角隔离、场表与区间检查。第二条命令重新核验表中完整连续塔的 Ewald 区间。

~~~sh
python3 -B ch39-finite-grid-ewald-continuum-limit-relative-vacuum.py
python3 -B ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py
~~~

[replay]: ch39-finite-grid-ewald-continuum-limit-relative-vacuum.py
[ewald]: ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py
[reference]: https://github.com/the-omega-institute/trureturing-experiments/blob/16cb3767f67649a97cca525c431028bbaba2b290/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
