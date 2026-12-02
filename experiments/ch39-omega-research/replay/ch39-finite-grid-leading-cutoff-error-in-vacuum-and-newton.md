# 两枚实际 ζ 零点的有限格真空能与逆 Newton 首项误差

固定第 \(1665780304\) 与 \(2852211511\) 枚正非平凡 ζ 零点给出的 Wilson 角。沿用共同的四维背景、\(M=M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、168 个周期复标量分量、两档体质量和极小曲率耦合。将内动量换成五轴最近邻周期 \(A_4\) 格，\(L\) 是各轴的周期参数。以后一枚减前一枚定义 \(\Delta V_L,\Delta H_L\)，其中 \(H\) 是作用密度 \(V-HR/(16\pi)\) 中的逆 Newton 系数。下标 \(\infty\) 表示相同参数下的连续内格。对每个固定 \(\epsilon>0\)，
\[
\begin{aligned}
\Delta V_L&=\Delta V_\infty+C_V L^{-2}+O_\epsilon(L^{-4+\epsilon}),\\
\Delta H_L&=\Delta H_\infty+C_H L^{-2}+O_\epsilon(L^{-4+\epsilon}).
\end{aligned}
\]
[实际零点和场表][zeros] · [连续相对作用][continuous] · [有限色散][grid]

| 系数 | 严格区间 |
| --- | --- |
| \(C_V\) | \((7.10145840,7.10145842)\times10^{49}\,\mathrm{GeV}^4\) |
| \(C_H\) | \((-1.57946966,-1.57946964)\times10^{18}\,\mathrm{GeV}^2\) |
| \(C_V/(M^2 C_H)\) | \((-0.112403,-0.112402)\) |

所有充分大的整数 \(L\) 上，\(\Delta V_L\) 在连续值上方，\(\Delta H_L\) 在连续值下方。测量同一格上的两个偏差时，二者分别除以各自的首项系数，差为 \(O_\epsilon(L^{-4+\epsilon})\)。此处的渐近余项未给出符号开始成立的最小 \(L\)。[区间复算][replay]

## 色散和相对作用

记 \(e=(0,0,1,-1,0)\)，\(\delta=qd e\)，\(q=6Y\)，\(b=(m/M)^2\)。连续格 \(A_4=\{v\in\mathbb{Z}^5:\sum_i v_i=0\}\) 的四个自由坐标确定第五个。有限格取 \(\sum_i n_i=0\bmod L\) 的五个模 \(L\) 坐标。每行的无量纲色散为
\[
 \varepsilon_L(v,\delta)=\frac{L^2}{\pi^2}\sum_i\sin^2\frac{\pi(v_i+\delta_i)}L,\qquad
 \varepsilon_\infty(v,\delta)=Q[v+\delta]=\sum_i(v_i+\delta_i)^2.
\]
热迹 \(K_{L,\delta}(z)=\sum_v e^{-z\varepsilon_L(v,\delta)}\) 逐动量计重。写 \(\Delta\) 为两角之差，\(g_r\) 为各行的复分量数，\(z=M^2t\)。在同一外背景上，极小耦合复标量的高斯行列式及四维体热核 \((4\pi t)^{-2}(1+tR/6)\) 给出
\[
 \Delta V_L=-\frac{M^4}{16\pi^2}\int_0^\infty z^{-3}\sum_r g_r e^{-b_r z}\Delta K_{L,\delta_r}(z)\,dz,\qquad
 \Delta H_L=\frac{M^2}{6\pi}\int_0^\infty z^{-2}\sum_r g_r e^{-b_r z}\Delta K_{L,\delta_r}(z)\,dz .
\]
两角的各行质量和重数相同。两端角非零，且 \(|qd|<1/2\)，因而每行有正谱隙，包括 \(m=0\) 的两行。有限格的全积分以下取 \(L\ge3\)。[连续模型的曲率与复场归一][continuous]

令 \(S_4(y)=\sum_i y_i^4\)，\(F_\delta(z)=\sum_{v\in A_4} S_4(v+\delta)e^{-z Q[v+\delta]}\)。在连续近似中，首个色散修正是 \(-\pi^2 S_4/(3L^2)\)，热迹首项因此为 \(L^{-2}(\pi^2 z/3)F_\delta\)。下文的小热时估计允许逐项积分。记
\[
 T_a=\int_0^\infty z^{-a}\sum_r g_r e^{-b_rz}\Delta F_{\delta_r}(z)\,dz\qquad (a=1,2).
\]
于是 \(C_V=-M^4 T_2/48\)，\(C_H=\pi M^2 T_1/18\)。

## 小热时消去与积分余项

在 \(z\le L^{-2}\)，有限迹的 Taylor 矩可用五坐标上的模 \(L\) 投影检查。令 \(f_{L,z}(y)=\exp[-z(L/\pi)^2\sin^2(\pi y/L)]\)，是周期 \(L\) 的函数。投影只保留五个傅里叶编号 \(m_i\) 两两同余模 \(L\) 的项，迹因子为 \(L^4\)。扭转的相位为 \(e^{2\pi i qd(m_3-m_4)/L}\)。在第 \(k\) 个色散矩中，\(\sum_i|m_i|\le k\)，因为每个余弦因子只增加一个坐标的频数至多一格。只有 \(|m_3-m_4|\ge L\) 的项能在两角间留下差。因此前 \(L\) 个矩（从 \(k=0\) 到 \(L-1\)）相消。用 \(0\le\varepsilon_L\le cL^2\)、\(c=5/\pi^2\) 得
\[
 |\Delta K_L(z)|\le 2L^4 e^{c}(czL^2)^L/L! .
\]
对每个固定整数 \(p\ge0\) 和 \(L\ge p\)，右边是 \(O_p(z^p)\)，由 \(L^{4+2p}c^L/L!\) 有界可见。

在 \(L^{-2}\le z\le1\)，令 \(a=L\sqrt z\)、\(x=\sqrt z\,y\)。缩放后的指数 \(g(x)=(a/\pi)^2\sin^2(\pi x/a)\) 在 \(|x|\le a/2\) 上满足 \(g\ge4x^2/\pi^2\)、\(|g'|\le2|x|\)、\(|g^{(k)}|\le C_k\)（\(k\ge2\)、\(a\ge1\)）。故 \(e^{-g}\) 各固定阶导数的 \(L^1\) 范数一致有界。傅里叶分部积分的边界项由周期性相消，得到
\[
 |\widehat f_{L,z}(m)|\le \frac{C_N}{L\sqrt z}
           \left(1+\frac{|m|}{L\sqrt z}\right)^{-N}.
\]
令 \(m_i=r+Lw_i\)，公共余数 \(r\) 居中取 \(L\) 种。相位差要求 \(w_3\ne w_4\)，其中至少一个非零，从而对应 \(|w_i+r/L|\ge1/2\)。每个因子取两阶衰减以便对 \(w\in\mathbb Z^5\) 求和。在这个非零坐标上另取任意阶衰减，得到任意次幂的 \(\sqrt z\)。求和 \(r\) 后，连同迹因子 \(L^4\)，前因子为 \(O(z^{-5/2})\)。因此整个 \(0<z\le1\) 上 \(\Delta K_L=O_p(z^p)\)，对每个固定 \(p\) 和所有充分大的 \(L\) 一致。连续迹 \(\Delta K_\infty\) 和 \(z\Delta F\) 的同样估计来自下节的 Poisson 公式，零绕行精确相消，非零绕行有正间隙。

展开其余热时区间时，在前四坐标取居中余数，再取第五坐标为前四个的负和。令 \(j\) 为前四个提升的最大绝对值。对 \(j\ge1\)，其中一个坐标在扭转后距 \(L\mathbb Z\) 至少为 \(j-\eta\)，\(\eta=6(9.35\times10^{-8})\)。两色散各自下界 \(c_0 j^2\)，有限格用 \(\sin s\ge2s/\pi\) 于 \(0\le s\le\pi/2\)。五坐标均为 \(O(1+j)\)，故
\[
 |\varepsilon_L-Q|\le C L^{-2}(1+j)^4,\qquad
 \left|\varepsilon_L-Q+\frac{\pi^2 S_4}{3L^2}\right|\le C L^{-4}(1+j)^6 .
\]
指数的二阶 Taylor 余项以两色散的最小值作高斯衰减。每点的误差由
\[
 CL^{-4}\big[z(1+j)^6+z^2(1+j)^8\big]e^{-c_0 z j^2}
\]
控制。壳数至多 \(80j^3\)（\(j\ge1\)），故 \(L^{-2}\le z\le1\) 上求和为 \(O(L^{-4}z^{-4})\)。连续格漏掉的代表元满足 \(j\ge L/2\)。用 \(1\le(2j/L)^4\) 插入未展开项及四次插入项的漏和，分别得 \(O(L^{-4}z^{-4})\) 和 \(O(L^{-6}z^{-5})\)。后者在 \(z\ge L^{-2}\) 服从前者上界。对 \(z\ge1\)，正谱隙也覆盖 \(j=0\)，含热时多项式的积分余项为 \(O(L^{-4})\)。

取 \(p>2\)、\(\tau=L^{-4/(p+4)}\)。在 \(0<z<\tau\)，用一致小热时界，连同最强权 \(z^{-3}\) 的误差为 \(O(\tau^{p-2})\)。在 \(\tau<z<1\)，用展开界，积分误差为 \(O(L^{-4}\tau^{-6})\)。两项均为 \(O(L^{-4+24/(p+4)})\)。取足够大的固定 \(p\) 得到表前两式。这里的 \(L\) 渐近余项与下节数值系数的截断余项是两种独立的界。

## 四次插入项的 Poisson 公式与截断界

直格基本胞的体积为 \(\sqrt5\)。用 \(w=(w_1,w_2,w_3,w_4,0)\) 表示对偶格，\(p_i=w_i-\bar w\)，\(q_*=\sum_i p_i^2\)，\(c=\pi^2 q_*\)。连续 Poisson 和中的高斯因子为 \(\pi^2 e^{-c/z}/(\sqrt5\,z^2)\)。在零和超平面做傅里叶变换时，高斯各坐标的边际方差为 \(2/(5z)\)，频移后的均值为 \(-i\pi p_i/z\)。逐坐标取四阶矩再求和，给出因子
\[
 P_w(z)=\frac{\pi^4\sum_i p_i^4}{z^4}
         -\frac{12\pi^2 q_*}{5z^3}+\frac{12}{5z^2}.
\]
\(F_\delta\) 的对偶和逐项乘 \(P_w(z)\cos(2\pi qd(w_3-w_4))\)。两角间零绕行消去。以下在 \(z=\pi\) 切换求和。同一套尾界覆盖 \(T_1,T_2\)。

### 直格 \(z\ge\pi\)

逐行保留自由坐标 \(j=\max_{i\le4}|v_i|\le5\)。每项令 \(X=Q[v+\delta]+b>0\)。对 \(a=1\)，解析积分为 \(I_1=-\operatorname{Ei}(-\pi X)\)。对 \(a=2\)，积分为 \(I_2=e^{-\pi X}/\pi-XI_1\)。乘 \(S_4(v+\delta)\) 后作差。

第 \(j\) 壳最多 \(80j^3\) 点。对遗漏的 \(j\ge6\)，两角都有 \(X\ge0.99j^2>1\)、\(S_4\le[4(2j)^4+(4j)^4]=320j^4\)。因 \(z^{-a}\le1\)，每角每点的无权积分至多 \(e^{-0.99\pi j^2}\)。故一复分量的差积分尾的绝对值至多
\[
 51200\sum_{j\ge6}j^7 e^{-0.99\pi j^2}<4\times10^{-39}.
\]

### 对偶格 \(0<z<\pi\)

保留五坐标直径 \(j=\max(w_i)-\min(w_i)\le8\)。质量为零时，用
\[
 J_\ell(c)=\int_0^\pi z^{-\ell}e^{-c/z}\,dz
     =\frac{(\ell-2)!e^{-c/\pi}}{c^{\ell-1}}
         \sum_{k=0}^{\ell-2}\frac{(c/\pi)^k}{k!}.
\]
\(T_2\) 使用 \(\ell=8,7,6\)，\(T_1\) 使用 \(\ell=7,6,5\)。在这一段，质量因子 \(e^{-bz}\) 属于 \([e^{-b\pi},1]\)。各个正积分 \(J_\ell\) 分别乘这个区间，再按各自系数的符号相加。

将每个 \(w\) 同移至最小坐标为零，直径 \(j\ge1\) 的壳点数恰为 \((j+1)^5-2j^5+(j-1)^5=20j^3+10j\le30j^3\)。两个极端到均值的平方和至少 \(j^2/2\)。又因 \(|p_i|\le j\)，有 \(q_*\le5j^2\) 和 \(\sum_i p_i^4\le5j^4\)。在 \(J_\ell\) 中置 \(u=\pi/z\) 并用 \(u^{\ell-2}\le e^{(\ell-2)(u-1)}\)（\(u\ge1\)），当 \(j\ge9\) 时得
\[
 J_\ell(c)\le\frac{\pi^{1-\ell}e^{-c/\pi}}{c/\pi-(\ell-2)}
              \le e^{-\pi j^2/2}.
\]
余弦差至多 2。故一个复分量的遗漏差积分绝对值至多
\[
 \frac{60\pi^2}{\sqrt5}\left(5\pi^4+12\pi^2+\frac{12}{5}\right)
             \sum_{j\ge9}j^7e^{-\pi j^2/2}<10^{-43}.
\]
两条尾和均用首项和自首壳起递减的相邻项比上界。对从 \(j=n\) 开始的 \(j^7 e^{-A j^2}\)，比值上界是 \((1+1/n)^7 e^{-A(2n+1)}\)。代码将两尾分别认证，再按全部复分量计重，连同角盒和解析积分传播至物理单位。[区间复算][replay]

## 算术输入与统一问题

《OMEGA MATH》所引冻结 RH 给出经典 ζ 零点的全局临界线结论。本计算复用两枚实际编号的全临界带计数、Hardy 变号和有理高度二分，分离出的两枚零点各自简单，所得差钟盒进入区间证书。有限格误差来自上述书面估计与球算术。周期局部色散、场表、固定半径和极小曲率耦合是物理输入。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限零点证书][zeros]

共同减除下，这两个量都是固定外背景上的标量一圈相对系数。绝对 \(G,\Lambda\) 还需要裸引力项和减除条件。要比较两个完整真空，还需要两套首钟味联络在共同基线下的费米作用、相互作用势及角和半径的稳定性检验。[连续相对作用][continuous] · [全圆径向证书][radial]

## 复算

在此目录用 Python 3.12 与 python-flint 0.9.0 运行。入口核对相邻的实际零点脚本的固定 SHA-256，再重算计数、差钟盒、截断尾与严格区间。

~~~sh
python3 -B -O ch39-finite-grid-leading-cutoff-error-in-vacuum-and-newton.py
~~~

[replay]: ch39-finite-grid-leading-cutoff-error-in-vacuum-and-newton.py
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[grid]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-finite-scalar-grid-retains-two-zero-full-top-gauge-window.md
[continuous]: https://github.com/the-omega-institute/trureturing-experiments/blob/1af6cce848cc66de19429c0d2bf88d2547f73453/experiments/ch39-omega-research/replay/ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
