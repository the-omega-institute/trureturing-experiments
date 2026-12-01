# RH 下真实零点与平滑中点的逐号 Serre 几何误差

在经典 RH 这一明确的解析前提下，令 $\gamma_n$ 为按重数排列的全部正非平凡零点纵坐标，$g_n$ 为预先指定的平滑计数中点。固定循环 Serre 模型、阶二 theta 基和首钟，则每个充分大的编号均满足

$$
|\gamma_n-g_n|\le\frac{\pi/2+o(1)}{\log\log n}.
$$

相应的折叠相位、归一化行列式 $D$、原始行列式读数和可重建点间平方距离的逐号误差均为 $O(1/\log\log n)$。对预登记原始读数阈值 $2^{-20}$，两列按同一编号分类的分歧比例的上界为 $(0.41210799247406\ldots+o(1))/\log\log N$。从前 $N$ 枚中等权取样，两列几何读数的联合极限分布支撑在对角线上。原第 2–257 枚留出中严格认证的八处阈值翻转依然成立。

## 1. 绝对编号及 RH 输入

记 $\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi$，其中对数伽马在右半平面连续，正实轴取实值。令 $M(t)=1+\vartheta(t)/\pi$，在上升支取 $M(g_n)=n-1/2$。用 $N(t)=\#\{j:0<\gamma_j\le t\}$ 计全部正纵坐标，重数计入。零点纵坐标之外，Riemann–von Mangoldt 公式为 $N(t)=M(t)+S(t)$，$S(t)=\pi^{-1}\arg\zeta(1/2+it)$ 取从 2 沿水平线与垂线的标准连续辐角。Stirling 公式给

$$
M'(t)=\frac{\log(t/(2\pi))}{2\pi}+O(t^{-2}).
$$

无条件的 $S(t)=O(\log t)$ 与计数主项已给出 $\gamma_n,g_n\sim2\pi n/\log n$。这里进一步使用 Carneiro、Chandee、Milinovich 在 RH 下的定理 2，

$$
|S(t)|\le \frac14\frac{\log t}{\log\log t}
+O\left(\frac{\log t\log\log\log t}{(\log\log t)^2}\right).
\tag{1}
$$

该渐近界适用于所有充分大的非零点高度。源论文定理及已有逐号投影证明给出同样的编号约定。 [CCM，定理 2](https://doi.org/10.1007/s00208-012-0876-z) · [原文](https://arxiv.org/pdf/1309.1526v1) · [DLMF §5.11](https://dlmf.nist.gov/5.11) · [已有逐号 RH 包络](ch39-rh-capped-prime-grid.md)

在任意共同高度 $\gamma$ 写 $N_-=N(\gamma-)$、$N_+=N(\gamma)$。其所有编号均为 $N_-+1,\ldots,N_+$。对非零点高度从左右逼近，式 (1) 原样适用于 $S(\gamma-)$ 和 $S(\gamma+)$，且 $N_\pm=M(\gamma)+S(\gamma\pm)$。因此每一编号 $n$ 都有

$$
n-\tfrac12\in[N_-+\tfrac12,N_+-\tfrac12],\qquad
|M(\gamma)-(n-\tfrac12)|\le\max(|S(\gamma-)|,|S(\gamma+)|).
$$

取跳点的两个单侧值使多重零点所占的全部编号都受同一控制。只取跳点辐角的平均值无法给出这一结论。比较 $M(\gamma_n)$ 与 $M(g_n)$，由于两高度渐近等价，连接它们的整个闭段上有 $M'=(1+o(1))\log\gamma_n/(2\pi)$。中值定理遂给

$$
|\gamma_n-g_n|\le \frac{\pi/2+o(1)}{\log\log\gamma_n}
=\frac{\pi/2+o(1)}{\log\log n}.
\tag{2}
$$

系数来自 $(1/4)\cdot2\pi$，两个单侧值取最大值，不相加。严格量词为任给 $\epsilon>0$，存在 $n_0(\epsilon)$，对每个 $n\ge n_0$ 有 $|\gamma_n-g_n|\le(\pi/2+\epsilon)/\log\log n$。最优常数及足以用于指定有限编号的 $n_0$ 尚未确定。多重零点、跨越 Gram 胞、两个高度跨越任一截尾边界均包含在这一量词中。

## 2. 统一的相位及几何残差

沿用源秩五实验的度量 $G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5$，在循环 Serre 构造中固定反向复取向、主极化 $f=(0,1,-1,0,1,0)$ 和原五步 $v_i$。令

$$
a=\arccos(1-724/1734)-\arccos(1-244/1734),\qquad
v=\frac{a}{2\pi},\qquad
\tau(h)=\operatorname{dist}(vh,\mathbb Z)\in[0,1/2].
$$

在标记点 $t v_i$ 的四点阶二 theta 取值中，设 $D$ 为任一四点行列式除以半周期同一子式的值。原证书在整个半周期上证明 $D(0)=0$、$D(1/2)=1$、$D'>0$ 于 $(0,1/2)$，并通过反射扩展为偶的一周期函数。预登记读数 $R=\min_i|d_i|$ 满足 $R=A D$，其中共同标尺 $A\in(1.27864806111323477,1.27864806111323479)$。恢复的任意两点间最短平方距离为

$$
Y(\tau)=d^2(\tau)=\min(2\tau^2,2\tau^2-2\tau+4/5).
$$

第一支在 $[0,2/5]$，第二支在 $[2/5,1/2]$，各支在接点的值一致。固定主极化及度量时，合格相位的唯一截面恢复五点，故该读数也可从标记规范类重建。几何公式在退化相位有连续延拓。行列式的六阶零点使相位圆的退化集恰为整数周。 [固定源 b4268aef][rank-five] · [源复算][rank-five-py] · [固定实验树 c93ba236][tree] · [行列式反演 d94023006][inversion] · [距离重建 bdcbd7027][geometry]

距离到固定闭集的函数是 1-Lipschitz，因此对于任意实高度 $h,k$，

$$
|\tau(h)-\tau(k)|\le v|h-k|.
$$

此式自动处理整周接缝及半周期折点。$Y$ 两段的导数分别为 $4\tau$ 和 $4\tau-2$，故全局 Lipschitz 常数可取 $8/5$，且该常数在第一支逼近 $2/5$ 时达到上确界。

对 $D$，沿用已证明的 Fourier 乘积分解 $D=\prod_{m\in\{0,1,2,4\}}f_m$ 和各 Gaussian 和的四阶导数尾界。截断 $\max|n_i|\le8$ 后，其每行从零至四阶的遗漏模长都小于 $4.680\times10^{-27}$。本次使用相同的源周期矩阵与导数程序，在 85 个闭区间上直接重算

$$
D'(I)\subset D'(s)+(I-s)D''(I),\qquad
\sup_{[0,1/2]}|D'|<47/10,
$$

其中 $s$ 是每个区间的有理中点。初始等分半周期为 64 个长度 $1/128$ 的区间，未能判定所需严格上界的区间才二等分。区间覆盖包含两个端点，反射给出全相位圆的同一上界。认证的最大上端点小于 $4.699065$，故 $R$ 可取 Lipschitz 常数 $47A/10<6.01$。 [导数尾界与精确乘积分解][inversion] · [本次外向复算](ch39-rh-uniform-smooth-clock-geometry.py)

令 $L_n=\log\log n$，$c=a/4=\pi v/2$。式 (2) 逐号推出以下上界。

| 绝对残差 | RH 上界的领先系数（乘 $1/L_n$） |
| --- | ---: |
| $|\tau(\gamma_n)-\tau(g_n)|$ | $c=0.10302699811851\ldots$ |
| $|D(\tau(\gamma_n))-D(\tau(g_n))|$ | $47c/10=0.48422689115702\ldots$ |
| $|R(\tau(\gamma_n))-R(\tau(g_n))|$ | $47Ac/10=0.61915577551681\ldots$ |
| $|Y(\tau(\gamma_n))-Y(\tau(g_n))|$ | $8c/5=0.16484319698962\ldots$ |

每行意为残差至多（所列系数 $+o(1)$）$/L_n$。数值由 Arb 重算。若给定任意有限高度差的认证上界 $e$，无需渐近式，可用 $ve$ 与相应三个 Lipschitz 常数逐点传递。$D$ 和 $Y$ 的误差也可用原函数的取值范围 $[0,1]$ 与 $[0,8/25]$ 截断。

## 3. 联合对角分布

写 $s_n=\{vg_n\}$，$u_n=\{v\gamma_n\}$。已有平滑双钟矩形星差异度为 $O(1/\log N)$，取第一坐标即得 $s_n$ 的一维星差异度 $\Delta_N^*=O(1/\log N)$。这一估计从同一个首钟频率、代数转子界、单调平滑间距和分部求和得到，对区间的位置及端点统一。 [原有平滑中点差异度](ch39-joint-phase-disagreement-rate.md#平滑中点的矩形差异度)

令 $F(t)=(D(\operatorname{dist}(t,\mathbb Z)),Y(\operatorname{dist}(t,\mathbb Z)))$，即先将圆周相位 $t$ 折叠，再计算两项读数。对任意连续测试函数 $\Phi$，定义同编号经验平均

$$
\frac1N\sum_{n\le N}\Phi(F(u_n), F(s_n)).
$$

式 (2) 及上述 Lipschitz 界使 $|F(u_n)-F(s_n)|\to0$，且每个充分大的编号均成立。由紧域上一致连续性，平均可将第一项换成 $F(s_n)$，误差趋于零。平滑相位的一维等分布遂给精确极限

$$
\int_0^{1/2} 2\Phi\big((D(\tau),Y(\tau)),(D(\tau),Y(\tau))\big)\,d\tau.
\tag{3}
$$

这给出共同折叠相位驱动的联合对角分布。将 $D$ 换为 $R$ 亦成立。实际或平滑相位恰为零的编号占比均趋于零，所以对仅在合格相位定义的重建几何读数，剔除这类编号也不改极限。两种输入各自具有原反演分布中的同一边缘定律。式 (3) 强于两个边缘分布相同的结论。

## 4. 原始阈值的精确 crossing 带

令 $b=2^{-20}$，定义 $\sigma=R^{-1}(b)$，逆函数在 $[0,1/2]$ 上取。预登记用原始 $R$ 判定 $R<b$，相位判定精确等价于 $\tau<\sigma$。程序重算得

$$
0.02867090705589<\sigma<0.02867090705591,
\quad 0.00019891289935<R'(\sigma)<0.00019891289937.
$$

更宽的整个 $[0.02866,0.02869]$ 上，$0.000196<R'<0.000202$。 [原阈值预登记 ce287878][design] · [本次闭区间复算](ch39-rh-uniform-smooth-clock-geometry.py)

若同编号两相位的折叠距离至多 $r$ 周，阈值分类有分歧或恰触边界只可能发生在平滑相位满足 $|\tau(g_n)-\sigma|\le r$ 时。严格大于 $r$ 的相位余量保证两端及连接段同属阈值的一侧。此结论包括阈值等号、原相位整周接缝和折叠点。对任一 $0<\sigma<1/2$，圆周上该闭带的精确 Haar 测度是

$$
B(\sigma,r)=2\big(\min(1/2,\sigma+r)-\max(0,\sigma-r)\big).
\tag{4}
$$

带由至多两段圆周弧构成。只要 $r\le\min(\sigma,1/2-\sigma)$，其测度恰为 $4r$。这个系数对应只知扰动绝对值上界时可能跨越阈值的全部相位，除边界零测集外，每个这样的相位都有容许的移向另一侧的扰动。若另知有号且固定的相位位移，实际跨越带可以更小。这里未给具体点列赋予这种扰动条件，式 (4) 控制最坏可跨越区域。

对原始读数的绝对误差上界 $q$，同样可用单调逆像定义带 $R^{-1}(\max(0,b-q))\le\tau\le R^{-1}(\min(A,b+q))$，精确测度为两逆像端点之差的两倍。当 $q\downarrow0$ 时它等于 $4q/R'(\sigma)+o(q)$。若跨越所涉及的整段折叠相位位于上述导数小区间，在该段内传递原始读数误差只需局部常数 $0.000202$，反演误差可用 $1/0.000196$。统一相位带因直接使用式 (2)，无需把全局行列式 Lipschitz 常数再经局部逆函数放大。

设 $P_b(N)$ 为前 $N$ 枚编号中该二元阈值分类不同的比例。去掉 $n<\sqrt N$，由式 (2) 的全尾量词可一致取

$$
r_N=\frac{a/4+o(1)}{\log\log N},\qquad |\tau(\gamma_n)-\tau(g_n)|\le r_N.
$$

平滑相位对任意一个区间的计数比例与长度之差至多 $2\Delta_N^*$。闭端点可由单侧极限纳入同样的界。对至多两段的式 (4) 同时计数，得

$$
P_b(N)\le N^{-1/2}+B(\sigma,r_N)+O(1/\log N),\qquad
\limsup_{N\to\infty}(\log\log N)P_b(N)\le a=0.41210799247406\ldots .
\tag{5}
$$

同一上界也适用于将任一阈值等号计入例外的比例。该常数是由统一高度界与精确角带测度推导的上界，分歧比例本身的渐近首项尚未确定。证明只数平滑相位经过的确定性区间，对真实相位或两列偏移的独立性没有任何要求。

## 5. 缩小阈值与匹配精度

在零端源证书有 $D(\tau)=C\tau^6+O(\tau^8)$，$C\in(1356.2280136121,1356.2280136123)$，且对 $0\le\tau\le1/64$，$|D(\tau)/\tau^6-C|\le21000\tau^2$（在零点取连续延拓）。本次微分重算也给 $6000<D'(\tau)/\tau^5<10400$ 于 $0<\tau\le1/64$。所以对 $0\le x\le y\le1/64$ 有

$$
1000 A(y^6-x^6)\le R(y)-R(x)\le \frac{5200 A}{3}(y^6-x^6).
\tag{6}
$$

在共同的下降阈值 $b_N\downarrow0$ 上令 $\sigma_N=R^{-1}(b_N)$。由同一展开，

$$
\sigma_N=(b_N/(AC))^{1/6}(1+O(b_N^{1/3})).
$$

式 (4) 和式 (5) 的第一项对每个 $N$ 同一阈值仍一致成立，$B(\sigma_N,r_N)\le4r_N$。平滑侧的低读数比例为 $2\sigma_N+O(1/\log N)$。若要求它的相对误差及实际侧的相对分歧都趋于零，充分条件为

$$
r_N=o(\sigma_N),\qquad 1/\log N=o(\sigma_N).
\tag{7}
$$

在 RH 的统一逐号尺度上，$b_N(\log\log N)^6\to\infty$ 即满足 (7)。阈值下降得更快时，绝对分歧比例仍趋于零，但相对稀有事件的保证需另行证明。式 (4) 在 $\sigma_N<r_N$ 时自动将带截在零端。对每个编号单独选阈值时，逐号相位余量判据仍成立，式 (5) 的共同阈值计数比例须另行核对。

若两端跨越阈值且折叠相位差至多 $r_N$，两端相位都不超过 $\sigma_N+r_N$。当这一上界小于 $1/64$，式 (6) 或微分界给原始读数残差至多 $10400 A r_N(\sigma_N+r_N)^5$。在 $r_N=o(\sigma_N)$ 时，这一上界相对 $b_N$ 为 $O(r_N/\sigma_N)$。因此缩小阈值的数值评估应将认证的高度误差传递为相位误差 $v e_N=o(\sigma_N)$。若直接认证读数，以绝对误差 $q_N=o(b_N)$ 反演，式 (6) 给阈值附近的反演相位误差 $O(\sigma_N q_N/b_N)$。这些精度条件可用有理区间和单调性核验，无需假定跨阈值的两个相位独立。

## 6. 无 RH 的平均结论

此前的有序匹配证明对所有正纵坐标无条件地给出每个固定偶数 $p\ge2$ 的高度矩

$$
\frac1N\sum_{n\le N}|\gamma_n-g_n|^p\ll_p w_N^p,\qquad
w_N=\frac{\sqrt{\log\log N}}{\log N}.
$$

它用截断计数之间的绝对面积恒等式及 Selberg 型 $S(t)$ 矩估计，仍按重数编号。对几何残差可直接乘本篇给出的 Lipschitz 常数取相应矩。对任意 $r>0$，相位差超过 $r$ 的比例为 $O_p((v w_N/r)^p)$。余下可能跨越的编号都处在式 (4) 的闭带上，故

$$
P_{b}(N)\ll_p r+1/\log N+(w_N/r)^p.
$$

取 $r=w_N^{p/(p+1)}$，得到 $O_p(w_N^{p/(p+1)})$，特别地 $p=2$ 给 $O((\log\log N)^{1/3}/(\log N)^{2/3})$。这一绝对比例界也允许每个前缀使用同一变化阈值 $b_N$。若 $w_N^{p/(p+1)}=o(\sigma_N)$，同样可得相对稀有事件的保证。式 (3) 的联合分布极限也可无条件地从一阶平均高度差得到。这里 RH 增加的是对每个充分大编号的统一点态约束。无条件平均矩推出密度意义的约束，少数编号的最大位移仍待控制。 [原无条件矩和规范窗分歧率](ch39-actual-smooth-gauge-disagreement-rate.md) · [Selberg 型矩的来源，定理 5](https://arxiv.org/pdf/2010.10675)

## 7. 有限留出复算及范围

原预登记固定编号 2–257、相位规则、基底归一与原始阈值。复算沿用其严格编号护栏，逐枚核对二进高度格两端全临界带计数 $n-1,n$ 与 Hardy $Z$ 异号。平滑侧以 $2^{-128}$ 相邻格点对同一上升支的中点方程二分。每侧均将完整高度球传入首钟与五个四点子式，认证所有 512 个 $R$ 均严格为正。逐样本行证书的 SHA-256 与原评分的 `b32f3a138b314f2112a83392171998146fb0a98d3a8ab69a6db341d52e115cd0` 完全一致。 [原留出设计][design] · [原评分](ch39-cyclic-serre-zero-holdout-score.md)

| 原始读数相对阈值 | 平滑 $<$ | 平滑 $>$ |
| --- | ---: | ---: |
| 实际 $<$ | 10 | 4 |
| 实际 $>$ | 4 | 238 |

严格翻转编号为 $4,14,47,79,96,105,151,241$，程序用两侧折叠相位与认证的 $\sigma$ 直接复证每处都严格跨越。两边均无阈值等号和未决项。全批最大残差经逐行外向计算得到以下严格上界，分别对应高度、折叠相位、原始行列式及平方距离。

| 量 | 最大绝对残差的上界 |
| --- | ---: |
| 高度 | 0.9938431167233 |
| 折叠相位（周） | 0.06518520012438 |
| $R$ | 0.2989495013594 |
| $Y$ | 0.07055069763399 |

这些有限证据独立于全局 RH。$8/256=1/32$ 的实测分歧与式 (5) 的渐近上界相容，因为 CCM 渐近余项未提供用于这 256 枚的显式起算高度。六阶端点公式及本篇有限评分尚未推出所有充分大编号的严格阈值余量。它们也未提供对经典 RH 的独立证明。Serre 构造的连续荷三联络与源秩五阈值模型之间仍缺少从同一主联络导出的完整动力学。原书 §33.9 的规范阈值与电弱标度、相互作用手征三代、味结构与质子选择律、引力与暗能量均仍开放。 [书中四问][book] · [《Omega 统一》四问总账][omega]

## 复算

在本 replay 目录运行。程序以 SHA-256 核对复用的证书代码与所引文本，使用单线程 256 位 Arb，并重算全半周期导数覆盖、局部阈值逆像、格距离公式和留出逐行证书。

~~~sh
python3 -B ch39-rh-uniform-smooth-clock-geometry.py
~~~

本次执行退出码 0，标准错误为空。含末尾换行的 1973 字节标准输出 SHA-256 为 `ac425f9adaf3117d242100d147a18dbd2fc664f8de862e2e46f3664a6ea7fbbb`。 [复算程序](ch39-rh-uniform-smooth-clock-geometry.py)

[rank-five]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[rank-five-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[tree]: https://github.com/the-omega-institute/trureturing-experiments/tree/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research
[inversion]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94023006/experiments/ch39-omega-research/replay/ch39-cyclic-theta-readout-phase-inversion.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/bdcbd7027/experiments/ch39-omega-research/replay/ch39-cyclic-serre-reconstructible-zero-geometry.md
[design]: https://github.com/the-omega-institute/trureturing-experiments/blob/ce287878a0ed65d2c58a0c132e4850f34bd7571b/experiments/ch39-omega-research/replay/ch39-cyclic-serre-zero-holdout-design.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
