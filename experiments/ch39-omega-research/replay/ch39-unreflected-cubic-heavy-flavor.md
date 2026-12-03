# 原十九点壳未反射三次导数的重味混合上界

固定正取向算术基、原磁输运和物理整数荷，双钟环面上处处有
\[
S=\sqrt{|V_{ub}|^2+|V_{cb}|^2}<0.00404.
\]
若先用两部门共用的任意概率测度平均质量矩阵，再取左奇异向量，则同一读数严格小于 \(0.00884\)。两界都低于原研究采用的 1 TeV 夸克参考下界 \(0.035\)。证据等级为固定有限模型内的书面证明及 Arb 外向舍入证书。[原夸克参考][reference] · [证书](ch39-unreflected-cubic-heavy-flavor.json)

## 固定作用和读数

取原图的 19 个站和 135 条无向边，删去极点 \((17,17,17)\) 的行列，保留原图度数。对有向边 \(j\to i\)，令 \((a,b;u,v)\) 为源码给出的整数数据。完整的电荷 \(q\) 输运为
\[
L_{q,ij}=\left(\frac{u+i\sqrt{3}\,v}{\sqrt{u^2+3v^2}}\right)^q U^{qa}V^{qb},
\qquad |U|=|V|=1.
\]
磁拉普拉斯 \(H_q\) 的对角是全图度数，非对角为 \(-L_{q,ij}\)，无边处为零。固定 \(R e_{(x,y,z)}=e_{(y,z,x)}\)、\(\omega=e^{2\pi i/3}\)，以 \(C\) 表示中性 11、17、19 三带上的全 \(\omega\) 投影。令 \(F\) 的列依次为归一后的 \(C(e_0-e_2),C(e_9-e_{10}),Ce_6\)。三条未归一轮廓可由 \(1,\omega^{-1},\omega^{-2}\) 沿 \(R\) 轨道生成，乘 \(1/3\) 即得投影向量。复算程序用整数对逐项检查它们在原中性拉普拉斯下的特征值和范数，保留投影种子的相位。[固定图源码][graph] · [投影构造][projector]

取 \(B=-15\operatorname{diag}(Ce_6)\) 和未反射三次导数
\[
M_q=F^T\big[(H_1^T)^2 B+H_1^T B H_q+B H_q^2\big]F,
\qquad q\in\{-4,2\}.
\]
这里的转置保留同站双线性。共享的正则左内积下，\(M_qM_q^*\) 的最大本征线投影记作 \(P_q\)。证书同时证明最大奇异值单纯。对任意单位代表 \(u_2\in\operatorname{ran}P_2\)，
\[
S=\|(I-P_{-4})u_2\|=\|P_2-P_{-4}\|_2.
\]
最后一个等式由两条线生成的二维子空间上的投影差本征值 \(\pm\sqrt{1-|\langle u_{-4},u_2\rangle|^2}\) 得出。因此轻味基和重线代表的相位均可自由选择。

## 用重列控制左奇异线

写 \(d_q=(M_q)_{33}\)，\(N_q=M_q/d_q\)，\(v_q=N_qe_3=(b_q,1)^T\)。以 \(L_q^{\rm light}\) 表示 \(N_q\) 的前两列，以 \(w_q\) 表示这两列的末行。定义
\[
D_q=L_q^{\rm light}-v_qw_q,\qquad
E_q=L_q^{\rm light}(L_q^{\rm light})^*,
\qquad N_qN_q^*=v_qv_q^*+E_q.
\]
分解 \(N_q=v_q(w_q,1)+(D_q,0)\) 给出 \(\sigma_2(N_q)\le\|D_q\|_2\)，同时 \(\sigma_1(N_q)\ge\|v_q\|\ge1\)。证书证明 \(d_q\ne0\) 且 \(\|D_q\|_F<1\)。

令 \(Q_q\) 为 \(v_q\) 的单位方向投影，\(P=I-Q_q\)，\(\hat v_q=v_q/\|v_q\|\)。因为 \(PL_q^{\rm light}=PD_q\)，有 \(\|PE_qP\|_2\le\|D_q\|_F^2\) 及 \(\|PE_q\hat v_q\|\le\|D_q\|_F\|L_q^{\rm light}\|_F\)。将最大本征值方程投影到 \(v_q^\perp\)，以 \(\lambda_1\ge1\) 下界化逆算子的分母，得到
\[
\|P_q-Q_q\|_2\le
\frac{\|D_q\|_F\|L_q^{\rm light}\|_F}{1-\|D_q\|_F^2}.
\]
两个归一化重列的末分量同为 1，所以 \(\|Q_2-Q_{-4}\|_2\le\|b_2-b_{-4}\|\)。将这个界和两个残差界相加即控制 \(S\)。

## 环面系数证书及共同平滑

程序先传播 \(F,H_qF,H_q^2F\) 的 Laurent 系数，再逐站收缩三项 \((H_1^kF)^TB(H_q^{2-k}F)\)。若 \(p=\sum c_{ab}U^aV^b\)，记 \(A(p)=\sum |c_{ab}|\)，则 \(|p|\le A(p)\) 且 \(|p|\ge |c_{00}|-A(p-c_{00})\)。程序用后式下界化 \(|d_q|\)，将前式逐项用于两个归一化残差。
\[
(D_q)_{ij}=\frac{(M_q)_{ij}d_q-(M_q)_{i3}(M_q)_{3j}}{d_q^2},
\qquad
(b_2-b_{-4})_i=\frac{(M_2)_{i3}d_{-4}-(M_{-4})_{i3}d_2}{d_2d_{-4}}.
\]
其中 \(D_q\) 的第三行严格为零。每个分子先按同幂相加，再取系数绝对值。平方根、复系数、绝对值和阈值比较均用外向舍入的 Arb 球。

对共同概率测度 \(\mu\)，令横线表示在双钟环面上取期望，在整个证明中以 \(\overline{M_q}\) 取代 \(M_q\)。每个线性界仍成立。计算乘积差时用恒等式
\[
\overline p\,\overline r=\overline{pr}-
\overline{(p-\overline p)(r-\overline r)}.
\]
Cauchy–Schwarz 和方差的最小二乘性质把后项的模上界化为 \(A(p-p_{00})A(r-r_{00})\)。比较两条重列时，将分子写成
\[
\big((M_2)_{i3}-(M_{-4})_{i3}\big)d_{-4}
 -(M_{-4})_{i3}(d_2-d_{-4}),
\]
取平均乘积时继续使用同一个 \(\mu\)。这保留了两个部门的共同相位依赖。

| 范围 | \(\|P_{-4}-Q_{-4}\|_2\) 上界 | \(\|P_2-Q_2\|_2\) 上界 | \(\|b_2-b_{-4}\|\) 上界 | \(S\) 严格上界 |
| --- | ---: | ---: | ---: | ---: |
| 整个双钟环面 | 0.001132 | 0.000788 | 0.002113 | 0.00404 |
| 质量矩阵的共同概率平均 | 0.003142 | 0.002196 | 0.003490 | 0.00884 |

两种范围内都有 \(|d_{-4}|>4825\)、\(|d_2|>4874\)。点态的 \(\|D_{-4}\|_F\)、\(\|D_2\|_F\) 分别小于 \(0.008511\)、\(0.007077\)，直接给出间隙。两条上界从证书中的严格有向比较得出。[复算程序](ch39-unreflected-cubic-heavy-flavor.py) · [机器证书](ch39-unreflected-cubic-heavy-flavor.json)

## 对原四问的范围

这排除 Q3 通过上述固定三次导数的实现。任一实际零点、任意实高度、任何仍落在双钟环面上的共同重定相和两个质量矩阵的共同非零整体尺度都在点态结论的范围内。共同正权平滑若在取奇异向量之前平均这两组质量矩阵，也在第二条上界的范围内。若改变边幅、改变左动能度量、在 \(H_q\) 层先平均再平方或加入其他词项，应对相应的新矩阵重新证明。要从同一作用回答 Q3，仍需推导能达到参考混合的质量与动能项，并由同一物理参数给出质量和混合读数。Q1、Q2、Q4 及四问的共同实现仍开放。

## 复算

从公开实验仓库根目录运行以下命令。需要 Python 3 和 python-flint，复算使用 python-flint 0.9.0。在加载图源码前，程序核对其固定 SHA-256。任一有向比较失败时以非零状态退出。

```sh
python3 experiments/ch39-omega-research/replay/ch39-unreflected-cubic-heavy-flavor.py
```

标准输出为 JSON，应与同目录证书一致。

[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[projector]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[reference]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-双时钟的三代手征环面.md#七点曲面上的双分量通量与三个局域耦合点
