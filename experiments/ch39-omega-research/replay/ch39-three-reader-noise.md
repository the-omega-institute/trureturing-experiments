# 三次相同读头在 64 格上的可观测偏差

使用仓内 RH 定理，给定同一正零点序号后，三个读头按同一个条件分布独立采样。正零点高度 $\gamma_i$ 按重数计，令 $S_2=\sum_i\gamma_i^{-2}$，则序号权 $w_i=1/(S_2\gamma_i^2)$。在 RH 下，中心化 Hadamard 乘积给出 $\xi(1/2+t)/\xi(1/2)=\prod_i(1+t^2/\gamma_i^2)$，故程序所取二次 Taylor 系数与常数项之比恰为 $S_2=\xi''(1/2)/(2\xi(1/2))$。[RH 原声明](https://github.com/the-omega-institute/trureturing/blob/e38bec90e0cbaa89370ee5f6cd7dfa7c7a6dbf86/D5/S3/Zeros/GRH.lean#L18)

假设每只读头在 $M\ge3$ 个标签上均匀。记 $C_2$、$C_3$ 为前两个标签不同、前三个标签两两不同的概率。复制权 $\lambda$ 的目标制备满足 $D=(1-2/M)C_2-C_3=0$。两头已能匹配两个指定权重的完整 64 格表。若保持这张表精确，第三只读头的 $D$ 对 $\lambda=2/5$ 必超过 **0.05132**，对 $\lambda=4-\sqrt{66/5}$ 必超过 **0.03001**。若两头概率矩阵与目标的算子范数误差至多 $10^{-4}$，单头边缘仍均匀，两项下界分别为 **0.04302** 和 **0.02365**。[两头构造](ch39-sixty-four-copy-table.md) · [三头精确分界](ch39-three-common-readers.md)

**给定条件纯度时的锐差。** 对条件分布 $p$ 写 $u=\mathbf{1}/M$、$v=p-u$、$s=\|v\|^2/(1-1/M)$。逐行的二、三项全异概率是 $1-Q_2$、$1-3Q_2+2Q_3$，其中 $Q_k=\sum p_j^k$。直接展开得到
$$
D(p)\ \ge\ 2\alpha s(1-\sqrt{s})\ \ge\ \alpha s(1-s),\qquad \alpha=(M-1)(M-2)/M^2.
$$
第一步使用 $\sum v_j^3\le(M-2)\|v\|^3/\sqrt{M(M-1)}$。确实，在零和单位球面上最大化立方和时，拉格朗日方程让各坐标至多取两个值。令正值出现 $k$ 次，代入和与范数约束得到 $(M-2k)/\sqrt{Mk(M-k)}$，随 $k$ 递减。$k=1$ 达到上界。对每个 $s\in[0,1]$，概率向量 $u+\sqrt{s}(e_j-u)$ 达到第一步等号。第二步用 $2(1-\sqrt{s})\ge1-s$。零和球面上的极值允许任意实坐标，所给达到者都在单纯形内。

**完整两头表。** 写 $J_\lambda=uu^T+(\lambda/M)(I-\mathbf1\mathbf1^T/M)$，实际表 $J=\sum_iw_i p_i p_i^T$。若 $\|J-J_\lambda\|_{\mathrm{op}}\le\eta$，在零和子空间上实际协方差的方向方差不超过 $\lambda/M+\eta$，且由迹下界 $\bar s=\sum_i w_i s_i\ge\lambda-M\eta$。均值为零使去掉第 $i$ 个原子后其余行总和为 $-w_i v_i$。余下二阶矩至少为 $w_i^2v_iv_i^T/(1-w_i)$，故
$$
0\le s_i\le U_i=\min\{1,(\lambda+M\eta)(1/w_i-1)/(M-1)\}.
$$
令 $m_i=w_i s_i$、$c_i=1-\sqrt{U_i}$，则 $D\ge 2\alpha\sum_i m_i c_i$。取前 $d$ 枚使其后的 $U_i=1$，记尾质量 $T_d$。对每个乘子 $L\ge0$ 有
$$
D/(2\alpha)\ \ge\ L(\lambda-M\eta-T_d)-\sum_{i=1}^d w_i U_i (L-c_i)_+.
$$
这是由 $0\le m_i\le w_iU_i$、$\sum_{i\le d}m_i\ge\lambda-M\eta-T_d$ 逐项得出的证书。程序取各行的 $c_i$ 为候选，比较 Arb 区间。它只要求有限前缀，在首枚 $U_i=1$ 后的单重随序号不增。上界算子误差指归一化的联合概率矩阵，采样误差须另外计入。

**只标定总碰撞。** 若只知 $C_2$ 与目标值的误差至多 $\beta$，则 $|\bar s-\lambda|\le e=M\beta/(M-1)$。写 $z=\mathbb E s(1-s)$。把 $s_i\ge1/2$ 的行取其最大坐标对应的顶点，其余行取均匀。取顶点的总权 $B$ 满足 $|B-\bar s|\le2z$。任意格上的顶点权 $B_j$ 满足
$$
|B_j-B/M|\le\sqrt{2z}+2z.
$$
对于取均匀的行，坐标误差至多 $\|p-u\|\le\sqrt s$，由 Cauchy–Schwarz 其平均至多 $\sqrt{2z}$。对于取顶点的行，坐标误差至多 $1-\max p_j\le1-Q_2\le1-s$，这部分平均至多 $2z$。原边缘为均匀即给出所列界。

于是若 $w_d>(\lambda+e)/M+\sqrt{2z}+2(1+1/M)z$，前 $d$ 枚均无法取顶点，必有 $B\le T_d$，即 $z\ge(\lambda-e-T_d)/2$。解上述二次不等式即可按任意前缀给出 $z$ 的下界，取各前缀中最大者后再用 $D\ge\alpha z$。在两个三头首次失配格数 $26,32$ 处，仅精确标定 $C_2$ 即分别得到 $D>7.28\times10^{-10}$、$D>2.45\times10^{-8}$。在 64 格，对应的标量下界为 $3.94\times10^{-5}$、$1.67\times10^{-5}$。[区间重放](ch39-three-reader-noise.py)

这些下界比较指定的条件独立三次读数和三头共享分支全复制的目标制备。原四寄存器模型在共享分支上只复制首对，分别校正同一三头制备的两头表与三头观测是这里的实验前提。

在本仓的 replay 目录运行 `python3 ch39-three-reader-noise.py`。程序与 `ch39-three-common-readers.py` 共用已钉版的谱权输入，依赖 python-flint 0.9.0。
