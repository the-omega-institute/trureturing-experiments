# 自由第十三塔下的目标角闭格细筛

设 $x,y\in(\mathbb R/2\pi\mathbb Z)^2$。十二座塔取目标角 $x$，第十三座塔取任意参考角 $y$。沿用公开基线的五荷连续弧谱、纯规范两圈阶跃流、源值及闭参数窗 $w\in[-9/20,-2/5]$、$L\in[12\log 10,13\log 10]$。联合条件要求对某个 $y,w,L$ 有三支规范逆耦合相等，且 $x$ 处单位荷全磁核可逆、净指数为 $+3$。面积以目标双角环面的 Haar 概率计。[固定模型与原闭格覆盖](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-free-reference-chiral-gauge.md)

## 闭格上的投影必要条件

令 $A=(A_1,A_2,A_3)$ 为逆耦合，取三条方向 $u=(115,-333,218),(1,-1,0),(0,-1,1)$，并令 $g_*=(36,28,33)/1000$。设

$$
\begin{aligned}
W_{u,q} &= \frac{u b_q}{2\pi}+\frac{u B_q g_*}{8\pi^2},\\
S_u(z)&=\frac12\sum_q W_{u,q}\sum_{j=1}^9\log E_{q,j}(z).
\end{aligned}
$$

在每个参数盒检验全部 $585$ 个轻阈值位于 $(L-8,L)$ 且所有重阈值高于 $L$。对于末段时钟 $t\in[-8,0]$，每个第 $q$ 荷的开启时刻 $\tau$ 按 $\frac12\log E-\log32+s_q(w)$ 计算。记 $n_q(t)=\sum_\tau \mathbf 1_{t\ge\tau}$，$P_q(t)=\sum_\tau(t-\tau)_+$。从两圈方程逐项积分得到

$$
\begin{aligned}
uA(L) &=
C_u+12S_u(x)+S_u(y),\\
C_u &=
uA(0)-\frac{u b_{\rm SM}L}{2\pi}
+117\sum_q W_{u,q}(s_q(w)-\log32)+R_u.
\end{aligned}
$$

$R_u$ 包含首段标准模型两圈修正、末段标准模型两圈修正及 $-\sum_q\int_{-8}^0n_q(t)uB_q(g(t)-g_*)\,dt/(8\pi^2)$，其中 $g_i(t)=1/A_i(L+t)$。首段纯标准模型流用固定 Taylor 包围。以 $L$ 子窗的两个端点包围首段终值，三支导数在 $A_i>3$ 时的定号给出端点间的包围。末段的投影积分保留 $g-g_*$ 和物种矩阵的方向信息。对于角格 $X$，只要某一方向的 $S_u(X)$ 与 $(-C_u-S_u(\mathbb T^2))/12$ 外包围严格分离，便可排除相应参数盒内的一切参考角。三个方向共用同一个参数盒。[原补偿投影与谱界](ch39-gauge-density-projection-compensated.md) · [两圈方程](ch39-affine-scale-two-loop.py)

### 阈值持续时长与流的包围

若每个开启时刻属于闭区间 $[\tau^-,\tau^+]$，则早曲线取所有 $\tau^-$，晚曲线取所有 $\tau^+$。对每个时间步 $[a,b]$，函数 $(b-\tau)_+-(a-\tau)_+$ 随 $\tau$ 单调不增。故晚曲线在两端之差包围 $\int_a^b n_q(t)\,dt$ 的下端，早曲线给出上端。对任意步内时刻，$n_q$ 和 $P_q$ 分别由晚曲线在 $a$ 与早曲线在 $b$ 夹住。

将一圈贡献写成 $P_q(t)$ 的线性组合。每一步在已认证的两圈修正初值上加 $[-10\Delta t,10\Delta t]$，得到候选流管。程序逐步检验流管内三支 $A_i>3$ 且两圈修正各分量导数绝对值严格小于 $10$。连续性与该严格导数界阻止修正走出流管。每个阶跃的取值不影响积分。步末用持续时长包围重阈值两圈贡献，每步也以这些时长包围补偿投影。

### 在整个角格上包围谱

目标投影来自九阶离散厄米块的行列式四角插值，使用公开 Laurent 二阶导数界和逐秩 Schur 损失。参考投影用整张参考角环面上的 $256^2$ 闭格取包络。首遍流计算使用全环面逐秩阈值包围。再对含有候选的目标格组使用局部逐秩阈值。每个组是 $512$ 网格的 $8\times8$ 格闭方块，角半宽 $h=8\pi/512$。

若 $M$ 是变动边的 $6\times3$ 矩形块，$\eta$ 是球算术求出的边系数模上界，矩形块的行、列最大变动边数为 $d_r,d_c$，则全方块上与中心的差满足

$$
\|\Delta M\|_2\le\sqrt{d_r d_c}\eta |q|h.
$$

这是由 $|e^{iq\theta}-e^{iq\theta_0}|\le |q||\theta-\theta_0|$、行和列和范数界直接推出。厄米块的变动部分为 $\left(\begin{smallmatrix}0&\Delta M\\\Delta M^*&0\end{smallmatrix}\right)$，范数同样由右端包围。对按重数排序的中心特征值用 Weyl 界，再用原 Schur 界 $ (\lambda_j-0.00007)/1.001<E_{q,j}<\lambda_j$，与全环面逐秩界取交。所得阈值覆盖方块边界与内部。参考阈值始终采用全环面包围。[谱排序、Schur 误差与重层分隔](ch39-all-phase-light-tower-floor.md)

从 $8\times8$ 个闭参数盒开始四分，只在父盒尚相容时查子盒。两遍分别最多达到每坐标 $32$ 与 $64$ 等分，末八单位各作 $128$ 小步。重叠判断在 Arb 端点乘 $2^{30}$ 后，下端取整向下、上端取整向上。程序只删除与所有闭参数盒均分离的目标闭格。

## 面积与复算

局部谱遍从基线 $12{,}276$ 个闭格中严格排除 $200$ 个，保留 $12{,}076$ 个。被排除格的归一面积为 $25/32768$，因此联合条件的目标角面积至多 $3019/65536$（约 $4.60663\%$）。相对于基线 $3069/65536$，上界下降约 $1.63\%$。全环面逐秩阈值的首遍保留了全部旧格。将首遍扩至原来的十条投影方向，并把每个参数坐标细分至 $64$ 份，也保留了全部旧格。

| 全环面格集 | 格数 | 紧凑坐标 JSON 的 SHA-256 |
| --- | ---: | --- |
| 原覆盖 | 12,276 | `afe38f767b309bf5ce8c2b912e3abea852d2f047487b3683ea0cd962ad90abf6` |
| 本次排除 | 200 | `8f4c56c99ca78f45ec6d1c0ff7195a31f6809173831deeef38f1244bfc8ed538` |
| 本次保留 | 12,076 | `afafdfcb65db297cc719aa85832cf3ec2d618edc03ab8d839f552f51126daf20` |

同时反号 $x\mapsto-x$ 在 $512$ 网格上送 $(i,j)$ 到 $(511-i,511-j)$。目标谱和单位荷核在该操作下等谱，自由参考相位遍历整个环面。角格接缝与参数盒边界均被包围。闭格只在零面积网格线上相交，故每个全格记 $1/512^2$。同一个上界也适用于 $(x,y)$ 的乘积 Haar 概率，因为联合集合包含于剩余目标格与完整参考环面的乘积。[规范反号谱](ch39-joint-gauge-yukawa-rh-density.md) · [磁核反号谱](ch39-fifth-root-index-torus.md)

保留闭格仅通过外包围必要条件。其联合解的存在性和精确面积仍未知，主联络的四个原问题仍开放。计算独立于真实零点编号。

在本次工作区中运行以下命令。基线复算依赖公开提交 `01e1ccff6bb123a34067a87dbe833f62285148b9`。原始核验将 36 个依赖脚本与该提交的 Git 对象逐项对照。归档复算在输出结果前核对按文件名排序的 SHA-256 清单摘要，也可直接在复算包解压目录运行。复算使用 Python 3.12.13、NumPy 2.5.4 和 python-flint 0.9.0，球算术使用 160 位 Arb。

```sh
replay=.cache/ch39-experiments-public/experiments/ch39-omega-research/replay
cover=.cache/ch39-continuous-refinement-baseline.jsonl
python3 -B -u "$replay/ch39-free-reference-chiral-gauge.py" --part cover --size 512 --cells > "$cover"
python3 -B -u "$replay/ch39-continuous-target-gauge-refinement.py" "$cover"
```

末行 JSON 给出按字典序排列的剩余代表格、全格面积与哈希。坐标哈希以无空白的 UTF-8 JSON 坐标数组计算。被删除格可以由基线坐标减去剩余坐标重建。
