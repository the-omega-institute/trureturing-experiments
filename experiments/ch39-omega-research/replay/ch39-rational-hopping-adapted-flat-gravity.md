# 有理有限程 Bloch 味线与适配的平坦 Einstein–Maxwell 度规

存在一个九带、有限 Fourier 支撑的 Hermitian Bloch 哈密顿量，其每个跳跃矩阵的实部和虚部都为有理数。其唯一最低带的实际 Berry 联络，在同一有向四环面上与一个光滑平坦度规一起精确满足经典无源欧氏 Einstein–Maxwell 方程，且 $\Lambda=0$、$\langle c_1^2,[T^4]\rangle=6$。在原倒格坐标中，适配度规的系数必随位置变化。以下给出九带存在证明、全域有理误差门槛及任何有限带数下的常系数度规障碍。保证的带数范围为 $5\le N_{\min}\le9$。[公开九带光滑投影](https://github.com/the-omega-institute/trureturing-experiments/blob/0dd210e5012676f45aa00fcbf673c289b21a446b/experiments/ch39-omega-research/replay/ch39-minimum-berry-bands-flat-flavor-gravity.md) · [固定四环面场方程及原三带失败](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7e20df83720c5f8e30d754e6b6146a87576f0c/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md)

## 1. 常曲率输入与导数界

取 $x=(x_1,x_2,x_3,x_4)\bmod1$，体积取向为 $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$。记 $e_{ij}=dx_i\wedge dx_j$，采用 $\nabla=P\,d$、$\nabla^2=-iF$ 和 $[F/(2\pi)]=c_1$ 的约定。固定公开九带投影 $P_0=WW^*$，其中 $W=v_1(x_1,x_2)\otimes v_3(x_3,x_4)$。归一化三分量局部框满足
$$
 v_n(x+1,y)=e^{-2\pi i n y}v_n(x,y),\qquad
 v_n(x,y+1)=v_n(x,y),\qquad
 v_n^*dv_n=-2\pi i n x\,dy .
$$
因此 $P_0$ 光滑且周期，$F_0=2\pi(e_{12}+3e_{34})$。在公开构造的每个片内，两个活跃分量取相位 $e^{-2\pi i n k y}$，平方振幅的总和为 $1$，频数 $k$ 的加权和为 $x$。切换时保留共同分量的频数，并按 $\cos^2\theta,\sin^2\theta$ 混合两组权重。接缝两侧的频数整体相差 $1$，故上式的相位乘子保证投影光滑。这里直接使用该公开投影。[九带投影的切换表、接缝与可执行源码](https://github.com/the-omega-institute/trureturing-experiments/blob/0dd210e5012676f45aa00fcbf673c289b21a446b/experiments/ch39-omega-research/replay/ch39-minimum-berry-bands-flat-flavor-gravity.py)

取 $H_0=-P_0$，其最低特征值为 $-1$，其余八个为 $0$。以下范数均为矩阵算子范数，统一取全环面上确界。可取
$$
 M=326,\qquad \max_j\|\partial_{x_j}H_0\|_\infty\le M.
$$
公开切换表在基本区间的所有活跃仿射平方权重均至少为 $1/10$，其斜率的绝对值至多 $1$。单个平方根的导数绝对值小于 $2$，每一对的振幅向量导数范数小于 $3$。令 $\beta(t)=e^{-1/t}$（$t>0$），在 $t\le0$ 延拓为零。每个切换的 $\theta=(\pi/2)\beta(t)/(\beta(t)+\beta(1-t))$，其中 $t$ 将宽度 $1/10$ 的区间线性缩放为 $[0,1]$。对 $0\le t\le1$，$0\le\beta'\le4e^{-2}<1$，且 $\beta(t)+\beta(1-t)\ge e^{-2}>1/8$，故商的导数小于 $8$。这里可由指数级数得到 $2<e<11/4$，并用 $\pi<4$。所以 $|\partial_x\theta|<160$。合并共同分量前，将旧、新两对的振幅分别乘 $\cos\theta,\sin\theta$ 并拼为四分量向量。其导数范数小于 $160+3$。合并时以两个实振幅的欧氏范数替换它们，此操作不增加导数范数。于是 $\|\partial_xv_n\|\le163$。在基本区间的相位频数满足 $|k|\le2$，所以 $\|\partial_y v_n\|\le8|n|\cdot2\le48$。单位张量因子和 $\partial(WW^*)=(\partial W)W^*+W(\partial W)^*$ 给出 $M=2\cdot163$。接缝上的投影导数由光滑性取极限。

取输入余标架 $(dx_1,dx_2,dx_3,3dx_4)$，令 $g_0=dx_1^2+dx_2^2+dx_3^2+9dx_4^2$。$F_0/(2\pi)$ 在这组正定向正交余标架中的两个辛块均为 $1$，故 $\star_{g_0}F_0=F_0$。原坐标中的通量为 $(1,0,0,0,0,3)$，陈数是 $2\cdot1\cdot3=6$，单位荷普通自旋 Dirac 净指标是 $3$。

## 2. 全域有理带隙与曲率判据

给 Hermitian $H$ 及有理上界 $\varepsilon_0,\varepsilon_1\ge0$，满足
$$
 \|H-H_0\|_\infty\le\varepsilon_0,\qquad
 \max_j\|\partial_{x_j}(H-H_0)\|_\infty\le\varepsilon_1 .
$$
设 $H_s=H_0+s(H-H_0)$。若 $\varepsilon_0\le1/4$，Weyl 不等式给每个 $H_s$ 的最低带隙下界 $1-2\varepsilon_0\ge1/2$。用正向圆 $\Gamma=\{\lambda:|\lambda+1|=1/2\}$ 写秩一 Riesz 投影 $P_s=(2\pi i)^{-1}\oint_\Gamma R_s\,d\lambda$，其中 $R_s=(\lambda I-H_s)^{-1}$。在该圆上 $\|R_0\|\le2,\ \|R_s\|\le4,\ \|R_s-R_0\|\le8\varepsilon_0$。因此
$$
 \|P_s-P_0\|_\infty\le4\varepsilon_0,\qquad
 \max_j\|\partial_jP_s-\partial_jP_0\|_\infty
 \le D:=8\varepsilon_1+24M\varepsilon_0.
$$
第二式由 $\partial_j R_s=R_s(\partial_j H_s)R_s$ 得出。将差分为一项 $R_s(\partial_j(H_s-H_0))R_s$ 和两项各含一个 $R_s-R_0$ 的乘积。乘圆长除以 $2\pi$ 的因子 $1/2$，分别得到 $8\varepsilon_1$ 和 $\tfrac12\cdot8\varepsilon_0 M(4+2)$。

以 $F_{H_s,ij}=i\operatorname{tr}(P_s[\partial_iP_s,\partial_jP_s])$ 计算实际曲率。$P_s-P_0$ 的秩至多二，其迹范数至多 $2\|P_s-P_0\|$。$P_s$ 的迹范数为一。将曲率差拆为投影差与旧交换子、当前投影与交换子差，利用 $\|[A,B]\|\le2\|A\|\|B\|$，得到逐分量的有理上界
$$
 \max_{i<j}\|F_{H_s,ij}-F_{0,ij}\|_\infty
 \le C:=16M^2\varepsilon_0+4MD+2D^2 .
$$
取 $F_1=F_H$，另定义直线路径 $\omega_t=F_0+t(F_1-F_0)$。因 $2\pi>6$，$\omega_t/(2\pi)$ 的六个分量与 $(1,0,0,0,0,3)$ 相差至多 $r=C/6$。若依序把差写为 $(a,b,c,d,e,f)$，则其 Pfaffian 为 $(1+a)(3+f)-be+cd$，统一下界为 $3-4r-3r^2$。验收条件 $C<3$ 给出 $r<1/2$ 和正的 Pfaffian，因此所有 $\omega_t$ 都闭合、非退化且诱导原取向。$\varepsilon_0\le1/4$ 与 $C<3$ 是充分判据。

无需选择最优误差分配。任意 $M\ge0$ 可用
$$
 \varepsilon_0=\frac{1}{64(1+M)^2},\qquad
 \varepsilon_1=\frac{1}{64(1+M)}.
$$
代入得 $D=(8+32M)/(64(1+M)^2)\le1/(2(1+M))$，从而 $C\le 1/4+2+1/2=11/4$。此种子的显式预算是 $1/6843456$ 和 $1/20928$。给定有理有限 Fourier 扰动 $E(x)=\sum_m E_m e^{2\pi i m\cdot x}$，可先核对 $E_{-m}=E_m^*$。各行对全部列和频数累加 $|\Re (E_m)_{ij}|+|\Im (E_m)_{ij}|$，最大行给 $\|E\|_\infty$ 上界。每个被加项再乘 $8|m_j|$，得到第 $j$ 方向导数的同类界。这是 Hermitian 矩阵的行和范数界，亦适用于导数。若参考近似已有全域误差上界，可直接把这组有理预算相加。取样只能检验样点。[有理算术复算](ch39-rational-hopping-adapted-flat-gravity.py)

## 3. 取得有理有限程哈密顿量

光滑周期矩阵 $H_0$ 的 Fourier 系数按超多项式速度衰减。例如对每项用 $(1-\Delta)^4$ 分部积分，给出 $O((1+|m|^2)^{-4})$。在四维中，即使乘一个 $|m|$，所得主控仍绝对可和，所以对称有限截断在 $C^1$ 中收敛至 $H_0$。固定一个使截断误差各自低于预算一半的盒 $|m_j|\le K$。逐项将保留的实部、虚部有理化，同时保持 $H_{-m}=H_m^*$，零频保持 Hermitian。若每个保留条目的实部、虚部误差绝对值之和至多 $\rho$，则有理化的矩阵误差至多 $9(2K+1)^4\rho$，一阶误差至多 $8K$ 乘这个量。取足够小的正有理 $\rho$ 使两项分别低于剩余预算。

于是某个九阶有理有限 Fourier 矩阵 $H$ 严格满足第 2 节的判据。其非零通量保证至少有一个非零频的跳跃矩阵，因为仅零频的哈密顿量会给出常投影和零曲率。这里的有限程指原倒格坐标的有限 Laurent 支撑。这一证明给出有限截断存在性和显式验收预算，具体截断阶 $K$ 和九阶跳跃矩阵系数仍待求取。谱投影由有限矩阵的孤立最低带求得，可以有无穷 Fourier 支撑。

## 4. Chern–Simons 原函数与同一个 Moser 微分同胚

带隙给出光滑线丛 $\widetilde B=\operatorname{im}P_s$，定义于 $T^4\times[0,1]$。两个端点的线丛经此同伦具有同一整陈类。取其真实投影联络的实曲率
$$
 \mathcal F=i\operatorname{tr}(P_s\,dP_s\wedge dP_s)
            =F_{H_s}+ds\wedge b_s,\qquad
 b_s(v)=i\operatorname{tr}\bigl(P_s[\partial_sP_s,\partial_vP_s]\bigr).
$$
这里 $d$ 同时作用于环面方向及 $s$。线丛曲率闭合给出 $\partial_s F_{H_s}=d_x b_s$。故 Chern–Simons 跨越一形式 $\alpha=\int_0^1 b_s\,ds$ 满足 $d_x\alpha=F_1-F_0$。$b_s$ 由全局投影写出，无需选全局本征矢量。

在第 2 节已证明辛性的同一条直线路径 $\omega_t$ 上，解 $\iota_{X_t}\omega_t=-\alpha$。其光滑实向量场在紧环面上有定义至 $t=1$ 的流 $\phi_t$，且 $\phi_0=\mathrm{id}$。Cartan 公式给出
$$
 \frac{d}{dt}(\phi_t^*\omega_t)
 =\phi_t^*(d\alpha+d\iota_{X_t}\omega_t)=0,
 \qquad \phi_1^* F_1=F_0.
$$
令 $\psi=\phi_1^{-1}$，把度规定为 $g_1=\psi^*g_0$。在原坐标中，$\psi$ 可提升为 $x$ 加周期位移，故
$$
 (g_1)_{ij}(x)=\sum_{a=1}^4L_a^2
 \,\partial_i\psi_a(x)\,\partial_j\psi_a(x),\qquad L=(1,1,1,3).
$$
适配余标架是 $(d\psi_1,d\psi_2,d\psi_3,3d\psi_4)$。$\phi_1$ 保持取向，Hodge 星随度规自然拉回。从 $F_1=\psi^*F_0$ 得 $\star_{g_1}F_1=F_1$、$dF_1=0$ 和 $d\star_{g_1}F_1=0$。$g_1$ 局部等距于 $g_0$，所以 $\operatorname{Ric}(g_1)=0$。四维正定签名下自对偶二形式的 Maxwell 应力恒为零。在正交余标架中若 $F=u(\theta^{12}+\theta^{34})$，则 $F_{\mu\rho}F_\nu{}^\rho=u^2g_{\mu\nu}$ 且 $F_{\rho\sigma}F^{\rho\sigma}=4u^2$。故
$$
 \operatorname{Ric}_{g_1}-\tfrac12 R_{g_1}g_1+\Lambda g_1
 =\kappa\bigl(F_{1,\mu\rho}F_{1,\nu}{}^\rho-\tfrac14g_{1,\mu\nu}F_{1,\rho\sigma}F_1^{\rho\sigma}\bigr)
$$
在 $\Lambda=0$ 和任意 $\kappa>0$ 时逐点成立。方程中的联络是 $H$ 谱线的 $P_1d$。$\alpha$ 用于流方程，联络和原倒格坐标中的跳跃矩阵均取自第 3 节的同一个 $H$。同曲率联络的平坦和乐自由度不进入这些经典场方程。

## 5. 为什么原倒格坐标的常系数度规失败

公开的零宇宙常数分类要求 $F$ 在平坦度规下平行且自对偶。对于任意给定的原坐标常 Gram 矩阵，Maxwell 方程使 $F$ 成为调和二形式。由平坦 Bochner 公式知 $F$ 平行，所以其系数为常数。以下代数论证排除有限 Laurent 哈密顿量孤立谱线的任意非零常系数曲率。它适用于任意复系数的有限 Hermitian Fourier 矩阵。

写 $w_j=e^{2\pi i x_j}$、$K=\mathbb C(w_1,\dots,w_4)$。在一个实环面点附近，简单本征值 $\lambda$ 延拓为代数解析芽，$L=K(\lambda)$ 是有限可分扩张。秩一投影在芽上由
$$
 P=\frac{\operatorname{adj}(\lambda I-H)}{\partial_\lambda\det(\lambda I-H)}
$$
给出，故其条目属于 $L$。在实环面上这就是正交谱投影。选一列非零的代数框 $s$ 并写 $P=s\,\ell$，其中 $\ell$ 为 $L$ 上的行，$\ell s=1$。在这个框中投影联络的系数是一形式 $\ell\,ds$，曲率为 $d(\ell\,ds)$。因此其实曲率公式 $F=i\,d(\ell\,ds)$ 在代数微分形式域上成立。若实环面上的 $F$ 是常系数，则由解析芽唯一性
$$
 F=\sum_{i<j}\gamma_{ij}\frac{dw_i}{w_i}\wedge\frac{dw_j}{w_j}\quad\text{于 }\Omega^2_{L/\mathbb C},
$$
其中 $\gamma_{ij}=F_{ij}/(2\pi i)^2$。唯一性可在局部复化的 $x_j$ 中逐个变量使用一元恒等定理。

对上式用归一化的域迹 $[L:K]^{-1}\operatorname{Tr}_{L/K}$。导数与迹可交换，因为特征零的代数扩张上导数唯一延拓，因而与取正规闭包中的各嵌入可交换。右边定义于 $K$，归一化迹保持它。由此得到一条 $K$ 上的有理一形式 $a$，使 $da=\sum\gamma_{ij}\,dw_i/w_i\wedge dw_j/w_j$。但 $da$ 的 $ij$ 系数为 $\partial_i a_j-\partial_j a_i$。把其余变量当参数，在 $w_i,w_j$ 依次取形式 Laurent 留数。对第一项先在 $w_i$ 取留数，结果是零，因为 Laurent 级数的导数无 $w_i^{-1}$ 项。对第二项，$\partial_j$ 可穿过在 $w_i$ 的留数，接着在 $w_j$ 的留数仍为零。常对数二形式则在此双留数读出 $\gamma_{ij}$，故每个 $\gamma_{ij}=0$。目标陈数为六，排除零曲率。于是对原坐标中的任何常 Gram 矩阵，任何带数的有限程孤立味线都无法给出该解。第 4 节的适配度规属于平坦度规，但在原坐标中无法有常系数。

另一个下界允许改变度规。固定公开结果表明零宇宙常数方程在 $T^4$ 上仍迫使非零曲率处处辛。秩一投影的射影映射拉回 Fubini–Study 形式为 $\pm F$，故须为辛浸入。$N\le2$ 维数不足。$N=3$ 时紧同维浸入应成为到单连通 $\mathbb{CP}^2$ 的覆盖，与 $T^4$ 的基本群矛盾。$N=4$ 的辛法丛为复线，而源切丛按平行辛结构是复平凡丛，故拉回射影切丛的二阶陈数应为零。Euler 正合列给出的实际数值为 $\binom42\cdot6=36$。因此下界为五。这里用九带公开构造给出上界，五至八带的可达性在此证明中未判定。[四带下界的公开证明](https://github.com/the-omega-institute/trureturing-experiments/blob/0dd210e5012676f45aa00fcbf673c289b21a446b/experiments/ch39-omega-research/replay/ch39-minimum-berry-bands-flat-flavor-gravity.md)

## 6. 模型范围与精确复算

三代在这里指所选味线的普通自旋扭曲 Dirac 净指标。陈类、九带种子、逼近矩阵和输入度规均为构造中的选择。允许的逼近矩阵有余量，输入自对偶平坦度规也有形状与整体尺度自由度。整个结论只约束经典欧氏无源单场模型。原算术背景尚未给出同一个 $H$ 与 $g_1$ 的选择规则、排除成对镜像零模的相互作用动力学、洛伦兹自旋二传播、Newton 绝对归一化或辐射稳定的微正暗能量。第 39 章统一四问保持开放。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/de4ebfbe057dfee2ae8f5de6c23b3a539e0b8219/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在本目录运行以下命令。[复算源码](ch39-rational-hopping-adapted-flat-gravity.py)

~~~sh
python3 -B ch39-rational-hopping-adapted-flat-gravity.py
python3 -B ch39-rational-hopping-adapted-flat-gravity.py --bounds 326 1/6843456 1/20928
~~~

默认入口用标准库分数验证有理预算、四维 Pfaffian 的 $64$ 个盒角、余标架与陈数。脚本用互为伴随的两项有理 Fourier 系数计算附加误差，并检验缺失伴随项、带隙范围与严格曲率门槛的边界用例。Pfaffian 在归一化半宽 $1/2$ 的盒上的最小值为 $3/4$，第 2 节通用下界在这里给出 $1/4$。给定三个有理全域上界时，充分判据成立返回 $0$，门槛拒绝返回 $1$，输入无效返回 $2$。两次默认运行均退出 $0$，标准错误为空，标准输出逐字节相同。有限 Fourier 逼近、域迹及 Moser 流的结论由书面论证给出。

| 内容 | SHA-256 |
| --- | --- |
| 固定研究 README | 9bdb54c762084390e4270771a1719866f84a440ebb24ca46110c8ba2de9450ca |
| 固定公开九带证书 Markdown | 86967242f201c3ffba548398071fd879f86475eb9c2a904dee3376d486f10321 |
| 固定公开九带证书 Python | 1ac7dca1e4a4c74b2f529bd9b7473eef40fa3b55c65842b3cc8ef9f3ed01c77a |
| 固定公开九带证书标准输出 | 91880fa3f6f94644000018cb17b1d838d8fc8ba02e32dbdbca919afaa6b62452 |
| 固定四环面场方程证书 Markdown | 43c0bc590b49c29ad17c2276216de97e1eebb84478186a9a9cccabd128340b9a |
| 固定四环面场方程证书 Python | b6d82e3d0a19272d6d699cc2a149fac171e50ce99bc40b4b7631709776e33c45 |
| 固定四环面场方程证书标准输出 | 9cb8fcab860e9119b22a780b16eb539c69157fd0008e9ed30e3619ff95d2b093 |
| 本文复算 Python | bf5e247154ecd0862accf8ee0f744e772d578b4cc240a31a1c39a18a6a684ea6 |
| 本文默认入口标准输出，含末尾换行 | 0c4966ea623f5ae1eaf08254c55ef1721b7a4bc60c69bf1120846e7c9f7db69c |
