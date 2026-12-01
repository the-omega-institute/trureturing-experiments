# 平坦边界扭转下重弱双重态 Dirac 算子族的指标障碍

取同一个光滑自旋四环面 $X=T^4$，单位 $X$ 荷线 $B$ 的第一陈类为 $z=e_{12}+3e_{34}$。在固定轻谱、由费米子抵消混合 $SU(2)^2U(1)_X$ 反常、重弱双重态按标准模型表象矢量配对且与轻态分开的模型中，任意光滑 Yukawa 质量剖面都使整个重双重态 Dirac 算子族在至少一个平坦边界扭转处失去可逆性。即使普通指标为零，这个结论仍由双环面上的指标第一陈类 $72\hat e_{12}+24\hat e_{34}$ 强制。固定证书的逐点质量障碍发生在 $X$ 上。本结论的奇异参数在 $\widehat X$ 上，其判定包含动能。[固定逐点质量证书](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

## 手征符号与共同扭转

沿用固定证书的 $G=S(U(3)\times U(2))$。每个无色弱双重态扇区取 $m=|6Y|>0$，且 $m\equiv3\bmod 6$。正超荷双重态的秩二标准模型丛记作 $U_m=W\otimes(\det W)^{(m-3)/6}$。两份全左手场表的味荷分别为 $x_{mi},y_{mj}$，各有 $N_m$ 项。把负超荷块共轭为物理右手场后，左右物理丛为
$$
E_m=U_m\otimes\bigoplus_i B^{x_{mi}},\qquad
F_m=U_m\otimes\bigoplus_j B^{-y_{mj}}.
$$
未共轭的负超荷左手块携带 $U_m^\vee$ 和 $B^{y_{mj}}$。质量剖面 $M_m:E_m\to F_m$ 的味条目截面属于 $B^{-x_{mi}-y_{mj}}$。全弱丛行列式属于 $\det F_m\otimes(\det E_m)^*\cong B^{-2s_m}$，其中 $s_m=\sum_i x_{mi}+\sum_j y_{mj}$。每味一次的旧行列式属于 $B^{-s_m}$。

固定任意自旋结构与光滑度规，并以 $\operatorname{ind}D^+_V=\langle\widehat A\,\operatorname{ch}V,[X]\rangle$ 规定正手征。对 $\theta\in\widehat X=\operatorname{Hom}(\pi_1 X,U(1))$，令 $E_\theta=E_m\otimes P_\theta,\ F_\theta=F_m\otimes P_\theta$。$P_\theta$ 同时乘在两个物理丛上，使 $M_\theta=M_m\otimes1$ 仍是全局映射。在全左手记账中，这对应正、负超荷两块分别用 $P_\theta,P_\theta^\vee$。带动能与质量的算子取
$$
\begin{split}
D^+_{m,\theta}:\
 H^1(S^+\otimes E_\theta\oplus S^-\otimes F_\theta)
 &\longrightarrow L^2(S^-\otimes E_\theta\oplus S^+\otimes F_\theta),\\
D^+_{m,\theta}
 &=
 \begin{pmatrix}
 \slashed D^+_{E_\theta} & 1_{S^-}\otimes M_\theta^\dagger\\
 1_{S^+}\otimes M_\theta & \slashed D^-_{F_\theta}
 \end{pmatrix}.
\end{split}
$$
可用整旋量 $\slashed D$ 反自伴的欧氏约定，此时 $\slashed D^-_V=-(\slashed D^+_V)^\dagger$。改动动能的相位约定不改变这里的符号类。完整分次自伴算子可写为 $\mathcal D_{m,\theta}=\left(\begin{smallmatrix}0&(D^+_{m,\theta})^\dagger\\D^+_{m,\theta}&0\end{smallmatrix}\right)$，其零模来自 $D^+_{m,\theta}$ 的核与余核。

质量剖面在紧 $X$ 上给出 $H^1\to L^2$ 的紧扰动。把质量连续乘以 $t\in[0,1]$，主符号保持为正手征 $E_\theta$ 与负手征 $F_\theta$ 的直和。整个同伦都是 Fredholm 族。允许任意光滑的扭转依赖零阶项，只要它们在 $\widehat X$ 上按丛变换律拼接。指标因此等于两个正手征指标之差，对光滑联络或度规的连续变形也稳定。

## Poincaré 线与指标计算

取 $e_i=dx_i,\ \hat e_i=d\theta_i$，$x_i,\theta_i\in\mathbb R/\mathbb Z$，原环面与双环面分别以 $e_{1234},\hat e_{1234}$ 定向，各单位体积类积分为 $+1$。积空间先排 $e$ 再排 $\hat e$。$P$ 在 $\theta=0$ 和 $x=0$ 上归一为平凡。用 $c_1=(i/2\pi)F_\nabla$ 时，在参数覆盖上取
$$
 \nabla=d-2\pi i\sum_i\theta_i\,dx_i,\qquad
 v(x,\theta+n)=e^{2\pi i n\cdot x}v(x,\theta).
$$
因此在正向 $x_i$ 圈的平行输运是 $e^{2\pi i\theta_i}$，且 $p=c_1(P)=-\sum_i e_i\hat e_i$。将字符记成其逆会把 $p$ 换成 $-p$。这里取用的 $p$ 次幂全为偶次，所得周期相同。

令 $\pi:X\times\widehat X\to\widehat X$。族指标定理应用于固定自旋 $X$ 上任意光滑扭转丛的 Dirac 族，给出
$$
\operatorname{ch}\operatorname{Ind}D_m^+
 =\pi_*\!\left(\widehat A(TX)\operatorname{ch}(E_m-F_m)e^p\right).
$$
这里 $\widehat A(TX)=1$，因为 $TX$ 平凡。右侧是沿 $X$ 推前的拓扑 Fourier–Mukai 公式。左侧是虚丛指标的陈特征，容许核与余核维数跳变。[Atiyah–Singer，《The Index of Elliptic Operators: IV》，Annals of Mathematics 93(1), 119–138 (1971)](https://annals.math.princeton.edu/1971/93-1/p06)

原环面上，$[E_m]-[F_m]$ 的秩为零。展开
$\operatorname{ch}(U_m)(\sum_i e^{x_{mi}z}-\sum_j e^{-y_{mj}z})$ 得
$$
\begin{split}
 \operatorname{ch}_1(E_m-F_m)&=2s_m z,\\
 \operatorname{ch}_2(E_m-F_m)&=s_m\,c_1(U_m)z+
         \left(\sum_i x_{mi}^2-\sum_j y_{mj}^2\right)z^2.
\end{split}
$$
$c_1(U_m)=(m/3)c_1(W)$。原七权见证的 $c_1(W)=3e_{13}$ 与 $z$ 的积为零。采用 $2T(\mathbf 2)=1$，三代轻谱每代的混合反常为 $3X_Q+X_L=4$，故重双重态须满足 $\sum_m s_m=-12$。系数 $2$ 来自 $U_m$ 的实际弱维数，并不来自反常的 Dynkin 指数归一。[固定轻重场表和反常复算](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-flavor-remnant-proton-model.py)

以 $\mathscr I=\operatorname{Ind}\bigoplus_m D_m^+$ 记总重双重态指标。原环面四次项积分给普通指标 $I=\sum_m\langle\operatorname{ch}_2(E_m-F_m),[X]\rangle$。原环面二次项只与 $p^2/2$ 配对。原环面零次项才会产生双环面四次陈特征。显式地，
$$
 \frac{p^2}{2}=-\sum_{i<j} e_{ij}\hat e_{ij},\qquad
 \frac{p^4}{4!}=e_{1234}\hat e_{1234},\qquad
 z^2=6e_{1234},\qquad
 \pi_*(z\,p^2/2)=-3\hat e_{12}-\hat e_{34}.
$$
因此
$$
 \operatorname{ch}(\mathscr I)=I+72\hat e_{12}+24\hat e_{34},\qquad
 \operatorname{ch}_2(\mathscr I)=0.
$$
这里的第一陈类是 $-24z$ 的整系数 Fourier–Mukai 变换。$c_1(\mathscr I)^2=3456\hat e_{1234}$，而虚丛的 $c_2(\mathscr I)=1728\hat e_{1234}$，由 $\operatorname{ch}_2=(c_1^2-2c_2)/2$ 得出。按 $12,13,14,23,24,34$ 排列，$z$ 的原环面周期为 $(1,0,0,0,0,3)$，其变换的双环面周期为 $(-3,0,0,0,0,-1)$，$c_1(\mathscr I)$ 的周期为 $(72,0,0,0,0,24)$。

## 奇异扭转与行列式零面

若 $I\ne0$，每一个扭转都有核或余核，且 $\dim\ker\mathcal D_\theta\ge |I|$。若任一独立扇区的普通指标非零，即使总 $I=0$，直和仍在每一个扭转奇异。即使各扇区普通指标都为零，处处可逆仍会使 $\mathscr I=0$，与其非零第一陈类矛盾。

取 $m=3,\ x=y=-6$ 和平凡弱背景，$E=(B^{-6})^{\oplus2}$，$F=(B^{6})^{\oplus2}$。两边正手征指标各为 $216$，差为零。平凡弱、色和超荷背景与七权净指标 $+3$ 相容，因为七个权线可取 $B^{\pm1}$，其指数都是 $\langle z^2,[X]\rangle/2=3$。本例亦可使用固定证书的 $c_1(W)=3e_{13}$，因为它与 $z$ 的杯积为零。零质量剖面给出每一个扭转都奇异的实例。另一荷配对 $x=-9,y=-3$ 保持 $s=-12$，在平凡弱背景上的普通指标为 $6(81-9)=432$。

$\theta=0$ 是所选自旋结构上的单位字符。若用周期自旋结构，它就是周期边界条件。族指标在 $I=0$ 时只保证存在奇异扭转，无法定位于 $\theta=0$。共同张量一条固定平坦线会平移谱随扭转的分布，保留全部陈数和同一逐点质量映射。只要某个具体族存在正则参数，此平移就可以把正则参数移到单位字符处。上述零指标模型的具体剖面是否在周期扭转有零模，仍须按实际算子判断。逐点 $\det M_m=0$ 是 $X$ 上的代数条件，单独使用它无法推出某个边界条件下的微分方程有零解。例如平凡丛、周期自旋及零质量时，给两手同一个非平凡平坦背景连接，单位边界扭转的四维自由 Dirac 傅里叶动量无零项，尽管质量处处为零。这个例子只用于区分两种失秩条件。

对总普通指标 $I=0$，采用带标准行列式截面的线
$$
 \mathcal L_\theta=(\det\ker D_\theta^+)^*\otimes\det\operatorname{coker}D_\theta^+,
 \qquad c_1(\mathcal L)=-c_1(\mathscr I).
$$
局部选一个有限维目标稳定化空间 $J$，使 $\mathrm{im}\,D_\theta^++J$ 张成目标空间。令 $V_\theta=(D_\theta^+)^{-1}(J)$，则 $\det(V_\theta\to J)$ 给出 $(\det V_\theta)^*\otimes\det J$ 的截面，且只在算子不可逆时为零。各稳定化的行列式线及截面按有限维行列式同构拼接。这也给出符号检查，$\det\mathscr I$ 是 $\mathcal L$ 的对偶，其第一陈类为正号。[Bismut–Freed，《The analysis of elliptic families. I. Metrics and connections on determinant bundles》，Communications in Mathematical Physics 106, 159–176 (1986)](https://doi.org/10.1007/BF01210930)

若截面在一张正向坐标二环面 $\widehat T_{ij}$ 上横截零截面，则零点以实导数相对于该环面取向与复线取向计号。总和为 $\int_{\widehat T_{ij}}c_1(\mathcal L)$。因此两张有非零读数的坐标面分别至少有 $72$ 和 $24$ 个横截零点，带号数为 $-72$ 和 $-24$。其余四张的带号数为零。这个陈类在每一张坐标面的任意平移上都有同样的积分，所以每一张 $12$ 或 $34$ 平行坐标面都含奇异点，即使截面未横截。若全局截面横截，定向零面代表
$$
 \operatorname{PD}(c_1(\mathcal L))=-72[\widehat T_{34}]-24[\widehat T_{12}],
 \qquad [\mathrm{zero}]\cdot[\mathrm{zero}]=3456.
$$
零面投影到任意一对补坐标时，Sard 定理保证几乎所有补坐标是正则值，故这些平移切片上的带号数由横截零点实现。全局横截性需要实际剖面或参数族证据。平凡弱背景且两弱分量完全相同的例子中，$D_\theta^+$ 有两份相同算子，标准行列式截面为单一弱分量截面的平方，在零点不能横截。若单一分量在切片横截，两个非零带号数为 $-36,-12$，在原行列式中各以重数二计。若截面恒为零或有更高退化，以上总陈数仍成立。任意扰动行列式线的截面可以实现几何代表，其零面未必来自容许的 Yukawa 剖面。

## 弱单态、块混合与选择定则

- 保持重双重态为闭块时，弱单态没有 $SU(2)^2U(1)_X$ 系数，也不改变重双重态子族的指标。相同 $\widehat X$ 上可定义复 Dirac 扭转的弱单态却可贡献总指标。例如加两个标准模型矢量型弱单态 Dirac 对，每对 $x=y=+6$，标准模型丛取平凡，则两对的虚陈特征之和为 $+24z$，正好抵消上述零普通指标例的 $-24z$。原场表的一对带超荷单态及两个中性单态在指定中性非对角配对时也给出这一记账。一般中性 Majorana 项若不保留共同的辅助扭转电荷，不能直接放入这个复 Dirac 族。这个抵消检验只使用同一归一的复族指标。
- 重双重态之间容许的零阶混合保留总重双重态主符号与指标。若混合消去原 $m$ 分块，只能再从总指标推出奇异性。若容许双重态与弱单态或轻态混合，需先核对规范表示和共同扭转是否允许该项，例如非标准模型单态的背景可以改变原配对条件。双重态不再是闭块时，受保护的是实际完整主符号的指标，其他块的贡献可以抵消它。固定主符号的零阶混合不会改写完整指标。完整指标为零只消去这项障碍。额外手征双重态、高弱表示或反常流入会改变所用的反常账本。
- 当无反常量子剩余 $Z_3$ 保持，真空及其可插入的背景荷均为 $0\bmod3$，且外部轻场仍有原来的字符时，$QQQL$ 的荷是 $4\equiv1\bmod3$，纯轻局域单次插入仍被禁止。这一点只用荷守恒。含补偿荷的外部缺陷态会定义另一算符。若在某些扭转重块失去可逆性，用纯轻作用统一消去该块就缺少所需谱隙。[固定选择定则](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-flavor-remnant-proton-selection.md)

## 文献比对与模型边界

Tenjinbayashi、Igarashi 与 Fujiwara 已在均匀场强下显式构造扭转周期边界的环面 Dirac 零模，并检验单个算子的手征与简并数。本例的两份未耦合动能也各有普通指标。加入质量后，指标之差可以为零，此时仍可用扭转空间的第一陈类判定全族不可逆。[《Dirac operator zero-modes on a torus》，Annals of Physics 322, 460–488 (2007)](https://doi.org/10.1016/j.aop.2006.02.013)

Atiyah–Singer 已给出 Dirac 族指标定理。Braam–van Baal 在四环面瞬子上用平坦扭转的 Dirac 算子做 Nahm 变换，把指标资料送到双环面。这里复用同一推前机制，并计算两份物理手征丛的差。Bismut–Freed 已建立相应行列式线理论。本证书特有的输入是三轻代混合反常和共轭味通量，将其代入总重双重态指标，得到零普通指标也适用的具体陈数和有条件的带号交数。这一比对支持相对固定证书的增量，没有建立关于发表优先权的全量检索。[Braam–van Baal，《Nahm's transformation for instantons》，Communications in Mathematical Physics 122, 267–280 (1989)](https://doi.org/10.1007/BF01257416)

格点文献中，Lüscher 在 Ginsparg–Wilson 手征测度构造中明确处理有限体积 Wilson 线，Adams 为 overlap 格点 Dirac 族构造指标丛，并在条件下联系连续极限。它们各自依赖相应格点算子与参数化。把本证书应用到原有限 Wilson 矩阵还需建立它在同一扭转族上的分次、丛拼接以及与上述连续主符号或族指标的匹配。四问仍按书中原验收标准保留为开放。[Lüscher，Nucl. Phys. B 549 (1999)](https://arxiv.org/abs/hep-lat/9811032) · [Adams，Nucl. Phys. B 624 (2002)](https://arxiv.org/abs/hep-lat/0109019) · [第 39 章四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 整数复算

在公开实验仓的 replay 目录运行下列命令。标准库程序在八个生成元上独立检查反交换、纤维向的单位积分、五项 Poincaré 指数、六个坐标二形式的变换，以及原通量与双环面行列式的平方。输出包括零指标、非零指标和分块算例、单双弱分量的带号周期和弱单态抵消算例。程序复算上同调整数与归一，光滑 Fredholm 族和横截性条件由上文论证。[复算脚本](ch39-proton-remnant-heavy-bloch-family-index.py)

~~~sh
python3 -B ch39-proton-remnant-heavy-bloch-family-index.py
~~~

Python 3.12.13 的复算退出码为 0，标准错误为空。六份固定输入来自提交 614d6afe9dfdbe86257eed725260e72f272b1b36，公开原始文件与本地 Git 对象逐字节相同。用固定对象组成的干净快照和当前工作树分别运行，得到同一标准输出。摘要覆盖原始字节及标准输出的末尾换行。

| 对象 | SHA-256 |
| --- | --- |
| 固定 README.md | b025cdec443eb02fe3a3b7e79fcadf86a64c811267213bcf5ed750ac284f4636 |
| 固定 ch39-three-family-flux-proton-remnant-mass-obstruction.md | 9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571 |
| 固定 ch39-three-family-flux-proton-remnant-mass-obstruction.py | dc67aaac3658d6321262776f3dd0db7510f96afadbad29d04d3f4229a2007a09 |
| 固定 ch39-flavor-remnant-proton-model.py | bc5541b5d42afd8dc3757436837a6a8a10466f78e1c8784d01486e48b34cd37d |
| 固定 ch39-flavor-remnant-proton-selection.md | 09aee0a0774f8b0676426d8b1048ee5a6802d7c1e96648df3c08cd855460b1fc |
| 固定 ch39-parallel-em-flavor-seven-weight-image.md | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| 固定逐点质量复算标准输出 | d8e01eec51998f06126554aa2b8db41750eb3248d4a17f6d0997653fabf9b65f |
| 固定反常荷复算标准输出 | e4174b34ccbedf052ffa53a1f4209243a865a6ed09eeeb52937edb556ba36844 |
| 本文 Python 源码 | 0c2990e81559648dc0f53c577d1dd38ed33b74654ee37d43cd3aa9e0af7283ad |
| 本文复算标准输出 | b65ad15272f3b728b83b22e1e661507269c7d0f460d360207ec7e18d4dbba67a |
