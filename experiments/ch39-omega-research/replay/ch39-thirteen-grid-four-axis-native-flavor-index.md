# 四轴 Wilson 参考核在十三格同取三条原生味线的指标

在固定的原生常曲率 003 联络上，书中四轴 Wilson 参考核取 Wilson 参数 $r=1$ 和无量纲裸质量 $-1$。三条味线在同一个 $13^4$ 周期格上的 overlap 指标为 $(0,0,+3)$。结论覆盖每条线的任意平坦扭转及全部 16 种自旋。在第 99,596 和第 4,194,321 枚实际零点的原双钟扭转下，两条秩二曲率线的 overlap 算子可逆，最小奇异值均严格大于 $1/60$，单位见下文。[书中四轴参考核](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L522) · [bbdcc460c 原双钟证书](https://github.com/the-omega-institute/trureturing-experiments/blob/bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md)

## 余切重标记与十三格链

令 $e^i=dx_i$，$E_i$ 为旧切向周期基。取余切基
$$
(a^1,a^2,a^3,a^4)=(e^1+e^2,e^2,e^3-e^4,e^4).
$$
其切向对偶是 $(b_1,b_2,b_3,b_4)=(E_1,E_2-E_1,E_3,E_3+E_4)$。变换保取向，行列式为 $+1$。以 $a^i=dz_i$ 写周期坐标一形式，旧通量 $u=e^{12}$、$v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}$、$w=-u-v$ 变成下表。记 $F=-2\pi i c$，则 $c_1=iF/(2\pi)=c$。

| 线 | $c_{12},c_{13},c_{14},c_{23},c_{24},c_{34}$ | 坐标自由轴 | $\frac12\int c\wedge c$ |
| --- | --- | --- | ---: |
| $u$ | $1,0,0,0,0,0$ | $3,4$ | $0$ |
| $v$ | $0,1,0,0,0,3$ | $2$ | $0$ |
| $w$ | $-1,-1,0,0,0,-3$ | 无 | $3$ |

严格上三角势写成 $\nabla=d-2\pi i(\sum_{i<j}c_{ij}z_i\,dz_j+\sum_i f_i\,dz_i)$。平移 $k\in\mathbb Z^4$ 的过渡乘子为 $\exp(2\pi i\sum_{i<j}c_{ij}k_i z_j)$。取站点代表 $0\le n_i<L$，物理正向链 $W_i(n)$ 的周数为
$$
 \frac{\sum_{j<i}c_{ji}n_j}{L^2}+\frac{f_i}{L}
 -\mathbf 1_{n_i=L-1}\frac{\sum_{j>i}c_{ij}n_j}{L}.
$$
末项把终点纤维送回基本盒。每个小面按前一轴、后一轴、反向前一轴、反向后一轴绕行，精确给 $\exp(2\pi i c_{ij}/L^2)$，包含跨接缝的面。任一固定横截面的 $ij$ 坐标二环面上，$L^2$ 个主周数之和为陈周期 $c_{ij}$。在 $L=13$ 时，每个主周数的分母为 $169$。[常曲率联络与过渡约定](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

bbdcc460c 的原双钟以周为单位取 $(x,y)=\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\bmod\mathbb Z^2$，其中 $\theta_D=\arccos(1-D/1734)$。旧平坦项为 $\eta_u=xe^3+ye^4$、$\eta_v=x(e^1-3e^3)+ye^3$、$\eta_w=-\eta_u-\eta_v$。重标记后的严格上三角势应在第 $j$ 轴加上旧磁势沿 $b_j$ 从原点出发的周数 $\tfrac12\sum_{i<k}(c_{\rm old})_{ik}(b_j)_i(b_j)_k$。两种写法有相同曲率和四个原点基本闭路和乐，故给同一个带联络线丛。得到
$$
 f_u=(0,-1/2,x,x+y),\qquad f_v=(x,-x,y-3x,y-3x+3/2),\qquad f_w=-f_u-f_v.
$$
去掉旧势的额外平坦项时取 $x=y=0$，保留重标记的磁性修正。自旋可另外加到周期周数上，味对偶将曲率与规范周数同时反号。[原两频率和三线平坦项](https://github.com/the-omega-institute/trureturing-experiments/blob/bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

## 核谱隙和指标符号

令 $T_i\psi(n)=W_i(n)^{-1}\psi(n+\hat i)$，把自旋周数并入链。按四轴顺序取书中的厄米 Clifford 矩阵 $X\otimes X,X\otimes Y,X\otimes Z,Y\otimes I$，其中 $X,Y,Z$ 为 Pauli 矩阵。手征矩阵为 $\Gamma=Z\otimes I=-\gamma_1\gamma_2\gamma_3\gamma_4$。定义
$$
 A_i=I-(T_i+T_i^*)/2,\qquad S_i=(T_i-T_i^*)/(2i),\qquad
 B=-I+\sum_i A_i+i\sum_i\gamma_i S_i,\qquad H_W=\Gamma B.
$$
取无量纲 $D_{\rm ov}=I+\Gamma\operatorname{sgn}H_W$。把裸质量记作 $-m_0$ 时 $m_0=1$。自由核的各 $\sin p_i$ 同时为零时，Wilson 标量为 $-1+2k$，其中 $k$ 是 $\pi$ 分量数。只有 $p=0$ 给一支无质量自由锥。[书中参考核及正谱投影约定](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L522)

记 $e_{ij}=\|[T_i,T_j]\|=2|\sin(\pi c_{ij}/169)|$、$S=\sum_{i<j}e_{ij}$。在正反向移位的每种组合上，交换子也有同样的范数界。四维平方给 $H_W^2=B^*B\ge(1-5S)I$。每轴自项用 $A_i^2+S_i^2=2A_i$ 与质量项抵消。对每对轴，$A_iA_j$ 与正算子 $(I-T_i)^*A_j(I-T_i)/2$ 的差的范数至多为 $e_{ij}$，故反交换项至少为 $-2e_{ij}I$，余下三个交换子各损失至多 $e_{ij}$。因此三条线都满足
$$
 S\le (2\pi/169)\sum_{i<j}|c_{ij}|\le10\pi/169<1/5,\qquad
 H_W^2\ge(1-5S)I\succ(83/1183)I.
$$
末式用 $\pi<22/7$。三线直和的每面最大缺陷由 $w$ 达到，复算给直和的 $1-5S>0.070845154429$。平坦扭转和自旋的每个面周数为零，缩去这些扭转的连续路径保持同一个谱隙界。若整个连接平坦，则 $S=0$。[六面求和的谱隙](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L217) · [逐对交换子估计](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/en/appendix-a-periodic-wilson-holonomy.md#L94)

若 $N$ 是站点数，$r_+$ 是 $H_W$ 的正谱秩，令 $V=\Gamma\operatorname{sgn}H_W$。$V$ 酉且 $\Gamma V\Gamma=V^*$，所以非实共轭特征空间对 $\Gamma$ 与 $\operatorname{sgn} H_W$ 的迹都无贡献。在 $V=-I$ 与 $V=+I$ 的空间上分别有 $\operatorname{sgn}H_W=-\Gamma$ 与 $\operatorname{sgn}H_W=\Gamma$。由 $\operatorname{Tr}\Gamma=0$ 得
$$
 I_{\rm ov}=\operatorname{Tr}(\Gamma|_{\ker D_{\rm ov}})
 =-\tfrac12\operatorname{Tr}\operatorname{sgn}H_W=2N-r_+.
$$
正物理质量的内矩阵实部严格为正，缩去跃迁和 Wilson 项可得正谱秩 $2N$。因此相对质量指标取正质量端点秩减负质量端点秩。若报告超额正谱秩 $r_+-2N$，符号反过来。反转 $\Gamma$ 或底空间取向也交换指标符号。[Adams，式 (15)–(18)](https://arxiv.org/pdf/hep-lat/0009026v2)

## 从十三格转移到同一联络的细网格

第七章的有限到细格比较要求保持各分块的超额秩，并需识别细链所采样的同一个光滑丛。这里可以逐轴、逐线验证。固定矩形网格间距 $h_i$，令 $\theta_{ij}=-2\pi c_{ij}h_i h_j$，于是 $T_iT_j=e^{i\theta_{ij}}T_jT_i$。沿轴 $i$ 二分，把新奇层的纤维沿半条边识别到前一偶层纤维。先把横向移位复制为 $\operatorname{diag}(T_j,T_j)$。轴向移位取路径
$$
 U_i(t)=\begin{pmatrix}
 \cos(t)T_i & \sin(t)I\\
 \sin(t)T_i & -\cos(t)I
 \end{pmatrix},\qquad 0\le t\le\pi/2.
$$
这是实正交层矩阵乘 $\operatorname{diag}(T_i,I)$，所以与任一横向移位的交换子范数保持原值。起点的第二块有 $T_i=-I$，内 Wilson 矩阵实部至少为 $I$。缩去其余项后得到重层 $\Gamma$，每个新增站点提供两个正特征值，恰好抵消新增秩基准。终点的轴向移位为 $J=\left(\begin{smallmatrix}0&I\\T_i&0\end{smallmatrix}\right)$。[副本旋转与重层](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7300243160)

随后把 $j\ne i$ 的奇层移位改为 $e^{it\theta_{ij}}T_j$，取 $0\le t\le1/2$。由于 $|\theta_{ij}|\le6\pi/169<\pi$，插值使用主对数。$[J,\operatorname{diag}(T_j,e^{it\theta_{ij}}T_j)]$ 的两个非零块的范数分别为 $|e^{it\theta_{ij}}-1|$ 与 $|e^{it\theta_{ij}}-e^{i\theta_{ij}}|$，都至多为原缺陷。两横轴的交换子范数保持原值，因为附加相位是常数。终点 $e^{i\theta_{ij}/2}$ 恰是同一联络的半宽横向小矩形相位，包含跨周期接缝的矩形。终点遂为原光滑连接在二分格的真实采样。平坦和乐随真实半边一起细分。依次二分四轴并反复整轮，得到 $L=13\cdot2^k$ 上的真实等距采样，每条线的 $2N-r_+$ 精确保持。书中对一般链场的丛重构与插值条件，在这里由原光滑联络和精确矩形相位落实。[各块秩比较](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7301151280) · [第七章的修正比较](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L357)

细格定值采用 Adams 的固定 $m_0$ 定理。它要求固定欧氏四环面、光滑连接的边平行输运、整周期采样和物理区 $0<m_0<2$。参考核用四个 $z_i$ 作为正交单位周期坐标，格距 $a=1/(13\cdot2^k)$，$r=m_0=1$，且原点在嵌套网格上固定。平坦和乐及自旋可沿有隙路径化为平凡。把单线嵌入 $L_c\oplus L_c^*$ 的 $SU(2)$ 对角联络，满足该文陈述的结构群条件。反酉 $\gamma_2\gamma_4 K$，其中 $K$ 为复共轭，固定全部 $\gamma_i$ 和 $\Gamma$，并使链复共轭。因此两对偶块的格点指标相同。连续两块的四次陈特征也相同，故双线等式可逐线除以二。Adams 的阈值可依赖联络，秩同伦把细格等式带回 $L=13$。[Adams，式 (5)、(15)–(18) 与正文定理](https://arxiv.org/pdf/hep-lat/0009026v2)

书中另引 Aoki 等的相对质量指标。书面修正保留格点帽函数全部 $3^4=81$ 个重叠项，并在两个互为伴随的非对角耦合中均取正号。采用这条细格路径时，还需用 $5S\le C a^2$ 将无量纲质量 $-1$ 接到 $-aM$，其中 $M>0$ 固定。$\sqrt{1-Ca^2}>1-aM$ 在充分细时成立，保证质量线有隙。正物理质量端点为自由秩 $2N$。本算例采用 Adams 的固定 $m_0=1$ 路径完成细格定值。[书中修正的 81 项与质量线](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7300728063) · [Aoki 等，定理 3.6–3.7 与引理 4.11](https://arxiv.org/pdf/2407.17708v2)

参考核取 $a^{1234}=e^{1234}$ 定向。用 $12,34$ 平面两个正磁场校准连续手征时，$-D^2$ 的自旋项为 $2\pi c_{ij}i\gamma_i\gamma_j$。两块都必须取 $i\gamma_i\gamma_j=-1$ 才能抵消轨道基态能量，二者之积正是 $\Gamma$，所以连续零模为正手征。平坦环面的 $\widehat A=1$，连续线指标为
$$
 \int\operatorname{ch}_2(L_c)=\tfrac12\int c\wedge c
 =c_{12}c_{34}-c_{13}c_{24}+c_{14}c_{23}.
$$
整体反转规范输运把 $c$ 变为 $-c$，平方保持符号。因此 $L=13$ 上三线指标为 $(0,0,+3)$，正谱秩为 $(57122,57122,57119)$。原度量 $G=I_4-J_4/5$ 与参考核的坐标欧氏度量给同一拓扑指标。[连续手征符号和磁动能配方](https://github.com/the-omega-institute/trureturing-experiments/blob/230bdac434e472ee53883b3248662a42b920140e/experiments/ch39-omega-research/replay/ch39-native-three-flavor-flux-orbits-kinetic-gap.md#零方向和乐与实际-dirac-核)

## 自由坐标方向排除两条秩二线的零模

若 $c_{ij}=0$ 对所有 $j$ 成立，严格上三角势下 $T_i$ 只含常平坦相位，其他链也与第 $i$ 坐标无关。沿该轴作 Fourier 分块，令 $f_i^{\rm tot}$ 为规范和自旋合成的周期周数。每块的 $T_i$ 特征值为 $e^{ip}$，$p=2\pi(k-f_i^{\rm tot})/L$。写 $B=B_0+i\gamma_i\sin p$，其中 $B_0$ 包括该轴的实 Wilson 项。由于其余 $\gamma_j$ 与 $\gamma_i$ 反对易，$K_i=\gamma_i B_0$ 是厄米矩阵。其极分解给出
$$
 V=B(B^*B)^{-1/2}=\gamma_i(K_i+i\sin p)(K_i^2+\sin^2p)^{-1/2}.
$$
将 $D_{\rm ov}\psi$ 左乘 $\gamma_i$ 后与 $\psi$ 取内积，虚部为 $\sin p\langle\psi,(K_i^2+\sin^2p)^{-1/2}\psi\rangle$。若 $\sin p\ne0$，该虚部排除非零核向量，也给 $\sigma_{\min}(D_{\rm ov})\ge|\sin p|/\|B\|$。令 $P_i^\pm=(I\pm\gamma_i)/2$，则 $B=3I-\sum_j(P_j^-T_j+P_j^+T_j^*)$，括号内各项为酉算子，所以 $\|B\|\le7$。

在 $L=13$ 时，因 13 为奇数，$p$ 到 $\pi\mathbb Z$ 的最小距离恰为 $\pi\,\operatorname{dist}(2 f_i^{\rm tot},\mathbb Z)/13$。故 $f_i^{\rm tot}\notin\tfrac12\mathbb Z$ 时上述定量下界覆盖所有动量。对于单个自旋，可逆性的充分条件还能放宽为 $f_i^{\rm tot}\notin\mathbb Z$。这样排除了 $p=0$，而 $p=\pi$ 时 $\operatorname{Re}B\ge I$，故 $D_{\rm ov}=(B+|B|)|B|^{-1}$ 可逆。另加的平坦字符也应计入 $f_i^{\rm tot}$。

在 $u$ 上取轴 $3$，在 $v$ 上取轴 $2$，相应原双钟周数为 $x,-x$。味对偶和半整自旋都保持 $d=\operatorname{dist}(2x,\mathbb Z)$。复算用原证书的 Hardy $Z$ 异号与全临界带零点计数确定两枚实际零点，再把整个高度护栏传播到 $d$。表中 $d$ 的端点乘 $10^{-12}$。

| 零点编号 | 高度护栏分子，分母 $2^{24}$ | 两端零点计数 | Hardy $Z$ 符号 | $d$ |
| --- | --- | --- | --- | --- |
| 99,596 | $[1252427438599,1252427438600]$ | $(99595,99596)$ | $(+,-)$ | $[494087074146,494087081966]$ |
| 4,194,321 | $[37524902927578,37524902927579]$ | $(4194320,4194321)$ | $(-,+)$ | $[497685548093,497685555913]$ |

两点均有 $d>49/100$，且 $\sin(\pi d/13)/7>1/60$。两条秩二线的参考 overlap 核均空，覆盖全部 16 种自旋及两种味符号。满秩线的有限 overlap 手征维数为 $(3+k,k)$，其中 $k$ 待定。原度量上的连续 Dirac 算子另有磁动能下界，在两枚实际零点的总核为 $(3,0)$。[实际高度与原连续谱证书](https://github.com/the-omega-institute/trureturing-experiments/blob/bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md#两个实际高度的有理包围)

四轴余标架、坐标欧氏动能和质量 $-1$ 是显式的格点调节器选择。原五步核另有第五跃迁，采用自身的 $m=139/40$ 约定和光滑通量门槛。上述秩同伦作用于四轴参考核。原五步核在 $13^4$ 上的谱和原第 39 章四个开放问题各有自己的验证条件。[五步核与其光滑磁通条件](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L56)

## 复算

在本目录用 Python 和 python-flint 0.9.0 运行下列入口。程序核对固定原证书源码的 SHA-256，以精确整数验证每线每平面全部 28,561 个有向小面，包含跨缝面。再用单线程 192 位 Arb 包围六面缺陷和、Wilson 核谱隙界和两个实际高度的自由动量界。有限 Wilson 正谱秩由上文的有隙同伦及细格定理确定。

~~~sh
python3 -B ch39-thirteen-grid-four-axis-native-flavor-index.py
~~~

[十三格复算程序](ch39-thirteen-grid-four-axis-native-flavor-index.py)
