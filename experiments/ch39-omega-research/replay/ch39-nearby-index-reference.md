# 邻号参考塔的相位极限与单位荷净指数

假设黎曼猜想，按重数排列实际正零点纵坐标 $\gamma_n$。令 $x_n$ 为第 $n$ 枚的原十九站双钟相位。若整数滞后 $k(n)$ 可正可负，$n+k(n)>0$，且 $k(n)/\log n\to c\in\mathbb R$，则 $(x_n,x_{n+k(n)})$ 的经验测度收敛到 Haar 相位 $x$ 经 $x\mapsto(x,x+2\pi c\omega)$ 的推前，其中 $\omega$ 是原两钟频率。到这张平移对角图的相位偏差对每个充分高编号都趋于零。

在十二份目标塔加一份参考塔的原高能模型中，若 $k(n)=o(\log n)$，则所有充分高编号的闭窗规范交点都具有可逆的原单位荷 Wilson 核和净指数 $I=0$。固定邻号是特例。这个逐号命题由同角闭覆盖与有限模型的连续性推出。

## 逐号高度差与相位余量

记 $T=\gamma_n$、$T'=\gamma_{n+k(n)}$、$u=\min(T,T')$、$v=\max(T,T')$、$\ell=\log(u/(2\pi))$，以下取 $u>2\pi$。令

$$
M(t)=\frac{t}{2\pi}\log\frac{t}{2\pi e}+\frac78,
\qquad C(t)=\frac{0.96\log t}{\log\log t}+\frac{1}{150t}.
$$

在非零点纵坐标使用黎曼–冯·曼戈尔特公式。RH 下 Simonič 的推论 1 给第一项的 $S(t)$ 上界，其引理 6 的证明给第二项的 Stirling 余项界。于每个零点取计数的左右极限，$n$ 落在该高度的左右计数之间，故 $|M(\gamma_n)-n|\le C(\gamma_n)$。重零点和同高的不同编号也满足此式。[Simonič，显式 RH 界](https://arxiv.org/abs/2010.13307v2)

设 $E=C(u)+C(v)$，$D=2\pi(|k(n)|+E)/\ell$。直接积分 $M'$ 有

$$
0\le M(v)-M(u)-\frac{\ell(v-u)}{2\pi}
\le \frac{(v-u)^2}{4\pi u},\qquad |M(v)-M(u)-|k(n)||\le E.
$$

第一式用 $0\le\log(1+s/u)\le s/u$，两式先给 $v-u\le D$，再给

$$
\left|T'-T-\frac{2\pi k(n)}{\ell}\right|
\le \frac{2\pi E}{\ell}+\frac{D^2}{2u\ell}.
$$

令 $\theta_d=\arccos(1-d/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，$x_n=\omega\gamma_n\bmod 2\pi$，$\Omega=\max_j|\omega_j|$。以每一角的最短圆周距离之最大值定义环面距离 $d_\infty$。乘以上式的频率并加上项 $2\pi\Omega|k(n)/\ell-c|$，得到可直接代入高度区间的余量

$$
d_\infty(x_{n+k(n)},x_n+2\pi c\omega)
\le \Omega\left(2\pi\left|\frac{k(n)}{\ell}-c\right|+
\frac{2\pi E}{\ell}+\frac{D^2}{2u\ell}\right).
$$

由计数主项反演，$\gamma_n\sim2\pi n/\log n$。若 $|k(n)|\le K\log n$，则 $u,v\sim2\pi n/\log n$，$\ell=\log n-\log\log n+o(1)$，$D=O_K(1)$。相位余量因此至多

$$
2\pi\Omega\left|\frac{k(n)}{\log n}-c\right|+
O_{K,\omega}\left(\frac{1}{\log\log n}+\frac{\log\log n}{\log n}\right).
$$

这个估计在 $|k(n)|\le K\log n$ 内一致，也适用于 $c=0$ 和负滞后。它对给定连续测试函数的误差可用其连续模量控制。对 Lipschitz 测试函数，乘以其 Lipschitz 常数即可。

## 平移对角线上的 Haar 推前

三个相位 $z_d=e^{i\theta_d}=(1734-d+i\sqrt{d(3468-d)})/1734$ 的虚二次平方类分别是 $-49166,-2534,-14874$，由复算程序逐项剥除平方因子。各 $z_d$ 的迹 $2(1734-d)/1734$ 是非整数有理数，故 $z_d$ 不是单位根。取三域的复合域，在其乘法群去扭后张量 $\mathbb Q$。每个 $z_d$ 由本二次域的符号特征作用，因为共轭送它到逆元。三种特征不同，特征投影将任意线性关系逐项拆开。三个像均非零，因此 $\omega$ 的两个分量在 $\mathbb Q$ 上独立。该论证允许平方类间有乘法关系。[原弧相位及 Landau 取样](ch39-零点与标准模型规范群积分.md)

给定 $h\in\mathbb Z^2\setminus\{0\}$，固定频率 $\lambda=h\cdot\omega\ne0$。对 $x=e^{|\lambda|}$ 使用 Landau 固定 $x$ 公式，再用 RH 下 $x^\rho=x^{1/2}e^{i|\lambda|\gamma}$，得到 $\sum_{0<\gamma\le T} e^{i\lambda\gamma}=O_\lambda(T)$，负频率用共轭。按编号截断至 $N$ 时，同高零点造成至多 $2C(\gamma_N)$ 个尾项。由 $\gamma_N=O(N/\log N)$，编号平均为 $O_h(1/\log N)$。Weyl 判据给出 $x_n$ 的 Haar 极限 $m$。

将任意连续 $\Phi(x,y)$ 中的 $y=x_{n+k(n)}$ 换为 $x_n+2\pi c\omega$，一致连续性和逐号余量使 Cesàro 误差趋零。由边缘的 Haar 极限，极限积分是 $\int\Phi(x,x+2\pi c\omega)\,dm(x)$。每个固定的双相位 Fourier 字符 $e^{i(h\cdot x+j\cdot y)}$ 的极限是 $\mathbf1_{h+j=0}e^{2\pi i c j\cdot\omega}$。字符平均的误差至多 $\|j\|_1$ 乘以上述逐号相位余量的平均，再加上 $h+j\ne0$ 时的 $O_{h+j}(1/\log N)$ 项。

## 闭窗规范根具有统一的邻角裕量

写 $x$ 为目标角、$y$ 为参考角。五荷仍是 $1,-4,6,2,-3$。每荷的轻谱对数质量由 $y$ 的九个质量和 $x$ 的九个质量重复十二次组成，共 117 个阈值。匹配参数为 $z=(w,L)$，闭窗 $B=[-0.45,-0.40]\times[12\log 10,13\log 10]$。记两圈纯规范流的末端差为 $F(x,y,z)=(A_1-A_2,A_3-A_2)$。同角全覆盖在 $y=x$ 时排除每个不落入已证磁盒的闭格。磁盒及其反号包含边与角，并认证原单位荷闭合五链 Wilson 核 $H(x)$ 可逆且 $I(x)=0$。因此全覆盖处理了环面接缝、窗边根和可能的重根。[同角全环面证书](ch39-self-reference-global-joint.md) · [覆盖计数](ch39-self-reference-global-joint-coverage.json)

为在近对角线上使用该证书，需要核对双角输入的根图是闭集。原全环面逐秩谱界给出九个正轻能级有统一下界，第十层高于重谱截断。能量窗内的厄米弧铅笔严格随能量下降，故有序过零能级关于相位连续，简并处仍按重数排序。五种质量位移在给定闭窗上连续。公开同角代码的 `parameters` 对 `cut=0` 的整环面谱区间先将每个秩的区间向独立阈值槽复制十三次，再调用逐步流包围。步进器 `Thresholds` 用各槽的独立上下端点夹住开启计数及累计曝光，因此它证明的轻阈值严格位于 $(L-8,L)$、重层关闭及全程 $A_i>3$ 的结论也覆盖把一个槽组改为任意 $y$ 的模型。这一步使用步进的正域包围。同角投影中的相关谱积恒等式只在对角线上使用。[全环面逐秩谱界](ch39-all-phase-light-tower-floor.md) · [整环面输入构造](ch39-self-reference-global-joint.py) · [原流的阈值包围](ch39-affine-scale-two-loop.py)

在固定窗口内排序有限个阈值，按相邻阈值之间的时长拼接正域向量场的解。排序相换只能发生在时长为零的一段，该段的流等于恒等，故拼接在阈值简并时仍连续。由此 $F$ 在 $\mathbb T^2\times\mathbb T^2\times B$ 连续。$H$ 的有限矩阵元素连续，其惯性在可逆域局部恒定。令 $D_0$ 为一切 $H(x)$ 奇异或净指数异于零的目标角。$D_0$ 是闭集，包含可能靠近净三区域的奇异边界。

于是坏根集合

$$
K_0=\{(x,y,z)\in\mathbb T^2\times\mathbb T^2\times B:x\in D_0,\ F(x,y,z)=0\}
$$

紧且与 $x=y$ 不交。若 $K_0$ 非空，连续函数 $d_\infty(x,y)$ 在其上取得严格正的最小值 $\eta$。若 $K_0$ 为空，可取 $\eta=\pi$。因此凡 $d_\infty(x,y)<\eta$，该闭窗的每一个根都有可逆的 $H(x)$ 和 $I(x)=0$。这也给出闭邻域 $d_\infty(x,y)\le\eta/2$ 内所有根上的统一正核隙，因为最小奇异值连续且这部分根集紧。只用到闭覆盖的逐点完整结论和紧性，无需假定覆盖格的边界离所有根有正距离。

当 $c=0$ 时，逐号相位余量终将小于 $\eta$。同理，若 $d_\infty(2\pi c\omega,0)<\eta$，把相位余量与该平移距离相加，也得到相同的逐号排除。这里证明 $\eta>0$，尚无其数值下界或统一起算编号。对任意其他 $c$，记 $P$ 为 $K_0$ 在 $(x,y)$ 上的投影。它是紧集，由弱收敛得到坏根编号的上密度至多 $m\{x:(x,x+2\pi c\omega)\in P\}$。这个上界没有要求平移图和事件边界相交的 Haar 测度为零。本文结论针对指定有限模型的参考输入规则。第 39 章四问及从主联络导出参考规则仍开放。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4)

## 有限复算

固定第 48067 枚为目标、其后第 48068 枚为参考。标准库入口核对公开高度文件的长度和 SHA-256，从两行 96 位整数相减并保留两端舍入误差，得 $0.326115206<\gamma_{48068}-\gamma_{48067}<0.326115208$。额外的区间复算以两端的零点计数和 Hardy $Z$ 变号重认两枚实际编号，再认证双角的最大圆周距离在 $(0.152,0.153)$ 弧度。它将这一对的五荷阈值送入原闭窗求根器，并对目标所在的磁盒或其反号复算两侧各 518 维的整数合同。复算用量与依赖见下列入口。[公开邻号及高度编码](ch39-consecutive-actual-gauge-48067.md) · [公开同角覆盖版本](https://github.com/the-omega-institute/trureturing-experiments/commit/b2000dd7b4c6f8955b368aed90ce1ec0ef6603a3)

区间复算确认闭窗恰有一个交点，$-0.4490<w<-0.4479$，$3.35\times10^{15}<Q/\mathrm{GeV}<3.43\times10^{15}$。目标净指数为 $0$，其 Schur 谱隙严格大于 $11636529/4096000000>0.0028$。该有限例由计数、变号和区间证书逐点认证，无需 RH。

在本目录执行以下命令。两次复算均以退出码 0 完成。第二条使用 Python 3.12.13、`python-flint` 0.9.0 和 NumPy 2.5.4，线性代数单线程。本次也单独重建了整环面 45 个逐秩能量界，并以 `cut=0` 复验 16 个闭参数子窗的正域。全环面的联合排除沿用公开覆盖。

```sh
python3 -B ch39-nearby-index-reference.py
python3 -B -u ch39-nearby-index-reference.py --interval
```
