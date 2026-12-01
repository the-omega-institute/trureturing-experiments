# 有限程 Bloch 哈密顿量中非零陈周期的 Berry 曲率分量有无限 Fourier 模

设 $T^4=(\mathbb R/2\pi\mathbb Z)^4$，$k_1,\ldots,k_4$ 是固定的 Bloch 角坐标。在一个周期正交基中，设有限维 $H(k)=\sum_{\nu}H_\nu e^{i\nu\cdot k}$ 只有有限项，并在实环面上厄米。设 $L$ 是一条处处为简单特征值、并与其他能带隔离的谱线。若 $L$ 在坐标二环面 $T^2_{ij}$ 上的第一陈数非零，则实 Berry 曲率的 $ij$ 分量有无限多个非零 Fourier 系数。因而 $c_1(L)\ne0$ 时，曲率既不能有有限 Fourier 支持，也不能在这些角坐标下恰为常量。矩阵维数和跃迁范围均可任意有限，特征值可有色散。

固定提交中的三模味线具有周期类 $z=e_{12}+3e_{34}$，其中 $e_{ij}=[dk_i\wedge dk_j/(2\pi)^2]$。同一固定证书还给出了保留带隙和 $z$ 的有限 Fourier 三带矩阵。下面的证明分别排除该矩阵 $12$ 和 $34$ 方向的有限 Fourier 曲率。这个结论也适用于任意有限程替代矩阵，只要最低孤立线仍有相同陈类。固定的 Einstein–Maxwell 模型还用曲率退化排除了原三模 Berry 联络在任意正定度量下进入 $\Lambda=0$ 分支。两项结论的度量假设在下文分别说明。 [固定的三模味线和有限 Fourier 近似](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md) · [固定的四环面 Einstein–Maxwell 结论](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7e20df83720c5f8e30d754e6b6146a87576f0c/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md)

## 1. 曲率和特征投影的代数延拓

设 $P(k)$ 是正交谱投影。带联络为 $P\,d$，在归一局部列框 $u$ 中的连接形式为 $u^\dagger du$。用下列虚值和实值形式固定符号。

$$
\mathcal F=\operatorname{Tr}(P\,dP\wedge dP),\qquad
\Omega=i\mathcal F,\qquad c_1(L)=[\Omega/(2\pi)].
$$

设 $x_j=e^{ik_j}$，$K=\mathbb C(x_1,x_2,x_3,x_4)$。在实环面上 $H_{-\nu}=H_\nu^\dagger$，所以把同一有限和解释为 Laurent 矩阵就给出 $(\mathbb C^\times)^4$ 上的全纯 $H(x)$。厄米条件只在实环面上用。原来的共轭角因子已写成 $x_j^{-1}$，复化后所有代数和微分均使用 $x_j$。有 $d\log x_j=i\,dk_j$。记 $\chi(t)=\det(tI-H)$。

在任一实环面点，选中本征值是 $\chi$ 的简单根，故由全纯隐函数定理，它在该点附近有一个全纯根芽 $\lambda$。把 $K$ 嵌入该点的亚纯函数芽，令 $E=K(\lambda)$。这是有限可分扩张。对这一支选取

$$
P=\frac{\operatorname{adj}(\lambda I-H)}{\partial_t\chi(\lambda)}\in M_N(E).
$$

分母在所选点非零。在实角邻域内对 $H$ 酉对角化，分子在选中本征线上的条目是所有其他本征值差之积，在补空间为零。这也证明公式容许其他带互相交叉或有永久简并。所得 $P$ 与原正交投影在实角邻域相等。

实角坐标可取局部复对数。在这个坐标中，全纯函数芽若在一块实开集为零，则逐个固定其余坐标，对每个复坐标应用一元恒等定理，得到整个复芽为零。亚纯芽的等式可先乘公共分母。由此 $P^2=P$ 以及 $\operatorname{rank}P=1$ 在 $E$ 中成立，后者可检查所有二阶子式及 $\operatorname{Tr}P=1$。若实环面上的某个曲率分量等于给定的 Fourier 多项式，同一个恒等定理把该分量的等式提升到 $E$。这一步只需局部根芽。

## 2. 场迹下降并消去常数项

在 $E$ 上取 $P$ 的像的一列基 $u$，把 $P$ 写成 $uv$，其中 $v$ 是行向量且 $vu=1$。投影联络 $P\,d$ 在此框中的连接形式为 $v\,du$，其曲率为 $d(v\,du)$。直接用 $P\,dP\,P=0$ 展开投影联络的平方也给出 $P\,dP\wedge dP$ 在像空间上的作用。由外部矩阵迹可得

$$
\mathcal F=d(v\,du)\qquad\text{在 }\Omega^2_{E/\mathbb C}\text{ 中}.
$$

这里 $v$ 是代数对偶行。实环面上取单位框时才有 $v=u^\dagger$。$E$ 中的框和原函数允许在实环面上有极点，所以这里的场上恰当性容许非零拓扑周期。

写 $\eta_i=d\log x_i$，$D_i=x_i\partial_{x_i}$。这四个微分分别构成 $\Omega^1_{K/\mathbb C}$ 和 $\Omega^1_{E/\mathbb C}$ 的基，四个 $D_i$ 在可分扩张上有唯一延拓。若 $a\in E$ 在最小多项式 $p(t)$ 中为根，延拓由 $D_i a=-(D_i p)(a)/p'(a)$ 决定。这里 $D_i p$ 只微分系数。把 $E$ 的各个 $K$-嵌入放在同一有限正规扩张，导子由唯一性与每个嵌入相容，故归一化场迹 $\tau=[E:K]^{-1}\operatorname{Tr}_{E/K}$ 与每个 $D_i$ 交换。按 $\eta_i$ 的基逐系数施加 $\tau$，并用 $d\eta_i=0$，得到

$$
\tau(\mathcal F)=d\bigl(\tau(v\,du)\bigr).
$$

尤其当整个 $\mathcal F$ 位于基域时，它有有理原函数。只要单个 $\mathcal F_{ij}$ 在基域中，该分量也被 $\tau$ 原样保留。若 $\tau(v\,du)=\sum_i b_i\eta_i$，此时 $\mathcal F_{ij}=D_i b_j-D_j b_i$。

取嵌入

$$
K\hookrightarrow \mathbb C((x_1))((x_2))((x_3))((x_4)).
$$

变量按所示顺序逐层加入。多项式环在此域中单射，故扩张到有理函数域。形式逐项求导在每一层保留 Laurent 合法性，并由乘积法则和商法则与 $K$ 上的原导子相同。取四层指数依次为零的系数 $\operatorname{CT}$。对任一 $b\in K$，$\operatorname{CT}(D_i b)=0$，因为 $D_i$ 按第 $i$ 个指数乘每一项。若 $\mathcal F_{ij}$ 为 Laurent 多项式，这个形式常数项就是多项式的零频。原角基中的 $\Omega_{ij}$ 是该 Laurent 分量在实环面上的 $-i$ 倍，所以它的零频也为零。这里对有理原函数只取形式系数，无需在实环面对它积分。

由 Bianchi 恒等式，或者从局部连接形式可知 $d\Omega=0$。固定其他两个角得到的所有 $T^2_{ij}$ 同调，故其周期相等。定义 $n_{ij}=(2\pi)^{-1}\int_{T^2_{ij}}\Omega$，取 $dk_i\wedge dk_j$ 的取向。把这个等式对另外两个角平均，得到

$$
\widehat\Omega_{ij}(0)
=\frac{1}{(2\pi)^4}\int_{T^4}\Omega_{ij}(k)\,d^4k
=\frac{n_{ij}}{2\pi}.
$$

六个坐标二环面的类是 $H_2(T^4;\mathbb Z)$ 的整基，$H^2(T^4;\mathbb Z)$ 无挠。任一非零陈数排除相应分量的有限 Fourier 支持。这也解释了任意闭的 Laurent 二形式为何在有非零周期时必有非零常数项。

分量约定为 $\mathcal F=\sum_{i<j}\mathcal F_{ij}\,\eta_i\wedge\eta_j$、$\Omega=\sum_{i<j}\Omega_{ij}\,dk_i\wedge dk_j$，其中 $\eta_i=i\,dk_i$、$\Omega=i\mathcal F$。因此 $\Omega_{ij}=-i\mathcal F_{ij}$，其归一 Haar 均值为 $n_{ij}/(2\pi)$。零周期分量可以有有限 Fourier 支持。例如全局框 $u=(\cos k_1,e^{ik_3}\sin k_1)$ 给出孤立谱线及分量 $\Omega_{13}=-\sin(2k_1)$。把这一模型与只沿 $12,34$ 两方向携带非零周期的可分模型作张量和，所得最低线同时具有非零陈类和这个有限 Fourier 的零周期分量。

## 3. 任意有限秩的第一陈类

对处处与补谱分离的秩 $r$ 谱簇，用 $K[t]$ 中 $\chi/\gcd(\chi,\partial_t\chi)$ 作为无重根部分。其判别式非零。实际选点时避开系数和判别式的极点及判别式的零点，也避开分解 $\chi=\prod_\ell p_\ell^{m_\ell}$ 中各因子的系数极点。非零 Laurent 多项式的限制无法在实环面上恒为零，故可以找到这样的实点。无重根部分的所有根在该点附近给出全纯芽。由这些芽生成 $K$ 的一个有限可分分裂域。实邻域内，厄米性使不同根之间的插值公式

$$
P_a=\prod_{b\ne a}\frac{H-\lambda_b I}{\lambda_a-\lambda_b}
$$

投影到 $\lambda_a$ 的整个本征空间，即使该根对应多条能带。所选簇的总 $P$ 是这些 $P_a$ 的和。复芽恒等定理与实谱投影给出代数域中的 $P^2=P$ 和 $\operatorname{rank}P=r$。用像空间的列框 $U$ 及行框 $V$ 写 $P=UV,\ VU=I_r$。令 $A=V\,dU$，则 $\operatorname{Tr}(P\,dP\wedge dP)=\operatorname{tr}(dA+A\wedge A)=d\operatorname{tr}A$，因为 $\operatorname{tr}(A\wedge A)=0$。这就是行列式线的曲率。场迹和常数项证明适用于 $c_1(\det\operatorname{im}P)$，即任意有限秩谱簇的第一陈类。此处的证明针对曲率的迹与第一陈类，未分析单个矩阵元或更高陈类。对谱线，在 $T^4$ 上用来读净指标的 $c_1^2\ne0$ 已蕴含 $c_1\ne0$。

固定胞内轨道位置也可纳入该证明。若采用带常数边界酉扭转的轨道约定，覆盖空间上的基变换 $W(k)=\operatorname{diag}(e^{ik\cdot r_a})$ 使 $B=W^{-1}dW=i\operatorname{diag}(r_a\cdot dk)$ 为常系数。带曲率的迹随之增加 $d\,\operatorname{Tr}(PB)$，因为在实角邻域的局部正交框中连接矩阵增加 $U^\dagger B U$。增加项的代数原函数 $\operatorname{Tr}(PB)$ 属于 $E$ 上的一形式，所以同样可用场迹。该论证允许 $r_a$ 取任意实数。 [胞内轨道约定及边界扭转](https://doi.org/10.21468/SciPostPhys.12.4.118)

## 4. 最近邻例子的精确极点

取 $h(k_1,k_2)=d\cdot\sigma$，$\sigma$ 为 Pauli 矩阵，并令

$$
d=(\sin k_1,\sin k_2,-1+\cos k_1+\cos k_2).
$$

它只有原点与四个坐标最近邻的 Fourier 支持。写 $a=\cos k_1,\ b=\cos k_2$，则

$$
\Delta=|d|^2=1+2(1-a)(1-b),\qquad
d\cdot(\partial_1 d\times\partial_2 d)=a+b-ab.
$$

最小带隙是 $2$。由 $P=(I-\widehat d\cdot\sigma)/2$ 和 $[\sigma_j,\sigma_\ell]=2i\epsilon_{j\ell m}\sigma_m$，下带的实曲率分量为 $f=(a+b-ab)/(2\Delta^{3/2})$。北极的唯一原像为 $(0,0)$，以球面外法向定向时该点的局部度数为 $+1$，故球面积形式拉回的积分为 $4\pi$，按上面的曲率因子 $1/2$ 得下带陈数 $+1$。此模型的 $d$ 在实角上为实向量。若要求所有跃迁矩阵在同一基下逐项实，则 $H(-k)=\overline{H(k)}$，复共轭反转 $c_1$，而角反演在 $H^2$ 上保持 $c_1$。环面二次上同调无挠，所以这一额外对称性会令 $c_1=0$。

沿 $k_2=\pi$，令 $x=e^{ik_1}$。$\Delta=5-2(x+x^{-1})$，三重积为 $x+x^{-1}-1$。把曲率平方后得到单值有理函数

$$
f^2=-\frac{x(x^2-x+1)^2}{32(x-2)^3(x-\tfrac12)^3}.
$$

$x=2,1/2$ 都是三阶极点。二者处的原三重积为 $3/2$，$\Delta$ 的 Euler 导数分别为 $-3,3$，均可用有理数复算。若 $f$ 在实角截面上有有限 Fourier 支持，则 $f^2$ 的 Laurent 多项式与上式在单位圆上相等，由恒等定理相等为有理函数，和非零有限极点矛盾。三阶极点还排除了 $f$ 本身作为单值有理函数，因为有理函数平方的极点阶数为偶数。实截面在 $k_1=0,\pi$ 分别给 $1/2,-1/18$。从四维全系数看，此截面也说明第一角方向的 Fourier 指数无界。这个极点证书给出精确非截断性，未估计各阶尾项大小。

## 5. 十三格采样、坐标和度量

在四维上用四带矩阵 $H_j=h(k_1,k_2)\otimes I_2+I_2\otimes h(jk_3,k_4)$，其中 $j$ 是正整数。唯一最低带是两个下带的张量积，最小间隙为 $2$，第一陈类为 $e_{12}+j e_{34}$，平方积分是 $2j$。取 $j=3,16$，两矩阵在每轴十三个等距点、包含角原点的 $13^4$ 格上逐项相同，连续陈类平方积分却分别为 $6,32$。这对模型的 Fourier 支持都有限。原公开证书在 $13^4$ 周期格上使用闭合第五链和质量 $139/40$ 的 Wilson 核得到重叠指数。连续 Bloch 族或连续扭角族另需指定，有限格重叠指数与连续 Berry 形式的关系须由该选定族证明。用 Bloch 线丛给时空 Dirac 算子赋予扭曲，还须指定底空间的识别或拉回。 [原十三格证书](https://github.com/the-omega-institute/trureturing-experiments/blob/930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa/experiments/ch39-omega-research/replay/ch39-4194321-actual-joint-continuation.md)

整仿射换角 $k'=Mk+b$，$M\in\mathrm{GL}(4,\mathbb Z)$，只重标 Fourier 格并常系数地变换二形式。任意固定正定常 Gram 矩阵给出平移不变平坦度量。它的平行二形式和调和二形式在这些角坐标中都有常系数，所以同一有限程谱线的 Berry 曲率不能作非零陈类的调和代表。非线性微分同胚一般会改变 Fourier 支持。经它拉回的平坦度量可以在原 Bloch 角下有变系数，平行性须在该度量的平行余标架中判断。

可以构造在某个平坦度量下曲率确实平行的有限程模型。将上面的二维最近邻模型按均匀 $m\times m$ 个角位移平移，把各矩阵作为不同张量因子上的算子相加。唯一最低线是所有平移下带的张量积，间隙至少为 $2$，哈密顿量仍只有最近邻支持。其曲率密度是各平移密度之和。由 $f$ 的一致连续性，除以 $m^2$ 后的和一致收敛到 $1/(2\pi)$。例如每一固定角位移改变矩形求积取点，整张角环面可按这些取点平移分格，每格直径至多 $2\pi\sqrt2/m$，误差受 $f$ 对该距离的连续模控制。因此某个有限 $m$ 使总曲率处处为正。Moser 定理给出把它拉回常面积形式的二维微分同胚。对两个二维坐标因子取同样的构造并再次张量求和，乘积微分同胚 $\phi$ 使四维曲率 $\Omega$ 的拉回 $\phi^*\Omega$ 为常二形式。若 $g_0$ 是常平坦度量，$g=(\phi^{-1})^*g_0$ 就使原 $\Omega$ 平行。此构造的陈类随 $m$ 改变，所得度量在原坐标下非平移不变。原三模投影本身的曲率在某点满足 $\Omega\wedge\Omega=0$，其自身的退化仍排除它在任意度量下成为非零自对偶的平行场。 [Moser 方法在 Bloch 曲率中的应用](https://doi.org/10.21468/SciPostPhys.12.4.118) · [固定三模的退化检验](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7e20df83720c5f8e30d754e6b6146a87576f0c/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md)

## 6. 与已发表结果的关系

Chen、Mazaheri、Seidel、Tang 在二维严格有限程模型中证明，隔离的单带或简并平坦带组若能量恰平，第一陈数为零。其前提涉及能量。本证明允许能量随角度变化，对 Berry 曲率提出约束。该论文也给出能量恰平、陈数为零但 Berry 曲率一般非零的 Lieb 格例子。 [J. Phys. A 47, 152001 (2014)](https://doi.org/10.1088/1751-8113/47/15/152001) · [公开全文](https://arxiv.org/abs/1311.4956)

Varjas、Abouelkomsan、Yang、Bergholtz 给出二维两带的常曲率障碍，其论证允许长程跃迁及胞内轨道位置。对有处处非零曲率的多带模型，他们使用 Moser 重参数化得到恰常曲率，并展示三带与四带数值构造。其论文结尾明确询问有限程是否也禁止恰常曲率。上述场迹证明排除了固定 Bloch 角及有限 Fourier 跃迁下的非零常曲率，并排除非零陈周期分量的有限 Fourier 支持。若把拉回后的恰常曲率矩阵视为同一固定 Bloch 角中的新模型，这个结论迫使其跃迁有无限支撑。此处未推导跃迁的衰减率。 [SciPost Phys. 12, 118 (2022)，§§2–4、7](https://doi.org/10.21468/SciPostPhys.12.4.118)

该障碍约束第二问与第四问之间的一条指定桥接方案，即让有限程谱线的原 Berry 曲率同时担当 Bloch 平移不变平坦度量下的非零调和源。通量类的调和代表仍可选，具体联络随之改变。原四问要求从同一主联络无事后拟合地导出相应物理量，四问仍开放。 [原书 §33.9 的四问](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 7. 精确复算与来源

在本文件所在的 replay 目录运行以下命令。程序只用 Python 标准库，以稀疏整数 Laurent 多项式和有理数核对两条恒等式、北极度数、两个极点、实截面的取值和十三格的混叠。一般障碍由上文证明。 [复算脚本](ch39-finite-range-berry-curvature-fourier-obstruction.py)

~~~sh
python3 -B ch39-finite-range-berry-curvature-fourier-obstruction.py
~~~

| 内容 | SHA-256 |
| --- | --- |
| 固定提交 7e7e20df 的实验 README | 566b73f8aeb71960102fff3fe96428a5a40776b68ff826ee3faf7454b914acfd |
| 固定提交 7e7e20df 的四环面源 Markdown | 43c0bc590b49c29ad17c2276216de97e1eebb84478186a9a9cccabd128340b9a |
| 同提交的四环面源 Python | b6d82e3d0a19272d6d699cc2a149fac171e50ce99bc40b4b7631709776e33c45 |
| 四环面源 Python 的原始标准输出 | 9cb8fcab860e9119b22a780b16eb539c69157fd0008e9ed30e3619ff95d2b093 |
| 固定提交 9b0fe5dd 的三模味线 Markdown | b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a |
| 同提交的三模味线 Python | b0c221cf34b1b72c99e5836599946c4c6039a6b5726a9c7cd5f1111143cac6ba |
| 三模味线 Python 的原始标准输出 | 461451f4d96e16f7fd97d8f276be02078296d2cb9653bbb7e235e7b3e015138f |
| 固定提交 930dabf7 的十三格证书 Markdown | 11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb |
| Chen 等人的 arXiv 1311.4956 PDF | d1a2e72be2aa026483fd05e460f9f688fbe376a9126777087c9f80cabcc14eb1 |
| Varjas 等人的 SciPost 出版 PDF | d26708bb7e18d497bc9e8850a06ad2410cfafc51e295f89d104633b75c78ecc3 |
| 本次 Python 源码 | 18cde9aeb45cfa674a4f31eb7acb09fdb3a6ceedb74998c2397a5d8e50e5926e |
| 本次标准输出（含末尾换行） | 27757cbc857c71504aae9059ce5e0b235dd544cd50748b0be9c52e9a76db16d6 |
