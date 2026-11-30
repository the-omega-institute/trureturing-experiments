# 三柄双钟曲面的 Dirac 核恰有三个同手征零模

在 Berry 相位选出的亏格三纵向曲面上，取三重椭圆分歧覆盖作为双钟映射的全纯代表。横向取对偶椭圆曲线，给乘积取 Kähler 度量，并用拉回的全纯庞加莱线丛及其 Chern 联络扭曲自旋 Dirac 算子。按原壳混合指标 $+3$ 的取向，完整两手征核的复维数为
$$
(\dim\ker D_{\rm phys}^+,\ \dim\ker D_{\rm phys}^-)=(3,0).
$$
这个连续代表排除了额外的镜像零模对。对每一种纵向 theta 特征、每一种横向自旋平线，维数相同。选择与旋转相容的自旋线和度量时，三个零模在三阶旋转群 $C_3$ 的三个不同字符下各占一维。[原壳 Berry 选站与曲面](ch39-shell-oriented-symmetric-square.md) · [分歧覆盖、纤维长度与字符复算](ch39-shell-three-unpaired-zero-modes.py)

## 将原双钟映射变形为全纯三重覆盖

令 $\Sigma$ 表示由三个同站三角环面对拼成的亏格三曲面。旋转 $\rho$ 在中央球面的两极各有一个固定点，另外三柄被轮换。两个钟角色与 $\rho$ 对易，目标两钟环面上的作用平凡。故复合映射 $F:\Sigma\to T^2_\chi$ 在每条旋转轨道上恒定，降为 $\bar F:B=\Sigma/C_3\to T^2_\chi$。商映射 $q:\Sigma\to B$ 的度为三，两处全分歧。带分歧 Euler 公式 $-4=3\chi(B)-2(3-1)$ 给出 $B$ 的亏格为一。按原曲面与 $(\chi_1,\chi_2)$ 的定向，每柄的两个周期依次映到 $(0,1)$、$(1,0)$，故 $\deg F=-3$，$\deg\bar F=-1$。

环面之间的映射由一阶整同调映射决定同伦类。$\bar F$ 对应行列式为 $-1$ 的整矩阵，因而同伦于一个仿射微分同胚 $b:B\to T^2_\chi$。给目标配复结构成为椭圆曲线 $E$，其复定向取为原钟坐标定向的反向。经 $b$ 给商面配复结构，并在 $\Sigma$ 上通过 $q$ 拉回复坐标，在分歧点用局部坐标 $t=w^3$ 补齐。于是 $h=b\circ q:\Sigma\to E$ 是全纯有限平坦三盖，$\Sigma$ 的复定向仍是原曲面定向。这一同伦改变纵向双钟映射的光滑代表，保留了壳环给定的两个整周期与混合第一陈类。[原三柄的面积配对与符号](ch39-cyclic-index-three-minimum-genus.md)

取 $\widehat E=\operatorname{Pic}^0(E)$，将 $\mathcal P$ 规一化为在两条零截面上平凡的庞加莱线丛。按原 Wilson 绕数标记横向圆周，取 $c_1=\sum_i dy_i\wedge h^*d\chi_i$ 的约定。对偶椭圆的复定向也反于原 $(y_1,y_2)$ 定向。例如在反向复坐标 $z=\chi_1-i\chi_2$ 中，平坦联络参数 $y_1d\chi_1+y_2d\chi_2$ 的 $(0,1)$ 部分以 $y_1-iy_2$ 为复线性坐标，乘一个固定非零复常数不改变定向。因此 $X=\Sigma\times\widehat E$ 的复乘积定向与给 $I=+3$ 的原四维乘积定向相反。

## 沿横向椭圆计算所有上同调

任取纵向自旋线 $S^2=K_\Sigma$。横向自旋线是 $\widehat E$ 上的二挠平线；以下允许任意额外平坦扭曲，合并记为 $\eta\in\operatorname{Pic}^0(\widehat E)$。用乘积 Kähler 度量、自旋联络和庞加莱线的 Hermitian Chern 联络。两手征自旋 Dirac 算子的核在复取向下分别是下列全纯线丛的偶、奇次 Dolbeault 上同调：
$$
\mathcal L=(h,\mathrm{id})^*\mathcal P\otimes
\operatorname{pr}_{\Sigma}^{*} S\otimes
\operatorname{pr}_{\widehat E}^{*}\eta .
$$
这是 Kähler 自旋恒等式 $D=\sqrt2(\bar\partial+\bar\partial^*)$ 和 Hodge 定理的直接应用。

先令 $\pi:E\times\widehat E\to E$ 且 $N=\mathcal P\otimes\operatorname{pr}_{\widehat E}^*\eta$。在 $\widehat E$ 上选一点 $b_0$。沿除子 $E\times\{b_0\}$ 扭一次，得到
$$
0\longrightarrow N\longrightarrow N(b_0)
 \longrightarrow N(b_0)|_{E\times\{b_0\}}\longrightarrow 0 .
$$
每条椭圆纤维上的 $N_x(b_0)$ 次数为一，Riemann–Roch 和 Serre 对偶给出 $h^0=1,h^1=0$。故在 $E$ 上，$R\pi_*N$ 由两个线丛之间的求值映射表示，源在次数零、靶在次数一。

纤维上任意非零截面恰有一个简单零点 $\phi(x)$，由 $\mathcal O(\phi(x)-b_0)=\mathcal P_x\otimes\eta$ 确定。椭圆的 Abel 映射和双对偶同构表明 $\phi:E\to\widehat E$ 是同构与平移的复合。局部选取上述截面的全纯生成元，其零除子是图像 $y=\phi(x)$，沿每条纤维重数一。该图像与 $y=b_0$ 横截相交，故求值映射在唯一的 $x_\eta$ 有一个简单零点，满足 $\mathcal P_{x_\eta}\otimes\eta\simeq\mathcal O$。两线丛之间的映射作为层态射单射，余核是支持在 $x_\eta$ 的长度一层。于是
$$
R\pi_*N\simeq\mathbb C_{x_\eta}[-1].
$$
一维纤维因子的标架可任取；未扭曲时 $x_\eta=0$。特别纤维上的平凡线本身有 $h^0=h^1=1$，上述推前的次数零层却为零；简单零点的两项复形保留了这个基变换现象。

沿 $h$ 作平坦基变换，再用投影公式，得到
$$
R(\operatorname{pr}_\Sigma)_*\mathcal L
 \simeq (\iota_\eta)_*(S|_{Z_\eta})[-1],
\qquad Z_\eta=h^{-1}(x_\eta)
$$
其中 $\iota_\eta:Z_\eta\hookrightarrow\Sigma$ 是闭嵌入，式中略去一个常数一维因子。$Z_\eta$ 依概形纤维取重数，长度恒为三。一般纤维有三个点，全分歧纤维在一点的局部代数为 $\mathbb C[w]/(w^3)$。零维层只有零阶全局上同调，张量线丛保持其长度。因此
$$
(h^0(X,\mathcal L),h^1(X,\mathcal L),h^2(X,\mathcal L))=(0,3,0).
$$
复取向下正负核为 $(0,3)$，指标为 $-3$。原四维取向颠倒，手征算子随之变号，正负核交换为 $(3,0)$。只改用对偶线 $\mathcal P^\vee$ 会反转两个混合项，保持 $c_1^2$，不足以交换这两个手征标签。

## 显式分歧模型与三种旋转字符

可取椭圆曲线 $E:y^2=x^3-x+1$，无穷远点为 $O$。直线 $y=1-x/2$ 在 $Q=(0,1)$ 处相切，还经过 $P=(1/4,7/8)$。代入得 $x^2(x-1/4)$，所以 $f=y-1+x/2$ 的除子为 $P+2Q-3O$。令 $t^3=f$ 并取归一化，得到连通的三循环覆盖，因 $\operatorname{ord}_P(f)=1$ 保证 $f$ 非立方。两处局部单值变换的指数为 $1,2\bmod3$，无穷远点不分歧。Riemann–Hurwitz 给出亏格三。该方程给出一张可精确核算的同型分歧数据实例；前面的计算直接适用于原商面产生的覆盖。[有理切线、幂零矩阵与字符检查](ch39-shell-three-unpaired-zero-modes.py)

记两个全分歧点在 $\Sigma$ 上的原像为 $P',Q'$。拉回 $E$ 上的非零全纯一形式可见 $K_\Sigma\simeq\mathcal O(2P'+2Q')$，故 $S=\mathcal O(P'+Q')$ 是显式的 $C_3$ 不变自旋线。其不变除子提供线性化，若平方线性化相差一个字符，可扭转 $S$ 的提升以弥合，因为 $\mathbb Z/3$ 上乘二可逆。对任意可如此线性化的自旋选择，取 $C_3$ 不变的 Hermitian 度量和相应联络，作用与 Dirac 算子对易。

非分歧纤维上三个一维取值被循环置换，得到正则表示。分歧纤维有按 $1,w,w^2$ 的滤层，切坐标 $w$ 的权为 $+1$ 或 $-1\bmod3$。张量线在该点的权若为 $a$，三个相继商的权为 $a,a\pm1,a\pm2$。有限群的复表示半单，故三种权在真正的零模空间中仍各出现一次。这一结论同时覆盖两种相反分歧和所有 $\eta$。

## 中性标量对味混合的条件

若将这个 Dirac 算子外张量一个带平凡联络的内部表示空间 $V$，每个内部权分量都复制相同的三个零模，总核为原核张量 $V$。这一操作本身只乘内部重数。把上、下型 Yukawa 顶角引入后，还须另外提供左右表示、标量与耦合。

若两种夸克质量映射共享上述三个旋转字符各一的左空间，保持同一精确酉 $C_3$ 对称，产生质量的标量真空为旋转中性，则 $Y_uY_u^\dagger$ 与 $Y_dY_d^\dagger$ 都与左旋转对易。三个不同字符的共同标架使两个厄米矩阵同时对角。若上下质量各自非简并，CKM 只余重排与重相位，Jarlskog 不变量 $J=0$。这个条件后果不决定三个质量的数值。含非中性真空、显式破缺或带重数的左字符时，需重新计算允许的耦合。

这里通过特定的全纯同伦代表、乘积 Kähler 几何及 Chern 联络求得完整核。原离散 Wilson 核及任意非全纯联络的镜像对数仍须由各自的谱决定。
