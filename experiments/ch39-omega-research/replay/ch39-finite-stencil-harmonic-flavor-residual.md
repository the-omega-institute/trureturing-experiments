# 固定 36 带的有限程味线逼近四环面的调和曲率

固定 $T^4=(\mathbb R/\mathbb Z)^4$ 的取向 $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$，取 $z=e_{12}+3e_{34}$ 和 $g=dx_1^2+dx_2^2+dx_3^2+9dx_4^2$。存在一列显式的 36 带有限程厄米 Bloch 哈密顿量，其最低带保持 $c_1=z$，与其余带的谱隙一致趋于 $2$。最低带的实 Berry 曲率以 $C^1$ 一致趋向 $F_0=2\pi(e_{12}+3e_{34})$。在同一个 $g$ 上，纯欧氏 $\Lambda=0$ Einstein–Maxwell 残差可任意小。位置 Fourier 截断取 $N=65\,536$ 时，曲率范数误差小于 $7\times10^{-15}$，应力算子范数小于 $2\times10^{-13}$，$\|d\star_g F_N\|_\infty<6\times10^{-9}$。以下各界覆盖连续环面。

## 固定模型和低维能带的误差下界

用 $\nabla^2=-iF$，所以 $[F/(2\pi)]=z$。在正交余标架 $(dx_1,dx_2,dx_3,3dx_4)$ 中，$F_0=2\pi(\theta^{12}+\theta^{34})$ 是平行自对偶形式。于是 $dF_0=d\star_g F_0=0$，且 $T(F_0)=0$。平直性给出 $\operatorname{Ric}=R=0$，故 $(g,F_0)$ 是固定公开证书的精确零宇宙常数分支的一例。这里 $x_i=k_i/(2\pi)$ 是周期为一的无量纲坐标。长度 $(1,1,1,3)$ 用同一长度单位给出。正交曲率分量按长度的负二次方计，曲率的一阶导数和二次应力分别按负三次和负四次方计。通过指定同一个带标记环面来比较 Bloch 曲率与欧氏模型中的二形式。 [固定欧氏 Einstein–Maxwell 证书](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7e20df83720c5f8e30d754e6b6146a87576f0c/experiments/ch39-omega-research/replay/ch39-three-family-torus-einstein-maxwell-source.md)

原三带线通过绕数 $1,3$ 的两个两带投影和对称压缩得到 $z$，其有限 Fourier 实现保持能隙与陈类。原 Berry 曲率在 $k_1=k_2=\pi/2$ 有核方向。其实任意三带光滑谱线都有某点曲率退化。谱线映射 $T^4\to\mathbb{CP}^2$ 把重言线的非退化曲率拉回。若拉回处处非退化，映射的微分处处可逆。紧性使这一局部微分同胚成为到连通 $\mathbb{CP}^2$ 的覆盖，而 $\mathbb{CP}^2$ 单连通，$T^4$ 的基本群为 $\mathbb Z^4$。在退化点，取近似曲率的单位核向量 $v$，则 $\|(F_0-F)v\|=2\pi$，因此 $4\times4$ 反对称分量矩阵的算子范数误差至少为 $2\pi$。同样的排除适用于三带以下，因为这些谱线也可嵌入同一个平凡三带丛。 [原三带味线与有限 Fourier 证书](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md) · [Hatcher, Algebraic Topology, §0, 复射影空间的胞腔结构](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf)

同一误差下界也适用于四带。若某个四带投影的曲率满足 $\|F-F_0\|_{\mathrm{op},\infty}<2\pi$，整条直线 $F_t=F_0+t(F-F_0)$ 都非退化，因为 $F_0$ 在该正交标架的最小奇异值是 $2\pi$。各 $F_t$ 的相容复结构可连续选取，因此切丛在 $F$ 的相容复结构下仍有 $c_1=c_2=0$。按重言线的符号选取射影辛形式，谱线映射于是给出到 $\mathbb{CP}^3$ 的辛浸入。切丛与复法线的直和使拉回切丛的 $c_2$ 为零，但射影 Euler 序列给出其积分 $6\langle z^2,[T^4]\rangle=36$。这排除了小于 $2\pi$ 的一致误差。下面采用 36 带，以便显式估计每个 Fourier 系数和截断余项。[四带的陈类障碍](https://github.com/the-omega-institute/trureturing-experiments/blob/0dd210e5012676f45aa00fcbf673c289b21a446b/experiments/ch39-omega-research/replay/ch39-minimum-berry-bands-flat-flavor-gravity.md)

## 常曲率的光滑线等距嵌入

先在 $(x,y)\in T^2$ 构造通量 $m\in\{1,3\}$。取三个位置中心 $a_j=j/3$，$j=0,1,2$。对覆盖空间上的 $x$，令 $s_j=\lfloor x-a_j+1/2\rfloor$、$\xi_j=x-s_j$、$d_j=|\xi_j-a_j|$。在第 $j$ 个图上 $d_j<1/4$。定义宽度序列
$$
 w_1=\cdots=w_{12}=1/16,\qquad w_{12+r}=2^{-r-2}\quad(r\ge1).
$$
记 $S(t)$ 为独立均匀变量 $\mathrm{Unif}[0,w_j]$ 之和的分布函数。宽度和为 $1$，故 $S$ 在 $t\le0$ 为 $0$、在 $t\ge1$ 为 $1$，且 $S(1-t)=1-S(t)$。任意 $r\ge1$，对最前 $r-1$ 个盒核各取一次分布导数，再以第 $r$ 个盒核的密度上界和其余概率卷积估计，得
$$
 \|S^{(r)}\|_\infty\le\frac{2^{r-1}}{w_1\cdots w_r}.
$$
保留至少两个未微分的盒核使所得密度连续，故 $S$ 光滑，各正阶导数在端点消失。

取
$$
 A_j(x)=\cos\!\left[\frac{\pi}{2}S\big(6(d_j-1/12)\big)\right],\qquad
 b_{j,\sigma}=A_j\sqrt{\frac{1+\sigma\xi_j}{2}},\qquad \sigma\in\{-1,1\}.
$$
支撑外定义 $b_{j,\sigma}=0$。$A_j$ 在 $d_j\le1/12$ 等于 $1$，在 $d_j\ge1/4$ 等于 $0$。相邻图交叠时两个 $S$ 的输入相加为 $1$，故窗函数的平方和为一。支撑内 $\xi_j\in[-1/4,11/12]$，两个根号内的权重都至少为 $1/24$。各分量在图边界平坦拼合，且
$$
 u_{m;j,\sigma}(x,y)=b_{j,\sigma}(x)\,e^{-2\pi i m(s_j+\sigma)y},\qquad
 \|u_m\|=1 .
$$
$u_m(x+1,y)=e^{-2\pi i my}u_m(x,y)$，$u_m(x,y+1)=u_m(x,y)$。乘子给出与覆盖空间局部连接相配的单位框变换。设 $p_\sigma=(1+\sigma\xi_j)/2$，则
$$
 \sum_\sigma p_\sigma=1,\qquad
 \sum_\sigma p_\sigma(s_j+\sigma)=s_j+\xi_j=x .
$$
对 $x$ 的实振幅项相加为 $\frac12\,d\|u_m\|^2=0$，故 $u_m^*du_m=-2\pi i m x\,dy$。这同时核对常曲率、通量的正号和等距嵌入对联络的保持。

令 $P_m=u_mu_m^*$，它是周期光滑的 $6\times6$ 厄米投影。取 $P=P_1(x_1,x_2)\otimes P_3(x_3,x_4)$。张量单位框的连接相加，故谱线的曲率精确为 $F_0$。其整类与原三带线相同，且 $\langle z^2,[T^4]\rangle=6$。固定证书中规范线的整类若照原样配对，七个净指标仍是 $+3$。平带哈密顿量 $H=I_{36}-2P$ 的谱恰为单重 $-1$、35 重 $+1$。

## Fourier 截断、跃迁系数与导数

在 $0\le x<1$ 上，活跃分量的 $s_j$ 只能为 $0,1$，相位指数 $s_j+\sigma$ 取值于 $\{-1,0,1,2\}$。所以 $P_m$ 在 $y$ 上精确只有 $|\ell|\le3m$。记 $P_{m,N}$ 为保留 $|n|\le N$ 的 $x$ Fourier 截断，定义
$$
 H_N=I_{36}-2P_{1,N}\otimes P_{3,N}.
$$
取 Fourier 约定 $e^{2\pi i(nx+\ell y)}$。矩阵元的系数为
$$
 \widehat P_m(n,\ell)_{j\sigma,h\tau}
 =\int_0^1 b_{j,\sigma}(x)b_{h,\tau}(x)
 \mathbf 1_{\{\ell=-m(s_j+\sigma-s_h-\tau)\}}\ e^{-2\pi i nx}\,dx .
$$
指标函数的切换处有一个窗函数及其各阶导数为零，故积分振幅光滑。$H_N$ 在整数四位移 $(n,\ell,n',\ell')$ 上的系数为 $-2\widehat P_1(n,\ell)\otimes\widehat P_3(n',\ell')$，另在零位移加 $I_{36}$。因此跃迁的逐轴范围为 $(N,3,N,9)$，且系数在反向位移共轭转置。范围是晶格位移的整数坐标。若采用 Manhattan 距离，半径至多 $2N+12$。对零频对角项，窗函数关于各自中心对称，三个窗的平方积分因平移相等且合计为一，所以 $\widehat P_m(0,0)_{j\sigma,j\sigma}=(1+\sigma a_j)/6$。例如 $j=h=0$ 的位点对角元为 $17/18$。 [NIST DLMF §1.8，Fourier 展开与收敛](https://dlmf.nist.gov/1.8)

系数可逐项算到任意给定误差。保留前 $J=12+d$ 个盒核，有限分布函数可用单纯形体积容斥求值
$$
 S_J(t)=\frac{1}{J!\prod_{j\le J}w_j}
 \sum_{B\subseteq\{1,\ldots,J\}} (-1)^{|B|}
       \left(t-\sum_{j\in B}w_j\right)_+^J .
$$
尾宽 $a_J=2^{-d-2}$ 给出 $S_J(t-a_J)\le S(t)\le S_J(t)$，区间宽度不超过 $16a_J$。取 $M$ 等分中点，用 $S_J$ 算三角窗，用有理的 Machin 公式和 Taylor 余项界把每个三角函数分量算到 $2^{-b}$，并用整数平方根给根号同样的误差。平方根及窗幅都在 $[0,1]$，相乘和相位因子的总取样误差不超过 $16\,2^{-d}+5\,2^{-b}$。积分振幅的前两阶导数界为 $314$ 和 $158000$，如下所证，故每个实、虚区间分量的中点误差不超过
$$
 \frac{158000+4396|n|+49n^2}{24 M^2}.
$$
脚本还把输出中心的舍入计入半径。令 $M,d,b$ 各自增大即可计算任一精确系数。以单个矩阵元为单位生成系数可避开完整四维系数表的存储。

**导数常数。** 令 $\rho=1/128$。在窗的过渡区，$S$ 与斜率 $\pm6$ 的仿射函数复合。角度 $\vartheta=(\pi/2)S$ 的 $1$ 到 $12$ 阶 Taylor 系数绝对值，以 $\rho^r$ 加权求和，上界为 $(\pi/4)(e^{3/2}-1)<11/4$。把余弦在实中心展开，截断取形式 Taylor 系数，绝对值加权和小于 $e^{11/4}<16$。根号项的对应界为 $(1-12\rho)^{-1}=32/29$，这来自 $p_\sigma\ge1/24$、$|p'_\sigma|=1/2$ 和 $|\binom{1/2}{r}|\le1$。于是每个 $b$ 的 $12$ 阶加权和小于 $18$，显式界
$$
 \|\partial_x^{12}P_m\|_\infty\le A:=6\cdot18^2\cdot12!\cdot128^{12}
$$
使用了 $6\times6$ 矩阵的算子范数不超过六倍最大矩阵元。此论证仅使用有限阶系数，窗可以具有平坦端点。

低阶使用更小的常数。由 $S',S''$ 的界得 $|\vartheta'|<151$、$|\vartheta''|<29000$，故 $|A_j'|<151$、$|A_j''|<52000$。根号的两阶导数界为 $6,36$，于是 $|b'|\le157,\ |b''|\le54000$。积分振幅的一阶界为 $2\cdot157=314$，二阶界至多为 $2\cdot54000+2\cdot157^2<158000$。令 $Y=m^{-1}\partial_y$。活跃矩阵元的相位在 $Y$ 方向每求导一次放大至多 $21$，因为 $6<2\pi<7$。得到
$$
 \|P_{m,x}\|\le1884,\quad \|Y P_m\|\le126,\quad
 \|P_{m,xx}\|\le944000,\quad
 \|Y P_{m,x}\|\le39564,\quad \|Y^2P_m\|\le2646 .
$$
这些范数取全域上确界。分部积分 12 次后，$|n|>N$ 的第 $n$ 项及其 $p,q$ 阶导数受 $A\,21^q(2\pi|n|)^{p-12}$ 控制。用积分估计两侧整数尾，得到
$$
 \|\partial_x^pY^q(P_{m,N}-P_m)\|_\infty
 \le \frac{2 A\,21^q}{6^{12-p}(11-p)N^{11-p}}
 \qquad (p+q\le2).
 \tag{1}
$$

## 谱隙与 Berry 投影误差

用常正交导数 $D=(\partial_1,\partial_2,\partial_3,\partial_4/3)$。取 $h=1/16384$，并用截断的导数范数
$$
 \|M\|_{k,h}=\sum_{|\alpha|\le k}\frac{h^{|\alpha|}}{\alpha!}
                      \|D^\alpha M\|_\infty,\qquad 0\le k\le2 .
$$
Leibniz 公式给出次乘性，也适用于两个因子的张量积。对各 $k$，将式 (1) 按此加权求和，记为 $e_k$。上面的低阶常数给出精确模型的单因子范数上界 $B_0=1$ 和 $B_1=B_2=9/8$，因为
$$
 1+(1884+126)h+(944000/2+39564+2646/2)h^2<9/8 .
$$
分解张量误差得 $\|H_N-H\|_{k,h}\le a_k:=2e_k(2B_k+e_k)$。特别地，$a_0,a_1,a_2$ 分别按 $O(N^{-11}),O(N^{-10}),O(N^{-9})$ 衰减。

若 $a_2\le1/6$，Weyl 界把最低带限制在 $[-1-a_0,-1+a_0]$，把其余带限制在 $[1-a_0,1+a_0]$。因此两带簇间的全域谱隙以及每点的直接谱隙都在 $[2-2a_0,\,2+2a_0]$。同一谱隙下界控制 $H+s(H_N-H)$ 的整个 $0\le s\le1$ 同伦，所以最低带投影 $Q_N$ 给出的谱线与 $P$ 同构。

沿圆 $\Gamma:|\zeta+1|=1/2$，$R=(\zeta I-H)^{-1}=(\zeta I+H)/(\zeta^2-1)$。其零阶范数至多为 $2$。由 $|\zeta^2-1|\ge3/4$ 及张量导数界，
$$
 \|R\|_{k,h}\le2+\frac83((9/8)^2-1)<3 .
$$
由于 $\|R(H_N-H)\|_{k,h}\le1/2$，Neumann 级数给 $\|R_N\|_{k,h}\le6$。用第二预解式 $R_N-R=R_N(H_N-H)R$，再在 $\Gamma$ 上作 Riesz 积分，得 $\|Q_N-P\|_{k,h}\le9a_k$。记 $d_0=9a_0,\ d_1=9a_1/h,\ d_2=18a_2/h^2$，则每项 $0,1,2$ 阶导数误差分别由 $d_0,d_1,d_2$ 控制，$d_2$ 含重复求导时的多重指标阶乘。 [Teschl, Mathematical Methods in Quantum Mechanics, 第二预解式与谱定理](https://www.mat.univie.ac.at/~gerald/ftp/book-schroe/schroe.pdf)

## 固定度量上的 Einstein–Maxwell 残差

在实曲率约定下，$F(P)_{ab}=i\operatorname{tr}\big(P[D_aP,D_bP]\big)$，可由局部单位框的 $i\,d(u^*du)$ 验证。令 $M_1=1884,\ M_2=M_1^2$。精确张量投影的各项一、二阶导数分别由 $M_1,M_2$ 控制。二阶导数在同一因子内用上述低阶常数，跨因子用一阶范数的乘积。令 $U_1=M_1+d_1$。秩一投影之差秩至多为二，所以 $\left|\operatorname{tr}((Q_N-P)X)\right|\le2d_0\|X\|$，而 $\left|\operatorname{tr}(Q_N X)\right|\le\|X\|$。展开一个交换子之差，得到每个正交分量的界
$$
 |(F_N-F_0)_{ab}|
 \le c_0:=4d_0M_1^2+2d_1(M_1+U_1).
$$
对任意光滑投影 $L$，$D_aL$ 相对于 $L$ 的像与核为非对角块，故 $\operatorname{tr}(D_cL[D_aL,D_bL])=0$。余下的两项各是带一个二阶导数的交换子。这给出
$$
 |D_c(F_N-F_0)_{ab}|
 \le c_1:=8d_0M_1M_2+4(d_2U_1+M_2d_1).
$$
因此 $\|F_N-F_0\|_\infty\le3c_0$，按 $O(N^{-10})$ 衰减。$F_N$ 是曲率，局部为外微分，所以 $dF_N=0$ 精确成立。每个 $d\star_g(F_N-F_0)$ 的正交三形式分量至多为 $3c_1$，因此 $\|d\star_gF_N\|_\infty\le6c_1=O(N^{-9})$。Hodge 星在该正交标架中为常系数。这个 Maxwell 界用到了哈密顿量的二阶导数。

若反对称分量矩阵为 $C$，应力为 $T(C)=CC^{\mathsf T}-\frac14\|C\|_{\rm HS}^2 I$。$C_0$ 的算子范数为 $u=2\pi$，Hilbert–Schmidt 范数为 $2u$。$\Delta C$ 的两种范数分别不超过 $3c_0$ 与 $4c_0$。展开平方得到
$$
 \|T(F_N)\|_{\infty,\mathrm{op}}
 \le 10u c_0+13c_0^2 \le70c_0+13c_0^2=O(N^{-10}).
$$
源证书的耦合常数为 $\kappa=8\pi G/e^2$。固定 $g$ 和 $\Lambda=0$ 时，Einstein 张量为零，方程残差为 $-\kappa T(F_N)$，故范数的界还需乘 $\kappa$。精确的无源 Maxwell 方程在固定 $g$ 和固定类上要求 $F=F_0$，因为调和代表唯一。光滑 $H$ 实现精确解。有限支撑序列给出上述残差控制，某个有限步能否达到精确曲率仍待证。

## 复算与适用范围

在 replay 目录运行两条命令。第一个命令给出 $N=65536$ 的有理上界，两个谱簇的间距在 $2\pm10^{-24}$ 内。可用 --cutoff 指定别的 $N$，或逐次把 $N$ 加倍，直到式 (1) 推出的所有上界低于所需容差。第二个命令给出 $\widehat P_1(0,2)_{0,1}$ 的有理包围，实部中心为 $10869/65536$，虚部中心为零，各分量半径为 $925/16384$。0 到 5 的行列按 $(0,-),(0,+),(1,-),(1,+),(2,-),(2,+)$ 排列。 [复算源码](ch39-finite-stencil-harmonic-flavor-residual.py)

~~~sh
python3 -B ch39-finite-stencil-harmonic-flavor-residual.py
python3 -B ch39-finite-stencil-harmonic-flavor-residual.py --factor-coefficient 1 0 2 0 1 --panels 512 --depth 9 --bits 16
~~~

复算采用 Python 标准库和有理数算术。谱隙、误差界和给定度量下的通量计算依赖上面的全域不等式。脚本另对 154 组活跃图与格点核对线性权重和移位乘子中整数部分。36 带与较大的跃迁范围来自本构造，原算术联络如何在其固定半径内产生该线、选择代数与作用量，以及欧氏数据如何给出洛伦兹动力学，均属原问题仍需建立的环节。原四问保持开放。 [原四问总表](https://github.com/the-omega-institute/trureturing-books/blob/d9cf471af3eeb2744bc432a4082ffd94cde235dc/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

| 固定输入 | SHA-256 |
| --- | --- |
| 欧氏 Einstein–Maxwell Markdown，7e7e20df | 43c0bc590b49c29ad17c2276216de97e1eebb84478186a9a9cccabd128340b9a |
| 欧氏 Einstein–Maxwell Python，7e7e20df | b6d82e3d0a19272d6d699cc2a149fac171e50ce99bc40b4b7631709776e33c45 |
| 欧氏 Einstein–Maxwell Python 的标准输出 | 9cb8fcab860e9119b22a780b16eb539c69157fd0008e9ed30e3619ff95d2b093 |
| 原三带线 Markdown，9b0fe5dd | b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a |
| 原三带线 Python，9b0fe5dd | b0c221cf34b1b72c99e5836599946c4c6039a6b5726a9c7cd5f1111143cac6ba |
| 原三带线 Python 的标准输出 | 461451f4d96e16f7fd97d8f276be02078296d2cb9653bbb7e235e7b3e015138f |
