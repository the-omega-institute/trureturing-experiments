# 周期扭转下重双重态 Dirac 算子的可逆见证

在方形平坦自旋四环面上，取周期自旋结构、单位扭转字符及平凡弱联络。固定 $c_1(B)=e_{12}+3e_{34}$ 与 $m=3,\ x=y=-6$。存在同一条 $B$ 上的光滑酉联络和光滑标准模型单态 Yukawa 剖面，使完整重双重态 Dirac 算子可逆。每个弱分量的二阶矩阵由 54 个可逆的二阶反对称块组成。严格谱隙下界包含所有高 Landau 能级。逐点质量仍有零集。[固定逐点质量证书](ch39-three-family-flux-proton-remnant-mass-obstruction.md)

## 背景、联络与剖面

写 $X=(\mathbb R/\mathbb Z)^4$，坐标依次为 $(x,y,u,v)$，使用标准体积及乘积度规。在覆盖空间上取
$$
\nabla^B_\eta=d-2\pi i(x\,dy+3u\,dv)+\frac{i\eta}{6}h(u)\,dx,\qquad
h(u)=\cos(2\pi(u-c_u)),\qquad
(c_x,c_u)=(5/12,17/36).
$$
$x$ 和 $u$ 各平移一周期时，截面分量分别乘 $e^{2\pi i y}$ 与 $e^{6\pi i v}$。最后一个联络项是全局光滑的纯虚一形式，曲率增量为 $(i\eta/6)h'(u)\,du\wedge dx$。$h$ 的平均值为零，联络增量的调和投影也为零。物理可容许性在此指光滑、有限作用及规范协变，经典场方程和标量势极小化属于额外条件。两物理手征的联络取同一个 $\nabla^B_\eta$ 的 $-6,+6$ 次幂，依次记相应线为 $E,F$。弱丛的平行平凡化给出这组数据的两份相同拷贝。

记 $\delta=1/64$。取标准偶光滑截断 $0\le\chi\le1$，在 $[-\delta/2,\delta/2]$ 取 1，在 $\mathbb R\setminus(-\delta,\delta)$ 取 0。例如令 $b(t)=e^{-1/t}$ 于 $t>0$，其余取 0，并取
$$
 \chi(a)=
 \frac{b(\delta^2-a^2)}
 {b(\delta^2-a^2)+b(a^2-\delta^2/4)}.
$$
在 $0<x,u<1$ 的平凡化中，取 $B^{12}$ 的截面
$$
 m_0=\chi(x-c_x)\chi(u-c_u)\,e^{2\pi i(5y+17v)}.
$$
剖面在此平凡化的边缘为零，按跃迁函数延拓便给出全局光滑截面。取质量 $M=\mu m_0\,1_{\mathbb C^2}$。另取三份 $B^3$ 光滑截面共同无零点，如固定证书的 $\mathbb {CP}^2$ 三坐标拉回。它们在每一点都给出精确 $\mathbb Z_3$ 稳定子。只给该重双重态配对赋予所写的 Yukawa 系数。轻场用原残余字符，剖面也保持轻重分块。[三份荷 3 的光滑见证](ch39-three-family-flux-proton-remnant-mass-obstruction.md#三份无共同零点的光滑见证)

每个弱分量采用反自伴欧氏动能 $D^\pm$，即 $D^-=-D^{+\dagger}$。取相同的质量及其厄米共轭，构造
$$
 T_{\eta,\mu}=
 \begin{pmatrix}D^+_{E,\eta}&\mu m_0^\dagger\\
 \mu m_0&D^-_{F,\eta}\end{pmatrix}
 \colon H^1(S^+\!\otimes E\oplus S^-\!\otimes F)
 \longrightarrow L^2(S^-\!\otimes E\oplus S^+\!\otimes F).
$$
完整自伴算子为 $\mathcal D=\left(\begin{smallmatrix}0&T^\dagger\\T&0\end{smallmatrix}\right)$，并取两个弱分量的直和。以下证明 $T$ 双射，并给出 $L^2$ 逆的范数界。

## Clifford 选择、Gram 矩阵与共轭

在 $\Lambda^\bullet\mathbb C^2$ 上记楔乘为 $a_j^\dagger$，缩并为 $a_j$。取 $\gamma_{2j-1}=a_j^\dagger+a_j,\ \gamma_{2j}=i(a_j^\dagger-a_j)$ 及 $D=\sum\gamma_\ell\nabla_\ell$。正手征为偶次数，自旋基记作 $1,e_1,e_2,e_{12}$，此处 $e_1,e_2$ 是旋量外代数生成元。对正荷 $F$，两个升次数的导数分别为 $A_x=\nabla_x+i\nabla_y,\ A_u=\nabla_u+i\nabla_v$，降次数的是 $-A_x^\dagger,-A_u^\dagger$。在 $e^{2\pi i(ny+jv)}$ 模上，
$$
 A_x=\partial_x+2\pi N(x-n/N),\qquad
 A_u=\partial_u+2\pi L(u-j/L),\qquad (N,L)=(6,18)
$$
（$\eta=0$）。对应振子 $A_x^\dagger A_x$ 与 $A_u^\dagger A_u$ 的步长为 $4\pi N,4\pi L$。在 $D^\dagger D$ 中，占据生成元 $e_j$ 另加对应步长。故 $F$ 的零模只有空自旋分量，补空间的最小奇异值至少 $\sqrt{4\pi N}>8$。

在二维磁场 $K>0$ 中，用下面的函数作零模基，指标 $r$ 取 $0,\ldots,K-1$。
$$
 f_{K,r}(a,b)=(2K)^{1/4}
 \sum_{t\in\mathbb Z} e^{2\pi i(r+Kt)b}\,
       e^{-\pi K(a-r/K-t)^2}.
$$
不同指标的 Fourier 支撑不交。同一指标先积周期 $b$，再将 $a$ 的高斯平方积分按 $t$ 拼成 $\int_{\mathbb R}e^{-2\pi K a^2}da$。因此 Gram 矩阵为单位阵。任意零模都由振子基态的 Fourier 系数给出，跃迁函数把这些系数按模 $K$ 连接。故 $F$ 的零模正交归一基为 $f_i\,1$，其中 $i=(r,s)$，$f_i=f_{N,r}(x,y)f_{L,s}(u,v)$。共有 $NL=108$ 个。

自旋反线性等距 $J$ 在上述基上把 $(1,e_1,e_2,e_{12})$ 依次映为 $(e_{12},e_2,-e_1,-1)$，并共轭系数和味线。它与各 $\gamma_\ell$ 及共轭后的实几何联络相容，且 $J^2=-1$。周期条件下它交换 $F,E$，所以 $E$ 的零模基为 $J(f_i\,1)=\bar f_i e_{12}$，有相同 Gram 矩阵和补空间隙。两种动能各有 $216$ 个正手征零模，负手征无零模。复算字段 `indices` 按两份正手征算子计。在耦合算子中，第二个对角块取负手征伴随算子，两块的 Fredholm 指标分别为 $+216$ 与 $-216$。任意标量质量的一阶零模矩阵都含自旋因子 $\langle 1,e_{12}\rangle=0$。动能扰动自身也没有跨越这两个丛的零模矩阵。固定常曲率、只变标量质量时，Schur 矩阵的偶次项因丛交换数为偶而消失。三次是这两条选择规则留下的首个候选，它容许两次传播各改变一个自旋占据位。以下使用一个质量顶角与一个联络顶角，给出联合二阶的实际非零项。

在共轭联络下，若 $\psi_i(\eta)$ 是 $F$ 的正手征零模基，$\langle \psi_i(\eta),m_0 J\psi_j(\eta)\rangle$ 是复反对称矩阵。逐点自旋反对称性来自 $J^2=-1$ 和 $m_0$ 的标量作用。反线性关系在这对共轭丛之间交换零模。每个弱分量的矩阵阶数为偶数 $108$，所以这种反对称性容许满秩。若采用弱基本表示的赝实共轭，$J$ 在平行弱基上还乘一个反对称不变张量。这给出两个反对称因子的张量积，仍容许满秩。

## 混合二阶矩阵

令 $R_0$ 是 $T_{0,0}$ 在核和余核正交补之间的逆，投影分别记 $P_{\rm in},P_{\rm out}$。由补空间隙和有界扰动，小 $\eta$ 下两个动能仍各有 $108$ 个正手征零模。可以取 $\psi_i(0)=f_i\,1$ 的光滑基并令 $\psi_i'(0)$ 与核正交。其构造是用补空间右逆校正 $f_i\,1$，再用接近单位的 Gram 矩阵归一化，后一步的线性项为零。线性方程给出
$$
 \psi_i'(0)=(-D_F^-D_F^+)^{-1}_{\perp}D_F^-\,(i h\gamma_1)(f_i\,1).
$$
$D^-_F(h f_i e_1)$ 的 $e_{12}$ 分量是 $-A_u(hf_i)=-h'f_i$。定义
$$
 K f_i=(A_x^\dagger A_x + A_u^\dagger A_u+4\pi(N+L))^{-1}(h' f_i).
$$
因此 $\psi_i'(0)$ 的顶分量为 $-i K f_i$。空分量在下式中由自旋正交性消去。有效矩阵的混合系数为
$$
 H_{ij}=i\int_X m_0\big(\overline{K f_i}\,\bar f_j-\bar f_i\,\overline{K f_j}\big).
$$
对 $\eta=\mu=\epsilon$ 设 $V=(T_{\epsilon,\epsilon}-T_{0,0})/\epsilon=V_A+V_M$，两项分别为动能和质量的导数。核基矢的一阶校正为 $-R_0V_A J\psi_j(0)$，余核基矢的一阶校正为 $-R_0^\dagger V_A^\dagger\psi_i(0)$。将两项代入质量投影，得到 $-P_{\rm out}(V_MR_0V_A+V_AR_0V_M)P_{\rm in}$。这恰是精确二阶系数 $H=-P_{\rm out}VR_0VP_{\rm in}$，因为纯联络及纯质量的两顶角都不能把 $E$ 送到 $F$。

积分 $y,v$ 要求整数动量相加为 $(5,17)$，所以每行 $i=(r,s)$ 只可能在列 $i'=(5-r,17-s)$ 非零。每对指标互为对偶且没有固定点。各平面的整数绕数必须分别相反。以下积分下界验证这些允许的矩阵元全部非零。

令 $d_x=(2r-5)/(2N)$，$d=(2s-17)/(2L)$。$x$ 平面的两个高斯乘积贡献
$$
 \sqrt{2N}\sum_{t\in\mathbb Z}
      e^{-2\pi N[(x-c_x)^2+(d_x+t)^2]} .
$$
$u$ 平面上，对整数动量 $j_0=L(c_u+d+w)$ 的高斯设 $a_0=j_0/L$。以该高斯为因子共轭掉振子基态后，$A_u^\dagger A_u$ 成为 $-\partial_u^2+4\pi L(u-a_0)\partial_u$。其热半群作用于 $h'$ 时，把正弦的自变量 $u$ 换成 $\rho u+(1-\rho)a_0$，并乘 $e^{-\pi(1-\rho^2)/(2L)}$，其中 $\rho=e^{-4\pi L t}$。该公式可把正弦和余弦作为复指数代入热方程直接验算。$x$ 因子始终在振子基态，且 $h'$ 与 $x$ 无关。对热半群积分给出 $K$ 的逆，其中
$$
 e^{-4\pi(N+L)t}\,dt=-\frac{\rho^{N/L}}{4\pi L}\,d\rho,\qquad N/L=1/3 .
$$

在配对列的 $u$ 动量上，$a_0$ 改成 $c_u-d-w$。两项 $Kf_i,Kf_{i'}$ 的正弦相减给出
$2\cos(2\pi\rho(u-c_u))\sin(2\pi(1-\rho)(d+w))$。
从 $h'=-2\pi\sin(2\pi(u-c_u))$ 与热积分得到绝对前因子 $1/L$。抽出 $u$ 平面的中心高斯乘积 $\sqrt{2L}e^{-2\pi L[(u-c_u)^2+d^2]}$ 后，剩下的实因子为
$$
 I_d(u)=\int_0^1 \rho^{1/3}e^{-\pi(1-\rho^2)/(2L)}
 \cos(2\pi\rho(u-c_u))
 \sum_{w\in\mathbb Z} e^{-2\pi L[(d+w)^2-d^2]}
       \sin(2\pi(1-\rho)(d+w))\,d\rho .
$$
高斯尾绝对收敛，允许逐项积分。互换 $w$ 与 $-w$ 给出 $I_{-d}=-I_d$。矩阵元 $H_{i,i'}$ 等于 $-i/L$ 乘上述两个平面高斯因子、$I_d(u)$ 及两个截断的积分。

当 $d>0$，允许的位移在 $[1/36,17/36]$。在截断支撑内，余弦与热指数因子都至少为 $3/4$。$w=0$ 项在整个区间非负。在 $\rho\in[1/4,1/2]$ 上，$\rho^{1/3}\ge1/2$。用 $\sin(\pi q)\ge 2\min(q,1-q)$ 于 $0\le q\le1$，正弦至少是 $\min(2d,2-3d)\ge d$。故这项积分至少 $d/16$。其余绕数满足
$$
 (d+w)^2-d^2 \ge (1-2d)|w|.
$$
对 $d\le1/4$ 取 $k=9$，对 $d>1/4$ 取 $k=1$。用 $\pi>3$ 得 $2\pi L(1-2d)\ge6k$。两侧绕数积分的总绝对值至多 $4/(400^k-1)$，其中 $e^6>400$。对全部位移，$d/16-4/(400^k-1)>1/1024$。所以在整个支撑上有固定符号和 $|I_d(u)|>1/1024$。

保留 $x$ 平面的 $t=0$ 项，在整个支撑上两平面合计的高斯指数绝对值小于
$$
 2(22/7)\big[N(\delta^2+c_x^2)+L(\delta^2+c_u^2)\big]<35 .
$$
高斯归一因子乘积大于 1。两截断取 1 的矩形面积为 $1/4096$，外侧贡献与内侧同号。使用 $e<3$ 得到保守统一界
$$
 \sigma_{\min}(H)=\min_i |H_{i,i'}|>
 c,\qquad c=\frac{1}{18\cdot1024\cdot16384\cdot 3^{35}} .
$$
这给出每个弱分量 $108$ 维矩阵的可逆性。

## 未截断算子的谱隙

取 $\eta=\mu=\epsilon=c/32$。每个弱分量的点态动能扰动范数至多 1，质量扰动范数也至多 1，故 $\|V\|\le2$。在正交补上 $\|R_0\|<1/8$，补块逆 $R_\epsilon$ 由 Neumann 级数给出且 $\|R_\epsilon\|<1/4$。零模 Schur 补的一阶项严格为零，并满足
$$
 S_\epsilon=\epsilon^2 H+\mathcal R_\epsilon,\qquad
 \|\mathcal R_\epsilon\|
 \le\frac{\epsilon^3\|V\|^3\|R_0\|^2}
 {1-\epsilon\|V\|\|R_0\|}<\epsilon^3/4 .
$$
故 $\sigma_{\min}(S_\epsilon)>c\epsilon^2/2$。块消元的两个三角因子及其逆的范数至多 $1+2\epsilon\|R_\epsilon\|$，其乘积小于 2。于是 $T_{\epsilon,\epsilon}$ 的 $L^2$ 逆范数小于 $4/(c\epsilon^2)$，逆映入 $H^1$ 由补块的椭圆逆给出。两份弱分量的完整自伴算子都有 $(-c\epsilon^2/8,c\epsilon^2/8)$ 内的谱隙。这个下界为解析证书中的保守值。结论覆盖指定的重双重态闭块和所构造的背景，原书四问仍开放。

对共同平坦扭转的全族，记归一化 Poincaré 线第一陈类为 $p=\sum_i e_i\hat e_i$，其中 $\hat e_i$ 是对偶环面一次生成元。两个物理弱分量的手征符号差的陈特征是 $2(e^{-6z}-e^{6z})=-24z$。族指标的第一陈类由 $-24z\,p^2/2$ 沿 $X$ 积分给出，为 $72\hat e_{12}+24\hat e_{34}$。因此这个具体剖面也在某些其他扭转失隙。

## 复算

在公开实验仓的 replay 目录运行。

~~~sh
python3 -B ch39-zero-index-heavy-periodic-twist.py
~~~

程序校验公开输入的原始字节、Clifford 矩阵、共轭、自旋选择、全部 $108$ 个 Fourier 匹配、整数及有理数误差界。连续算子的推导及剖面拼接见上文。[精确算术复算](ch39-zero-index-heavy-periodic-twist.py)

Python 3.12.13 标准库，退出码为 0，标准错误为空。摘要覆盖原始字节及标准输出的末尾换行。

| 对象 | SHA-256 |
| --- | --- |
| 公开逐点质量证书 | `9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571` |
| 本次复算脚本 | `8893da9c5470e4c20e208be52aa3e9ffe7e5767827a71e169c049099156dd9b1` |
| 标准输出 | `69a8ad790a8cf8300da878909887f6d911cafbb083fe95f789a6011ca02db0e5` |
