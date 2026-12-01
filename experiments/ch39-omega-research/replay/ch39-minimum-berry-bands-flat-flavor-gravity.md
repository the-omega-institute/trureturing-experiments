# 四环面零宇宙常数解的 Berry 味线至少需要五模

设 $P:T^4\to\operatorname{End}(\mathbb C^N)$ 是任意光滑秩一正交投影，$B=\operatorname{im}P$，并取投影联络 $\nabla=P\,d$ 的实曲率 $F=i\nabla^2$。在同一闭定向四环面上，若 $F$ 作为唯一物质场满足经典无源欧氏 Einstein–Maxwell 方程，且 $\Lambda=0$、$\langle c_1(B)^2,[T^4]\rangle=6$，则 $N\ge5$。下面给出九模投影，其 Berry 曲率逐点等于固定三带证书所选陈类的常曲率代表。因而所需最小维数位于 $[5,9]$。固定三带证书的三个内模实现的是线丛及其陈类。这里另外要求 Berry 曲率本身满足场方程。 [固定三带味线](https://github.com/the-omega-institute/trureturing-experiments/blob/9b0fe5ddf6388e86805415db2d6674058e20fb7f/experiments/ch39-omega-research/replay/ch39-minimal-three-mode-berry-flavor-line.md) · [七权指标证书](https://github.com/the-omega-institute/trureturing-experiments/blob/930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

## 场方程把允许的曲率限制为平行自对偶形式

写 $z=c_1(B)=[F/(2\pi)]$。使用正定度量 $g$、正耦合 $\kappa$ 和实二形式 $F$。方程是

$$
dF=d\star_g F=0,\qquad
\operatorname{Ric}-\tfrac12R g+\Lambda g=\kappa T,\qquad
T_{\mu\nu}=F_{\mu\rho}F_\nu{}^\rho-\tfrac14 g_{\mu\nu}F_{\rho\sigma}F^{\rho\sigma}.
$$

取迹得 $R=4\Lambda=0$。四环面没有处处正标量曲率的度量。可用小曲率扭曲直接看出这一点。若基底度量有 $R\ge r_0>0$，在 $x_i$ 周期为 $m$ 的有限覆盖上保留拉回度量，取线丛曲率 $2\pi m^{-2}(dx_1\wedge dx_2+dx_3\wedge dx_4)$。两个坐标周期均为一，切丛平凡，所以扭曲 Dirac 指标为 $\tfrac12\langle c_1^2\rangle=1$。Chern 类和常曲率联络可由整平移乘子构造，具体形式也见下文。拉回度量在覆盖坐标中与坐标度量一致可比。扭曲 Lichnerowicz 公式中的曲率 Clifford 项范数为 $O(m^{-2})$，而标量项至少为 $r_0/4$。取 $m$ 充分大后两个手征核都为零，与指标矛盾。 [Gromov–Lawson 的小曲率扭曲方法](https://www.numdam.org/item/PMIHES_1983__58__83_0/) · [Atiyah–Singer 指标公式](https://doi.org/10.2307/1970717)

从 $R=0$ 推出 $\operatorname{Ric}=0$ 可以用共形 Laplace 算子的第一特征值。令 $g_t=g-t\operatorname{Ric}_g$，在四维取 $L_t=-6\Delta_{g_t}+R_{g_t}$，其中 $\Delta=\operatorname{div}\operatorname{grad}$。在 $t=0$，第一特征值为零，特征函数为常数。该特征值简单，归一化后对本征方程求导并积分，得到 $\lambda_1'(0)=\operatorname{Vol}(g)^{-1}\int R'_0\,dV_g$。因为 $L_t1=R_{g_t}$，Laplace 项对常数的变分为零。标量曲率一阶变分给出 $R'_0=|\operatorname{Ric}|^2$，这里用到 $R=0$ 和缩并 Bianchi 恒等式。若 $\operatorname{Ric}\ne0$，小的正 $t$ 给出 $\lambda_1(t)>0$。用正的第一特征函数 $\varphi_t$ 作共形变换 $\varphi_t^2g_t$，其标量曲率为 $\varphi_t^{-3}L_t\varphi_t>0$，矛盾。

在 Ricci 平坦度量上，Bochner 公式使四个独立的调和一形式平行。平行一形式由任一点的值决定，因此它们在每一点都组成余标架。对常系数的线性组合做正交化即可得到全局平行正交余标架，进而得到平坦度量。无源 Maxwell 方程使 $F$ 调和，平坦 Bochner 公式又使 $F$ 平行。用正定向的正交余标架在一点写 $F=u\theta^{12}+v\theta^{34}$，则 $T=\tfrac12(u^2-v^2)\operatorname{diag}(1,1,-1,-1)$。Einstein 方程给出 $T=0$。平行性与 $\int F\wedge F=6(2\pi)^2>0$ 使 $u=v\ne0$，即 $F$ 处处非零且自对偶。其平方处处为正，所以 $F$ 是辛形式。反过来，平坦度量和自对偶的常曲率代表满足上述方程。

## 辛浸入给出的维数下界

投影对应光滑映射 $f:T^4\to\mathbb{CP}^{N-1}$，且 $B=f^*\mathcal O(-1)$ 带拉回的投影联络。取正的 Fubini–Study 形式 $\omega_{\rm FS}$ 满足 $[\omega_{\rm FS}/(2\pi)]=h=c_1(\mathcal O(1))$。用单位局部框 $w$ 写 $\nabla=d+w^*dw$，则 $F=i\,d(w^*dw)=-f^*\omega_{\rm FS}$。若 Berry 曲率采用相反号，则写 $F=f^*\omega_{\rm FS}$，同时 $[F/(2\pi)]=-z$。取 $\Omega=f^*\omega_{\rm FS}=\pm F$ 后，$\Omega$ 仍是平行、自对偶的辛形式，其平方及所诱导的取向在这两种符号下相同。复共轭射影坐标把 $\omega_{\rm FS}$ 变号，也给出了变换符号的显式方式。

若 $df(v)=0$，则 $\Omega(v,\cdot)=0$，所以 $df$ 处处单射。由实维数立即排除 $N=1,2$。若 $N=3$，则 $f$ 是局部微分同胚，像在连通的 $\mathbb{CP}^2$ 中既开又闭。紧致性使其成为覆盖，但 $\mathbb{CP}^2$ 单连通，连通覆盖只能为一重。实际覆盖次数须是 $\int_{T^4}(f^*h)^2=6$，矛盾。等价地，$T^4$ 与 $\mathbb{CP}^2$ 的基本群不同。

对 $N=4$，记 $E=f^*T\mathbb{CP}^3$，它带拉回的辛形式。$df(TT^4)$ 是辛子丛，故

$$
E=df(TT^4)\oplus \nu,\qquad \nu=df(TT^4)^{\perp_{\omega_{\rm FS}}},
$$

其中 $\nu$ 是实秩二辛丛。这是沿映射的丛分解，允许浸入有自交。对实辛丛 $(V,\omega)$ 和任意正定纤维度量 $b$，以 $b(Au,v)=\omega(u,v)$ 定义反对称可逆算子 $A$。极分解给出相容复结构 $J=A(-A^2)^{-1/2}$，满足 $\omega(\cdot,J\cdot)>0$。在切丛上取 $b=g$、$\omega=\Omega$。$A$ 与 $J$ 都平行，从全局平行标架中选一点的酉基并沿标架延拓，得到复秩二平凡丛。取 $\Omega$ 的另一整体符号时，$J$ 换成 $-J$，同样得到复平凡丛。在 $\nu$ 上任取正定纤维度量并作相同构造，得到复线。两块的直和结构相容于 $E$ 上的辛形式。

射影空间原来的复结构在 $E$ 上也相容。对任一相容结构 $J_i$，取 $b_i=\omega(\cdot,J_i\cdot)$，上述极分解会恢复 $J_i$。在 $b_0,b_1$ 之间线性插值并逐点作极分解，便得到两个相容结构之间的光滑同伦。所得复丛的陈类因此相同。这个同伦论证只用丛上的复结构，完全适用于非全纯的辛浸入。Whitney 公式给出 $c_2(E)=c_2(TT^4,J)+c_1(TT^4,J)c_1(\nu)+c_2(\nu)=0$。

另一方面，射影 Euler 正合列 $0\to\mathcal O\to\mathcal O(1)^{\oplus 4}\to T\mathbb{CP}^3\to0$ 给出 $c(E)=(1+f^*h)^4$，所以

$$
\left\langle c_2(E),[T^4]\right\rangle
=6\left\langle(f^*h)^2,[T^4]\right\rangle
=6\cdot6=36.
$$

由此排除全部 $N\le4$。在 $N=5$ 时，辛法向有复秩二。Euler 正合列此时要求 $\langle c_2(\nu),[T^4]\rangle=60$，线丛的二阶陈类为零这一步已不适用。$N=5$ 的存在性在这里仍待判定。

## 九模常曲率投影

取实坐标 $x,y$，各自在二维环面上模 $1$。先在覆盖空间上构造三分量单位向量 $v_n(x,y)$，其中 $n$ 为整数。要求

$$
v_n(x+1,y)=e^{-2\pi i n y}v_n(x,y),\qquad
v_n(x,y+1)=v_n(x,y),\qquad v_n^*dv_n=-2\pi i n x\,dy .
$$

在 $0\le x\le1$，给每个活跃分量一个整数频数 $k$，形如 $a(x)e^{-2\pi i n k y}$。若两分量频数为 $k<l$，给它们的振幅平方分别取 $(l-x)/(l-k)$、$(x-k)/(l-k)$。这两权重之和为一，其频数加权和为 $x$。按下表顺序使用五对，每一行在指定区间平滑切换到下一行。

| 当前分量和频数 $(j,k)$ | 切换区间 |
| --- | --- |
| $(1,-1),(2,1)$ | $[1/10,1/5]$ |
| $(3,0),(2,1)$ | $[3/10,2/5]$ |
| $(1,0),(2,1)$ | $[3/5,7/10]$ |
| $(1,0),(3,1)$ | $[4/5,9/10]$ |
| $(1,0),(2,2)$ | 末端保持 |

每次切换有一个共同的分量，且其频数不变。记 $t=(x-a)/(b-a)$，令 $\beta(t)=e^{-1/t}$ 当 $t>0$，其余处为零，取

$$
\theta(t)=\frac{\pi}{2}\frac{\beta(t)}{\beta(t)+\beta(1-t)} .
$$

仅旧的一项用旧振幅乘 $\cos\theta$，仅新的一项用新振幅乘 $\sin\theta$。共同分量的振幅取旧、新两个加权振幅的平方和的正根。各行在其使用区间内的成对权重均至少为 $1/10$，所以共同分量的正根光滑。$\theta$ 在两个端点的所有正阶导数都为零，消失分量与各自的延续拼接光滑。切换时总权重及频数加权和分别是两行读数的 $\cos^2\theta,\sin^2\theta$ 凸组合，仍恰为 $1,x$。因此 $v_n^*dv_n=\sum_j a_j\,da_j-2\pi i n\sum_j k_j a_j^2\,dy=-2\pi i n x\,dy$。

末行的两个频数恰为首行频数各加一。对于末行的 $x$ 与首行的 $x-1$，两项权重分别完全相等，这个仿射恒等式在接缝的邻域成立。于是 $v_n(x+1,y)=e^{-2\pi i n y}v_n(x,y)$ 的延拓跨接缝光滑。$n$ 整数使 $y$ 周期成立，两个平移乘子相容。投影 $v_nv_n^*$ 在两方向均周期，其实 Berry 曲率为 $2\pi n\,dx\wedge dy$。

现取 $W=v_1(x_1,x_2)\otimes v_3(x_3,x_4)$，在 $\mathbb C^9$ 中令 $P=WW^*$。两个因子均为单位向量，张量联络相加，故

$$
F=i\,d(W^*dW)=2\pi(dx_1\wedge dx_2+3dx_3\wedge dx_4)
$$

逐点成立。标准坐标取向下，$z^2$ 的积分为 $2\cdot1\cdot3=6$。取平坦度量 $g=dx_1^2+dx_2^2+dx_3^2+9\,dx_4^2$，其正交余标架为 $(dx_1,dx_2,dx_3,3dx_4)$，故 $F/(2\pi)$ 的两个辛块均为 $1$，自对偶且 $T=0$。改用 $v_{-1}\otimes v_{-3}$ 得到另一整体符号。用 $-P$ 可使该线成为带隙为一的唯一最低谱线。

同一构造也可实现任一允许的 $(g,F)$ 的曲率。在 $T^4$ 的整一次上同调格中，对整二类 $[F/(2\pi)]$ 取交错形式的整基标准形 $d_1e_{12}+d_2e_{34}$，其中 $0<d_1\mid d_2$。因 $d_1d_2=3$，两数是 $1,3$。平方为正使此整基与指定取向一致。四个整基类的调和代表组成平行余标架。将它们从一点积分并模 $1$，得到到标准四环面的局部微分同胚，因整基给出一次覆盖，该映射是微分同胚。按此映射拉回九模投影。拉回常曲率是平行的，且与 $F$ 同类，由调和代表唯一性，它等于 $F$。这里固定的对象是曲率。若额外指定和乐，还需比较同曲率联络的平坦部分。

## 额外要求全纯时

若再要求 $f$ 对应平行结构 $J$ 与射影复结构全纯，则不存在有限维解。取 $\Omega=f^*\omega_{\rm FS}$ 的相容 $J$，在任一点用平行标架给局部复坐标，并将平坦 Kähler 势归一为 $\mu_1|z_1|^2+\mu_2|z_2|^2$，其中 $\mu_j>0$。在像点的射影仿射图中，全纯提升可写为 $(1,g_1,\ldots,g_{N-1})$。$\log(1+\sum|g_j|^2)$ 与平坦势的 $\partial\bar\partial$ 相等，故在充分小单连通坐标球上，两势相差某个全纯函数的实部。通过乘以适当的无零全纯标量，得到提升 $(h_j)_{j=0}^{N-1}$ 满足 $\sum|h_j|^2=e^{\mu_1|z_1|^2+\mu_2|z_2|^2}$。限制到 $z_2=0$ 并比较 Taylor 系数。若 $a_r\in\mathbb C^N$ 为各 $h_j(z_1,0)$ 的 $z_1^r$ 系数向量，则 $\langle a_s,a_r\rangle=0$ 当 $r\ne s$，且 $\|a_r\|^2=\mu_1^r/r!>0$。有限维空间容不下这一无穷正交系。这个额外结论采用全纯性，九模构造属于光滑范畴。

## 适用范围与复算

$N$ 是平凡环境空间的复维数。谱线秩为一，固定证书中的三代数值来自 Dirac 净指标 $\tfrac12\langle z^2\rangle=3$。这里没有从原算术主联络生成投影，也没有用动力学选择三代、排除成对镜像模、推出洛伦兹引力或确定宇宙学标度。原四问仍开放。 [第十五章的四个开放问题](https://github.com/the-omega-institute/trureturing-books/blob/de4ebfbe057dfee2ae8f5de6c23b3a539e0b8219/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

在同一 replay 目录运行如下命令。 [复算源码](ch39-minimum-berry-bands-flat-flavor-gravity.py)

~~~sh
python3 -B ch39-minimum-berry-bands-flat-flavor-gravity.py
~~~

脚本使用 Python 标准库，以整数和有理数验证各切换的权重恒等式、接缝、杯积、两个通量符号的应力及 Euler 正合列的陈数。另对四个切换区间等共十四个带符号样本，检查可调用投影的 Hermitian 性、幂等性、迹与周期性。光滑性和逐点曲率由上面的恒等式证明。新脚本连续两次退出 $0$，标准错误为空，排序 JSON 标准输出逐字节相同。固定三带脚本也已重放并核对原输出摘要。

| 内容 | SHA-256 |
| --- | --- |
| 固定三带提交的 README | 78888857a3300562b6879989f68ec36ec79dd92ffa7355d4ffe413c146864646 |
| 固定三带味线 Markdown | b3ddd82ab753593248e895caf96cfdd8134049da6846a31f6e30e73e66aea64a |
| 固定三带味线 Python | b0c221cf34b1b72c99e5836599946c4c6039a6b5726a9c7cd5f1111143cac6ba |
| 固定三带味线 Python 的标准输出 | 461451f4d96e16f7fd97d8f276be02078296d2cb9653bbb7e235e7b3e015138f |
| 固定七权证书 Markdown | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| 固定书稿第十五章 | 24f78dc04522563bf126200eea33df116b1a193e2f1eeb0d30aa533c6da21d24 |
| 本次 Python 源码 | 1ac7dca1e4a4c74b2f529bd9b7473eef40fa3b55c65842b3cc8ef9f3ed01c77a |
| 本次标准输出，含末尾换行 | 91880fa3f6f94644000018cb17b1d838d8fc8ba02e32dbdbca919afaa6b62452 |
