# 实现 Chern 平方六的最小三模 Berry 味线

固定公开提交的七权模型中，若七个每色或无色净指标均为 $+3$，辅助味线 $B$ 必须满足 $\langle c_1(B)^2,[T^4]\rangle=6$。在平凡内模空间中实现这样的谱线最少需要三模。本实验构造三个能带，最低带实现所需陈类平方。[固定七权证书](https://github.com/the-omega-institute/trureturing-experiments/blob/930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa/experiments/ch39-omega-research/replay/ch39-parallel-em-flavor-seven-weight-image.md)

## 七权约束

全色和标准电磁生成元平行时，约化和乐群为 $K\simeq U(1)^2$，其两条生成线记为 $A,R$。定义丛为 $V=A^{-1}\otimes\mathbb C^3$ 和 $W=(A\otimes R)\oplus(A^2\otimes R^{-1})$。记 $\lambda=c_1(A),\rho=c_1(R),z=c_1(B)$，用尖括号表示杯积在定向基本类上的求值。四环面切丛平凡，因此线 $C$ 的 Dirac 指标为 $\langle c_1(C)^2\rangle/2$。下表中 $\epsilon=+1$ 对应共同味线，$\epsilon=-1$ 对应单态使用对偶味线。标准电磁荷取 $E=3Q_{\rm em}=(6Y+3(2T_3))/2$。[指标公式](https://doi.org/10.2307/1970715)

| 权 | $E$ | 扭曲后的第一陈类 |
| --- | ---: | --- |
| $Q_+$ | 2 | $\rho+z$ |
| $Q_-$ | −1 | $\lambda-\rho+z$ |
| $L_+$ | 0 | $-2\lambda+\rho+z$ |
| $L_-$ | −3 | $-\lambda-\rho+z$ |
| $u^c$ | −2 | $-2\lambda+\epsilon z$ |
| $d^c$ | 1 | $\lambda+\epsilon z$ |
| $e^c$ | 3 | $3\lambda+\epsilon z$ |

令 $(n,m,t,h,k,l)=(\langle\lambda^2\rangle/2,\langle\rho^2\rangle/2,\langle z^2\rangle/2,\langle\lambda\rho\rangle,\langle\lambda z\rangle,\langle\rho z\rangle)$。把三个单态的指标设为 $3$，分别得到 $4n+t-2\epsilon k=3,\ n+t+\epsilon k=3,\ 9n+t+3\epsilon k=3$，所以 $n=k=0,t=3$。再由 $Q_+,Q_-,L_-$ 得 $m+l=0,\ m-h-l=0,\ m+h-l=0$，所以 $m=h=l=0$。剩下的 $L_+$ 也取 $3$。原两条规范线的 Gram 块为零，两线与味线的整配对也为零。脚本从七条线权生成方程，用有理消元验证两种分配的唯一解。

## 三类来源

**约化和乐环面的字符。** 任意连续字符只给出 $A^a\otimes R^b$，其中 $(a,b)\in\mathbb Z^2$。原 Gram 块为零，所以这些字符的第一陈类 $a\lambda+b\rho$ 都平方为零。它们仍可有非零第一陈类或非平凡平坦和乐。这个障碍用的是上面的配对计算。结构群是环面时，主丛的底空间仍可以是四维的。

**通过 $H^4=0$ 的参数空间拉回。** 若 $X$ 上的投影给出线丛 $L$，通过 $f:T^4\to X$ 得到 $B=f^*L$，则 $c_1(B)^2=f^*(c_1(L)^2)=0$ 当 $H^4(X;\mathbb Z)=0$。特别地，即使两个钟角随位置变化，只要投影通过连续映射 $f:T^4\to T^2$ 分解，可得陈类均为二维生成元的整倍拉回，平方为零。全局 RH 双角按零点高度选定算术背景。固定高度时各格点使用同一组全局参数。空间坐标用于定义底空间上的场，四个 Bloch 动量属于周期平移的对偶环面。若把构造放在动量环面，所算陈数测量动量空间的谱线。用作时空 Dirac 指标的扭曲时，需要时空上的线丛和联络，或一个明确的拉回及其基本类配对。

**平凡 $r$ 模空间中的谱线。** 连续线投影给出映射 $T^4\to\mathbb{CP}^{r-1}$，谱线是重言线 $\mathcal O(-1)$ 的拉回。反过来，任意光滑线投影 $P$ 都可由 $-P$ 的最低谱线实现。一模只给出平凡线。二模时 $H^4(\mathbb{CP}^1;\mathbb Z)=0$，所以只允许平方为零的类。这个条件在 $T^4$ 上也充分。整基下交错形式的二维块标准形给出 $c=d_1e_{12}+d_2e_{34}$。平方为零意味着至多一个非零块，于是可从相应二维环面上整倍生成元拉回，用到 $S^2$ 的度数映射实现。三模足以给出所有整二次上同调类。复线丛的分类映射 $T^4\to\mathbb{CP}^{\infty}$ 经胞腔逼近落在四维骨架 $\mathbb{CP}^2$，再取光滑代表。维数下界依赖平凡环境丛的假设。[复线丛分类](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf)

## 显式三带模型

取 $T^4=T^2_{12}\times T^2_{34}$，坐标 $k_i$ 按顺序定向且各自模 $2\pi$。用 $j=1,3$ 分别在两因子上定义
$$
d_j(x,y)=(\sin(jx),\sin y,-1+\cos(jx)+\cos y),\qquad
P_j=\frac{1-\widehat d_j\cdot\sigma}{2},\qquad \widehat d_j=d_j/|d_j|.
$$
其中 $\sigma$ 是 Pauli 矩阵，$P_j$ 投影到 $d_j\cdot\sigma$ 的下带。恒等式 $|d_j|^2=1+2(1-\cos(jx))(1-\cos y)$ 给出 $1\le |d_j|\le3$。球面取外法向定向。北极原像满足 $jx=y=0\pmod{2\pi}$，每个原像的定向雅可比为 $j$，所以 $\deg(\widehat d_j)=j$。

设 $(\theta,\phi)$ 是球面极角和方位角。下带的北方和南方单位框可取
$$
u_N=(-e^{-i\phi}\sin(\theta/2),\cos(\theta/2)),\qquad
u_S=(\sin(\theta/2),-e^{i\phi}\cos(\theta/2)).
$$
重叠区满足 $u_S=-e^{i\phi}u_N$。取连接一形式 $u^*du$ 和 $c_1=iF/(2\pi)$，沿北半球边界取正向。由 Stokes 公式，下带在球面上的陈数为 $+1$，所以在两环面上的陈数为 $+1,+3$。上带与下带的直和为平凡丛，陈数取反。反向绕行也可反转陈数。两因子同时取相反陈数时，$z$ 变号且平方仍为 $6$。度数三来自这里选定的 $k_3\mapsto3k_3$。

令 $u,v$ 为两个下带的单位局部框，$P_{\rm sym}=(1+\mathsf S)/2$ 中的 $\mathsf S$ 交换张量因子。令 $q=P_{\rm sym}(u\otimes v)$。在 $2\times2$ 系数矩阵表示下，反对称 singlet $(01-10)/\sqrt2$ 的秩为二，Segre 线上的张量秩为一。交换算符给出定量界
$$
\|q\|^2=\frac{1+|u^*v|^2}{2}\ge\frac12.
$$
因此对称投影在线上处处给出到其像的同构。所得 $B$ 与两条拉回线的张量积 $L_1\otimes L_3$ 同构。令 $J:\mathbb C^3\hookrightarrow\mathbb C^2\otimes\mathbb C^2$ 的列向量为 $00,(01+10)/\sqrt2,11$。全局三带厄米矩阵为
$$
H(k)=-J^*(P_1(k_1,k_2)\otimes P_3(k_3,k_4))J.
$$
唯一最低特征值为 $-\|q\|^2$，其余两个为 $0$。取两因子分别在南北极，使 $u\perp v$，故最小带隙恰为 $1/2$。压平矩阵 $H/\operatorname{tr}(-H)=-P_B$ 的带隙为 $1$。

还可直接计算压缩映射 $T^4\to\mathbb{CP}^2$ 在 $[0:1:0]$ 的度数。因子线必须分别为 $[1:0]$ 和 $[0:1]$，共有两个有序分支。第一支用 $u=(1,a),v=(b,1)$，第二支用 $u=(a,1),v=(1,b)$。目标仿射坐标的一阶项分别为 $\sqrt2(b,a)$ 和 $\sqrt2(a,b)$，两支都保复定向。下带的球面谱线映射各反向一次，乘积保向。对每个有序分支乘两边的南北极雅可比符号之和，得到 $1\cdot3+1\cdot3=6$。$\mathbb{CP}^2$ 的重言线陈类平方在基本类上求值为一，所以这个度数独立给出 $\langle c_1(B)^2\rangle$。

## Pfaffian 与联络

以 $e_{ij}$ 表示坐标整基的杯积，取 $\lambda=e_{13},\rho=e_{14},z=e_{12}+3e_{34}$。三个类的 Gram 矩阵为 $\operatorname{diag}(0,0,6)$。若 $z_{ij}$ 是 $iF_B/(2\pi)$ 在各坐标二维环面上的积分，则
$$
\operatorname{Pf}(z)=z_{12}z_{34}-z_{13}z_{24}+z_{14}z_{23}=3,
\qquad \langle z^2\rangle=2\operatorname{Pf}(z)=6.
$$
脚本从 $e_1,e_2,e_3,e_4$ 的排列奇偶独立算杯积，再与 Pfaffian 和压缩映射度数比较。

规范线可取常曲率联络。用覆盖空间坐标 $x_i=k_i/(2\pi)$ 和整数平移 $s$，对 $c=\sum_{i<j}c_{ij}e_{ij}$ 用截面的平移乘子 $\exp(2\pi i\sum_{i<j}c_{ij}s_i x_j)$ 及连接形式 $-2\pi i\sum_{i<j}c_{ij}x_i\,dx_j$。分别取 $c=\lambda,\rho$。张量、对偶和直和诱导的联络保持 $\det V\otimes\det W$ 的平凡化。

对味线记 $X=u\otimes v$、$b=q^*q$、$s=u^*v$。归一框 $w=q/\sqrt b$ 的 Berry 联络为
$$
\alpha_B=w^*dw
=\frac{X^*dX+\bar s\,u^*dv+s\,v^*du}{2b}-\frac12\,d\log b.
$$
张量联络 $\alpha_T=X^*dX=u^*du+v^*dv$ 与 $\alpha_B$ 在局部框变相时加上同一个相位微分。因此 $\alpha_B-\alpha_T$ 是全局虚值一形式，两个曲率之差是其外微分。取 $u=(1,0),v=(3,4)/5,du=i(0,1),dv=0$，得到 $\alpha_T=0$ 和 $\alpha_B=6i/17$。谱线同构给出整陈类相加，曲率公式给出相同的周期积分。各权的带联络线由规范权线与 $B$ 或其对偶带联络线张量而成。

## 有限 Fourier 哈密顿量

精确 $H$ 是有限维厄米矩阵。若还要求有限 Fourier 支持，把 $|d|^{-1}$ 替换为
$$
g_N(x)=\frac13\sum_{j=0}^N\frac{\binom{2j}{j}}{4^j}x^j,
\qquad x=1-|d|^2/9\in[0,8/9],\qquad N=17.
$$
未截断的和等于 $|d|^{-1}$。级数系数 $c_j=\binom{2j}{j}/4^j$ 递减，故 $\sum_{j>N}c_jx^j\le x^{N+1}\sum_{j\ge0}c_jx^j$。相对误差至多为 $x^{N+1}$。每个近似两带因子 $(1-g_N(x)d\cdot\sigma)/2$ 是正收缩，和精确投影的范数差至多为 $x^{N+1}/2$。两项张量差再经等距压缩，得到
$$
\|H_N-H\|\le(8/9)^{18}<1/8.
$$
该误差小于原带隙的四分之一。直线插值上的 Weyl 界给出带隙至少 $1/2-2(8/9)^{18}>1/4$，故近似矩阵的最低谱线与 $B$ 同构。逐轴 Fourier 频率上界为 $(18,18,54,18)$，因为 $|d|^2$ 在每轴只有一次基本谐波，17 次幂后再乘 $d$ 增加至多一次。源码的 three_band_hamiltonian 可直接求值两种矩阵。统一误差界由有理数验证。

## 原算术联络需要的数据

原证书在 $13^4$ 周期格上，用半径受限的原算术输运、原双钟边地址、严格闭合第五链和质量 $139/40$ 的 Wilson 核求重叠指标。这里的三带族在连续四环面上指定了三个内模，并预先选定度数三。有限 Fourier 矩阵在 Bloch 解释下对应一组有限程跃迁，其支持和谱隙界只约束这组跃迁。13 点单轴动量上频率 54 与频率 2 的取值相同，所以单靠有限采样无法给连续谱线的绕数赋值。[原周期格和核的固定证书](https://github.com/the-omega-institute/trureturing-experiments/blob/930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa/experiments/ch39-omega-research/replay/ch39-4194321-actual-joint-continuation.md)

若从原主联络实现这一途径，至少须指定三个内模及其规范变换，给出超出原字符和双角分解的四维投影，并证明原半径内的输运或细化怎样产生该线、保持谱隙和再现七权指标。若保留非平凡规范背景，还须核对它与所得味线的整配对。原第二问另要求同一作用量动力学选出三代，并建立全分支规范不变、严格局域的手征测度和受控的相互作用连续极限。七个 $+3$ 是净指标，仍容许附加的反向配对零模。原四问保持开放。[原第二问](https://github.com/the-omega-institute/trureturing-books/blob/de4ebfbe057dfee2ae8f5de6c23b3a539e0b8219/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)

## 复算

在本文件所在的 replay 目录执行以下命令。脚本只使用 Python 标准库，输出为排序后的确定性 JSON。[复算源码](ch39-minimal-three-mode-berry-flavor-line.py)

~~~sh
python3 -B ch39-minimal-three-mode-berry-flavor-line.py
~~~

脚本独立生成七权方程，核对同号及共轭扭曲的 Gram 解、Chern 数符号、压缩映射度数 $6$、Pfaffian $3$、最小压缩带隙 $1/2$ 和 Fourier 误差界。32 个有理局部框的一阶微分检查覆盖联络公式、局部相位变换及两个连接的具体差值。一般复框的恒等式由上面的推导给出。本次复算退出码为 $0$，标准错误为空。

| 内容 | SHA-256 |
| --- | --- |
| 固定七权证书 Markdown | 8a2578e35e44f0331d7be33d809cae696c56f3a0e9825eacebeb3ec2d4dc3404 |
| 本次 Python 源码 | b0c221cf34b1b72c99e5836599946c4c6039a6b5726a9c7cd5f1111143cac6ba |
| 本次标准输出（含末尾换行） | 461451f4d96e16f7fd97d8f276be02078296d2cb9653bbb7e235e7b3e015138f |
