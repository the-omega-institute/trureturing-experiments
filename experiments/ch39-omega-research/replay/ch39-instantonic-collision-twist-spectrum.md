# 五步循环 Serre 碰撞的负手征谱与短线谱隙

原生五点 Serre 族在整数钟相位的理想极限，是两条互逆的五阶平坦线和原点的三单位荷。负手征 \(D^+D^-\) 的每个固定序号本征值都趋于两张移位倒格上的相应平方动量，每个动量有两重自旋。在原生短线圆与全部 16 种自旋结构上取最小值，端点的 \(m^2/M_{\rm KK}^2\) 对非零整数荷为 \(7/40\)，对零荷为 \(3/10\)。全部合格相位共享一个正的短线谱隙，内部最小值尚待计算。[原生轨道的端点证明](ch39-cyclic-serre-integer-phase-bubbling.md) · [平坦角色与支点](ch39-cyclic-bubble-charge-boundary.md)

## 1. 联络、量纲和端点假设

令 \(X=\mathbb R^4/\mathbb Z^4\)，坐标周期为一，令 \(\boldsymbol 1=(1,1,1,1)^{\mathsf T}\)。物理取向为 \(dx_1\wedge\cdots\wedge dx_4\)，\(G_0=I-\boldsymbol 1\boldsymbol 1^{\mathsf T}/5\)，倒格范数为
\[
 \|a\|_*^2=a^{\mathsf T}G_0^{-1}a=\sum_{i=1}^4 a_i^2+\Big(\sum_{i=1}^4 a_i\Big)^2.
\]
生成元 \(R\) 循环 \(v_i=e_i\ (1\le i\le4)\) 与 \(v_5=-\boldsymbol 1\)。用五角星极化 \(f=(0,1,-1,0,1,0)\) 定义复结构，六个分量按 \(12,13,14,23,24,34\) 排列。复取向与物理取向相反。取其唯一循环不变的对称主极化线 \(L\)。零概形 \(Z_t=\{tv_i\}_{i=1}^5\) 在 \(0<t<1\) 的四点取值与实斜率判据成立。相应 Serre 扩张 \(0\to L^{-1}\to E_t\to L I_{Z_t}\to0\) 给出光滑不可约 \(SU(2)\) 联络 \(A_t\)，其曲率物理自对偶且物理荷为 \(3\)。原壳首钟 \(t_n=\{a\gamma_n/(2\pi)\}\)，其中 \(a=\arccos(1-724/1734)-\arccos(1-244/1734)>0\)。合格编号满足 \(0<t_n<1\)，其自然密度为一。逐枚排除 \(t_n=0\) 仍需证明。在这里用连续短线参数覆盖实际双钟给出的子集。 [连续 Serre 构造][cyclic] · [相位例外与实际零点][phase] · [首枚公开见证][first] · [固定物理约定][earlier]

**端点假设。** 对每个 \(t_\nu\to0^+\)，联络 \(A_{t_\nu}\) 有子序列及酉规范，在 \(X\setminus\{0\}\) 的每个紧集上光滑收敛到平坦 \(A_*\)，其底丛为 \(P\oplus P^{-1}\)，\(P\) 是固定的非平凡 \(R\)-不变平坦线，缺失的荷三全部位于原点。也可直接假定整个族有此理想极限。对称的 \(L\) 和 \(Z_{1-t}=(-I)Z_t\) 给出 \(A_{1-t}\simeq(-I)^*A_t\)，因为每个非零 Serre 扩张的类线一维，Hermitian–Einstein 解在规范意义下唯一。拉回交换 \(P,P^{-1}\)，保持原点和度量，故也给另一端点的假设。假设中的全序列量词用于紧化全族。单条已收敛碰撞序列就足以适用下文的谱收敛定理。 [Serre 族规范等价与反演][reconstruct] · [Uhlenbeck–Yau][uy]

原生五点轨道的局部代数确定了端点的角色。按相切循环权 \(1,3\) 取复坐标 \(x,y\)；\(v_1\) 的两复投影均非零。五点碰撞的平坦局部商有基 \((1,x,y,x^2,xy)\)，特殊纤维的理想为 \((y^2,x^3,x^2y)\)。归一化 Serre 泛函取 \(y\) 的系数，乘法配对的湮灭空间为 \(\langle x,x^2,xy\rangle\)，残余长度二的理想为 \((x,y^2)\)。复算确认这段二重结构落在且只落在 \(\Theta+T,\Theta-T\) 两张不变 theta 平移上，\(T=(4,3,2,1)/5\)。残余长度减主极化自交为 \(2-2=0\)，原长度减自交为 \(5-2=3\)。因此它指向由这两张平移给出的逆对及原点的荷三损失。对实际 \(G_0\) 的斜率半稳定性和紧化比较给出此层对应的唯一理想极限。原生族因此取下文的 \(j=1\) 行。 [相对扩张与紧化比较](ch39-cyclic-bubble-charge-boundary.md) · [解析证明](ch39-cyclic-serre-integer-phase-bubbling.md) [代数复算][bubble] · [theta 二重结构判据][punctual] · [Uhlenbeck 紧性][ucompact] · [Uhlenbeck 可去奇点][urem]

## 2. 碰撞中的有限序号谱收敛

记 \(F_\theta\) 为以周为单位的平坦酉角色线，\(\theta\in\widehat X=\mathbb R^4/\mathbb Z^4\)。选取使平行动量写成 \(n+\theta\) 的谱约定。自旋结构 \(\sigma\in\{0,1/2\}^4\) 将两根负手征平坦旋量都乘同一符号角色。\(S^-\) 的复秩为二。在 \(S^-\otimes E_t\otimes F_\theta\) 上，Lichnerowicz–Weitzenböck 公式中的标量曲率和自对偶曲率 Clifford 项均为零，因此
\[
 H_{t,\sigma,\theta}=D^+D^-=(D^-)^*D^-=\nabla^*\nabla .
\]
用 \(\lambda_k(t,\sigma,\theta)\) 按非减顺序、含重数和零本征值给 \(H\) 编号，从 \(k=1\) 起。不可约性排除每个光滑内点的平行味截面，对所有平坦扭转都有 \(\ker D^-=0\)。物理指标给 \(\dim_{\mathbb C}\ker D^+=3\)。\(SU(2)\) 的行列式交替张量给出保持联络的复线性 \(E_t\simeq E_t^\vee\)，故固定同一 \(\theta\) 的基本和对偶味谱相同。 [固定手征与对偶约定][earlier] · [Lawson–Michelsohn，第二章 Weitzenböck 公式][spin] · [指标定理][index]

下面的论证适用于固定紧致四维平坦环面、有限个奇点、给定的光滑极限联络，以及任意光滑收敛于该极限的点外酉识别。点外识别随序列使用，范数和能量均取全局度量。若 \(\theta_\nu\to\theta_*\) 于对偶环面，可取局部有界实提升，使额外平坦联络的系数光滑收敛至 \(\theta_*\) 的系数。

1. **上界。** 固定极限算子的前 \(k\) 个正交归一本征截面，乘以 \(\eta_r\)，其中 \(\eta_r=0\) 于各 \(B_r\)，\(\eta_r=1\) 于 \(X\setminus\bigcup B_{2r}\)，且 \(|d\eta_r|\le C/r\)。点集有限且维数四，\(\|d\eta_r\|_2=O(r)\)。极限截面光滑，故截断后的有限维试探空间在 \(L^2\) 与能量范数中趋于原空间。先固定 \(r\) 并运回原丛，在零邻域延拓为零。点外光滑收敛给 Gram 矩阵和能量矩阵收敛。用 min–max 后令 \(r\downarrow0\)，得 \(\limsup_\nu\lambda_k(t_\nu,\sigma,\theta_\nu)\le\lambda_k(*,\sigma,\theta_*)\)。这个论证也覆盖极限有零本征值的角色。

2. **能量有界的截面不会把 \(L^2\) 质量留在气泡中。** Kato 不等式 \(|d|u||\le|\nabla u|\) 和固定紧四环面的 Sobolev 不等式给
\[
 \|u\|_4^2\le C\big(\|\nabla u\|_2^2+\|u\|_2^2\big).
\]
对上述有界能级的单位截面，Hölder 不等式给 \(\int_{B_r}|u|^2\le \operatorname{Vol}(B_r)^{1/2}\|u\|_4^2=O(r^2)\)，常数与规范、曲率和扭转无关。此估计也对前 \(k\) 个本征截面的任意单位线性组合成立。

3. **下界。** 取达到 \(\liminf\lambda_k\) 的子序列。前 \(k\) 个正交本征截面在每个避点紧域的普通局部 \(H^1\) 范数一致有界，因为点外规范下连接系数一致有界。Rellich 紧性和对可数穷尽取子序列给局部强 \(L^2\) 及弱 \(H^1\) 收敛。小球估计保全所有内积，得到 \(k\) 个全局 \(L^2\) 正交归一的极限。弱下半连续性在各避点域上应用于每个固定线性组合 \(u\)，再穷尽，得到
\[
 \int_{X\setminus\{0\}}|\nabla_*u|^2
 \le(\liminf_\nu\lambda_k(t_\nu,\sigma,\theta_\nu))\|u\|_2^2 .
\]
\(u\) 有有限全局 \(L^4\) 范数。由于 \(\|d\eta_r\|_4\) 一致有界，\(\|u\,d\eta_r\|_2\le C\|u\|_{L^4(\cup(B_{2r}\setminus B_r))}\to0\)。因此截断在极限丛中收敛于全局 \(H^1\) 截面，去点能量即其全局能量。对所得 \(k\) 维空间再用 min–max，得所需 \(\liminf\) 下界。

令 \(s_k=\sqrt{\lambda_k}\)，即 \(D^-\) 从负手征出发的升序奇异值。给两个角色取相距最短的实提升，差记 \(\delta\)。共用定义域和度量后，\(D^-(\theta+\delta)-D^-(\theta)\) 是乘子 \(2\pi i\,c(\delta)\)，算子范数为 \(2\pi\|\delta\|_*\)。对 \(\|D^-u\|_2/\|u\|_2\) 用三角不等式及 min–max 再交换角色，得到
\[
 |s_k(t,\sigma,\theta+\delta)-s_k(t,\sigma,\theta)|
 \le 2\pi\|\delta\|_* .
\]
同一常数适用于极限及每个 \(k\)。故有限网格加三角不等式给每个固定 \(k\) 在任意紧角色集上的一致收敛，包括整个 \(\widehat X\)。固定 \(k\) 时，紧集上的一致有界性也给 \(\lambda_k\) 的一致收敛。有限个自旋结构可同时纳入。沿允许的端点序列，对任一不收敛的子序列再用端点假设和上述论证，会与该序列距极限有正距离矛盾。 [Kato 不等式与热核支配][hsu] · [Sobolev 与 Rellich 紧性][sobolev]

## 3. 碰撞端点的完整谱、计数和单位

令 \(p\) 是 \(P\) 的和乐向量。固定性要求角色在五个 \(v_i\) 上同值，且 \(v_1+\cdots+v_5=0\)，所以 \(p=j\boldsymbol 1/5\bmod\mathbb Z^4\)，\(j\in\{1,2,3,4\}\)。交换 \(P,P^{-1}\) 可取 \(j=1,2\)。按 \(f(T,\cdot)\) 取主极化像时，向量为 \((-1,-1,4,-1)/5\)，即 \(j=1\) 逆对。若选相反的极化同态符号，两条线互换。 [固定角色与主极化计算][characters]

每个 \(\sigma,\theta\) 的完整极限多重集如下，其中每个 \((n,\epsilon)\) 条目写两次，并将全部条目一起升序排列。
\[
 \boxed{\ \lambda_k(*,\sigma,\theta)=
  \operatorname{sort}_{k}
   \big\{4\pi^2\|n+\sigma+\theta+\epsilon j\boldsymbol 1/5\|_*^2:
   n\in\mathbb Z^4,\ \epsilon=\pm1,\ \text{每项重数 }2\big\}.\ }
\]
这来自平坦线的协变平面波 \(e^{2\pi i n\cdot x}\) 乘两根负手征旋量。相同能量在不同动量或两条线上出现时，重数相加。原周期一源约定 \(m=M\sqrt{\lambda}\)，物理度量若写成 \(\ell^2G_0\) 则 \(M=\ell^{-1}\)（自然单位）。故 \(M_{\rm KK}=2\pi M\)，归一化 \(m^2/M_{\rm KK}^2=\lambda/(4\pi^2)\)。有些阈值文献在各自章节将 \(M\) 直接简记为 \(M_{\rm KK}\)，比较时以公式中的定义为准。 [原共振质量单位][source] · [周期一换算][units] · [全塔文献的标尺简记][allkk]

设 \(\rho\ge0\) 为质量截止与 \(M_{\rm KK}\) 的比。每个规范表示的完整内模计数为
\[
 N_*(\rho;\sigma,\theta)=2\sum_{\epsilon=\pm1}\ \sum_{n\in\mathbb Z^4}
       {\bf1}\{\|n+\sigma+\theta+\epsilon p\|_*^2\le\rho^2\}.
\]
这是含边界和可能的零的计数。分支移位可逐坐标取平衡代表 \(a_i\in[-1/2,1/2)\)。\(\|n+a\|_*^2\ge |n+a|^2\)，故所有可计入格点都在 \(|n_i|\le\lfloor \rho\rfloor+1\) 中。任意截止内于是可以精确排序。椭球体积为 \(\pi^2\rho^4/(2\sqrt5)\)，因为 \(\det(G_0^{-1})=5\)。每个单位格胞相对其中心的倒格范数至多 \(\sqrt5\)，夹在半径 \((\rho-\sqrt5)_+\) 与 \(\rho+\sqrt5\) 的椭球体积间，得
\[
 N_*(\rho;\sigma,\theta)=\frac{2\pi^2}{\sqrt5}\rho^4+O((1+\rho)^3)
\]
且误差一致于移位。有限序号谱收敛给极限壳层以外的固定截止计数最终相等。截止落在极限壳层上时，极限的严格与非严格两个计数分别夹住序列计数的下极限与上极限。沿短线全部内模都为正。内点的每个负手征模被 \(\lambda^{-1/2}D^-\) 等距送到一个正手征伙伴，给一个四维 Dirac 多重态，原三重正手征核另计。若按单个色弱分量数粒子层，\(Q,U,D,L,E\) 的塔计数分别乘 \(6,3,3,2,1\)。若算规范阈值，则用完整表示的指标 \(T_i\) 纳入上述重数。

## 4. 短线与 16 种自旋的精确最小值

设 \(e=(0,0,1,-1)\)，\(\theta=qd e\)，\(d\in\mathbb R/\mathbb Z\)。极限中消隙须 \(n+\sigma+qd e\pm p=0\)，前两个坐标已排除等式，因为 \(\pm j/5\notin\tfrac12\mathbb Z\bmod\mathbb Z\)。对于同一自旋结构，整体取负可将 \(+p,-p\) 的优化互换并反转 \(d\)。设 \(b=n+\sigma+p\)，\(u=b_1,\ v=b_2,\ w=b_3+b_4\)。固定 \(b\) 有精确恒等式
\[
 \|b+qd e\|_*^2=u^2+v^2+\tfrac12 w^2+(u+v+w)^2
                 +2\left(qd+\tfrac12(b_3-b_4)\right)^2.
\]
对任一非零整数 \(q\)，\(d\) 覆盖全短线角色圆，故在所有动量与角的联合最小值中可令末项为零。把 \(d\) 拉回任一周期时，用反向整数动量平移即可保持同一个见证。固定自旋的三个剩余变量各走一维整数移位格，移位为 \(j/5+\sigma_1,\ j/5+\sigma_2,\ 2j/5+\sigma_3+\sigma_4\)。合并全部自旋则变成 \((j/5+\tfrac12\mathbb Z)^2\times(2j/5+\tfrac12\mathbb Z)\)。精确枚举可取任一试探值 \(B\) 作上界，仅保留 \(|u|,|v|\le\sqrt B,\ |w|\le\sqrt{2B}\) 内的候选。\(q=0\) 时直接以 \(\|b\|_*^2\ge |b|^2\) 枚举四维移位格。

| \(P\) 的逆对 | \(Q,u^c,d^c,L,e^c\) 各表示、各权的短线最小 \(m^2/M_{\rm KK}^2\) | 中性 \(N^c\) 的最小 \(m^2/M_{\rm KK}^2\) |
| --- | ---: | ---: |
| \(j=1\) | \(7/40\) | \(3/10\) |
| \(j=2\) | \(3/40\) | \(1/5\) |

带荷联合最小值也可手算。用下方见证的 \(B=7/40\)，\(j=1\) 只须检查 \(u,v\in\{1/5,-3/10\}\) 和 \(w\in\{-1/10,2/5\}\)。在两个 \(w\) 值上分别得到最小 \(7/40,3/10\)。\(j=2\) 用 \(B=3/40\)，只须检查 \(u=v=-1/10\) 和 \(w\in\{-1/5,3/10\}\)，分别给 \(1/5,3/40\)。中性情形以表内试探上界约束各坐标。\(j=1\) 的坐标取 \(1/5\) 或 \(-3/10\)，设后者有 \(k\) 个，则平方范数为 \((4-k)/25+9k/100+(4/5-k/2)^2\)，在 \(k=1,2\) 取到最小。\(j=2\) 的坐标取 \(-1/10\) 或 \(2/5\)，设后者有 \(k\) 个，则平方范数为 \((4-k)/100+4k/25+(-2/5+k/2)^2\)，在 \(k=0,1\) 取到最小。

荷表为 \((q_Q,q_U,q_D,q_L,q_E,q_N)=(1,-4,2,-3,6,0)\)。同一表示的所有色弱权承受同一个超荷角色。原模型的基本／对偶味号对这里的谱无影响。带荷的锐值对每一个非零整数 \(q\) 都成立。单个给定实际零点的自旋和 \(d\) 固定，表中是对整圆及全部自旋取到的界。 [固定荷表与味号][source-py] · [原生短线角色][source]

令 \(h=2(\sigma_1+\sigma_2)\) 取 \(0,1,2\)，\(r=2(\sigma_3+\sigma_4)\bmod2\) 取 \(0,1\)。以 \(40\) 为共同分母，带荷的精确自旋表为

| \(h\) | \(j=1,\ r=0\) | \(j=1,\ r=1\) | \(j=2,\ r=0\) | \(j=2,\ r=1\) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 12 | 7 | 28 | 23 |
| 1 | 12 | 7 | 8 | 23 |
| 2 | 12 | 27 | 8 | 3 |

\(q=0\) 时，以 \(20\) 为共同分母，按 \(2\sum_i\sigma_i=0,1,2,3,4\) 排序，\(j=1\) 的分子为 \((16,6,6,16,16)\)，\(j=2\) 为 \((24,14,14,4,4)\)。

- 在 \(+p\) 线上，\(j=1\) 可取 \(\sigma=(0,0,1/2,0)\)、\(n=(0,0,-1,0)\) 及 \(qd=1/4\)，得到动量 \((4,4,-1,-1)/20\)。\(j=2\) 可取 \(\sigma=(1/2,1/2,1/2,0)\)、\(n=(-1,-1,-1,0)\) 及 \(qd=1/4\)，得到 \((-2,-2,3,3)/20\)。这些等式使用 \(d=1/(4q)\) 的实提升。
- \(q=0,j=1\) 可取 \(\sigma=(1/2,0,0,0)\)、\(n=(-1,0,0,0)\)，得到 \((-3,2,2,2)/10\)。\(q=0,j=2\) 可取 \(\sigma=(1/2,1/2,1/2,1/2)\)、\(n=(-1,-1,-1,-1)\)，得到 \((-1,-1,-1,-1)/10\)。
- 用第一条的两个带荷见证自旋，在 \(q=1,d=1/4\) 时，所有 \(m^2/M_{\rm KK}^2\le1\) 的层分别是 \(j=1\) 的 \(7/40\)（两重）、\(27/40\)（四重），以及 \(j=2\) 的 \(3/40\)（两重）、\(23/40\)（四重）。

带荷的锐平方质量若用 \(M^2\) 表示，系数为 \(7\pi^2/10\) 与 \(3\pi^2/10\)。相对于 \(M_{\rm KK}\)，带荷锐质量分别约 \(0.41833\) 与 \(0.27386\)。

## 5. 开相位族的紧化与全角色圆环的差别

Serre 类线可在每个内点附近光滑选取非零局部基。做法是在五个互异点上局部平凡化取值纤维，用恒定秩的四到五取值矩阵取对偶核，再以相对 Ext 给局部扩张。四点子式非零和每个局部残量非零保证丛族局部光滑。内点的固定行列式 Hermitian–Einstein 方程在线性化中给出作用在无迹 Hermitian 端同态上的协变 Laplace 算子，常数因子可并入方程。其核是平行无迹端同态，由不可约性为零。椭圆可逆性和隐函数定理给解在局部光滑丛识别下连续，正则性给光滑空间坐标依赖。结合 min–max 或第 2 节的无奇点情形及扭转 Lipschitz 界，\(s_1(t,\sigma,\theta)\) 在内点联合连续。 [平凡行列式与 HE 解][cyclic] · [Kobayashi，Hermitian–Einstein 方程][kob]

端点假设及第 2 节给 \(s_1\) 在两个端点的连续延拓。短线角色集 \(C=\{d e: d\in\mathbb R/\mathbb Z\}\) 为紧圆，\(qC=C\) 对每个非零整数 \(q\) 成立，零角色也在 \(C\) 内。由内点不可约和第 4 节的端点正下界，
\[
 \delta_{\rm short}=
 \min_{\substack{t\in[0,1],\ \sigma\in\{0,1/2\}^4\\ \theta\in C}}
 \frac{s_1(t,\sigma,\theta)}{2\pi}>0 .
\]
这给出所有合格实际零点、每个标准模型荷和全部自旋共同的物理界 \(m\ge M_{\rm KK}\delta_{\rm short}\)。全族常数的数值仍需内点谱数据。端点锐值只约束全族常数的上方，并可作为靠近端点的显式局部界。例如两端各有一个邻域，所有短线正谱满足 \(m^2/M_{\rm KK}^2\ge 3/80\)，对两个逆对均适用。邻域宽度由分析收敛决定。

在全角色环面中，\(\theta=-\sigma\mp p\) 给恰一条平坦线的零动量，故每个这种极限角色有两个负手征零本征值，另一条线仍有正隙。内点按全角色取最小值依旧为正。沿碰撞序列固定这样的角色，第一和第二负手征本征值都趋零，全开相位族在全角色环面上的下确界为零。实际零点相位在圆上等分布，因此也有任意靠近端点的合格编号。这条全角色失隙论证独立允许选定上述角色。原生实际短线取值受 \(C\) 限制。碰撞极限的体相 Dirac 指标为零，光滑内点的三重正手征指标和缺失的荷三属于带点缺陷的极限数据。

## 6. 完整 KK 阈值、共同尺度和三支规范差

上述计数纳入所有动量与两重负手征自旋。对一圈有限固有时还可在取极限前控制高能尾。在无量纲时间 \(\tau\) 上记
\[
 K_{t,\sigma,\theta}(\tau)=\sum_{k\ge1}e^{-\tau\lambda_k(t,\sigma,\theta)/(4\pi^2)} .
\]
粗 Laplace 热半群由标量热半群支配。具体地，Kato 型热方程比较给纤维热核的算子范数至多标量热核。对半时间热核平方取 Hilbert–Schmidt 范数再积分，得到秩四的迹上界
\[
 K_{t,\sigma,\theta}(\tau)\le 4\sum_{n\in\mathbb Z^4}e^{-\tau\|n\|_*^2}.
\]
因此对任何 \(\tau\ge a>0\)，归一化平方能量大于 \(B\) 的尾至多为 \(4e^{-aB/2}\sum_n e^{-(a/2)\|n\|_*^2}\)。或由 \(N_t(\sqrt B)\le e^{aB}K_t(a)\) 选一个一致的有限序号截断。于是固定序号收敛可推出固定正时间窗内全热迹和有限固有时积分的收敛，且一致于紧角色集。端点的热迹也可直接从第 3 节的两个四维 theta 和求出。全紫外行列式需要独立的减除和匹配。 [热核支配][hsu] · [固定有限固有时边界][units] · [阈值处方及全谱投影][allkk]

在未破缺规范零模计算中，假定顶角在 KK 味模上是恒等。每个正谱 Dirac 多重态贡献 \(-b_i^a W/(2\pi)\) 到 \(A_i=\alpha_i^{-1}\)，其中 \(b_i^a=(4/3)T_i(a)\)，\(T_1=(3/5)Y^2d_3d_2\)。用第 3 节的每表示计数与整个 \(b_i^a\) 相乘即可。按 \(Q,U,D,L,E\) 排列，系数向量依次为
\[
 (2/15,2,4/3),\ (16/15,0,2/3),\ (4/15,0,2/3),\
 (2/5,2/3,0),\ (4/5,0,0).
\]
中性 singlet 的贡献为零。五个带荷表示的系数之和为 \((8/3,8/3,8/3)\)。在 \(d=0\)（或整数角等价点），所有这些塔都有同一个谱，故在任一共同谱阈值权重下，整塔只加共同逆耦合位移。即使阈值开启，源文中心输入的单圈差仍满足原 \(J=J_0\approx-40.58190070\)，其中 \(J=b_{23}^{\rm SM}(A_1-A_2)-b_{12}^{\rm SM}(A_2-A_3)\)。两项差同时为零要求 \(J=0\)，故这个场表在该角没有交点。 [固定边界与消尺度式][source] · [完整表示指标][allkk]

对任意固定物理能窗 \(\mu_0\le\mu\le\mu_{\max}\)，端点假设允许共同选 \(M_{\rm KK}\delta_{\rm short}>\mu_{\max}\)，使该费米 KK 塔在尖阈值处方中完全解耦。固定有限固有时处方取 \(a=(M_{\rm KK}/\mu)^2\)、\(b=(M_{\rm KK}/\mu_0)^2\)；当 \(a\ge1\)，\(K_t(\tau)\le K_t(1)e^{-(\tau-1)\delta_{\rm short}^2}\) 及 \(K_t(1)<324\) 给每个表示
\[
 0\le \sum_k W_{\rm pt}(m_k,\mu)
 =\tfrac12\int_a^b K_t(\tau)\,\frac{d\tau}{\tau}
 \le \frac{162}{a\delta_{\rm short}^2}e^{-(a-1)\delta_{\rm short}^2}.
\]
这里 \(K_t(1)\) 用 \(\|n\|_*^2\ge |n|^2\) 和单维高斯格和上界 \(1+\sqrt\pi<3\)。相同中心输入下，充分大的共同标尺使这份塔的有限固有时修正一致趋零，原消尺度差仍远离零。对任意给定的中等标尺和一般 \(d\)，精确交汇仍需计算两条独立规范差及共同边界数据。源文的交点依赖两条另加的零指标磁线共振，本 Serre 块的完整塔计数只给当前费米子场表的贡献。若理论还放入体希格斯、规范重塔或其他场，它们各需自己的算子、阈值和匹配输入。共同标尺和本征值给的是未破缺的几何 KK 质量。三代观测质量和混合需要希格斯真空、汤川矩阵及极点匹配。第 39 章 §33.9 原四问仍开放，按原书标准为 \(0/4\)。 [源模型交点与输入][source] · [体希格斯和完整计数示例][allkk] · [第 39 章 §33.9][book] · [《Omega 统一》§15.3][omega]

## 7. 精确复算

在 replay 目录运行下列命令。标准库复算固定来源摘要，直接运行已有整数相位代数证书，从原脚本读取荷表，并认证两类角色、全部 16 种自旋的有理最小值、见证向量和示例截止内的完整简并。第二个入口接受有理 \(d\) 和平方截止，输出按能量递增的“归一化平方能量:重数”。负分数角用等号形式传入，例如 `--d=-1/16`。 [本篇复算][replay]

~~~sh
python3 -B ch39-instantonic-collision-twist-spectrum.py
python3 -B ch39-instantonic-collision-twist-spectrum.py --j 1 --spin 0010 --charge 1 --d 1/4 --radius-squared 1
~~~

Python 3.12.13 默认复算退出 0，标准错误为空。含末行换行的标准输出为 895 字节，SHA-256 为 **008717495422c65c4fd594c854aadd4d9fc5d5243b1a16e28c29ba0678af8636**。相位例外的现有区间证书也实际复算退出 0。这些运行认证有限代数和格谱读数。谱收敛由第 2 节证明，原生联络的端点识别由第 1 节引用的独立证明给出。

[source]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[source-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[phase]: ch39-cyclic-serre-phase-exception-set.md
[cyclic]: ch39-cyclic-five-step-orbit-serre-index.md
[reconstruct]: ch39-cyclic-serre-reconstructible-zero-geometry.md
[characters]: ch39-cyclic-serre-family-characters-and-ckm.md
[bubble]: ch39-cyclic-serre-integer-phase-bubbling.py
[punctual]: ch39-cyclic-serre-punctual-charge-two.md
[units]: ch39-global-finite-energy-dirac-threshold-window.md#精确热谱和投影
[allkk]: ch39-all-kk-high-window-light-higgs-multiplicity.md#有限边界和全谱计数
[replay]: ch39-instantonic-collision-twist-spectrum.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q1-action-and-ew
[uy]: https://doi.org/10.1002/cpa.3160390714 "Uhlenbeck–Yau, On the existence of Hermitian-Yang-Mills connections in stable holomorphic vector bundles, CPAM 39 (1986), S257–S293"
[ucompact]: https://doi.org/10.1007/BF01947069 "Uhlenbeck, Connections with L^p bounds on curvature, CMP 83 (1982), 31–42"
[urem]: https://doi.org/10.1007/BF01947068 "Uhlenbeck, Removable singularities in Yang-Mills fields, CMP 83 (1982), 11–29"
[spin]: https://press.princeton.edu/books/paperback/9780691085425/spin-geometry "Lawson–Michelsohn, Spin Geometry, Princeton University Press, 1989"
[index]: https://doi.org/10.2307/1970715 "Atiyah–Singer, The Index of Elliptic Operators I, Annals of Mathematics 87 (1968), 484–530"
[hsu]: https://doi.org/10.4310/jdg/1214435380 "Hess–Schrader–Uhlenbrock, Kato's inequality and the spectral distribution of Laplacians on compact Riemannian manifolds, Journal of Differential Geometry 15 (1980), 27–37"
[sobolev]: https://doi.org/10.1090/cln/005 "Hebey, Nonlinear Analysis on Manifolds: Sobolev Spaces and Inequalities, AMS/CLMS, 1999"
[kob]: https://doi.org/10.1515/9781400858682 "Kobayashi, Differential Geometry of Complex Vector Bundles, Princeton University Press, 1987"
