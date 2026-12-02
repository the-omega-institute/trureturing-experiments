# 任意光滑荷三自对偶味联络上的完整 Higgs 塔轻质量排除

在五步平坦四环面上，取任意光滑、物理取向自对偶的荷三 \(SU(2)\) 味联络。保留轻规范零模与五座带荷 Dirac 正谱塔，并用同一超荷和乐下的周期、味单态复双重态全塔替换标准模型基线的一份 Higgs。在指定的一圈绝对有限固有时模型中，对整个 \(1\,\mathrm{TeV}\) 边际输入盒、所有共同费米子自旋、任意短线角和任意初选 \(M_{\rm KK}>0\)，有
\[
 \begin{gathered}
 10^{13}\le \mu/\mathrm{GeV}\le10^{17},\qquad A_1(\mu)>0,\qquad
 h_{\rm geom}\le130\,\mathrm{GeV}
 \\[2pt]\Longrightarrow\quad
 M_{\rm KK}>0.3968\,\mu,\qquad
 \max_i A_i(\mu)-\min_i A_i(\mu)>1.573 .
 \end{gathered}
\]
所以轻几何 Higgs 和高窗正交汇不能共存。正交点事实上要求 \(h_{\rm geom}>2200\,\mathrm{GeV}\)。证明使用所有相位和全部十六种共同自旋，适用于原五点族和相邻步对族的光滑点。联络无须有 \(C_5\) 提升。相位可以来自实际黎曼零点，也可任意指定。[完整标量计数][replacement] · [物理取向与五塔][interior] · [输入盒][inputs] · [本次有理复算][replay]

## 1. 固定场表、几何和物理时间窗

取 \(X=\mathbb R^4/\mathbb Z^4\)，\(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)，用度量体积 \(dV\)。记 \(V_X=1/\sqrt5\)，\(Q[p]=p^{\mathsf T}G_0^{-1}p=|p|^2+(\sum_i p_i)^2\)。注入半径为 \(R=1/\sqrt5\)，因为将整格向量补第五坐标零后，\(5G_0[n]\) 是五坐标的两两差平方和，其非零最小值为 \(4\)。在味基本表示用 \(|F|^2=\sum_{i<j}-\operatorname{tr}(F_{ij}^2)\)，物理自对偶与荷数给 \(\mathcal E=\int_X |F|^2dV=24\pi^2\)。[谱与度量 ad85f436e][spectrum] · [最短原格与能量 da535b56e，§1][scale] · [曲率约定 ad85f436e][energy]

令 \(e=(0,0,1,-1)\)，短线角 \(d\in\mathbb R/\mathbb Z\)，共同自旋角色 \(\sigma\in\{0,\tfrac12\}^4\)。费米子 \(r\) 的总角色是 \(\sigma+q_rde\)。平直底和物理自对偶方向使负手征的 Weitzenböck 曲率项消失，得到 \(H_\theta=\nabla_\theta^*\nabla_\theta\)。其复秩为 \(s_*=2_{\rm spin}\cdot2_{\rm flavor}=4\)，旋量因子、味丛的基本或对偶及平坦角色均保留在计数中。若负手征有非零零模，它必平行，曲率随之处处杀掉该向量。非零无迹反厄米二阶矩阵在味基本或对偶纤维上可逆。于是只要某处某个 \(F_{ij}\ne 0\)，便与平行截面处处非零矛盾。荷三的能量保证存在这样的点。每个负手征正本征态与其另一手征伙伴计一个四维 Dirac 层，净三代手征核已计在轻场基线。味表示之间的等谱由 \(SU(2)\) 的平行交替形式给出。[手征配对及谱归一化 8e1619cc2，§1][interior] · [任意光滑荷三处的零模排除 da535b56e，§1][scale]

写 \(M=M_{\rm KK}\)。负手征粗拉普拉斯本征值 \(\lambda\) 对应物理质量 \(m=M\sqrt{\lambda}/(2\pi)\)。周期味单态 Higgs 的每个动量 \(n\in\mathbb Z^4\) 计一个复弱双重态，\(m_n^2=M^2Q[n+3de]\)，故其最轻几何质量 \(h=h_{\rm geom}=\sqrt2 M\|3d\|_{\mathbb T}\)。取最近整数 \(k\) 时，\(n=-ke\) 同时最小化后两坐标的平方，且坐标和为零。令 \(s\) 为物理固有时，\(\tau=M^2s\)，\(a=(M/\mu)^2\)，\(b=(M/\mu_0)^2\)，\(\ell=\log(\mu/\mu_0)\) 且 \(\mu_0=10^3\,\mathrm{GeV}\)。共同曝光量为
\[
 W_\mu(m)=\tfrac12\int_{\mu^{-2}}^{\mu_0^{-2}}e^{-sm^2}\frac{ds}{s},
 \qquad W_r=\tfrac12\int_a^b K_r(\tau)\frac{d\tau}{\tau},\qquad
 W_H=\tfrac12\int_a^b \Theta_{3de}(\tau)\frac{d\tau}{\tau},
\]
其中 \(K_r(\tau)=\operatorname{Tr}e^{-\tau H_{\sigma+q_rde}/(4\pi^2)}\)，\(\Theta_z(\tau)=\sum_n e^{-\tau Q[n+z]}\)，且 \(W_\mu(0)=\ell\)。[标量质量与一份基线替换 da535b56e，§§3–4][scale]

取 \(A_i=4\pi/g_i^2\)，\(g_1=\sqrt{5/3}\,g_Y\)，输入 \(g_i(\mu_0)\in g_{c,i}\pm\delta_i\)，其中 \(g_c=(0.467453,0.63811,1.0583)\)，\(\delta=(0.000027,0.00003,0.0030)\)。一圈跑动为
\[
 A(\mu)=A^{\rm SM}(\mu)
   -\frac{\sum_r b^r W_r+b^H(W_H-\ell)}{2\pi},\qquad
 A^{\rm SM}(\mu)=A(\mu_0)-\frac{\ell}{2\pi}b^{\rm SM},\qquad
 b^{\rm SM}=(41/10,-19/6,-7).
 \tag{1}
\]
整个 Higgs 谱含可能的零质量层及并列层，基线只扣去一份。各层的群迹已计色、弱维数。使用 \(T_1=(3/5)(q/6)^2d_3d_2\)、基本色弱指标 \(1/2\) 及 Dirac、复标量系数 \(4/3,1/3\) 得

| 场 | \(q\) | 单层 \(b=(b_1,b_2,b_3)\) |
| --- | ---: | --- |
| \(Q\) | \(1\) | \((2/15,2,4/3)\) |
| \(U=u^c\) | \(-4\) | \((16/15,0,2/3)\) |
| \(D=d^c\) | \(2\) | \((4/15,0,2/3)\) |
| \(L\) | \(-3\) | \((2/5,2/3,0)\) |
| \(E=e^c\) | \(6\) | \((4/5,0,0)\) |
| \(H\) | \(3\) | \((1/10,1/6,0)\) |

场表取固定规范零模、上述五份荷三基本或对偶味谱，以及一个正则归一的周期标量塔。输入耦合是该匹配式的给定边界，计算保留绝对曝光量。 [完整替换及正性][full-scalar] · [外给边界与输入盒][adjacent] · [输入盒极值][inputs]

## 2. 由局部试探函数得到全时间均匀热迹下界

用平坦平行标架把每个 \(T_yX\) 与欧氏 \(\mathbb R^4\) 等同，令 \(x=y+z\) 表示注入球上的度量平移。取
\[
 \chi(z)=c_\chi(1-|z|^2/R^2)_+,\qquad
 \int_{\mathbb R^4}\chi^2 dz=1,\qquad
 \kappa=\int|\nabla\chi|^2 dz=\frac{16}{R^2}=80,\qquad
 \int |z|^2\chi^2 dz=\frac{2R^2}{5}=\frac{2}{25}.
\]
两项积分用四维径向体积 \(r^3dr\) 即得。对每个 \(y\) 选纤维单位正交基 \((\xi_{y,l})_{1\le l\le4}\)，由旋量和味基向量的张量积及平坦线的单位向量构成。对有限个光滑局部酉标架作可测分片即可选出这样的基。以 \(P_{y,y+z}\) 表示沿短径向线段的酉输运，定义单位截面
\[
 f_{y,k,l}(y+z)=\chi(z)e^{ik\cdot z}P_{y,y+z}\xi_{y,l},
 \qquad |z|<R,\quad k\in\mathbb R^4 ,
\]
在其余部分延零。对每个 \(y\)，开放球单射，\(\chi\in H^1_0(B_R)\) 使延零截面位于二次型定义域，亦可从内支撑光滑截面在 \(H^1\) 中逼近。半径等于注入半径时不用选择球边界上的平行输运。

对任意 \(L^2\) 截面 \(u\)，先在 \(k\) 中应用欧氏 Plancherel，再求和 \(l\)，得
\[
 \sum_l\int_{\mathbb R^4}|\langle f_{y,k,l},u\rangle|^2\frac{dk}{(2\pi)^4}
    =\int_{B_R}\chi(z)^2 |u(y+z)|^2dz .
\]
对 \(y\in X\) 积分，固定 \(z\) 的环面平移保持 \(dV\)，右边变成 \(\|u\|_2^2\)。因此该族以测度 \(dV(y)\,dk/(2\pi)^4\) 给出恒等算子的弱分解。对热半群的非负谱展开使用 Tonelli，再对每个单位试探截面的谱概率测度用 Jensen，得到
\[
 \operatorname{Tr}e^{-tH_\theta}
 \ge\int_X\sum_l\int_{\mathbb R^4}
       e^{-t\|\nabla_\theta f_{y,k,l}\|_2^2}\frac{dk}{(2\pi)^4}\,dV(y)
 \qquad (t>0).
\]
该步只需要有限型能量 \(\|\nabla_\theta f\|_2^2\)，可覆盖上述 Lipschitz 截断。

在径向酉标架中，局部平行处理旋量和扭转线，只剩味联络一形式 \(A^y\)。反厄米性使实截断导数的混合项为零。于是有某个实向量 \(\beta_{y,l}\) 使
\[
 \|\nabla_\theta f_{y,k,l}\|_2^2
  = \kappa+|k|^2+2k\cdot\beta_{y,l}+U_{y,l},\qquad
 U_{y,l}=\int\chi(z)^2\sum_i|A_i^y(y+z)\xi_{y,l}|^2\,dz .
\]
在 \(k\) 中配平方并积分产生 \((4\pi t)^{-2}\exp(t|\beta_{y,l}|^2)\)。舍去因子 \(\exp(t|\beta_{y,l}|^2)\ge1\)，再对 \(dV(y)/(4V_X)\) 与四个基向量的求和用 Jensen，得到
\[
 \operatorname{Tr}e^{-tH_\theta}\ge
 \frac{4V_X}{(4\pi t)^2}\,e^{-t(\kappa+\bar U)},\qquad
 \bar U=\frac{1}{4V_X}\int_X\sum_l U_{y,l}\,dV(y).
 \tag{2}
\]

径向规公式 \(A_i^y(y+z)=\int_0^1 v z^j F_{ji}^y(y+vz)\,dv\) 来自微分 \(v A_i^y(y+vz)\)。对味矩阵的 Hilbert–Schmidt 范数用带权 Cauchy–Schwarz，
\[
 |A^y(y+z)|^2\le \tfrac12\int_0^1 v|\iota_zF(y+vz)|^2\,dv.
\]
自对偶二形式在四维满足 \(|\iota_z F|^2=|z|^2|F|^2/2\)。例如令 \(z\) 沿第一正交轴，三个含第一轴的曲率分量与三个互补分量的范数逐对相等。酉输运保持所有范数。对固定 \(v,z\) 将中心 \(y\) 平移到 \(y+vz\)，积分的体积因子为一。四个基向量求和后除以四，等效于在味 Hilbert–Schmidt 范数上除以二，因为旋量因子出现两次。因此
\[
 \bar U\le\frac{\mathcal E}{16 V_X}\int |z|^2\chi(z)^2 dz .
\]
系数 \(1/16\) 来自 Cauchy–Schwarz、\(\int_0^1 v\,dv\)、自对偶收缩和纤维平均四个因子 \(1/2\)。将 \(t=\tau/(4\pi^2)\) 代回 (2)，得到所有 \(\tau>0\)、所有角色和同一荷数下的光滑联络一致成立的下界
\[
 K_r(\tau)\ \ge\ \frac{4\pi^2}{\sqrt5\,\tau^2}e^{-c_*\tau},
 \qquad c_*=\frac{20}{\pi^2}+\frac{3\sqrt5}{100}<2.094 .
 \tag{3}
\]
这里的指数只用总曲率能量。径向规与能量约定沿用原试探截面证书。积分所有中心和局部连续动量，使结果成为全热迹下界。 [原径向规与能量 da535b56e][scale] · [热迹量纲 8e1619cc2][interior]

## 3. 超荷正性给出共同尺度和标量曝光界

令 \(C_0=\pi^2/\sqrt5\)，\(B_f=\sum_r b_1^r W_r\)。因为 \(b_1^{\rm SM}-b_1^H=4\)，\(b_1^HW_H\ge0\)，由 (1) 在 \(A_1>0\) 时得
\[
 B_f < 2\pi A_1(\mu_0)-4\ell
 \le \frac{8\pi^2}{(0.467453-0.000027)^2}-40\log 10<269.28 .
\]
另一方面 \(\sum_r b_1^r=8/3\)，故 (3) 给 \(B_f\ge(16/3)C_0\int_a^b e^{-2.094\tau}\tau^{-3}\,d\tau\)。设 \(a_0=63/400\)。若 \(a\le a_0\)，整个区间 \([a,a/a_0]\) 都在物理窗内，因为 \(b/a=(\mu/\mu_0)^2\ge10^{20}>1/a_0\)。把 \(\tau=(a/a_0)u\) 代入该段，\(e^{-2.094\tau}\ge e^{-2.094u}\)，且 \((a_0/a)^2\ge1\)，从而
\[
 B_f \ \ge\ \frac{16C_0}{3}\int_{a_0}^1 e^{-2.094u}\frac{du}{u^3}
 \ >\ 271 .
\]
末项用 \(e^{-x}\ge\sum_{k=0}^7(-x)^k/k!\) 逐项积分得到。矛盾给出 \(a>a_0\)，且 \(M>\sqrt{a_0}\mu>0.3968\,\mu\)。[超荷预算的替换约定][full-scalar] · [有向数值下界][replay]

取 \(h\le2200\,\mathrm{GeV}\)。令 \(d_0\in\{0,1/3,-1/3\}\bmod1\) 为最近中心，取相邻实提升；则 \(\sqrt2 M|d-d_0|=h/3\)。通过整数平移把 \(3de\) 化为 \(z=3(d-d_0)e\)。于是 \(\sqrt{Q[z]}=h/M<10^{-9}\)。对于其余动量 \(n\ne0\)，\(Q[n]\ge2\) 给
\[
 Q[n+z]\ge \big(\sqrt{2}-10^{-9}\big)^2>1.99 .
\]
去掉 \(n=0\) 后记标量热迹为 \(K_{H,+}\)。被去掉的最低层曝光量至多为 \(\ell\)。整个短时 \(0<\tau\le1\)，Poisson 求和及原复算中的非零倒格和上界 \(1/200\) 给 \(\Theta_z(\tau)\le(201/200)C_0/\tau^2\)。这份余项界先在 \(\tau=1\) 计算，再逐项比较所有 \(0<\tau\le1\)。因最低层在 \(\tau\le1\) 的热权大于 \(0.999\)，以及余谱在 \(\tau\ge1\) 具有平方隙 \(1.99\)，可向整个 \([a_0,\infty)\) 扩张正积分并估计
\[
 \begin{aligned}
 W_H-\ell
 &\le \tfrac12\int_a^b K_{H,+}(\tau)\frac{d\tau}{\tau}\\
 &\le \frac{(201/200)C_0}{4}(a_0^{-2}-1)
          -\frac{0.999}{2}\log(1/a_0)
          +\frac{(201/200)C_0-0.999}{2(1.99)}
  <43.54 .
 \end{aligned}
 \tag{4}
\]
长时间用 \(K_{H,+}(\tau)\le K_{H,+}(1)e^{-1.99(\tau-1)}\) 及 \(1/\tau\le1\)。若给同一标量算子加非负二次型且保持单层群迹，min–max 使每层曝光量至多仍为上述几何谱值，同一上界也适用。[Poisson 和、尾项及一次扣除][full-scalar] · [本次有理复算][replay]

## 4. 用物理质量比较完整费米子谱

固定味联络，只插值平坦角色 \(\sigma+ze\)。将平坦线的参数变化写在同一 Hilbert 空间，\(\nabla/(2\pi)\) 的差是乘法 \(i(z-z')e\)，算子范数为 \(\sqrt2|z-z'|\)。用同一试探子空间的三角不等式再取 min–max，按复重数排序的物理质量 \(m_k(z)\) 满足
\[
 |m_k(z)-m_k(z')|\le\sqrt2 M|z-z'|.
\]
该比较保持共同自旋，适用于有序值交叉处。于是沿任意实角色线段每个 \(m_k\) 绝对连续且几乎处处可微。下面用积分路径上的一致导数和估计来换和与积分。[有序质量 Lipschitz 比较][third]

物理窗固定时，\(|W'_\mu(m)|=\int_{\mu^{-2}}^{\mu_0^{-2}}m e^{-sm^2}ds\)。前四个有序层分别满足
\[
 |W_\mu'(m)|\le \frac{1-e^{-(m/\mu_0)^2}}{m}<\frac{2}{3\mu_0}.
\]
\(m=0\) 用连续极限。设 \(y=(m/\mu_0)^2\)，\((1-e^{-y})/\sqrt y\) 的正最大点满足 \(e^y=1+2y\)。严格凸性和 \(e^1<3\) 给唯一正根 \(y>1\)。该点的值是 \(2\sqrt y/(1+2y)<2/3\)，因为这个表达式在 \(y\ge1\) 严格递减。

其余层用 \(m e^{-sm^2}\le(es)^{-1/2}e^{-sm^2/2}\)。粗拉普拉斯的 Kato 半群支配给 \(K_\theta(u)\le4\Theta_0(u)\)，且
\[
 K_\theta(10)\le4\left(1+\frac{2}{e^{10}-1}\right)^4<4.01 .
\]
这里使用 \(Q[n]\ge|n|^2\) 与整数 \(n_i^2\ge|n_i|\)。第五层归一化平方质量 \(x_5\) 满足 \(5e^{-10x_5}\le K_\theta(10)\)，所以 \(x_5>1/50\)，用 \(4.01e^{1/5}<5\) 即可认证。对 \(\tau=M^2s\in[a_0,20]\)，有 \(K_\theta(\tau/2)\le4\Theta_0(a_0/2)<2900\)，因为周期 theta 单调且短时有 Poisson 上界。对 \(\tau\ge20\)，余谱热迹至多 \(4.01e^{-(\tau/2-10)/50}\)。于是
\[
 \sum_{k\ge5}|W_\mu'(m_k)|\le
 \frac{1}{M}\left(9\cdot2900+100\cdot4.01\right),
\]
其中短段 \(\int_{a_0}^{20}d\tau/\sqrt\tau<9\)，长段取 \(\tau^{-1/2}\le1\)，两段均可舍去 \(1/\sqrt e\)。结合 \(M>0.3968\times10^{13}\,\mathrm{GeV}\) 与前四层，\(\sum_{k\ge1}|W_\mu'(m_k)|<0.002667/\mathrm{GeV}\)。对每层沿角色线段应用绝对连续函数的积分公式，再对非负的导数绝对值和用 Tonelli，可得全塔阈值比较
\[
 |W(z)-W(z')|\le L_W\sqrt2 M|z-z'|,
 \qquad L_W=0.002667/\mathrm{GeV}.
 \tag{5}
\]
中间每个角色均有相同热迹上界，极轻质量与近简并也满足同一估计。此比较用有上端的物理窗，\(\mu_0\) 固定为 \(1\,\mathrm{TeV}\)。[Kato 与秩四热迹 8e1619cc2，§3][interior] · [有向常数复算][replay]

## 5. 三个中心的配对与规范极差

定义
\[
 j=(23/6,-111/10,109/15),\qquad p=(2/3,-6/5,8/15),\qquad
 J=j\cdot A,\quad V=p\cdot A.
\]
两投影消去共同逆耦合，\(j\cdot b^{\rm SM}=0\)，\(p\cdot b^{\rm SM}=14/5\)，且 \(-j\cdot b^H=22/15,\ -p\cdot b^H=2/15\)。\(A_i(\mu_0)\) 对各自的 \(g_i>0\) 单调，所以极值在输入盒角点。最大 \(V\) 的 SM 基线在能窗左端。八角点有理复算给 \(J_{\rm SM}<-40.060\) 与 \(V_{\rm SM}<-2.92990\)。[原 \(J\) 与群迹 8e1619cc2][interior] · [原 \(V\) 与输入盒][third] · [角点复算][replay]

\(SU(2)\) 味基本表示有平行反线性酉映射，将复平坦角色反号。共同自旋满足 \(-\sigma\equiv\sigma\bmod\mathbb Z^4\)，所以固定自旋时 \(\sigma+ze\) 与 \(\sigma-ze\) 的粗拉普拉斯逐序号等谱。比较两座塔时可对一端反号或加整数角色。表中 \(\eta\) 表示右端角色使用 \(\eta q_s d\)，份额为精确的投影系数配对。每一行满足 \((q_r-\eta q_s)d_0\in\mathbb Z\)。因此用 (5) 比较 \(d\) 处两塔时，右端可加上此整数，得到质量移位上界 \(|q_r-\eta q_s|h/3\)。

| 最近中心及投影 | 左、右塔 \(r,s\) | 右端符号 \(\eta\) | 配对份额 |
| --- | --- | ---: | ---: |
| \(0,\ J\) | \(Q,D\) | \(+1\) | \(88/15\) |
| \(0,\ J\) | \(Q,U\) | \(-1\) | \(92/15\) |
| \(0,\ J\) | \(L,U\) | \(+1\) | \(42/15\) |
| \(0,\ J\) | \(L,E\) | \(-1\) | \(46/15\) |
| \(\pm1/3,\ V\) | \(Q,U\) | \(-1\) | \(16/15\) |
| \(\pm1/3,\ V\) | \(Q,D\) | \(-1\) | \(8/15\) |
| \(\pm1/3,\ V\) | \(L,E\) | \(-1\) | \(8/15\) |

在 \(0\) 处五塔完全等谱，\(j\) 消去它们。在 \(\pm1/3\) 处三座夸克塔等谱，两个轻子塔等谱，\(p\) 分别消去两组。表的各份额用尽各投影的正、负系数。对 \(|q_r-\eta q_s|\) 加权求和再除以三，\(J,V\) 的结果分别为 \(544/45,32/15\)。在每个待检验背景上保持联络固定即可做这一平坦角色比较，即使原生成规则让联络与两钟角共同变化。[精确中心的群迹与共轭][third] · [原高能窗来源 0a208a279][spin-source]

最后由 (1)、(4)、(5) 得，按最近中心的对应分支，
\[
 \begin{aligned}
 d_0=0\quad &\Longrightarrow\quad
 J<-40.060+\frac{(22/15)\,43.54+(544/45)h L_W}{2\pi},\\
 d_0=\pm1/3\quad &\Longrightarrow\quad
 V<-2.92990+\frac{(2/15)\,43.54+(32/15)h L_W}{2\pi}.
 \end{aligned}
\]
代 \(h=130\,\mathrm{GeV}\) 两个上界分别小于 \(-29.22,-1.888\)。任意和为零的实权向量 \(c\) 满足 \(|c\cdot A|\le(\sum_{c_i>0}c_i)(\max A_i-\min A_i)\)。这里两个正权和为 \(111/10,6/5\)，所以极差统一大于 \(1.573\)。若在同式代 \(h=2200\,\mathrm{GeV}\)，两个上界仍严格为负。这给出正交点的几何质量必要下界。所有能量估计只使用 \(\mu\ge10^{13}\,\mathrm{GeV}\)，故对同一处方的每个更高有限 \(\mu\) 也成立。[本次有理复算][replay]

相邻步对族已有同场表的重标量正交点。中心输入、自旋 \(0011\)、固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 与 \(d=1/2\) 时，连续稳定相位中有 \(\mu_*\simeq1.01209\times10^{15}\,\mathrm{GeV}\) 和 \(A_*\simeq38.50663\)。两份最轻标量质量都是 \(M_{\rm KK}/\sqrt2\simeq1.41421\times10^{16}\,\mathrm{GeV}\)。实际零点可逐个预设正容差在固定尺度逼近该交点，精确命中编号仍开放。本排除使用轻几何质量，对相邻步对族及原五点族的任意光滑背景都适用。[相邻步对完整 Higgs 塔与实际零点][adjacent] · [原五点碰撞附近的完整标量界][full-scalar]

## 6. 复算与适用范围

在同一 replay 目录执行。

~~~sh
python3 -B ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.py
~~~

程序固定直接使用的源文件 SHA-256，复用 Machin、指数上界、Poisson 余项及对数下界代码。新常数、配对群迹、边界角点和极差用有向有理数核对。对所有联络、连续角色和无限谱的量词来自第 2–5 节的解析估计。相关源版本 [0ee066d99][source-0ee] · [8be8412b5][source-8be]。[本次复算][replay]

Python 3.12.13 实跑退出码为 \(0\)，标准错误为零字节。标准输出含末行换行，共 444 字节，SHA-256 为 **93e4bcdca2277c6f8122018112a5704bb51b1cd132dc7a27c903aee7bfa93381**。

本证明的物理量是几何质量和指定绝对窗的一圈逆耦合。电弱真空、二次项与极点质量匹配、高圈及额外场需要各自的动力学。第 39 章要求从同一主联络无事后拟合地导出规范与电弱标定、相互作用手征三代、味与质子选择律及洛伦兹引力与真空尺度，四问仍开放，第一性原理验收为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》§15.3][omega]

[replacement]: https://github.com/the-omega-institute/trureturing-experiments/blob/da535b56e/experiments/ch39-omega-research/replay/ch39-uniform-covariant-levels-positive-hypercharge-higgs.md#4-把希格斯纳入跑动时的计数
[scale]: https://github.com/the-omega-institute/trureturing-experiments/blob/da535b56e/experiments/ch39-omega-research/replay/ch39-uniform-covariant-levels-positive-hypercharge-higgs.md
[interior]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[spin-source]: https://github.com/the-omega-institute/trureturing-experiments/commit/0a208a2795dbdffd7fd3f398ce9d45cb706135e7
[source-0ee]: https://github.com/the-omega-institute/trureturing-experiments/commit/0ee066d99
[source-8be]: https://github.com/the-omega-institute/trureturing-experiments/commit/8be8412b5
[full-scalar]: ch39-native-flat-collision-full-scalar-tower-positive-window.md
[inputs]: ch39-rank-five-input-box-two-doublets.md#输入盒的精确极值
[third]: ch39-periodic-spin-one-third-high-window-exclusion.md
[adjacent]: ch39-adjacent-fixed-scale-full-higgs-tower-crossing.md
[replay]: ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
