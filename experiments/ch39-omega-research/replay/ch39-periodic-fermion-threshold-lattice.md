# 标准模型商群的周期阈值格与费米子有限窗

令 \(G=S(U(3)\times U(2))\)。在未破缺规范零模的一圈处方中，新增场取相同的周期总边界角色和同一个固有时曝光。把一份复标量的投影系数写成 \(i=30(\Delta b_1-\Delta b_2)\)、\(j=6(\Delta b_2-\Delta b_3)\)。任意有限维复 \(G\) 表示的全部可实现投影构成格
\[
L=\{(i,j)\in\mathbb Z^2:i+2j\equiv0\pmod6\}.
\]
抵消色立方、混合引力–超荷和通常 \(SU(2)\) Witten 反常的四维左 Weyl 场总谱落在 \(4L\)，矢量型 Dirac 谱恰好实现 \(4L\)。这些结论由商群的整共权和表示环推出。

保留原五塔、1 TeV 中心规范输入和 \(M_{\rm KK}=2\times10^{16}\) GeV。在零 Wilson 角和 \(\mu\in[10^{13},10^{15}]\) GeV，零体质量周期费米子类的最优总斜率坐标为 \((186,27)\)，三支逆耦合极差约为 \(0.17439866617181819\)。允许新增场共享可调正质量时，两份周期 Dirac 弱双重态在 \(\mu\simeq5.0017863\times10^{13}\) GeV 精确匹配。两种结论使用完整 KK 曝光，真空选择仍是独立问题。[书稿 #5520][book] · [原费米子相对势][energy] · [周期复标量的固定尺度与质量根][scalar] · [复算程序][replay]

## 1. 商群共权与整个标量格

令 \(q=6Y\) 是覆盖群 \(U(1)\) 的整数角色。映射
\[
(g_3,g_2,z)\longmapsto\operatorname{diag}(z^{-2}g_3,z^3g_2)
\]
满射到 \(G\)，核由 \((e^{2\pi i/3}I_3,-I_2,e^{i\pi/3})\) 生成。在每个表示中记
\[
X_2=\operatorname{diag}(1/2,-1/2),\quad
X_3=\operatorname{diag}(1/3,1/3,-2/3),\quad H=Y+X_2+X_3 .
\]
在覆盖群中沿 \(H\) 走 \(2\pi\) 正好到达上述核生成元。故 \(H\) 生成商群中的圆，\(G\) 表示的每个 \(H\) 权都是整数。

定义 \(T_1=(3/5)\operatorname{Tr}Y^2\)。\(T_2,T_3\) 为包含旁观因子重数的 Dynkin 指数，基本表示取 \(T=1/2\)。对两个非阿贝尔因子分别取根共权 \(X=\operatorname{diag}(1,-1)\) 和 \(\operatorname{diag}(1,-1,0)\)。其权为整数并经 Weyl 对称成正负对，故 \(\operatorname{Tr}X^2\) 为偶数。由于 \(\operatorname{Tr}X^2=4T_s\)，两支的 \(2T_s\) 都是整数。对每个不可约表示，\(Y\) 是标量，两支非阿贝尔生成元各自无迹，因而 \(\operatorname{Tr}H^2\) 的三个混合迹都为零。直接和保持这些等式，所以
\[
\begin{aligned}
\operatorname{Tr}H^2&=\operatorname{Tr}Y^2+T_2+\tfrac43T_3,\\
j&=2T_2-2T_3,\\
C:=\frac{i+2j}{6}
 &=\operatorname{Tr}Y^2-T_2-\tfrac23T_3
  =\operatorname{Tr}H^2-2T_2-2T_3 .
\end{aligned}
\]
这里用了复标量的 \(\Delta b_a=T_a/3\)。\((C,j)\) 都是整数，给出 \(L\) 的必要性。

五种标准场形状都降为 \(G\) 表示。色三重态的中心指数为 \(t_3=1\)，反三重态取 \(t_3=-1\)，色单态取 \(0\)。弱双重态的中心指数为 \(t_2=1\)，弱单态取 \(0\)。下表各行满足 \(q+2t_3+3t_2\equiv0\pmod6\)。

| 场 | \((r_3,r_2)_Y\) | 复标量 \((i,j)\) | \((C,j)\) |
| --- | --- | ---: | ---: |
| \(Q\) | \((\mathbf3,\mathbf2)_{1/6}\) | \((-14,1)\) | \((-2,1)\) |
| \(U\) | \((\overline{\mathbf3},\mathbf1)_{-2/3}\) | \((8,-1)\) | \((1,-1)\) |
| \(D\) | \((\overline{\mathbf3},\mathbf1)_{1/3}\) | \((2,-1)\) | \((0,-1)\) |
| \(L_{\ell}\) | \((\mathbf1,\mathbf2)_{-1/2}\) | \((-2,1)\) | \((0,1)\) |
| \(E\) | \((\mathbf1,\mathbf1)_1\) | \((6,0)\) | \((1,0)\) |

\(E,L_{\ell}\) 在 \((C,j)\) 中组成标准基。五行总和为零，因此任一行的相反向量可由另外四行各一份实现。取非负场数即得到整个格，场表可取同一质量。若还要求总表示本身忠实，可追加投影为零的完整家族。限制 \(SU(5)\) 基本表示的 \(D^*\oplus L_{\ell}^*\) 在对角块上忠实，故该家族已足以消除额外核。[原场表与指标归一化][scalar]

## 2. Weyl 反常与 Dirac 子格

对 \(SU(3)\) 表示 \(R\)，以 \(Z=\operatorname{diag}(1,1,-2)\) 定义 \(A_3(R)=\operatorname{Tr}_R Z^3/\operatorname{Tr}_{\mathbf3} Z^3\)。这是归一化色立方指数，因 \(\mathfrak{su}(3)\) 的不变对称三次张量空间为一维。记 \(B_3(R)=2T_3(R)\)。在直接和上它们都可加。在张量积上，生成元为 \(Z_R\otimes I+I\otimes Z_S\)。展开立方时混合项各含一个一次迹，因而消失。对二次迹同理。于是 \(F=A_3,B_3\) 都满足
\[
F(R\otimes S)=\dim(S)F(R)+\dim(R)F(S).
\]
它们在 \(\mathbf3,\overline{\mathbf3},\mathbf1\) 的取值分别为 \(A_3=(1,-1,0)\)、\(B_3=(1,1,0)\)。

这三个类生成 \(SU(3)\) 表示环。具体地，具有最高权 \(a\omega_1+b\omega_2\) 的不可约表示在 \(\mathbf3^{\otimes a}\otimes\overline{\mathbf3}^{\otimes b}\) 中恰出现一次，因为最高权线是一维。每个其余不可约分量的最高权都比该最高权少一个非零的正根和。两条单根各在基本权坐标中有分量和 \(1\)，所以其余分量的最高权坐标和严格小于 \(a+b\)。对 \(a+b\) 归纳并减去较低项即得环生成性。两指数按同样的张量积律延伸至虚表示，故 \(A_3\) 整值且
\[
A_3(R)\equiv B_3(R)\pmod2
\]
对所有有限维表示成立。限制到色子群时，弱因子按旁观重数计入。因而四维总色立方反常为零蕴含总 \(2T_3\) 为偶数。

通常的自旋流形 \(SU(2)\) 大规范变换对四维左 Weyl 测度给符号 \((-1)^{2T_2}\)，指数含旁观重数。该反常抵消给总 \(2T_2\) 为偶数。这里直接使用这个条件。关于 \(\mathbb Z_6\) 商群中它和局域反常条件的关系，见 Davighi、Gripaios 与 Lohitsiri 的讨论。[商群与反常][global]

整共权又给
\[
\operatorname{Tr}H^2\equiv\operatorname{Tr}H
=\operatorname{Tr}Y=\sum_R\dim(R)Y_R\pmod2.
\]
右侧为混合引力–超荷反常的系数。其为零时总 \(C,j\) 都为偶数。四维 Weyl 系数 \(\Delta b_a=2T_a/3\) 是复标量的两倍，故抵消上述反常的 Weyl 总谱落在 \(4L\)。Dirac 的 \(\Delta b_a=4T_a/3\)，且每份 Dirac 的两份左 Weyl 分别在 \(R,\overline R\)，满足局域反常抵消和通常 Witten 条件。上一节的非负生成证明每个 \(4L\) 点都可由同曝光的 Dirac 谱实现，在允许矢量配对的反常抵消 Weyl 类中也因此可达。严格手征的质量机制另需给定。若不同场或不同层的曝光不等，格条件约束的是未加曝光权重的系数总和。

## 3. 总周期角色和完整固有时实势

零角的普通周期指新增场在内四环面的**总**平坦角色为 \(0\)。原自旋 \(0011\) 给 \(\sigma=(0,0,1/2,1/2)\)，原五个味塔的角色保持 \(\sigma+q_rb\)。新增味单态若沿用这个自旋，须显式张量固定角色 \(-\sigma\) 的平坦线，故其总角色为 \(q_rb\)。平坦线是新增边界输入。有效场表按每个 KK 本征值计一个四维 Dirac 层。若采用具体高维场产生这些层，还需给出其自旋分解与重数。[自旋与全时相对势][energy]

写 \(m\) 为共同体质量、\(s=m^2/M_{\rm KK}^2\) 及 \(G_0=I-\mathbf1\mathbf1^{\mathsf T}/5\)。令
\[
\Theta_\theta(\tau)=\sum_{n\in\mathbb Z^4}e^{-\tau Q[n+\theta]},\qquad
Q[n]=|n|^2+(\textstyle\sum_i n_i)^2 .
\]
对外部四维体积和单个规范内部分量，以 \(\mathcal I=\int_0^\infty e^{-s\tau}(\Theta_{qb}(\tau)-\Theta_0(\tau))\,d\tau/\tau^3\) 记相对热迹积分。按 \(M_{\rm KK}^4\) 归一化，复标量实势差为 \(-\mathcal I/(16\pi^2)\)，Weyl 模的对数模长给 \(+\mathcal I/(16\pi^2)\)，Dirac 给 \(+2\mathcal I/(16\pi^2)\)。在二次平坦背景上，外动量积分中的 \(\log(p^2+m^2+M_{\rm KK}^2Q)\) 权重分别为 \(+1,-1,-2\)。Schwinger 对数差和外部高斯积分给出上述系数，规范群维数最后另乘。因此 Weyl 与 Dirac 的实势权重相对于复标量为 \(-1,-2\)，而规范阈值系数倍数为 \(2,4\)。

Poisson 展开给 \(\Theta_{qb}-\Theta_0=-\sum_{w\ne0}k_w(\tau)(1-\cos(2\pi q\,w\cdot b))\)，且 \(k_w=\pi^2e^{-\pi^2w^{\mathsf T}G_0w/\tau}/(\sqrt5\,\tau^2)>0\)。零绕行精确抵消。非零绕行的最短范数和高斯尾保证短时收敛。长时 \(\Theta_\theta\le\Theta_0\le\Theta_0(1)\) 对 \(\tau\ge1\) 成立，因此 \(m=0\) 时 \(\tau^{-3}\) 仍可积。周期的新增自由费米子项在 \(qb\notin\mathbb Z^4\) 处严格降能，且在零角驻定。这给出新增项自身的符号。总势还须比较原五塔与作用量中其余项。

Weyl 公式只给实部，手征行列式的相位需要选定正则化和测度，并检查相应背景上的反常。严格手征的单个带荷四维 Weyl 模一般没有独立的规范不变正质量。此处的正质量见证全部用矢量型 Dirac。若外部时空也取有限周期盒，精确的费米子零模须显式约去或由插入饱和。上面的无限外体积相对能量密度也可由正红外调节取零质量极限得到。[正则化、零模和绕行支配][energy]

## 4. 零体质量类的完整搜索范围与精确匹配见证

设 \(A_a=\alpha_a^{-1}\)、\(D^0_{ab}=A_a(\mu_0)-A_b(\mu_0)\)、\(\ell=\log(\mu/\mu_0)\)。输入为 \(\mu_0=10^3\) GeV、\(g_a^0=(0.467453,0.63811,1.0583)\)、\(A_a(\mu_0)=4\pi/(g_a^0)^2\)，SM 斜率坐标为 \((218,23)\)。零角时原五塔共享同一个半周期谱，且完整家族的群指标相等，故原五塔的投影在两项规范差中精确抵消。原三个手征零模的轻谱贡献已在原基线中计入。该抵消对每个允许的味联络成立。[原零角匹配处方 §3][scalar] · [半角色一致谱隙][gap]

定义 \(a=(M_{\rm KK}/\mu)^2\)、\(c=(M_{\rm KK}/\mu_0)^2\) 和共同周期曝光
\[
W_m(\ell)=\frac12\int_a^c e^{-\tau m^2/M_{\rm KK}^2}\Theta_0(\tau)\frac{d\tau}{\tau}.
\]
由于 \(a\ge400\)、\(Q[n]\ge|n|_1\)，设 \(x=e^{-a}\)，则 \(\Theta_0(a)-1\le8x(1+x^2)/(1-x)^4\)。因此全部新增正 KK 模的曝光小于 \(10^{-170}\)，对允许的 \(m\ge0,\mu\) 一致成立。原半周期正谱曝光也一致小于 \(1.15\times10^{-22}\)，用其平方谱隙 \(>0.12\)、\(K_h(5)\le4\Theta_0(5)\) 及全上尾积分得到。后一公共项只用于检验共同逆耦合为正。

先取 \(m=0\)，则 \(W_0=\ell+\eta\)，\(0\le\eta<10^{-170}\)。将费米子投影写成总斜率坐标减基线 \((i-218,j-23)\in4L\)。两差为
\[
x_{12}=D^0_{12}-\frac{i\ell+(i-218)\eta}{60\pi},
\qquad
x_{23}=D^0_{23}-\frac{j\ell+(j-23)\eta}{12\pi}.
\]
极差为 \(\max(|x_{12}|,|x_{23}|,|x_{12}+x_{23}|)\)。任何极差小于 \(0.175\) 的候选都满足
\[
\frac{60\pi(D^0_{12}-0.175)}{\ell_{\max}+10^{-170}}
 < i <
 \frac{60\pi(D^0_{12}+0.175)+218\,10^{-170}}{\ell_{\min}}.
\]
对 \(j\) 用 \(12\pi,D^0_{23},23\) 得到同样的缩限。Arb 外包给 \(180<i<220,\ 26<j<33\)。在这个已证明完备的整数矩形内，施加 \(j-23\equiv0\pmod4\) 和 \(i-218+2(j-23)\equiv0\pmod{24}\)，只余下表。

| 总斜率坐标 | 仅保留零 KK 模时的极差最小值 |
| --- | ---: |
| \((186,27)\) | \(0.17439866617181819\ldots\) |
| \((202,31)\) | \(0.45572673403753325\ldots\) |
| \((210,27)\) | \(1.52864141591940761\ldots\) |

具体地，令 \(p=i/30,\ q'=j/6\)。两差在 \(\ell_*=2\pi(D^0_{12}+D^0_{23})/(p+q')\) 处相反，极差为 \(|pD^0_{23}-q'D^0_{12}|/(p+q')\)。两条差的斜率都严格为负。交叉点两侧分别由一条差的绝对值控制下界，所以该点是唯一极小。对这三个点加入全 KK 尾，极差在每个 \(\ell\) 的变化小于 \(10^{-170}\)，故最佳格点保持为 \((186,27)\)。在最佳格点，\(W_0'(\ell)=\Theta_0(a)\)，由上界可知完整 \(x_{12},x_{23}\) 仍严格递减。完整的 \(x_{12}+x_{23}\) 有唯一零点，夹在 \(\ell_*\pm |(i-218)/30+(j-23)/6|\,10^{-170}/(p+q')\) 内。此处两差异号，故精确极小值也由这两条差夹出。极小在 \(\mu\simeq6.37866009967953\times10^{14}\) GeV，一份 Dirac \(Q\) 与一份 Dirac \(E\) 实现其斜率。允许质量趋于零时，此数也给出该斜率下零质量端点的极限。[独立缩限与 Arb 证书][replay]

正共同质量改变了阈值在 \(\ell\) 和 \(W_m\) 上的分解。两份矢量 Dirac \(L_\ell\) 的阈值差与八份同质量复标量 \(H\) 完全相同。因 \(Y\) 异号只在超荷迹中平方，二者正好复用已公开的双重态质量根。原五塔仍只产生共同折扣，九份完整标量家族也只贡献共同折扣，故可取纯费米子新增谱。消去曝光给
\[
\ell=\frac{2\pi(D^0_{12}+\tfrac25D^0_{23})}{44/5},
\qquad
8W_m=6\bigl(2\pi D^0_{23}-\tfrac{23}{6}\ell\bigr).
\]
在固定尺度，\(W_m\) 连续且严格随 \(m>0\) 下降。把复算的整个 KK 尾计入后，所需光谱曝光仍被 \(m=13673.79465\) 和 \(13673.79467\) GeV 的读数严格夹住。因此两份 Dirac 双重态有唯一共同质量根，且三支公共逆耦合大于 \(38.66617\)。共同质量可调类的全局最小极差为零，因为有显式见证且极差非负。

沿零质量最佳点的阈值方向，另有仅由 \(Q,E\) 组成的独立见证。两份 Dirac \(Q\) 和两份 Dirac \(E\) 给
\[
\ell=\frac{60\pi D^0_{12}+8(12\pi D^0_{23})}{402},
\qquad W_m=\frac{12\pi D^0_{23}-23\ell}{8}.
\]
于是 \(\mu\simeq6.69943233741441\times10^{14}\) GeV，要求 \(W_m\simeq14.27147027368416\)。全窗端点核验给唯一共同质量 \(m\in(3\times10^8,4\times10^8)\) GeV，公共逆耦合大于 \(35.50001\)。同方向若只取一份 Dirac \(Q\) 加一份 Dirac \(E\)，要求 \(W_m\simeq28.54294054736831\)，超过在该尺度的最大周期曝光 \(\ell+\eta < 27.23045881998295+10^{-170}\)。[双重态原根][scalar] · [两个正质量见证的完整有限窗复算][replay]

## 5. 有限差钟容差与 RH 的输入位置

固定两份 Dirac \(L_\ell\) 的匹配尺度、质量根和原味联络族，沿原双钟短线取 \(b=d e\)，\(e=(0,0,1,-1)\)。令 \(S_e(\tau)=\sum_w (w\cdot e)^2k_w(\tau)\)。自由 Poisson 等式在零角上沿 \(e\) 求二阶导给 \(S_e(\tau)\le \tau Q[e]\Theta_0(\tau)/(2\pi^2)\)，其中 \(Q[e]=2\)。每份新增塔的曝光变化至多 \(q_r^2d^2(c-a)\Theta_0(a)\)。原塔多出因子 \(4\)，因为其绕行系数绝对值至多 \(4k_w\)，且半周期角色的各绕行正弦为零。这里丢弃了质量抑制，故不等式对所有允许的味联络一致成立。逐差累加系数 \((4/3)|T_a-T_b|\) 及电荷平方，原塔与两份 Dirac \(L_\ell\) 合计的三个常数为 \(1048/5,92,868/5\)，都以 \(d^2(c-a)\Theta_0(a)/(2\pi)\) 为公共因子。于是
\[
\Delta_{\rm gauge}\le
\frac{1048}{5}\frac{(c-a)\Theta_0(a)}{2\pi}d^2
<0.000134\qquad (|d|\le10^{-16}) .
\]
色支不感受新双重态，原塔的低角谱隙仍大于 \(0.11\)，所以此窗内三支均大于 \(38.666\)。这是固定中心输入和固定匹配尺度的充分窗。[原谱隙与小角估计][gap] · [同窗 Poisson 二阶界 §4][scalar] · [复算程序][replay]

新公开的全零点前缀给出至高度 \(10^6\) 的 1,747,146 枚计重零点，最近零角的编号为 151487，且全部 \(\lVert d\rVert>1.28\times10^{-7}\) 周。这个角距证书只依赖原双钟，因此也用于这里的费米子谱。对其中 \(\lVert d\rVert\le10^{-3}\) 的编号，新双重态的 \(n=0\) 模质量平方至少为 \(13673.79465^2+18M_{\rm KK}^2(1.28\times10^{-7})^2\)。其 \(n\ne0\) 模满足 \(Q[n-3de]\ge0.99Q[n]\)，由 \(Q\) 范数三角不等式和 \(Q[n]\ge1\) 得到。将这个全尾和原五塔的低角隙折扣计入，曝光下降使 \(A_2-A_3>2.88\)。更大的差钟区间未用这个估计覆盖。[固定双钟的全前缀证书][prefix] · [费米子下界复算][replay]

在任一稳定的首钟开区间内固定一个中心。已有的 RH 倍高窗盒计数，对任意预定的双钟中心 \((u_0,0)\)，在每个充分高的 \((T,2T]\) 给出至少 \(c_0T/\log T\) 枚计重实际零点，首钟留在稳定区间且 \(\lVert d\rVert=O((\log T)^{-1})\)。它与上式合成 \(O((\log T)^{-2})\) 的固定尺度规范极差，可最终进入这里的有限充分窗。给出首个达标编号仍需量化算术盒常数和起算高度，或直接检验零点高度区间。冻结的 RH 声明提供的是经典 RH 输入。本文的商群、反常格和 KK 区间为书面推导与数值证书。味联络、边界扭转、质量和比较不同味联络的作用量基线仍由有效模型给定。[Omega 数学的证据分级][omega] · [冻结 RH][frozen] · [经典 RH 下的盒计数][boxes]

## 6. 复算

在复算目录或 ZIP 解压目录运行。脚本核对固定来源的 SHA-256，并复用周期曝光和群指标的公开实现。要求 Python 3 和 python-flint。本实验的格证明独立于对有限候选点的枚举。

~~~sh
python3 -B ch39-periodic-fermion-threshold-lattice.py
python3 -B -O ch39-periodic-fermion-threshold-lattice.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-zero-wilson-crossing.md
[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/15f70e86ae103e96d56d6bdad12117ef0ee4d50b/experiments/ch39-omega-research/replay/ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[global]: https://arxiv.org/abs/1910.11277
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[replay]: ch39-periodic-fermion-threshold-lattice.py
[prefix]: https://github.com/the-omega-institute/trureturing-experiments/blob/b2c9a0b5e0f89ecfff24b3815d64a14f48f997de/experiments/ch39-omega-research/replay/ch39-periodic-scalars-million-height-prefix.md
