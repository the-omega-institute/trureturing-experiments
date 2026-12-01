# 三代味秩五模型的全塔类空交汇

固定 \(Q_0=1000\,\mathrm{GeV}\) 的三支逆耦合，保留 b4268aef0 的五条味线、扭转和三代，使用 c93ba2368 的有限类空一圈 Dirac 极化。对原共振盒中的**每个**双钟相位，均存在一个共用的 \(M_{\rm KK}\in(8.4,9.0)\times10^{15}\,\mathrm{GeV}\)，使两项规范差在 \(Q\in(5.0007,5.0029)\times10^{13}\,\mathrm{GeV}\) 同时为零。原证书的 \(M_{\rm KK}\in[1,3]\times10^{16}\,\mathrm{GeV}\)、\(|\log(Q/Q_0)-24.635646043\ldots|\le0.01\) 矩形内，类空投影 \(J<-0.21\)。正的共用绝对逆耦合依赖紫外归一化。在下文显式指定的共同局域归一化中，交点的逆耦合在 \((38.664,38.669)\)。[b4268aef0 的秩五构造及原矩形](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [c93ba2368 的类空核及同源参考](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

## 固定背景、质量单位与全部谱

取周期为一、周期自旋和度量 \(G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5\)。通量为 \((u,v,w,u,-u)\)，其中 \(u=e^{12}\)、\(v=\sqrt5\,\star_{G_0}u\)、\(w=-u-v\)。新增两线的平坦扭转互为对偶，正线取 \(\kappa=(1/6,1/3)\) 周。味动能沿用共同的 \(17I+C^2\)，\(C\) 为标记 Wilson 方格过滤器。原三代 Weyl 家族计入未破缺、质量忽略的 SM 一圈基线。外部规范零模在内味模上作用为恒等，每个正质量内手征配对给一个四维 Dirac 场。物理质量 \(m=M\sqrt{D_{\rm int}^2}\)，\(M_{\rm KK}=2\pi M\)，下文谱参数 \(\lambda=m^2/M_{\rm KK}^2\)。[秩五作用、零模与谱隙](ch39-three-chiral-vectorlike-resonance-extension.md) · [Dirac 配对和外规范零模](ch39-native-dirac-tower-gauge-threshold-projection.md)

双钟 \(z=(x,y)\) 以周为单位。沿用超荷和乐 \(\chi=(x-y)(e^3-e^4)\)。按 \((Q_{\rm quark},u^c,d^c,L,e^c)\) 排列，记 \(q_r=6Y_r=(1,-4,2,-3,6)\)、\(\epsilon_r=(+1,-1,-1,+1,-1)\)。三个短线分别取 \((\sigma,\eta)=(+1,0),(+1,\kappa),(-1,\kappa)\)，带和乐及关闭和乐的相位是
\[
 a_{\sigma,\eta,r}=\sigma\epsilon_r(z+\eta)+q_r(x-y)(1,-1),
 \qquad a_{\sigma,\eta,r}^{\,0}=\sigma\epsilon_r(z+\eta).
\]
关闭操作对整个背景共用，味符号反转保持每条参考线的谱。三个短线的全部模式为
\[
 H=\tfrac15\begin{pmatrix}4&-1\\-1&4\end{pmatrix},\quad G=H^{-1},
 \qquad\lambda=G[n+a]+jh,\quad h=\sqrt3/\pi,\quad n\in\mathbb Z^2,\quad j\ge0.
\]
这里二次型记为 \(G[d]=d^{\mathsf T}Gd\)，\(j=0\) 重数一，\(j\ge1\) 重数二。因此 \(K_a(\tau)=\Theta_G(\tau,a)\coth(h\tau/2)\)，\(\Theta_G=\sum_n e^{-\tau G[n+a]}\)。长线 \(v\) 用周期格 \(H_v=\left(\begin{smallmatrix}2&3\\3&6\end{smallmatrix}\right)\)、相位 \((x,1/2+y)\) 及步长 \(h_v=\sqrt{15}/\pi\) 替换 \(H,a,h\)。固定一个零平面动量后的商磁线次数绝对值为一，故仍有基态一重、激发二重。满秩线的两磁步长为 \(h,h_v\)，每个轨道基态的简并为三。去掉三代 Weyl 零模后，其全正谱热迹为
\[
 K_w(\tau)
 =3\left(\frac{1+e^{-(h+h_v)\tau}}{(1-e^{-h\tau})(1-e^{-h_v\tau})}-1\right)
 =\tfrac32\bigl(\coth(h\tau/2)\coth(h_v\tau/2)-1\bigr).
\]
第一式计入同一内手征中的两种自旋能移 \(0,h+h_v\) 及全部两重升降格。原磁曲率的 Pfaffian 给出轨道简并，正谱由另一手征逐层配对。超荷字符在 \(v\) 的零格上平凡，在 \(w\) 上可由平移吸收，所以这两条线在同源比较中逐谱抵消。[零格、商磁次数和满秩磁场](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#磁零平面与手征计数) · [原短线的全谱和重数](ch39-two-actual-native-dirac-determinant-thresholds.md)

取 \(p=(1/3,1/6)\) 和闭相位盒 \(z=p+(\delta_x,\delta_y)\)，其中 \(\delta_x,\delta_y\in[499,501]/10^{15}\)。仅新增两条短线各有一个轻 \(L\) 模，最轻平方质量除以 \(M_{\rm KK}^2\) 为
\[
 \lambda_\pm=\tfrac56(\delta_x+\delta_y)^2+
 \tfrac{k_\pm^2}{2}(\delta_x-\delta_y)^2,\qquad (k_+,k_-)=(5,7).
\]
于是 \(9.0\times10^{-13}<\sqrt{\lambda_\pm}<9.2\times10^{-13}\)。对其余短线带和乐和参考磁基态，复算在 \(p\) 将相位居中后检验 \(n\in\{-1,0,1\}^2\)，并用 \(G\succeq I\) 处理盒外动量。省去两个指定轻态后中心值均至少 \(1/18\)。任一短线相位在 \(G\) 范数中的位移小于 \(1/100\)，故质量平方下界为 \((1/\sqrt{18}-1/100)^2>1/20\)。长线 \(G_v=H_v^{-1}\succeq I/8\)，两个中心化相位坐标的绝对值均大于 \(1/4\)，其平方质量下界为 \(1/64\)。所有正磁激发的间隔至少 \(h>1/2\)。在交点的质量标尺窗，其余带荷态全部重于 \(8\times10^{14}\,\mathrm{GeV}\)。[原相位盒及轻模读数](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒)

## 共同类空核与 Poisson 紫外抵消

规定 \(A_i(Q_0)=4\pi/g_i^2\)，其中 \(g_1=\sqrt{5/3}\,g_Y\)，\(g=(0.467453,0.63811,1.0583)\) 为给定中心值。SM 基线为 \(A_i(Q_0)-b_i\ell/(2\pi)\)，\(\ell=\log(Q/Q_0)\)，\(b=(41/10,-19/6,-7)\)。对一个 Dirac 层，用 \(X\) 的概率密度 \(6x(1-x)\)、\(u_X=X(1-X)\) 定义
\[
 S_m(Q)=\mathbb E\log\frac{m^2+u_XQ^2}{m^2+u_XQ_0^2},\qquad
 \delta A_i=-\frac{T_i}{3\pi}\,S_m.
\]
这里 \(T_i\) 含旁观群维数。固定边界是把文献表列中心值直接指定为本模型的 \(Q_0\) 读数。此处的精确存在量词限于这组中心边界。[表 2 的边界来源](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [单层号、规范归一化及边界转换](ch39-spacelike-vacuum-polarization-dirac-thresholds.md#单层的号归一化与共同窗口)

令 \(\tau=M_{\rm KK}^2s\)，\(r=Q/M_{\rm KK},\ r_0=Q_0/M_{\rm KK}\)，\(\delta=r^2-r_0^2\)。由 Frullani 公式，\(S_m=\int_0^\infty e^{-\lambda\tau}W(\tau)d\tau/\tau\)，其中
\[
 W(\tau)=\mathbb E(e^{-u_Xr_0^2\tau}-e^{-u_Xr^2\tau}),\qquad
 0\le W(\tau)\le\delta\tau/5.
\]
上界来自 \(e^{-y}\) 的导数绝对值至多一和 \(\mathbb E u_X=1/5\)。单层重质量行为为 \(S_m=(Q^2-Q_0^2)/(5m^2)+O(m^{-4})\)，积分确实看到任意重谱。

在同一 \(\tau\) 下先取 \(K_a-K_{a^0}\)。在 \(0<\tau\le1\)，Poisson 展开
\[
 \Theta_G(\tau,a)=\frac{C_H}{\tau}\sum_{k\in\mathbb Z^2}
       e^{-\pi^2H[k]/\tau}e^{2\pi i k\cdot a},\qquad C_H=\pi\sqrt{\det H}.
\]
零频精确消去。给定 \(H\succeq dI\)，令 \(P=\pi^2d,\ \rho=e^{-P}\)。最大坐标范数为 \(j\) 的格壳有 \(8j\) 点。以 \(j^2\ge j\)、\(\coth(h\tau/2)\le(1+2/h)/\tau\) 求和，单条线去除零频后的热迹绝对值由
\[
 \frac{8C_H(1+2/h)}{(1-\rho)^2}\frac{e^{-P/\tau}}{\tau^2}
\]
包住。在 \((0,1]\) 上积分即得 \(B_{\rm P}=8C_H(1+2/h)\rho/[P(1-\rho)^2]\)。短线取 \(d=3/5\)，长线可取 \(d=3/8\)。紫外端的相对积分绝对收敛。红外端可用下节的谱隙包络和 \(W/\tau\le\delta/5\)，轻态也在整个闭盒内保持严格正质量。两端的一致包络允许取掉共同下限，并证明积分在见证矩形和相位闭盒上连续。[同一个类空热窗与相对收敛](ch39-spacelike-vacuum-polarization-dirac-thresholds.md#同一参考谱与相对极化的收敛)

表示迹 \(\sum_r T_i(r)=2\) 对三支相同。关闭和乐后的每条短线是一个等谱完整家族，原长线和满秩线也都是等谱完整家族。因此所有规范差均由共同调节后的 \(\sum_{\rm short,r}T_i(r)(K_{a_{\sigma,\eta,r}}-K_{a_{\sigma,\eta,r}^{\,0}})\) 的积分给出。这是同一个谱标准的相位差，且可直接由同一截止下的带和乐总迹求三支差得到。绝对参考项保留在共同方向，见下文的局域归一化。

## 全谱误差和 Poincaré–Miranda 矩形

用 \(c\) 表示倒格本征下界，\(G\succeq cI\)。在 \(\tau\ge1\)，相位取居中代表，离开 \(n=0\) 的二维磁基态和至多 \(2A_c e^{-c\tau/4}+A_c^2 e^{-c\tau/2}\)，其中
\[
 A_c=1+e^{-3c/4}+\frac{e^{-2c}}{1-e^{-4c}}+
                    \frac{e^{-15c/4}}{1-e^{-5c}}.
\]
一维的非零整数对 \(\pm j\) 到相位的距离分别至少 \(j-1/2,j\)。\(j=1\) 单独保留，其余用相邻平方增量下界 \(4,5\) 求几何级数，乘开两个一维和即得二维余项。完整磁基态和至多 \((1+A_c e^{-c\tau/4})^2\)。磁激发因子至多 \(2e^{-h\tau}/(1-e^{-h})\)。设所保留的 \(n=0,j=0\) 项的平方质量下界为 \(g\)，若这一项是已提出的轻态则可仍把 \(e^{-g\tau}\) 加入正包络。于是余下热迹在 \([1,\infty)\) 的积分上界为
\[
 \begin{split}
 B(c,g,h)={}&E(g)+2A_c E(c/4)+A_c^2 E(c/2)\\
 &+\frac{2}{1-e^{-h}}\big[E(h)+2A_c E(h+c/4)+A_c^2 E(h+c/2)\big],
 \qquad E(v)=e^{-v}/v.
 \end{split}
\]
对每条短线和每个表示，从带和乐热迹中提出指定轻态（若有），再减去整个参考热迹。两部分在 \(\tau\ge1\) 均非负，差的绝对值至多两者的共同点态上界。在 \(\tau\le1\)，短线相对迹用两份 Poisson 非零频的包络，提出的轻态至多一。因此每组相对暴露提出轻态后的误差由
\[
 |\Delta S_{\rm heavy}|\le (\delta/5)\,B_{\rm pair},\qquad
 B_{\rm pair}=2B_{\rm P}+1+B(1,1/20,h)<51.280
\]
包住。每一个 KK 动量和磁层均已进入包络，余项由物理比例 \(Q^2/M_{\rm KK}^2\) 控制。

记 \(D_{ij}=A_i-A_j,\ b_{ij}=b_i-b_j,\ J=b_{23}D_{12}-b_{12}D_{23}\)，并用 \(F=D_{23}+(5/44)J\) 消去两个轻 \(L\) 的贡献。\(J\) 的表示权为 \((-9,67/10,22/5,-22/5,23/10)\)，绝对值和为 \(134/5\)。\(F\) 的表示权绝对值和为 \(23/22\)。因此三短线余项给下式中的 \(|e_J|\le(134/5)(\delta/5)B_{\rm pair}/\pi\)、\(|e_F|\le(23/22)(\delta/5)B_{\rm pair}/\pi\)。
\[
 \begin{aligned}
 J&=J_0+\frac{22}{15\pi}(S_{m_+}+S_{m_-})+e_J,\\
 F&=-\frac{b_{23}}{2\pi}(\ell-\ell_*)+e_F,\qquad
 \ell_*=\frac{2\pi}{b_{23}}\bigl(D_{23}(Q_0)+\tfrac5{44}J_0\bigr).
 \end{aligned}
\]
其中 \(J_0=J(Q_0)=-40.58190070119\ldots,\ \ell_*=24.63564604295\ldots\)。轻模 \(S_m\) 随 \(Q\) 增、随 \(m\) 减。对 \(s_0=(Q_0/m)^2\)，用 \(\mathbb E\log u_X=-5/3,\ \mathbb E(1/u_X)=6,\ \mathbb E u_X^2=3/70\) 得到
\[
 L_m=2\log(Q/m)-5/3-s_0/5,\qquad
 L_m\le S_m(Q)\le L_m+\tfrac{3}{140}s_0^2+6(m/Q)^2 .
\]
此式只用 \(\log(1+x)\le x\)、\(\log(1+x)\ge x-x^2/2\) 和非负性。两个轻质量的向外端点可独立用于所有相位。

在 \(\ell=\ell_*\pm0.01\) 和 \(M_{\rm KK}=8.4\times10^{15},9.0\times10^{15}\,\mathrm{GeV}\) 所围成的矩形上，复算认证统一误差 \(|e_J|<0.003165,\ |e_F|<0.000124\)。以下面符号已包含误差。

| 面 | 全面符号界 |
| --- | --- |
| 低 \(M_{\rm KK}\) | \(J>0.022\) |
| 高 \(M_{\rm KK}\) | \(J<-0.019\) |
| 低 \(\ell\) | \(F>0.0058\) |
| 高 \(\ell\) | \(F<-0.0058\) |

Poincaré–Miranda 给出内部共同零点。因 \(b_{23}\ne0\)，\(J=F=0\) 等价于两项规范差同时为零。星号附近的交点满足 \(|\ell-\ell_*|\le 2\pi|e_F|_{\rm max}/b_{23}<0.000203\)。把交点的总轻暴露等效为两个相同质量的暴露，单调性将等效质量夹在两真质量之间。用两个等效质量测试点 \(7900,7940\,\mathrm{GeV}\) 和质量比上界 \(92/90\)，得两真质量各在 \((7720,8120)\,\mathrm{GeV}\)。对旧矩形，按 \(M_{\rm KK}\ge10^{16}\,\mathrm{GeV}\)、\(\ell\le\ell_*+0.01\) 取同一上界，得到 \(J<-0.21\)。该排除的能区就是所写矩形。每个相位允许各自选一个 \(M_{\rm KK}\)，同一交点对所有谱层使用这一个质量标尺。

## 正的绝对逆耦合及剩余共同匹配

设 \(K_{\rm ref}\) 为三个短线参考热迹加 \(K_v+K_w\)。全部五条线的单个表示热迹有同一个首项 \(\alpha/\tau^2\)，\(\alpha=2\pi^2/\sqrt5\)，以及 \(O(1)\) 余项。对短线和长线，可从 Poisson 零频和 \(\coth\) 展开读出。对满秩线，首项为 \(6/(hh_v)=\alpha\)。故 \(K_{\rm ref}=5\alpha/\tau^2+O(1)\)。记 \(L=5\alpha\)，\(c_1=\delta/5,\ c_2=-3(r^4-r_0^4)/140\)。在共同固有时下限 \(\varepsilon\) 处，\(\int_\varepsilon^\infty W K_{\rm ref}\,d\tau/\tau\) 的发散项为 \(Lc_1/\varepsilon+Lc_2\log(1/\varepsilon)\)。\(Q_0\) 相减固定常数动能项，剩下的两项分别是横向标量极化里的 \(Q^2-Q_0^2\) 与 \(Q^4-Q_0^4\) 局域多项式。

指定一个共同有限部
\[
 U_{\rm fin}(Q,z,M_{\rm KK})
 =-\frac{2}{3\pi}\int_0^\infty
 \left[W(\tau)K_{\rm ref}(\tau)
       -{\bf1}_{\tau\le1}\frac{L}{\tau^2}(c_1\tau+c_2\tau^2)\right]\frac{d\tau}{\tau}.
\]
阶数零的归一化由各支在同一 \(Q_0\) 的边界读数固定。上式只在同一时间尺度减去共同发散的局域多项式，保留参考积分的完整有限动量依赖。允许的共同有限局域项在逆耦合单位写成 \(k_2(r^2-r_0^2)+k_4(r^4-r_0^4)\)。两系数的单位由 \(M_{\rm KK}\) 给定，且对三支及所有相位共用。取 \(k_2=k_4=0\) 定义一个显式的绝对模型。这两个有限系数及更一般的 UV 匹配由外部输入决定。允许独立改动三支的局域项会改变规范差，超出本见证的共同 UV 条件。

有限部的量级可随相对包络一起复算。小时间用 \(0\le\coth y-1/y\le y/3\)（乘 \(y\sinh y\) 后逐项比较幂级数），故单条短线或长线的 \(\int_0^1|K-\alpha/\tau^2|d\tau\) 至多 \(B_{\rm P}+C_H h/6\)（长线用 \(H_v,h_v\)）。满秩线的小时间积分至多 \(\tfrac32(1+b/(3a)+a/(3b)+ab/9)\)，此处 \(a=h/2,\ b=h_v/2\)。大时间三条短线用 \(B(1,1/20,h)\)，长线用 \(B(1/8,1/64,h_v)\)，满秩线用
\[
 3[E(h)+E(h_v)]/[(1-e^{-h})(1-e^{-h_v})].
\]
相加得
\[
 \int_0^\infty\left|K_{\rm ref}-{\bf1}_{\tau\le1}L/\tau^2\right|d\tau<992.570.
\]
由 \(W=\int_{r_0^2}^{r^2}\mathbb E(u_X\tau e^{-su_X\tau})\,ds\) 和指数的交错 Taylor 不等式，
\(0\le W-c_1\tau-c_2\tau^2\le\delta r^4\tau^3/128\)，其中 \(u_X\le1/4\)。这给出全矩形 \(|U_{\rm fin}|<0.001524\)。轻 \(L\) 的色迹为零，色支相对余项绝对值小于 \(0.000237\)。交点取色支读绝对值，零有限局域系数时
\[
 A_{\rm fin,*}=A_3(Q_0)+\frac7{2\pi}\ell_{\rm root}
                  +e_{\rm color}+U_{\rm fin}\ \in(38.664,38.669).
\]
一般共同系数时，交点逆耦合是 \(A_{\rm fin,*}+\delta_* \xi_*\)，其中 \(\xi_*=k_2+(r_*^2+r_0^2)k_4\)。绝对正性的充要条件为 \(\xi_*>-A_{\rm fin,*}/\delta_*\)。这个临界系数在所有已证交点落于 \((-1.26,-1.08)\times10^6\)。等价地，共同加性位移的临界值落于 \((-38.669,-38.664)\)。这些界量化在所指定有限部中尚待匹配的共同方向。

## 实际黎曼零点及适用范围

原双钟来自半径平方 \(867\) 的壳弦，\(\theta_d=\arccos(1-d/1734)\)，
\(z(\gamma)=\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\bmod\mathbb Z^2\)。
对每个非零整数 Weyl 字符，两实频率的整数线性组合非零。原证书通过三个模长为一的代数数的二次特征正交及无限阶证明这一点。设频率绝对值为 \(\lambda>0\)，朗道公式给出 \(\sum_{0<\gamma\le T}e^{\lambda(\rho-1/2)}=O_\lambda(T)\)，其中 \(\rho=\beta+i\gamma\) 遍历临界带零点。同高的 \(\beta,1-\beta\) 配对，利用 Ford–Zaharescu 的零点偏移计数界，将该和换成 \(\sum e^{i\lambda\gamma}\) 的误差为 \(O_\lambda(T/\log T)\)。用 \(N(T)\sim T\log T/(2\pi)\) 归一化后应用 Weyl 判据，得到全部实际正纵坐标按重数计的无条件二维 Haar 等分布。闭盒边界零测，盒的自然密度恰是 \((2/10^{15})^2=4\times10^{-30}\)。这是一个交点保证集的精确密度，特别给出无穷多个实际正纵坐标的见证。首个命中编号和更大的交点相位集合的密度仍待确定。[实际零点的逐字符证明](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度) · [原算术频率与零模证书](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

对任意正高度，两个双钟坐标至少一个无理。三条短线的相位线性部分有非零整数本征值 \(\sigma\epsilon_r,\sigma\epsilon_r+2q_r\)，平坦扭转及自旋只加有理数，因此短线不产生额外手征核。长线也有无理相位，满秩线保留三重净核。交点属于给定秩五扩展和给定中心边界的一圈模型。味扭转和每个相位的共用标尺仍需动力学选取。实际测量输入经新增物质重新提取、两圈效应、希格斯与 Yukawa 标定、格点手征实现、质子选择定则和引力极限，都在原四问的开放范围内。[书中四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 区间复算

在本目录用 Python 3.10 或更高版本及 python-flint 运行。脚本校验固定源文件 SHA-256、复用原有理通量及边界检查，并以 192 位单线程 Arb 包围全谱误差、四面符号、旧矩形上界和共同局域项的正性门槛。相位盒覆盖和无限尾由本文的解析不等式给出。[复算脚本](ch39-spacelike-rank-five-relative-crossing.py)

~~~sh
python3 -B ch39-spacelike-rank-five-relative-crossing.py
~~~
