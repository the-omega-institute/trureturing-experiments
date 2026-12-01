# 秩五短磁线模型的 1 TeV 输入盒与两条轻双重态

在固定的五线味联络、周期自旋和短线超荷处方下，Antusch、Hinze、Saad 所报 1 TeV 三支边际输入的每一种组合，与原共振相位盒所选的每一枚实际黎曼零点，都给出一个正的一圈三支交点。每个输入和零点可选一个 $M_{\rm KK}$ 给整座塔定标。尖阈值和有限固有时各自有唯一的窗内解，标尺依赖处方。两个实际轻双重态一般有质量分裂。把同一物质谱改按分段纯规范两圈轻场方程运行，在原 KK 窗内则排除交点。

| 一圈处方 | 各轻双重态质量（GeV） | 共同 $M_{\rm KK}$（GeV） | 交点能量 $\mu$（GeV） | 共同逆耦合 $A$ |
| --- | ---: | ---: | ---: | ---: |
| 尖阈值 | $(13996.55,23838.90)$ | $(1.5302,2.6167)\times10^{16}$ | $(4.88204,5.12368)\times10^{13}$ | $(38.61632,38.71641)$ |
| 有限固有时 | $(10487.70,17862.63)$ | $(1.1465,1.9607)\times10^{16}$ | 同上 | 同上 |

区间涵盖完整正谱。固有时重谱对每支逆耦合的绝对贡献小于 $10^{-160}$。表内质量是未破缺谱模型的 Dirac 层质量。低能输入沿用 SM 场内容提取的 $\overline{\rm MS}$ 数值作为共同边界。边际盒是本计算的独立扰动域，联合置信水平须另行拟合。[输入表 2 与 §2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [固定秩五模型 b4268aef0](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [固定边界方案 c93ba2368](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-relative-dirac-boundary-scheme.md)

## 输入盒的精确极值

令 $\mu_0=1000\,{\rm GeV}$，$g_1=\sqrt{5/3}\,g_Y$，$A_i=4\pi/g_i^2$ 为边界输入。取

$$
g_c=(0.467453,0.63811,1.0583),\qquad
h=(0.000027,0.00003,0.0030),\qquad
g_i\in[g_{c,i}-h_i,g_{c,i}+h_i].
$$

设 $t=\log(\mu/\mu_0)$，$b=(41/10,-19/6,-7)$，一个 Dirac $(1,2)_{-1/2}$ 的增量为 $b^L=(2/5,2/3,0)$。设 $V$ 为两个轻模的总暴露量，$H$ 为完整重谱的逆耦合修正。运行到 $t$ 后三支逆耦合的向量是 $A+H-bt/(2\pi)-b^L V/(2\pi)$。用 $w=(23/6,-111/10,109/15)$，$J=w\cdot A_{\rm run}$，$\kappa=44/(15\pi)$。$w$ 消去共同常数和 SM 斜率，且 $-w\cdot b^L/(2\pi)=\kappa$。再投影到 $p=(5,-3,-2)$，它消去共同常数和轻双重态的斜率，且 $p\cdot b=44$。

对任意边界向量 $a$ 定义

$$
\begin{aligned}
T(a)&=\frac{\pi}{22}(5a_1-3a_2-2a_3),\\
W(a)&=-\frac{w\cdot a}{\kappa}=\frac{\pi}{88}(-115a_1+333a_2-218a_3),\\
L(a)&=T(a)-W(a)/2=\frac{\pi}{176}(155a_1-357a_2+202a_3),\\
C(a)&=a_3+\frac7{2\pi}T(a)=\frac{35a_1-21a_2+30a_3}{44}.
\end{aligned}
$$

独立的两个投影给出交点的充要条件 $t=T(A+H)$、$V=W(A+H)$，共同逆耦合为 $C(A+H)$。在 $H=0$ 的尖阈值中，令 $t_*=T(A)$、$W_*=W(A)$。两轻场开启时，$L(A)=\log(m_{\rm geo}/\mu_0)$，其中 $m_{\rm geo}=\sqrt{m_+m_-}$。因此 $t_*,W_*,\log(m_{\rm geo}/\mu_0)$ 在逆耦合三个坐标中都是线性的。若直接计算 $\log(m_{\rm geo}/{\rm GeV})$，只需加上 $\log(1000)$。

对系数向量 $c$ 和正因子 $f$，$f\sum_i c_i A_i$ 的精确最小值为
$$
4\pi f\sum_i \frac{c_i}{(g_{c,i}+\operatorname{sgn}(c_i)h_i)^2}.
$$
最大值取反号。三个坐标各自单调，所有极值均由表中对应的角点达到。角点符号指 $g_c\pm h$。数值为精确式的近似值。

| 量 | 最小角点 | 最小值 | 最大角点 | 最大值 |
| --- | --- | ---: | --- | ---: |
| $t_*$ | $+--$ | 24.6114149420665 | $-++$ | 24.6597232893725 |
| $W_*$ | $-+-$ | 42.9041686491760 | $+-+$ | 44.0178493672263 |
| $L(A)$ | $+-+$ | 2.63882557005992 | $-+-$ | 3.17130365317800 |
| $C(A)$ | $+-+$ | 38.6163220021017 | $-+-$ | 38.7164051435738 |

在整个盒内，一条 $m\ge\mu_0$ 的轻双重态暴露量至多为 $t_*$，故 $W_*>t_*$ 排除单条轻双重态。两条位于 $\mu_0$ 时的尖阈值总量是 $2t_*$，固有时总量至少是 $2t_*-\gamma_{\rm E}-E_1(1)$。二者都超过 $W_*$。这里的计数适用于该 Dirac 表示与选定的一圈场表。

## 一个共同 KK 标尺与重谱余量

沿用 $p_0=(1/3,1/6)$ 及 $z=p_0+(\delta_x,\delta_y)$，$\delta_x,\delta_y\in[499,501]/10^{15}$。两条轻 $L$ 谱线的归一化质量 $c_\pm=m_\pm/M_{\rm KK}$ 满足

$$
c_\pm^2=\frac56(\delta_x+\delta_y)^2+\frac{k_\pm^2}{2}(\delta_x-\delta_y)^2,\qquad (k_+,k_-)=(5,7).
$$

两个式子对两个偏移均严格递增。其平方偏导下界为 $(5/3)\,2\delta_{\min}-49(\delta_{\max}-\delta_{\min})>0$。因此两质量因子的共同最小、最大值为 $c_{\min/\max}=\sqrt{10/3}\,\delta_{\min/\max}$。由于 $|\delta_x-\delta_y|/(\delta_x+\delta_y)\le 1/500$，比值 $m_-/m_+$ 的精确上界为

$$
r=\left(\frac{\frac56+\frac{49}{2\cdot500^2}}
                 {\frac56+\frac{25}{2\cdot500^2}}\right)^{1/2}<1.00002881 .
$$

两参数不同端点时达到 $r$。这比只用 $9.0\times10^{-13}<c_\pm<9.2\times10^{-13}$ 给出的比值界更紧。原选定盒面积 $4\times10^{-30}$，计重的实际正零点双钟序列无条件 Haar 等分布。里面有无穷多个实际高度，且其相位在盒中稠密。以下证明对连续闭相位盒逐点成立，因而适用于其中每个实际高度。等分布给出这组编号的自然密度，首个编号仍待定位。[原两轻谱、重隙和经典驻点](ch39-three-chiral-vectorlike-resonance-extension.md) · [实际零点等分布](ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度)

取 $M=M_{\rm KK}\in[10^{16},3\times10^{16}]\,{\rm GeV}$，$|t-T(A)|\le0.01$，以及 $s=\log(M/\mu_0)$。除两轻模与已纳入 SM 的三代外，每个正层的质量大于 $M/10$。在尖阈值窗内 $H=0$。固有时积分下端 $a=(M/\mu)^2>37000$，上端 $b_s=(M/\mu_0)^2$。原证书的每表示单手征重热迹在 $\tau=1$ 小于 $3000$，由四条秩二线各小于 $144\cdot5$ 和满秩线小于 $80$ 相加得到。定义 $K_i^{\rm h}$ 为按 $T_i$ 加权的重热迹，指标和为 2，故 $K_i^{\rm h}(\tau)<6000 e^{-(\tau-1)/100}$ 对 $\tau\ge1$ 成立。于是

$$
H_i=-\frac1{3\pi}\int_a^{b_s} K_i^{\rm h}(\tau)\frac{d\tau}{\tau},
\qquad
|H_i|<\frac{2}{3\pi}\frac{300000}{37000}e^{-369.99}<10^{-160}.
$$

改变 $t,s$ 只移动积分端点，分别得到 $\partial_tH_i=-2K_i^{\rm h}(a)/(3\pi)$ 和 $\partial_sH_i=2(K_i^{\rm h}(a)-K_i^{\rm h}(b_s))/(3\pi)$。两者绝对值均小于 $10^{-157}$，这里用重迹随 $\tau$ 递减。该包络包含所有磁层及 Fourier 格点。用指数量级包络可直接在有限精度重放，未知的极小加法余项无需数值消差。[完整磁层证书](ch39-three-chiral-vectorlike-resonance-extension.md#完整塔的有理相位盒) · [原单塔的固有时窗](ch39-global-finite-energy-dirac-threshold-window.md)

每条轻双重态的尖阈值暴露量为 $\log(\mu/m_\pm)$，在整个闭窗中两条均开启。固有时暴露量为 $\tfrac12[E_1(u)-E_1(v)]$，$u=(m/\mu)^2,\ v=(m/\mu_0)^2$。由 $E_1(u)=-\gamma_{\rm E}-\log u+R(u)$ 得

$$
2E_{\rm PT}=2\log(\mu/m)-\gamma_{\rm E}+R(u)-E_1(v),\qquad
u-u^2/4\le R(u)\le u,\qquad 0<E_1(v)<e^{-v}/v .
$$

这里 $R(u)=\int_0^u(1-e^{-x})\,dx/x$。在闭窗中 $u<4\times10^{-19}$、$v>81$，并且 $R(u)-E_1(v)>2\times10^{-20}$。这些界同时使用了 $9000<m_\pm<27600$ 和两个能量端点。于是对总暴露量 $V_{\rm PT}$ 有
$$
V_{\rm PT}=2\log(\mu/m_{\rm geo})-\gamma_{\rm E}+d,\qquad
2\times10^{-20}<d<4\times10^{-19}.
$$
这里 $d$ 是两个轻场 $R(u)-E_1(v)$ 的均值。固有时边界项 $E_1(v)$ 与重谱尾分别保留。

在 $t=T(A)\pm0.01$ 两面，$t-T(A+H)$ 严格异号。在 $M=10^{16}\,{\rm GeV}$ 的面，用 $L_{\min}-0.01$ 和 $M c_{\max}$ 从下方估计 $V-W(A+H)$，固有时还须减去 $\gamma_{\rm E}$。两处方所得下界均 $>0.23$。在 $M=3\times10^{16}\,{\rm GeV}$ 的面，用 $L_{\max}+0.01$ 和 $Mc_{\min}$ 从上方估计。尖阈值的上界 $<-0.23$，固有时修正只使上界更低。

对每个 $s$，第一个投影方程 $t=T(A+H(t,s))$ 在两张 $t$ 面之间有唯一解，因为其左减右对 $t$ 的导数 $>0.99$。隐函数满足 $|dt/ds|<10^{-156}$。沿此曲线，第二个投影函数 $V-W(A+H)$ 严格随 $s$ 下降。尖阈值时 $\partial_s V=-2$、$\partial_t V=2$。固有时每场给出 $\partial_s E_{\rm PT}=-e^{-u}+e^{-v}$ 与 $\partial_t E_{\rm PT}=e^{-u}$，所以两场的 $\partial_s V<-1.99$ 且 $|\partial_tV|\le2$。重谱和隐函数项的总导数影响小于 $0.01$。两张 $M$ 面异号给出各自唯一的交点。无论处方，第一支运行到交点前非增，第三支在交点前大于其正的边界值减去重尾，第二支从正的边界值最多减去两轻场的 $2b^L_2 t/(2\pi)$ 与重尾。三支在这段运行中保持正值。

## 尖锐质量界与有限能量等质量条件

尖阈值中，标尺显式为 $M=\mu_0 e^{L(A)}/\sqrt{c_+c_-}$。在连续相位盒中，每条质量各自的精确最小和最大值为

| 质量 | 最小值 | 最大值 |
| --- | ---: | ---: |
| $m_+$ | $\mu_0e^{L_{\min}}/\sqrt r$ | $\mu_0e^{L_{\max}}$ |
| $m_-$ | $\mu_0e^{L_{\min}}$ | $\mu_0e^{L_{\max}}\sqrt r$ |

标尺的精确两端为 $\mu_0e^{L_{\min}}/c_{\max}$ 与 $\mu_0e^{L_{\max}}/c_{\min}$。实际选中零点的稠密性给出相同的上下确界。达到等号还需要相位命中对应的角点或对角线。固有时完整交点满足
$$
\log(m_{\rm geo}/\mu_0)=L(A)-\gamma_{\rm E}/2+L(H)+d/2.
$$
其中 $|L(H)|<1.3\times10^{-159}$，几何平均质量对 $e^{-\gamma_{\rm E}/2}\mu_0e^{L(A)}$ 的对数改变量严格介于 $0$ 与 $2.01\times10^{-19}$。每条质量乘上相应的 $\exp(\pm\frac12\log(m_-/m_+))$，标尺除以 $\sqrt{c_+c_-}$，即得到开头的固有时区间。

只含两个轻场的辅助等质量模型中，令 $m_{\rm eq}=\mu_0 e^\ell$，以 $t=T(A)$ 求 $2E_{\rm PT}(m_{\rm eq},t)=W(A)$。KK 面的比较给出在 $9000<m_{\rm eq}<27600\,{\rm GeV}$ 内的唯一根。有限能量下 $\ell$ 的精确表达是这个隐式根。其偏导为
$$
\frac{\partial\ell}{\partial A_i}
=\frac{e^{-u}\,\partial_i T-\tfrac12\partial_i W}{e^{-u}-e^{-v}}.
$$
分母为正，分子与 $\partial_i L$ 同号，因为 $(1-e^{-u})|\partial_iT|\le u|\partial_iT|\ll|\partial_iL|$。所以有限能量辅助等质量的精确极值仍由 $L$ 的两个角点给出。两端根的 Arb 包围分别为 $(10487.85307618,10487.85307620)$ 和 $(17862.36205685,17862.36205688)\,{\rm GeV}$。在完整交点上用实际 $t$ 和 $W(A+H)$ 定义辅助等效质量，它位于两实际质量之间，因为 $E_{\rm PT}$ 严格随质量下降。

两个实际谱层共质量的充要条件是 $\delta_x=\delta_y$，因为 $c_-^2-c_+^2=12(\delta_x-\delta_y)^2$。连续相位盒的每一个对角点都可按上面的固有时存在性证明选同一标尺，满足质量、能量、耦合和全塔条件。对实际正零点高度 $\gamma$，对角条件还要求 $\gamma(\nu_1-\nu_2)\in\mathbb Z+1/6$，其中 $\nu_j$ 为原双钟周频率。现有等分布足以证明对角命中为零密度，以及盒内有无穷多个严格分裂的实际零点。因此对每个选中零点强制整塔的两轻层等质量这一命题为假。是否有个别实际零点精确命中该对角线，本复算未判定。[双钟相位与频率的固定定义](ch39-real-zero-clock-flat-twists-three-chiral-modes.md#原始频率与全局扭转)

## 边界扰动与减除方案

对任何附加边界偏移 $\|\delta A\|_\infty\le\epsilon$，四个精确的算子范数依次为

$$
\|T\|_{\infty\to1}=\frac{5\pi}{11},\qquad
\|W\|_{\infty\to1}=\frac{333\pi}{44},\qquad
\|L\|_{\infty\to1}=\frac{357\pi}{88},\qquad
\|C\|_{\infty\to1}=\frac{43}{22}.
$$

取偏移符号沿系数符号即取等。原盒的重谱给出 $t$、$V$、共同逆耦合距离无重谱值的界分别为 $1.5\times10^{-160}$、$2.4\times10^{-159}$、$2\times10^{-160}$。对独立附加的固定边界偏移 $\epsilon=0.008$，把 $t$ 条带重定心到 $T(A+\delta A)$，仍有 $a>36000$、$|H_i|<10^{-155}$ 且 $u<4\times10^{-19}$。两处方的 KK 面对跖余量分别保持 $>0.02$ 与 $<-0.02$，从而保住窗内存在性。尖阈值的最大统一附加半径还有精确式

$$
\epsilon_{\rm sh}=
\frac{\min\bigl\{L_{\min}-\log(10^{16}\,{\rm GeV}\,c_{\max}/\mu_0),\
                 \log(3\times10^{16}\,{\rm GeV}\,c_{\min}/\mu_0)-L_{\max}\bigr\}}
{\|L\|_{\infty\to1}}
=0.0107283122781\ldots .
$$

这是闭 KK 窗下的半径。超过它少量时，取使 $L$ 达到箱外极值的输入及偏移，再取逼近相应相位端点的实际零点，共同标尺即越界。该论证中能量保持在重隙以下，两轻场开启。固有时的 $\epsilon=0.008$ 是有证充足半径。

这补充了单塔的相对 Dirac 边界计算。该计算给相同零动量 EFT 系数下单个 Dirac 层在类空点 $Q_0$ 的有限差 $-T_i F(Q_0^2/m^2)/(3\pi)$，其中 $0\le F(y)\le y/5$。本例两新增双重态在 $Q_0=1\,\mathrm{TeV}$ 的此项合计每支绝对值 $<0.0002$，因为 $\sum T_i=(3/5,1,0)$ 且 $m>10487.70\,{\rm GeV}$。这个数只适用于两轻 Dirac 层的指定有限差。模型的一圈交点使用固定输入边界和各自阈值核。从 SM 提取量出发的全 EFT 转换、重塔的绝对高能匹配及观测量重拟合仍待建立。[相对 Dirac 边界与单塔排除](ch39-relative-dirac-boundary-scheme.md)

## 两圈纯规范轻场流

取质量无关系数加尖阈值，在每条轻质量处连续匹配，略去 Yukawa、有限两圈匹配与 KK 重层。在 $\mu<10^{15}\,{\rm GeV}$ 时两圈跑动只含 SM 与已开启的 $n\in\{0,1,2\}$ 条轻双重态。用 $C_A=(0,2,3)$，$T^L=(3/10,1/2,0)$，$C^L=(3/20,3/4,0)$。每个 Dirac 场加 $4T_i^LC_j^L+\delta_{ij}(20/3)C_A(i)T_i^L$。因此

$$
\dot a_i=-\frac{b_i+n b_i^L}{2\pi}
-\frac1{8\pi^2}\sum_j\frac{B_{ij}+n\Delta B_{ij}}{a_j},
\quad B=\begin{pmatrix}199/50&27/10&44/5\\9/10&35/6&12\\11/10&9/2&-26\end{pmatrix},
\quad \Delta B=\begin{pmatrix}9/50&9/10&0\\3/10&49/6&0\\0&0&0\end{pmatrix}.
$$

[Luo 与 Xiao 的 SM 两圈跑动](https://arxiv.org/abs/hep-ph/0207271) · [乘积规范群的两圈物质项](ch39-native-dirac-tower-gauge-threshold-projection.md#两圈纯规范物质矩阵)

令 $Q(t)$ 是上式两圈项沿**实际两圈路径**的时间积分。给 $A$ 代入 $A+Q(t)$，一圈的两个投影恒等式仍精确成立，$H$ 在本轻场截断方程中取零。特别是投影零点 $t=T(A+Q(t))$ 在两轻质量以上时，

$$
J=\frac{88}{15\pi}\bigl[L(A)+L(Q(t))-\log(m_{\rm geo}/\mu_0)\bigr].
$$

区间程序从整个输入盒出发，在 $0\le t\le28$ 以 $h=1/16$ 步长包围 ODE。起点状态区间向各方向扩 $2h$ 构成单步管。在管内枚举可有的 $n$，核验所有 $a_i>0$ 及 $|\dot a_i|<2$，故首次离开论证保证实际路径留在管内。以管上的导数区间乘 $h$ 更新状态。同时把 $T,L$ 直接作用在两圈导数的有理矩阵列上，再按同一管的 $1/a_j$ 积分。这样保留了投影系数中的抵消。横跨任一质量的时间步纳入全部三个 $n$，覆盖任何允许的两质量次序、分裂和共同标尺。

重放验证 $dT(a(t))/dt<0$，且 $T(a(24))>0>T(a(25))$。所以在考察区间内仅有一个投影零点，落在 $24<t<25$，而该点的 $J>3.97$。这严格排除原 $M_{\rm KK}$ 窗内、所有盒输入及选定相位的纯规范两圈轻场交点，能窗为 $1\,{\rm TeV}\le\mu\le10^{15}\,{\rm GeV}$。该能窗内重层在尖阈值下全部关闭。

用浮点 RK4 作窗外数值试算，在同一个轻场方程中把两个质量同时设为可调的共同值。中心输入给出 $m\approx289.23\,{\rm TeV}$、$\mu\approx4.62064\times10^{13}\,{\rm GeV}$、$A\approx38.89357$。八个角点数值读数分别包在 $225.86$–$371.08\,{\rm TeV}$、$4.5099$–$4.7334\times10^{13}\,{\rm GeV}$ 与 $38.8451$–$38.9424$。两种时间步给出相近的数值解，角点统计只覆盖计算的八个输入。该质量区间需要把 $M_{\rm KK}$ 提高到约 $2.5$–$4.1\times10^{17}\,{\rm GeV}$ 才能按选定相位盒的谱因子换算。窗外的完整两圈匹配与分裂质量交点仍待验证。

## 复算和原书范围

在本目录运行 Python 与 python-flint 0.9.0。复算核对两份固定研究及上游数值证书的 SHA-256，复用原相位与通量检查，用 Fraction 和单线程 192 位 Arb 检查输入角点、重热迹包络、暴露量面、质量区间和两圈投影下界。浮点 RK4 独立输出窗外数值。此次命令退出码为 0，输出包括尖阈值半径 `0.0107283122781`、重谱上界的近似值 `3.55682943573e-161` 和两圈区间结论 `J at projected zero > 3.97`。[本报告复算程序](ch39-rank-five-input-box-two-doublets.py) · [上游相位复算](ch39-three-chiral-vectorlike-resonance-extension.py) · [上游边界复算](ch39-relative-dirac-boundary-scheme.py)

~~~sh
python3 -B ch39-rank-five-input-box-two-doublets.py
~~~

固定六阶扭转、正味动能和逐输入逐零点选定的统一标尺是本模型的条件。原 §33.9 的四问仍开放，分别涉及无拟合主联络的阈值与希格斯标定、非微扰格点外尔三代、汤川与重子算符、洛伦兹引力与绝对尺度。这里的秩五连续谱问题与《Omega 统一论》第四章的壳塔和阈值模型各有自己的场表与质量窗。[原书 §33.9 四问](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [《Omega 统一论》第四章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch04-gauge-crossings-and-monotone-barriers.md)
