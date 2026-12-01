# 完整周期标量塔仍排除首钟整数碰撞附近的高能正交汇

在原生五点 Serre 族的首钟整数碰撞端点，味平坦角色为 \(P_1^{\pm1}\)。固定 1 TeV 标准模型中心输入，在 \(10^{13}\le\mu/\mathrm{GeV}\le10^{17}\) 的绝对有限固有时模型中，保留五个带荷 Dirac 塔，去掉基线中的一份四维 Higgs，再计入周期、味单态、整数超荷 \(q_H=3\) 的完整复标量双重态塔。对任意 \(M_{\rm KK}>0\)、共同短线角 \(d\) 和全部 16 种费米子自旋，若 \(A_1(\mu)>0\)，则端点有 \(J<-26.96\)。同一个两侧穿孔邻域内的原生光滑背景满足 \(J<-26.92\)，邻域对所有上述参数一致。这里 \(J\) 是三支逆耦合的线性组合，三支相等必有 \(J=0\)。两处在 \(A_1>0\) 时，三支极差都大于 \(2.42\)。因此该能窗内没有正交点，无须给最低标量层加轻质量约束。邻域宽度由谱收敛给出存在性。[碰撞谱 ad85f436e][spectrum] · [费米子端点证书][flat-j] · [任意曲率热核估计 8e1619cc2][interior] · [绝对正性与标量计数 da535b56e][scale] · [有理复算][replay]

## 1. 谱、群迹与一次基线替换

单位周四环面的度量和动量平方型为
\[
 G_0=I_4-\mathbf 1\mathbf 1^{\mathsf T}/5,\qquad
 Q[x]=x^{\mathsf T}G_0^{-1}x=|x|^2+\Big(\sum_i x_i\Big)^2 .
\]
记 \(p=\mathbf1/5\)、\(e=(0,0,1,-1)\)、\(\sigma\in\{0,1/2\}^4\)。端点费米子塔 \(r\) 的动量移位为 \(z_{r,\pm}=\sigma+q_r d e\pm p\)，每个分支的每个动量有两根负手征旋量，计作两个四维 Dirac 层。周期味单态标量的移位为 \(z_H=3de\)，每个动量计一个复双重态，弱维数已在群迹里计入。两种塔的归一化平方质量均为 \(Q[n+z]\)，\(n\in\mathbb Z^4\)，物理平方质量乘以 \(M_{\rm KK}^2\)，其中 \(M_{\rm KK}=2\pi M\) 是源谱使用的质量单位。端点的平坦体块正谱按极限谱计算，三代轻手征场保留在给定的边界模型中。[平坦双对偶与角色 ad85f436e][flat-roles] · [谱重数、质量单位与谱收敛][spectrum]

取 \(A_i=4\pi/g_i^2\)、\(g_1=\sqrt{5/3}\,g_Y\)，\(g(\mu_0)=(0.467453,0.63811,1.0583)\)，\(\mu_0=10^3\,\mathrm{GeV}\)。全 SM 斜率为 \(b^{\rm SM}=(41/10,-19/6,-7)\)。由 \(T_1=(3/5)(q/6)^2d_3d_2\)，基本色、弱指标各为 \(1/2\)，得到下表。这里 \(d_3,d_2\) 是表示维数，Dirac 和复标量分别乘 \(4/3\) 和 \(1/3\)。

| 场 | \(q\) | 四维单层一圈系数 \(b=(b_1,b_2,b_3)\) |
| --- | ---: | --- |
| \(Q\) | \(1\) | \((2/15,2,4/3)\) |
| \(u^c\) | \(-4\) | \((16/15,0,2/3)\) |
| \(d^c\) | \(2\) | \((4/15,0,2/3)\) |
| \(L\) | \(-3\) | \((2/5,2/3,0)\) |
| \(e^c\) | \(6\) | \((4/5,0,0)\) |
| \(H\) | \(3\) | \((1/10,1/6,0)\) |

写 \(u=M_{\rm KK}^2s\)、\(a=(M_{\rm KK}/\mu)^2\)、\(b=(M_{\rm KK}/\mu_0)^2\)，则 \(ds/s=du/u\)。固定绝对物理窗 \(s\in[\mu^{-2},\mu_0^{-2}]\)。单层曝光量以及无质量极限为
\[
 W_\mu(m)=\frac12\int_a^b e^{-u m^2/M_{\rm KK}^2}\,\frac{du}{u},
 \qquad \ell=W_\mu(0)=\log(\mu/\mu_0).
\]
令 \(W_r,W_H\) 分别为整座塔的曝光量之和。端点热迹为 \(K_r=2(\Theta_{z_{r,+}}+\Theta_{z_{r,-}})\) 和 \(K_H=\Theta_{z_H}\)，其中 \(\Theta_z(u)=\sum_n e^{-uQ[n+z]}\)。同一测度 \(\tfrac12\,du/u\) 乘各热迹后逐塔积分。固定规范零模外腿和原中心边界，逆耦合为
\[
 A(\mu)=A(\mu_0)-\frac{(b^{\rm SM}-b^H)\ell+\sum_r b^r W_r+b^H W_H}{2\pi}.
 \tag{1}
\]
式 (1) 从基线去掉一份无质量 Higgs，并保留标量塔的每个动量，包括可能的零质量层。若最低层并列，以下估计只提出其中一层，余下各层照常计数。[原边界与一圈归一化][flat-j] · [标量替换计数 da535b56e，§4][scale]

取 \(w=(23/6,-111/10,109/15)\)，\(J=w\cdot A\)。有 \(w\cdot\mathbf1=w\cdot b^{\rm SM}=0\)，\(w\cdot b^H=-22/15\)。所以
\[
 J=J_0+\Delta J_f+\frac{22/15}{2\pi}(W_H-\ell),\qquad
 \Delta J_f=-\frac{1}{2\pi}\sum_r(w\cdot b^r)W_r .
 \tag{2}
\]
\(J_0\in(-40.581900702,-40.58190070)\)。端点的费米子加权热迹证书给任意共同有限窗 \(|\Delta J_{f,\rm flat}|<6.61138\)，故加标量前 \(J_0+\Delta J_{f,\rm flat}<-33.97052070\)。这也核实了旧证书公布的 \(J<-33.96\)。对任意三支 \(A_i\)，\(|J|\le(111/10)(\max_i A_i-\min_i A_i)\)。[费米子端点证书，§2–3、§6][flat-j] · [端点复算][flat-py]

## 2. 超荷正性与短时标量曝光量

去掉基线 Higgs 后 \(b_1^{\rm SM}-b_1^H=4>0\)。令 \(B_f=\sum_r b_1^r W_r\)，由式 (1) 在 \(A_1>0\) 时得到
\[
 B_f<2\pi A_1(\mu_0)-4\ell-b_1^H W_H
 \le \frac{8\pi^2}{(0.467453)^2}-40\log 10 <269.24 .
 \tag{3}
\]
这里使用 \(\ell\ge 10\log 10\) 和 \(b_1^H W_H\ge0\)。任意正交点都满足 \(A_1>0\)，所以足以在此预算下排除 \(J=0\)。

Poisson 求和给任意实移位 \(z\) 的表达式
\[
 \Theta_z(u)=C(u)\sum_{k\in\mathbb Z^4}
     e^{-\pi^2G_0[k]/u}\,e^{2\pi i k\cdot z},\qquad
 C(u)=\frac{\pi^2}{\sqrt5\,u^2}.
\]
对 \(0<u\le1\) 取非零频率的绝对和，用 \(u=1\) 的同一和控制。复算给其上界 \(0.003868<1/200\)。有限部分统计 \(\|k\|_\infty\le2\) 的 624 个非零向量的整数范数 \(5G_0[k]\)。令 \(m=\|k\|_\infty\)，把第五坐标 \(0\) 加入，\(G_0[k]\) 是五坐标相对均值的平方离差和。仅用 \(0\) 与一个绝对值为 \(m\) 的坐标就得 \(G_0[k]\ge m^2/2\)。第 \(m\) 壳的格点数至多 \(80m^3\)。取 \(\eta=49/10<\pi^2/2\)，遗漏壳由
\[
 \sum_{m\ge3}80m^3 e^{-\eta m^2}
 \le\frac{80\cdot3^3 e^{-9\eta}}{1-(4/3)^3 e^{-7\eta}}<10^{-12}
\]
控制，分母用 \(m\ge3\) 时相邻壳上界项的最大比。因而 \(C(u)(199/200)\le \Theta_z(u)\le C(u)(201/200)\)，且 \(\Theta_z(1)<4.431<6\)。[同一倒格 Poisson 归一化][flat-j] · [尾项复算][replay]

端点每个费米子塔有四份移位 theta，且 \(\sum_r b_1^r=8/3\)。逐热时比较后在 \(I_{\rm short}=[a,b]\cap(0,1]\) 积分，得
\[
 W_{H,\rm short}\le
 \frac{201/200}{(199/200)\,4(8/3)}\,
 \frac12\int_{I_{\rm short}}\sum_r b_1^r K_r(u)\frac{du}{u}
 <25.50 .
 \tag{4}
\]
若采用较宽的 \(1\pm 0.1\) 包络，式 (4) 的前因子改为 \((11/9)/(4(8/3))\)，同一预算已给 \(W_{H,\rm short}<45\)。两种计算都先比较完整短时标量塔，去掉最低层只会减小这部分曝光量。

## 3. 去掉一个最低层后的长时上界

任意两格点之差 \(k\ne0\) 满足 \(Q[k]\ge2\)。若欧氏平方长只有 \(1\)，坐标和平方再给 \(1\)。以 \(Q\) 范数排序，任取两个最短的不同格点，包含并列时的两个位置。它们相距至少 \(\sqrt2\)，由三角不等式，第二短格距至少 \(\sqrt2/2\)。故从 \(\Theta_{z_H}\) 去掉一个最低层，剩余热迹 \(K_{H,\rm extra}(u)\) 在 \(u\ge1\) 满足
\[
 K_{H,\rm extra}(u)\le \Theta_{z_H}(1)e^{-(u-1)/2},\qquad
 W_{H,\rm extra,long}\le\frac12\Theta_{z_H}(1)\int_1^\infty
          e^{-(u-1)/2}\,du <4.431<4.50 .
\]
积分已用 \(1/u\le1\) 并向整段 \(u\ge1\) 扩张。最低层的 \(W_\mu(m_{\rm low})\le\ell\) 保证
\[
 W_H-\ell\le W_{H,\rm extra}\le W_{H,\rm short}+W_{H,\rm extra,long}.
 \tag{5}
\]
这个比较也适用于在同一标量算子上加非负质量平方项的情形。min–max 使每个有序平方质量只能升高，其逐层曝光量随之下降。采用 \(45+6\) 的粗界，式 (2) 的标量上移量已经小于 \(12\)。采用复算中的未舍入短、长时上界，标量上移小于 \(7.002\)，从而 \(J_{\rm flat}<-26.96\)。

## 4. 原生光滑邻域与实际零点

设 \(t\) 为首钟相位。固定一个光滑荷三自对偶背景，da535b56e 的试探截面证书给 \(u^c\) 塔至少 256 个质量小于 \(213M_{\rm KK}\) 的层。若 \(M_{\rm KK}\le\mu/1704\)，这 256 层都低于 \(\mu/8\)，每层曝光量大于 \(547/384\)。它们从 \(A_1\) 扣除的总额大于 \(30632/495>58>A_1(\mu_0)\)。式 (1) 中去掉一份基线 Higgs 后，剩余基线和标量塔仍各自从 \(A_1\) 作非负扣除，故
\[
 A_1>0\ \Longrightarrow\ M_{\rm KK}>\mu/1704,\qquad a>1704^{-2}.
 \tag{6}
\]
这个结论对同一度量和场表下任意光滑荷三自对偶 \(SU(2)\) 背景成立。[256 个试探截面与绝对正性 da535b56e，§1–2、§4][scale]

由碰撞谱的紧热时一致收敛，存在对 \(d,\sigma,r\) 共同的穿孔邻域，使全部 \(u\in[1704^{-2},1]\) 满足
\[
 |K_{t,r}(u)-K_{\rm flat,r}(u)|<\frac{4C(u)}{200}.
\]
于是 \(K_{t,r}(u)\ge(99/100)4C(u)\)。有正交点可能性的短时间窗由式 (6) 落入这一紧区间，若 \(a\ge1\)，短时间窗的积分就是零。现在式 (4) 改用分母 \((99/100)4(8/3)\)，得到 \(W_{H,\rm short}<25.63\)。标量是味单态，前节长时界适用于同一族的任意 \(t\)。复算给出标量上移量小于 \(7.032\)。[谱收敛 ad85f436e，§2、§6][spectrum] · [穿孔邻域的一致量词 8e1619cc2，§5][interior]

在同一穿孔邻域内可再要求 \(|\Delta J_{f,t}-\Delta J_{f,\rm flat}|<1/100\)，且对所有共同有限窗一致。原端点证书 §4 给加权热迹差在 \(du/u\) 下的一致 \(L^1\) 收敛。短时由覆盖空间高斯支配和零绕数抵消给可积包络，长时由一致带荷谱隙及 \(u=1\) 热迹界给指数包络，中段用紧热时收敛。因此 \(J_t<-40.58190070+6.61138+0.01+7.032<-26.92\)。短时间下端用式 (6) 控制，费米子投影在全时间轴上一致收敛，所以任意大的 \(M_{\rm KK}/\mu\) 也在同一个邻域内受此结论约束。[端点费米子证书，§4][flat-j] · [曲率一致的绕数支配 8e1619cc2，§2–3][interior]

整数端点是由原生族确定的起泡极限，起泡证书 §6 将实际零点的首钟相位与该连续族对应。任何实际零点给出的非整数相位只要落入上述邻域，都满足同一排除。首钟的 Haar 等分布给两侧各有无穷多个实际零点趋向端点，精确整数命中仍待判定。任意给定的相邻零点编号须用其首钟相位判定归属。对远离碰撞的原生相位以及任意光滑荷三内点，式 (6) 仍给必要尺度界。全塔的 \(J\) 排除还需相应的短时费米子热迹下界和费米子投影控制。8e1619cc2 的 \(1/3000\) 谱隙判据针对仅含费米子塔的投影，其余量须与式 (2) 新增的标量项比较。[起泡极限及实际首钟采样][bubbling] · [任意光滑背景的原费米子判据][interior]

## 5. 复算

在本 replay 目录执行。

~~~sh
python3 -B ch39-native-flat-collision-full-scalar-tower-positive-window.py
~~~

程序固定所读源文件的 SHA-256，复用源端点的谱隙、费米子积分界、圆周率与指数上界。独立枚举新 Poisson 余项并重建群迹。预算中的 \(\log 10=3\log2+\log(5/4)\) 用 \(2\operatorname{artanh}((x-1)/(x+1))\) 的前 12 个正项取下界，指数用正项 Taylor 多项式的倒数取上界，再向上舍入。证明给出光滑邻域的一致收敛，程序核对所选误差余量下的有理不等式。[本篇复算][replay] · [端点积分及谱隙复算][flat-py] · [光滑谱上界复算][scale-py]

Python 3.12.13 实跑退出码为 \(0\)，标准错误为空。标准输出含末行换行，共 538 字节，SHA-256 为 **c027218694817c5c08e011a5e1b3113867199f3ded4091dfbfeaf8a24e1bc70b**。

~~~text
j=1; five charged Dirac towers; 16 spins; one periodic complex H doublet
Gap = 7/40; sum b1^f = 8/3; b1^(SM-H) = 4; w.b^H = -22/15
-40.581900702 < J0 < -40.58190070; |Delta J_f,flat| < 6.61138
A1 > 0 gives B_f < 269.24; on smooth charge-three backgrounds M_KK > mu/1704
Poisson remainder < 0.003868; Theta_z(1) < 4.431; second scalar square >= 1/2
Scalar extra exposure: short < 25.50 (flat), < 25.63 (nearby); long < 4.50
Scalar upward shifts < 7.002 (flat), < 7.032 (nearby)
If A1 > 0: J_flat < -26.96; J_nearby < -26.92; spread > 2.42
~~~

这些结论使用指定的一圈绝对固有时匹配、规范零模、五个费米子塔和一个周期标量塔。规范与电弱标定、相互作用手征三代与镜像、味与质子选择律、洛伦兹引力与真空标度的四问仍开放。按同一作用量无事后拟合的标准，书中验收仍为 \(0/4\)。[《量子计算的几何直觉》§33.9][book] · [《Omega 统一》第十五章][omega]

[flat-roles]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-flat-double-dual-at-collision.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[bubbling]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad85f436e6163e9114f81b4718ff6107db6871c0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-integer-phase-bubbling.md
[flat-j]: ch39-flat-collision-three-gauge-threshold.md
[flat-py]: ch39-flat-collision-three-gauge-threshold.py
[interior]: https://github.com/the-omega-institute/trureturing-experiments/blob/8e1619cc2c425fd18a24607a84becfabc6ba4fd1/experiments/ch39-omega-research/replay/ch39-uniform-collision-gauge-window-on-interior.md
[scale]: https://github.com/the-omega-institute/trureturing-experiments/blob/da535b56e/experiments/ch39-omega-research/replay/ch39-uniform-covariant-levels-positive-hypercharge-higgs.md
[scale-py]: ch39-uniform-covariant-levels-positive-hypercharge-higgs.py
[replay]: ch39-native-flat-collision-full-scalar-tower-positive-window.py
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md
