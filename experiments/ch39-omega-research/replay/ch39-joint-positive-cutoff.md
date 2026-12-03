# 实际零点与非负固有时截止的联合平均

**证据级别：条件数学推导与球算术复算。** 固定十九点壳、原双钟、十六重标量、电弱对称原点、$R=32$、$\kappa=\overline M_P/724^2$ 及原一圈热核。质量单位为未约化普朗克质量 $M_P=1.22089\times10^{19}\,\mathrm{GeV}$，约化质量取 $2.435\times10^{18}\,\mathrm{GeV}$。本页研究归一正概率平均，允许截止与背景任意相关。其结论适用于这些背景的任意规范角条件分布，并给出局部牛顿项取负时仍有效的方差界。原始依据固定于 [68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a 的谱与曲率先验](https://github.com/the-omega-institute/trureturing-experiments/blob/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay/ch39-chiral-induced-gravity-vacuum.py)、[非负有效截止轮廓匹配观测曲率所需的峰值](https://github.com/the-omega-institute/trureturing-experiments/blob/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay/非负有效截止轮廓匹配观测曲率所需的峰值.md) 和 [共同引力截止对重场质量源与规范动能的限制](https://github.com/the-omega-institute/trureturing-experiments/blob/68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a/experiments/ch39-omega-research/replay/共同引力截止对重场质量源与规范动能的限制.md)。

## 平均的对象与真空项的符号

在任意概率空间上取背景及有效轮廓 $H_\omega(x)\ge0$ 的联合变量，$x=(Q/M_P)^2$。例如 $H_\omega(x)=\mu_\omega([x,\infty))$，其中 $\mu_\omega$ 为总质量 1 的有限有符号测度，且 $\int(1+x^2)d|\mu_\omega|<\infty$。普通正截止混合取 $\mu_\omega\ge0$，故 $0\le H_\omega\le1$。假定可测，平均真空有限，平均牛顿项绝对可积。零点 $n$ 可以携带任意非负素数分数 $s_n$，只要求总和严格正且有限，概率为 $s_n/\sum s_n$。有限支撑不限制分数的大小。下文的局部公式逐样本成立，故无需独立性、等权或对零点的密度估计。

对每个样本，设 $z_j=m_j^2/M_P^2$，$g_j$ 为玻色减费米偏振，$\alpha_j$ 为牛顿热核权。锐截止的导数和零点初值为
\[
 K'(x)=\frac{1}{2\pi}\sum_j\alpha_j e^{-z_j/x},\qquad
 W'(x)=-\frac{x}{4\pi}\sum_jg_j e^{-z_j/x},\qquad K(0)=W(0)=0.
\]
记 $K_\omega=\int HK'\,dx$、$W_\omega=\int HW'\,dx$，$\bar K=\mathbb E K_\omega$、$\bar W=\mathbb E W_\omega$。谱的轻层有 $(g,\alpha)=(-62,1/6)$，重层共 98 行。按原全相位前缀证书，重层任一质量前缀的 $\sum g_j\le0$，总和为 $-248$。令 $k=1/(12\pi)$、$w=31/(4\pi)$、$C=545/6$。对递减的 $e^{-z/x}$ 用分部求和并保留最后一项，得到 $W'(x)>2wx$ 对所有 $x>0$ 成立。略去负牛顿权则得 $K'(x)\le C/(2\pi)$。因此 $W_\omega>0$ 只要 $H_\omega$ 在正半轴有非零积分，否则 $K_\omega=W_\omega=0$。负的局部 $K_\omega$ 不能抵消真空能。

有效作用先线性平均 $G^{-1}$ 与 $8\pi\rho$。由 $G^{-1}=M_P^2\bar K$、$8\pi\rho=M_P^4\bar W$、$\Lambda=8\pi G\rho$，在 $\bar K>0$ 时有
\[
 \Lambda G=\frac{\bar W}{\bar K^2}.
\]
匹配观测 $G=M_P^{-2}$ 和 $\Lambda G=\epsilon=10^{-122}$ 恰要求 $(\bar K,\bar W)=(1,\epsilon)$。

## 峰值、方差与局部负牛顿项

给每个样本一个有限非负可测峰值上界 $A_\omega\ge\operatorname{ess\,sup}H_\omega$，记 $I_\omega=\int H_\omega dx$、$L_\omega=\int xH_\omega dx$。对于 $A=0$ 将 $I^2/A$ 与 $K_+^2/A$ 定义为零。将轮廓与 $A\mathbf1_{(0,I/A]}$ 比较，同面积的质量移动给出
\[
 D_\omega=L_\omega-I_\omega^2/(2A_\omega)\ge0.
\]
证明来自 $\int (x-I/A)(H-A\mathbf1_{(0,I/A]})dx\ge0$。等号当且仅当在正半轴几乎处处为该矩形。若 $0<\bar A=\mathbb EA<\infty$，设 $r=\mathbb EI/\bar A$。展开平方有恒等式
\[
 2\mathbb EL=\frac{(\mathbb EI)^2}{\bar A}
 +\mathbb E[A(I/A-r)^2]+2\mathbb ED.
\]
各期望存在，因为 $\bar W$ 有限给 $\mathbb EL\le\bar W/(2w)$，再由 Cauchy–Schwarz 得 $\mathbb EI$ 有限。两个非负附加项分别度量不同轮廓的占据长度方差及轮廓偏离低端矩形的损失。二者同时为零要求所有正峰值样本均取相同长度的矩形。此恒等式结合 $\bar W\ge2w\mathbb EL$ 对任意正概率律有效。即使 $\mathbb EA=\infty$，仍有 $\mathbb EL\le\bar W/(2w)$。

更直接地，记 $P=(K_\omega)_+$、$N=(-K_\omega)_+$、$c_0=31\pi/C^2$。由 $P\le CI/(2\pi)$ 得 $W_\omega\ge c_0 P^2/A$。定义 $p=\mathbb EP/\bar A$。对 $P/A$ 展开以 $A$ 加权的方差，即有
\[
 \boxed{\frac{\bar W}{\bar K^2}\ge c_0\left[
 \frac{(1+\mathbb EN/\bar K)^2}{\bar A}
 +\frac{\mathbb E[A(P/A-p)^2]}{\bar K^2}\right].}
\]
当 $\bar K>0$ 时总体不等式严格，因为 $W'>2wx$ 且正牛顿样本有正概率。特别地，普通正截止可直接取 $A=1$，方差即 $\operatorname{Var}(P)$。由此 $\Lambda G>0.0118037788112320$，而且局部负牛顿项和正牛顿项的波动均提高这个下界。全局粗界的中间 Cauchy–Schwarz 等号要求 $P/A$ 常数，若再要求没有负项，则需 $N=0$ 几乎处处。此界适用于不设截止上限的分布，不需要局部 $K_\omega>0$。

## 全域质量隙与尖锐的红外峰值预算

原谱带证书在各荷内分别排序 $h=\lambda|\lambda-c|$，带电荷只取最后十六行，中性取全部十八行。质量为奇荷 $\kappa h$、偶荷（含中性）$32\kappa h$。对全双钟谱带的正下端分别平方后，重层 $z_j$ 一致大于 $4.55\times10^{-12}$。最弱的是荷 1，区间复算的下端约 $4.550002938185695\times10^{-12}$。这覆盖实际零点的原双钟谱及其原径向小扰动。因而同一相位集合的任何条件概率律都有相同的严格正重隙。

写 $B=\sum_{\rm heavy}|\alpha_j|=596/3$。对 $z_0=4.55\times10^{-12}$，用 $ye^{-y}\le1/e$ 逐行积分，得到
\[
 |\bar K-k\mathbb EI|\le \frac{B}{2\pi e z_0}\mathbb EL\le\frac{B}{4\pi e w z_0}\bar W.
\]
在匹配点，即使峰值期望不有限，$\mathbb EI$ 仍有限（低 $x$ 的 $K'$ 一致为正，高 $x$ 的面积由 $L$ 控制），且 $|k\mathbb EI-1|<5.19\times10^{-111}$。代入上一节恒等式，真空预算同时约束轮廓形状和占据长度的方差。

更尖锐的峰值约束可用一个积分对偶量直接覆盖高截止尾。取 $X=10^{-60}$。一致质量隙、$\sum_{\rm heavy}|g_j|=1544$ 及 $e^{-u}\le8!/u^8$、$ue^{-u}\le9!/u^8$ 给出在 $(0,X]$ 上的四项一致误差（$K'/k-1$、$xK''/k$、$W'/(2wx)-1$、$W''/(2w)-1$）的绝对值均小于 $\eta=10^{-330}$，复算上界为 $2.617\times10^{-381}$。对精确匹配设 $\lambda=1/(2\epsilon)$。在 $x\ge X$，$K'-\lambda W'<0$，因为 $K'\le C/(2\pi)$、$W'>2wx$。在 $x<X$，其正部被 $[k(1+\eta)-2\lambda wx]_+$ 控制，后者为零的端点小于 $X$。故
\[
 \frac12=\bar K-\lambda\bar W
 \le \bar A\int_0^\infty[k(1+\eta)-2\lambda wx]_+dx
 =\bar A\frac{k^2(1+\eta)^2}{4\lambda w},
 \quad
 \bar A\ge\frac{1116\pi}{\epsilon(1+\eta)^2}.
\]
在任一固定背景边缘分布上，取共同矩形 $H=A\mathbf1_{(0,t]}$。记 $K_b(t),W_b(t)$ 为该分布的平均锐截止读数。它们连续且在 $(0,X]$ 上一致接近 $kt,wt^2$，相对误差至多 $\eta$。在 $t=(\epsilon/93)(1\pm10^{-302})$ 的两端，$W_b(t)-\epsilon K_b(t)$ 异号，故存在满足精确匹配的 $t$ 与 $A=1/K_b(t)$。所需峰值与 $1116\pi/\epsilon$ 的相对差小于 $10^{-300}$，给出与下界同阶并在该精度内重合的预算。允许零截止的归一测度为 $(1-A)\delta_0+A\delta_t$。若要求截止严格正，可取 $s=rt$ 并将矩形改为 $(0,s]$ 高度 1、$(s,t]$ 高度 $A$。用平均的 $K_b,W_b$ 代入原两截止构造，连续性及低端异号给出 $r\downarrow0$ 时逼近的精确匹配。此处 $A$ 和 $t$ 是为检验预算而按观测值解出的参数，物理上需要额外机制产生它们。

于是 $\mathbb EA$ 的下确界位于 $1116\pi10^{122}(1\pm10^{-300})$ 内，约 $3.506017401406209\times10^{125}$，这对任意边缘律成立。局部相关峰值允许把峰值预算分配给稀有背景，无法减小该期望的下界。对一般 $\epsilon\downarrow0$，可取 $X=\sqrt\epsilon$，一致误差趋于零且高端对偶项为负，得到相同的首项渐近。规范角条件选择不会改变这个首项。

普通锐截止若全部落在 $(0,T]$ 且 $T\downarrow0$，一致重隙给 $\bar K\sim k\mathbb Ex$、$\bar W\sim w\mathbb Ex^2$，乘性误差对分布一致，故
\[
 \Lambda G=1116\pi\left(1+\frac{\operatorname{Var}(x)}{(\mathbb Ex)^2}\right)(1+o(1)).
\]
等长锐截止使方差项为零。若希望在低截止支撑内共同达到最小渐近值，需要相对方差趋零。软轮廓另有前述形状损失。低截止支撑条件对于这条相对误差式是必要的使用前提，前面的全域对偶界允许任意高端尾部。

同一个 $H_\omega$ 用于重场源和规范动能时，$I_j=\int He^{-z_j/x}dx\le L/(ez_j)$、$J_j=\int He^{-z_j/x}dx/x\le4L/(e^2z_j^2)$ 逐样本成立。真空匹配后取期望，仍可按各荷的统一质量下端给出原文的规范动能三项界（$2.969\times10^{-102},2.012\times10^{-101},1.138\times10^{-101}$）。用同一比较能标及原轻场运行，将三支平均重修正代入原投影式，逆耦合极差仍大于 $3.6166$。若改变比较能标、热核、粒子荷或作用的定义，须重新建立相应物理联系。本页保留完整的相互作用与 $\Lambda$CDM 动力学为开放问题。

## 三枚实际零点的有限复算

选择编号 11661、11934、12207，均在原谱供应器的高度范围内。预定分数 $s_n=\sum_{p=2,3}|1+e^{i\gamma_n\log p}|^2$，归一权约为 $(0.2232542702,0.3934366504,0.3833090793)$，相应截止 $x=10^{-18}(1,2,4)$。用原 $E_2,E_3$ 核逐行计算后先求平均，有 $\bar K\simeq6.74648225\times10^{-20}$、$\bar W\simeq1.95623970\times10^{-35}$、$\Lambda G\simeq4298.00883124$。方差倍率 $1.225894894165258$，对 $1116\pi$ 归一的曲率和此倍率之差经球算术认证小于 $10^{-20}$。

第二个例子把第三项分数乘 $1/1000$，取 $x=(10^{-6},2\cdot10^{-6},10^{-4})$。最后一个局部 $K$ 约为 $-2.515536812468\times10^{-4}$，但 $\bar K\simeq1.9582207193\times10^{-6}>0$。局部三项 $W$ 均正，混合曲率约为 30.542448029。利用负牛顿项及方差，粗界从 0.0118037788112320 提高为大于 0.0139942585066。两个样本安排用于检验不等式，均没有匹配观测牛顿常数。

使用 Python 3 与 python-flint 0.9.0，从本回放目录运行 `python3 -B ch39-joint-positive-cutoff.py`。程序复算全域谱带、前缀和、质量隙、红外误差、完整的有理数矩恒等式与两个实际零点样本，并产出 [区间结果](ch39-joint-positive-cutoff.json)；[复算程序](ch39-joint-positive-cutoff.py) 复用固定源码。此处数学结果为条件手工推导与数值区间证书，尚未 Lean 冻结。
