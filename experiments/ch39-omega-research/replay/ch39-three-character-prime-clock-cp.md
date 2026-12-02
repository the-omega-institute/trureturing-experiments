# 三个壳字符的双素数投影能产生 CP，最轻 CKM 列仍有等模约束

同一枚实际正 ζ 零点给出的素数 $2,3$ 相对相位，在指定的两个秩一质量投影中可以产生 $J\ne0$。第 $8{,}533{,}062{,}591$ 枚给出 $|J|\simeq 0.04494806$ 的区间证书。当 $z\ne1$ 时，整个模型族的最轻下型态都有两个等模分量，因此按《统一》引用的 $1\,\mathrm{TeV}$ CKM 输入盒，即使重排三个上型标签，最轻列的最大单项模偏差也严格大于 $0.107$。

## 模型与精确计算

使用同一十九点壳连续代表的三个左手 $C_3$ 字符，每种字符占一条正交复直线。取这些直线为共同基，并设 $H_u$ 在此基实对角且非简并。把两个相干投影直接接到下型质量平方算符上，

$$
H_d=d_0 I+a uu^\dagger+b vv^\dagger,qquad
u=\frac{(1,1,1)^T}{\sqrt3},qquad
v=\frac{(1,z,z^2)^T}{\sqrt3},qquad
z=z_2\overline{z_3}=\exp(i\gamma\log(2/3)).
$$

这里 $a,b>0$、$d_0\ge0$，$d_0$ 与下文的 Wilson 差钟 $d$ 是不同量。三个字符的相对基相位和两个投影的接线均由此模型指定。既有全纯覆盖计算提供三条左手字符线。既有带荷 Higgs 构造另外指定了标量势和循环 Yukawa 顶角。[三个壳零模](ch39-shell-three-unpaired-zero-modes.md) · [带荷 Higgs 构造](ch39-three-mode-charged-higgs-cp.md)

如果两个实对角质量平方 $D_u,D_d$ 只分别加上 $aP,bP$，其中 $P$ 是同一个秩一投影，则交换子为 $[bD_u-aD_d,P]$。两个乘积各至多秩一，交换子行列式恒为零。两谱分别非简并时，Jarlskog 恒等式给出 $J=0$。这个结论允许对角块任意取值。[Jarlskog 恒等式](https://doi.org/10.1103/PhysRevLett.55.1039)

对两个投影写 $z=e^{i\theta}$、$c=\cos\theta$。三个闭环因子乘成 $(a+b\bar z)^2(a+bz^2)/27$，其虚部为

$$
\operatorname{Im}(H_{12}H_{23}H_{31})
 = \frac{ab(a-b)}{27}(\sin 2\theta-2\sin\theta).
$$

令 $X=(\sqrt a\,u,\sqrt b\,v)$。由 $X^\dagger X$ 的两个本征值得到 $H_d$ 的谱 $d_0,d_0+\lambda_-,d_0+\lambda_+$，其中

$$
\lambda_\pm=\frac{a+b\pm S}{2},\qquad
S=\sqrt{(a-b)^2+4ab\bigl((1+2c)/3\bigr)^2}.
$$

当 $z=1$ 时，$d_0$ 是重根。当 $z\ne1$ 时，$|u^\dagger v|=|(1+2c)/3|<1$，故 $\lambda_->0$，而上面两个本征值恰在 $a=b,\ c=-1/2$ 时相等。在非简并区域，Jarlskog 恒等式的下型差积为 $\lambda_-\lambda_+ S$，且 $\lambda_-\lambda_+=4ab(1-c)(2+c)/9$。于是

$$
|J|=\frac{|a-b|\,|\sin\theta|}{6(2+\cos\theta)S}.
$$

在非简并区域，CP 不变量非零当且仅当 $a\ne b$ 且 $\sin\theta\ne0$。由 $S\ge |a-b|$ 和 $(2+c)^2-3(1-c^2)=(2c+1)^2$，对 $a\ne b$，最大值 $1/(6\sqrt3)$ 正好在两枚本原三次单位根取得。固定 $a,b$ 而 $\theta\to0$ 时，

$$
\lambda_-=\frac{2ab}{3(a+b)}\theta^2+O(\theta^4),\qquad
|J|=\frac{|a-b|}{18(a+b)}|\theta|+O(|\theta|^3).
$$

原正温十九态 Gibbs 迹取重数 $7,6,6$。固定非零 Wilson 角 $d$ 及正素数权时，它的相位最优要求两个绝对相位都等于
$z_*(d)=-\overline{1-e^{2\pi i d}}/|1-e^{2\pi i d}|$。
此时 $z=1$，下型最轻本征值二重简并。上面的趋零公式适用于邻近的非简并点。若 $d=0$，该热迹对两个相位平坦。[十九态全温相位最优](https://github.com/the-omega-institute/trureturing-experiments/blob/5cc5a79d6df1e744e0d3db33cf1bfcf19cd521d0/experiments/ch39-omega-research/replay/ch39-c3-two-prime-open-band.md)

## 任意相位的 CKM 障碍

对 $z\ne1$，与 $u,v$ 同时正交的唯一一条线由 $w=(\bar z,-(1+\bar z),1)^T$ 张成。$H_d$ 在这条线上取最小本征值 $d_0$。因 $H_u$ 的本征轴就是字符轴，最轻 CKM 列的模值按字符顺序是

$$
\frac{(1,|1+z|,1)}{\sqrt{4+2\cos\theta}} .
$$

任取三个两两分离的目标区间 $I_1,I_2,I_3$，若 $x_i=x_j$，则对任意 $y_i\in I_i,y_j\in I_j$ 有
$\max(|x_i-y_i|,|x_j-y_j|)\ge\operatorname{dist}(I_i,I_j)/2$。
因此重排味标签后仍有统一下界 $\tfrac12\min_{i<j}\operatorname{dist}(I_i,I_j)$。下型列按质量辨识，重编号不改变最轻列与物理 $d$ 列的比较。

沿用《统一》引用的参考输入表 2，把 $1\,\mathrm{TeV}$ 的四个边际 $1\sigma$ 区间作直积盒。标准 CKM 参数化和 Arb 给出 $|V_{ud}|\in(0.974,0.975)$、$|V_{cd}|\in(0.224,0.227)$、$|V_{td}|\in(0.008,0.010)$。由此得到严格偏差 $>0.107$。这些是从已引用的角度和相位盒推出的外包区间。[《统一》第八章](https://github.com/the-omega-institute/trureturing-books/blob/268bda810e83a7ebea8c4aecd516c4a473396364/books/omega-unification/en/ch08-flavor-hierarchy-and-ckm.md) · [参考输入表 2](https://arxiv.org/pdf/2510.01312v2#page=14) · [CKM 参数化式 (12.3)](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf#page=1)

## 同一实际零点的三个误差

第 $8{,}533{,}062{,}591$ 枚的高度用原精确二进有理端点隔离。全临界带计重累计值依次为 $8{,}533{,}062{,}590$ 与 $8{,}533{,}062{,}591$。24 次保号二分缩窄相位高度盒，Hardy $Z$ 在内盒端点仍为 $(-1,+1)$，故该枚是唯一简单临界线零点。脚本将同一高度盒传给原双钟、两个素数及下型投影。演示取 $a=2,b=1$，并以 $H_u=\operatorname{diag}(1,4,9)$、$d_0=0$ 为例。两者的具体值对这些读数无影响，只需上型非简并和下型共同移量。[原端点、能标及全顶输入规范证书](ch39-three-scale-reflected-zero-pairs.md)

| 读数 | 向外取整的严格区间 |
| --- | --- |
| $10^9d$，周数乘十亿 | $(6.812833,6.812835)$ |
| $\Re z$ | $(0.19823917,0.19823918)$ |
| $\Im z$ | $(-0.98015368,-0.98015367)$ |
| $\lvert J\rvert$ | $(0.04494806,0.04494807)$ |
| $\lvert V_{1d}\rvert=\lvert V_{3d}\rvert$ | $(0.47692219,0.47692220)$ |
| $\lvert V_{2d}\rvert$ | $(0.73830240,0.73830242)$ |
| $\operatorname{dist}(z_2,z_3)$，弧度 | $(1.37123521,1.37123522)$ |
| $\operatorname{dist}(z_2,z_*(d))$，弧度 | $(1.30762725,1.30762727)$ |
| $\operatorname{dist}(z_3,z_*(d))$，弧度 | $(2.67886246,2.67886248)$ |

在这个编号自己的光滑联络、原五塔和两档 168 个复标量下，原证书在同一运行能标 $\log(\mu/(1\,\mathrm{TeV}))=26.6508$ 及整个顶输入带 $[0.8573,0.8659]$ 给出规范逆耦合极差 $\Delta<0.000360069$。这个角位于原中支规范容差带，并高于 $29/21$ 连续真空角窄盒 $10^9|d|\in[6.790266,6.790273]$ 的上端。[同编号规范流](ch39-three-scale-reflected-zero-pairs.md) · [原窄角盒](ch39-signed-wilson-zero-prefix.md)

## 相对相位、绝对相位与开放规范窗

记 $r=\operatorname{dist}(z_2,z_3)$ 及 $e_p=\operatorname{dist}(z_p,z_*(d))$，均取圆上短弧的弧度值。三角不等式给 $r\le e_2+e_3$。若 $r\le\epsilon\le2\pi/3$，非简并点满足
$|J|\le\sin\epsilon/[6(2+\cos\epsilon)]$，因为 $\sin t/(2+\cos t)$ 在这个区间单调增加。相对相位任意逼近 CP 最大点时，两个绝对误差中较大的一个的下极限至少是 $\pi/3$。

冻结经典 RH 提供全部非平凡零点的位置。用原双钟的非零频率证明和 Landau 公式，已有结果给 $(u,d,z_2,z_3)$ 的计重联合 Haar 极限。对任意固定、边界零测且正测度的规范开窗 $G$，若规范条件只依赖 $u,d$，再约束相对相位落入弧长 $L$ 的弧，则正高度编号的命中自然密度是 $\operatorname{Haar}(G)L/(2\pi)$。于是若指定规范窄窗内有合格开集，实际编号可同时进入该开集并任意逼近任一本原三次单位根。结论适用于每一组固定正宽度，首个编号、缩窗速率和精确等式的命中仍待证明。[《OMEGA MATH》冻结 RH 说明](https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology) · [冻结声明](https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [原双钟与有限素数相位的联合极限](ch39-two-clocks-prime-phases.md)

若要求 $e_2,e_3<\epsilon\le\pi/2$，并同时要求 $r<\eta\le2\epsilon$，则固定 $d\ne0$ 后两个绝对带的相位误差坐标构成边长 $2\epsilon$ 的正方形，裁掉总面积 $(2\epsilon-\eta)^2$ 的两个三角形。与同一 $G$ 联合命中的自然密度为 $\operatorname{Haar}(G)(4\epsilon\eta-\eta^2)/(4\pi^2)$。只开相对窗允许共同绝对相位绕整圆变化。绝对窗收窄时，两投影逐步合并，$J$ 趋零，等模约束在所有非简并点继续成立。

## 复算与第三问

在复算目录运行下列命令。Python 3.12.13、python-flint 0.9.0（192 位单线程）和 SymPy 1.14.0 的组合核验了高度计数、闭环虚部、谱差、最轻态投影及 CKM 输入盒。规范流使用同编号的已发表证书。绝对相位误差和相对相位误差分别传播。[复算脚本](ch39-three-character-prime-clock-cp.py) · [完整复算包](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-three-character-prime-clock-cp.py
~~~

有限矩阵的两个正投影是外加的有效味算符。第三问还需要从同一壳作用计算规范允许的 Yukawa 顶角及真空，导出相对素数相位进入这些顶角的机制，在共同规范背景上复现质量与 CKM，并求得质子衰变算符及其系数。[第三问](https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99)
