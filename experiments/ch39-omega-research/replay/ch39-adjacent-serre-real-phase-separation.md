# 相邻步对 Serre 族的精确实稳定域与 theta 分离界

固定原五步环面、五角星主极化、标记辛基和相邻步支点 $Z(u)=\{u(v_i+v_{i+1})\}$。以周计的首钟 $u$ 取任意实数。该 Serre 族的光滑斜率稳定域恰为 $\mathbb R\setminus\tfrac12\mathbb Z$。整周五点碰撞，非整数半周给严格半稳定的局部自由丛。记 $r(u)=\operatorname{dist}(u,\tfrac12\mathbb Z)$，五张固定 theta 除子的归一化截面的最小模为 $\tau(u)$。在原标记的单位模归一化下，有全圈定量界

$$
\max\left\{\frac{124}{125}r(u),\ \frac{31}{20}\min(r(u),1/100)\right\}
\ \le\ \tau(u)\ \le\ \frac{1571}{1000}r(u).
$$

前 754 枚实际正非平凡黎曼零点的首钟全在稳定域，最小 $\tau$ 由第 43 枚的 $\Theta_0$ 取得，严格处于 $(0.0016532499417158,0.0016532499417160)$。全实圈结论来自 Fourier 系数的支配不等式与无限尾界。有限编号结论是它的直接推论。

## 1. 旧源与稳定性归约

旧的 [4a0fd49b8 相邻步构造](https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md) §1 证明五点对非整数参数自由，给出最小除子面积、等变扩张与稳定当且仅当避开五张不变 theta 的判据。横截性与紧致性给出有限例外，§2 已识别两个端点。[2cc3cde4f8 密度渐近](https://github.com/the-omega-institute/trureturing-experiments/blob/2cc3cde4f8bd7e0049b7767911dec89c5ebba07d/experiments/ch39-omega-research/replay/ch39-actual-zero-density-asymptotics-near-half-turn-crossings.md) 使用有限例外和交点谱函数的连续解析性质。[8baa09aac 规范类刚性](https://github.com/the-omega-institute/trureturing-experiments/blob/8baa09aac/experiments/ch39-omega-research/replay/ch39-adjacent-pair-gauge-class-wilson-rigidity.md) 的全相位投影是二次极化的特征分量，用于恢复首钟。[1c11383be 低角窗](https://github.com/the-omega-institute/trureturing-experiments/blob/1c11383be/experiments/ch39-omega-research/replay/ch39-zero-angle-ordinals-and-universal-gauge-spread.md) 复算 754 枚中四个低差钟编号的几何与规范极差。[ff182336f 单步族例外集](ch39-cyclic-serre-phase-exception-set.md) 的主角直线是单步 $u v_1$。这里计算相邻步直线 $u(v_1+v_2)$ 上的五张主 theta。公开树 47aba6cdf 中未见此直线的全局模长分离判据。

沿用 4a0fd49b8 的 $L_0$ 对称主线丛与线性化 $L=L_0\otimes\chi$，其中 $\chi(R)=e^{2\pi i/5}$。扩张的行列式平凡，$c_2=3$。若非整数 $u$ 有非负斜率饱和线子丛，它到 $LI_{Z(u)}$ 的映射非零。由最小面积等号只能出现零斜率子线，其除子为 theta 平移。两不同平移的交长为二，因此含五点的 theta 唯一，必被循环固定。反向由消没 $H^1(L^{-1}P_j^{-1})=0$ 提升平坦线 $P_j=L\mathcal O(-\Theta_j)$ 的映射，得到严格半稳定。循环固定除子为 $\Theta_j=\Theta_0+jT$，$j=-2,-1,0,1,2$，$T=(4,3,2,1)/5$。由于轨道自由且这些除子不变，只需检验 $uw_1-jT\in\Theta_0$。

## 2. 周期矩阵、特征及归一化

用 $B=(e_1,e_2,e_3,e_3+e_4)$，复坐标 $z=p+\Omega q$。度量 $G_0=I-\mathbf1\mathbf1^{\mathsf T}/5$，极化 $f=(0,1,-1,0,1,0)$，另外的固定二形式 $h=(1,0,0,1,0,1)$（坐标顺序 $12,13,14,23,24,34$）。原 Hodge 计算给 $\sqrt5 *_\mathrm{phys}f=-2f-h$。记 $s=\sqrt5$，$a=(1+2/s)/2$，$b=1/(2s)$，$C=\sqrt{(5+2s)/4}$。由 $f_+=af+bh$，复结构在辛基中为 $-B^{-1}G_0^{-1}f_+B/C$（二形式按交替矩阵表示）。其左上、左下块分别为 $U/C,W/C$，其中

$$
U=\begin{pmatrix}b&a-b\\2b&a\end{pmatrix},\qquad
W=\begin{pmatrix}2a&b-a\\b-a&2a\end{pmatrix}.
$$

由复结构在 $z=p+\Omega q$ 中作乘 $i$，得到 $Y=CW^{-1}$ 及 $X=-UW^{-1}$。在 $\mathbb Q[s]/(s^2-5)$ 内直接乘法得

$$
X=\begin{pmatrix}(1-s)/4&-1/2\\-1/2&(s-5)/4\end{pmatrix},
\qquad XW=-U.
$$

$Y$ 交换两坐标不变且 $Y\succ I/2$（复算检查对角减去非对角绝对值）。主线丛半角色取 $p\cdot q+2\alpha\cdot p+2\beta\cdot q\pmod2$。程序在标记旋转四列比较这个二次细化，十六个特征只有 $(2\alpha;2\beta)=(1,1;1,0)$ 不变。另以整矩阵核验 $(I-R)5T=5e_1$ 及 $\det(I-R)=5$。辛坐标中 $uw_1-jT$ 的提升是 $p=(u-4j/5,u-3j/5)$、$q=(-j/5,-j/5)$。这些坐标保持原点与半周的标记，见 [原主 theta 定义与单位框](ch39-cyclic-serre-explicit-first-zero-theta.md)。

令 $w=n+\alpha$，$p_0=(-4j/5,-3j/5)$，$k=w_1+w_2=n_1+n_2+1\in\mathbb Z$。直接将 $z=p+\Omega q$ 代入主 theta 级数并乘实因子 $e^{-\pi q^{\mathsf T}Yq}$，得

$$
F_j(u)=\sum_{n\in\mathbb Z^2}
 e^{-\pi(w+q)^{\mathsf T}Y(w+q)}
 e^{i\pi[w^{\mathsf T}Xw+2w^{\mathsf T}(p_0+Xq+\beta)]}
 e^{2\pi iku}.
$$

此因子正是原源程序 normalized_theta 的模长归一化。原 ThetaLine 的额外相位 $e^{i\pi(q^{\mathsf T}Xq+q^{\mathsf T}p)}$ 模长为一。故 $\tau(u)=\min_j|F_j(u)|$。全圈使用未折回的实提升，$k$ 为整数，$F_j$ 周期为一。

将 $n$ 与交换其坐标的格点配对。$Y$ 交换不变，两个常相位的和除以 $\pi$ 为 $-k(k-1)-2kj$，是偶整数。这来自 $X_{11}+X_{22}=-1$、$X_{12}=-1/2$、$(p_0+Xq+\beta)_1+(p_0+Xq+\beta)_2=-j+1/2$。因此按 $k$ 聚合的系数 $c_{j,k}$ 为实数，且 $F_j=\sum_k c_{j,k}e^{2\pi iku}$。复算只需余弦计算系数，并以直接二维复指数和交叉核验第 43 枚。

## 3. 无限级数的有理分离界

截断 $\max|n_i|\le8$。外层 $m\ge9$ 的格点数为 $8m$，$|k|\le2m+1$，$|\alpha_i+q_i|\le9/10$。因 $Y\succ I/2$ 且 $\pi>3$，包含 $\max(1,|k|)$ 权的绝对尾和至多

$$
\sum_{m\ge9}8m(2m+1)e^{-3(m-1)^2/2}
\ \le\ 16\cdot9\cdot19e^{-96}<10^{-38}.
$$

相邻项比小于 $1/2$，并随 $m$ 增大而下降。用单线程 192 位 Arb 外向计算截断系数，再从余量减去该尾上界。对 $j=0,\pm1$ 认证

$$
B_j=|c_{j,1}-c_{j,-1}|-\sum_{k\ge2} k|c_{j,k}-c_{j,-k}|
>\begin{cases}31/125&j=0,\\47/100&j=\pm1.\end{cases}
$$

对 $j=\pm2$，最大截断系数的模减去其余所有系数的模及尾界严格大于 $719/1000$。

| 指标 | 认证余量所在的开区间 |
| --- | --- |
| $0$ | $(0.24840703404939,0.24840703404941)$ |
| $\pm1$ | $(0.47093131471193,0.47093131471195)$ |
| $\pm2$ | $(0.71916474784914,0.71916474784916)$ |

表中是减去尾界后的有限和余量。上述严格有理阈值由程序断言。对 $j=0,\pm1$ 的虚部，使用 $|\sin kt|\le k|\sin t|$ 给 $|F_j(u)|\ge B_j|\sin(2\pi u)|$。其余两条由反三角不等式统一界定，故整个实圈

$$
\tau(u)\ge\frac{31}{125}|\sin(2\pi u)|.
$$

当 $0\le r\le1/4$，有 $|\sin(2\pi u)|=\sin(2\pi r)\ge4r$。在 $r\le1/100$ 用三次 Taylor 下界，并在余区用正弦单调性，有 $\tau\ge (31/20)\min(r,1/100)$。另一方面 $F_0$ 在 $u=0,1/2$ 因奇特征严格为零。后者将 $\beta$ 加 $(1/2,1/2)$，得到奇特征 $(1,1;0,1)$（二倍坐标模二）。加权尾界同时认证 $2\pi\sum_k |k c_{0,k}|<1.571$，由积分得所述上界。由此完成全实圈证明。

在非整数半周，五个互异支点都在 $\Theta_0$，唯一性与原提升判据给严格半稳定，平坦分次双对偶为 $\mathcal O_X^{\oplus2}$。整周则五点碰撞，按照 4a0fd49b8 §2 已给出的相对扩张，中心双对偶为 $P_1\oplus P_{-1}$，缺陷长三。相邻步族的这两个极限与原标记一致。此处沿用原自旋、极化和 $\chi$ 线性化，主 theta 零集仅取决于底层主线丛。

## 4. 任何非半整输入的可认证界及有限前缀

设外向有理闭盒 $[A/Q,B/Q]$ 包含首钟，$Q>0$，$A\le B$，允许负数和任意整数周。取 $R=(A+B)\bmod Q$，则盒中各点到半整格距离至少为

$$
d=\frac{\max(0,\min(R,Q-R)-(B-A))}{2Q}.
$$

证明是盒中点的半整格距离减半宽度，再取非负部分。代入第 3 节得到严格有理下界。任意已知非半整实数都可用足够细的有理盒认证。闭盒跨越半整点时距离界为零。

对原算术输入，沿用 $\theta_D=\arccos(1-D/1734)$，$u(\gamma)=\gamma(\theta_{724}-\theta_{244})/(2\pi)$（未取模）。冻结的 [GRH.riemannHypothesis](https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) 在书库合入 #5520 的锁文件中提供临界线定位。本节的有限编号另用全带计数验证。以 python-flint 0.9.0 的 acb.zeta_zeros 给 754 个高度球，对 $Q=2^{64}$ 网格外向取整。独立检查 754 盒互斥、每盒两端 Hardy Z 严格异号、首左端与末右端的全带计数分别为 0 与 754。故各盒按重数恰含一枚零点且无遗漏。再乘原频率并外向取整成首钟盒，逐一计算上式。除第 43 枚外，753 枚的有理下界严格大于 $0.001688$。第 43 枚的五个 Fourier 模另作区间直接比较，由 $\Theta_0$ 唯一取得最小值。二维原式另算复指数和，认证同一开区间。

紧凑 JSON 数组按行记录 (编号, 高度下端整数, 高度上端整数, 首钟下端整数, 首钟上端整数)，分母一律 $2^{64}$，无末换行。复算得到 SHA-256：

```text
33d67519d22a44b494fc254bd21ad387df859cc74d59c010fa7c8047e9c71bfc
```

在公开 ZIP 解包目录运行（Python 3.12，python-flint 0.9.0）：

```sh
python3 ch39-adjacent-serre-real-phase-separation.py
python3 ch39-adjacent-serre-real-phase-separation.py --box 1/3 1/3
python3 ch39-adjacent-serre-real-phase-separation.py --prefix
```

首条给出全圈 Fourier 余量及导数上界。第二条给距离下界 $1/6$ 与模长下界 $62/375$。第三条同时验证有限编号证书。

## 5. 统一问题边界

这是固定标记 Serre 族的书面证明配合 Arb 区间复算。由精确稳定域和原交点连续性、两端符号以及稳定分量内解析性，4a0fd49b8 与 2cc3cde4f8 的固定尺度交点集是非空有限集，离两坏相位有正距离。要给这段距离具体数值，还需味谱在两端的显式收敛模或可覆盖两端邻域的严格谱包围。

原差钟 $d=(\theta_{724}-\theta_{804})\gamma/(2\pi)$ 上的半周刚性属另一条件。实际零点的首钟对于所有编号是否均避开半整格仍须算术证明或逐号证书。RH 冻结声明给临界线定位，关于精确相位命中的证据仍需额外输入。原固定尺度交点要求 $d=1/2\pmod1$ 与味谱匹配，在同一连续味联络的零差钟比较下还受 [dd3e074 的相对费米子势](https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md) 的降能障碍。全能标排除 9ccb78954 和四维独立方向变分的结果属于其各自假设。长期统一仍需实际编号的精确谱匹配，或主作用给出经认证的允许变分与动力学选择。
