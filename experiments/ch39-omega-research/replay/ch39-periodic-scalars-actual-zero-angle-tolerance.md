# 固定周期标量模型的实际零点极差与小角容差

沿用公开构造 15f70e86a 的自旋 $0011$、原五座 Dirac 塔、九份质量 $10^9\,\mathrm{GeV}$ 的完整周期复标量家族，以及八份共同质量 $m_H$ 的周期弱双重态。匹配尺度仍为 $\mu=5.001786321893156\ldots\times10^{13}\,\mathrm{GeV}$，KK 标尺仍为 $M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$，$m_H$ 是原有限曝光等式的唯一根 $13673.794663892555\ldots\,\mathrm{GeV}$。用 $d$ 表示以周计的最短有号差钟。对每个允许的固定味联络，整个 $\lvert d\rvert\le10^{-14}$ 窗内三支逆耦合均大于 $28.60931$，极差 $\Delta<0.000408$。该界扩展至 $\lvert d\rvert\le1.55\times10^{-14}$ 时有 $\Delta<0.00097712$。实际编号满足后一窗口及稳定性条件的自然密度恰为 $3.10\times10^{-14}$，因而达成 $\Delta\le0.001$ 的编号有至少这一**下自然密度**。[固定构造 15f70e86a][model] · [实际低角编号 1c11383be][ordinals]

## 固定有限窗与逐族误差

设 $e=(0,0,1,-1)$、$Q[n]=|n|^2+(\sum_i n_i)^2$，故 $Q[e]=2$。用无量纲时间 $\tau=M_{\rm KK}^2t$，固有时窗为 $[a,c]$，其中 $a=(M_{\rm KK}/\mu)^2=159885.736635828\ldots$、$c=(M_{\rm KK}/10^3\,\mathrm{GeV})^2=4\times10^{26}$。正质量 $m$、整数荷 $q$ 的周期复标量第 $n$ 层的归一化平方质量是 $(m/M_{\rm KK})^2+Q[n+qde]$。设 $s=(m/M_{\rm KK})^2$ 和 $\sigma=s+2q^2d^2$，$n=0$ 层的曝光是

$$
F(\sigma)=\frac12\int_a^c e^{-\tau\sigma}\,\frac{d\tau}{\tau}
         =\frac{E_1(a\sigma)-E_1(c\sigma)}2 .
$$

因此主层损失 $L_q(d)=F(s)-F(s+2q^2d^2)$ 非负。对 $r=d^2$ 求导有

$$
\frac{dL_q}{dr}
=q^2\int_a^c e^{-\tau(s+2q^2r)}\,d\tau>0 .
$$

所以整窗的每个主层损失都可用右端半径的值控制。对 $n\ne0$，$Q[n]\ge|n|_1\ge1$，反三角不等式给出

$$
\sqrt{Q[n+qde]}
\ge\sqrt{Q[n]}-\frac{6\sqrt2}{1000}
\ge (1-6\sqrt2/1000)\sqrt{Q[n]} .
$$

平方因子严格大于 $0.98$。令 $x=e^{-0.98a}$，每个分量的全部非零格点曝光落在 $[0,T_s]$，其中

$$
T_s=\log(\mu/10^3\,\mathrm{GeV})\frac{8x(1+x^2)}{(1-x)^4}<10^{-68000}.
$$

这里把 $Q[n]\ge|n|_1$ 的格点和按四个坐标展开，再删除原点。零角与任一角的尾差绝对值至多 $T_s$。全标量损失非负也可直接由 Poisson 展开看出，零角色使每个具有正系数的余弦项达到最大。以下每格是相应闭窗内**每份**标量的完整曝光损失的严格有理上界，已计非零格点尾。[原场表与窗归一化][model] · [区间复算][replay]

| 分量（荷） | $\lvert d\rvert\le10^{-14}$ | $\lvert d\rvert\le1.55\times10^{-14}$ |
| --- | ---: | ---: |
| $Q$（$1$） | $4.0\times10^{-14}$ | $9.61\times10^{-14}$ |
| $U$（$-4$） | $6.4\times10^{-13}$ | $1.5376\times10^{-12}$ |
| $D$（$2$） | $1.6\times10^{-13}$ | $3.844\times10^{-13}$ |
| $L$（$-3$） | $3.6\times10^{-13}$ | $8.649\times10^{-13}$ |
| $E$（$6$） | $1.44\times10^{-12}$ | $3.4596\times10^{-12}$ |
| $H$（$3$） | $0.001921718$ | $0.004604543$ |

原 Dirac 五塔用同一个低角谱隙 $g=(\sqrt{0.12}-6\sqrt2/1000)^2>0.11419$。按原构造的热核支配，各塔完整曝光在 $[0,R_f]$，其中 $R_f=2\Theta_0(5)e^{-(a-5)g}/(ag)<10^{-7900}$。其一圈折扣 $C_i(d)$ 的群迹列和都是 $8/3$，所以 $0\le C_i(d)\le(8/3)R_f/(2\pi)$。零角五塔共用同一热迹，$C_i(0)$ 与支号无关。完整标量家族也共同平移零角三支。原匹配等式 $\ell=\log(\mu/\mu_0)$ 和 $W_{m_H}(0)=W_*$ 保证 $A_i(0)=A_*(A)$ 精确相等。脚本从原等式夹紧同一个根，随后使用这一精确等式消去公共偏置与标准模型的固定部分。[原谱隙与精确消元][model] · [原五塔有限窗排除][fermions]

以 $B_{fi}$ 记计入份数的复标量系数。三支的角响应满足

$$
A_i(d)-A_i(0)=S_i(d)+\eta_i(d)+C_i(0)-C_i(d),\qquad
S_i(d)=\frac1{2\pi}\sum_f B_{fi}L_{q_f}(d).
$$

这里 $|\eta_i|\le T_s\sum_f B_{fi}/(2\pi)$。各 $B_{fi}\ge0$。两支作差时，公共零角值和共同 $C_i(0)$ 都消去，剩余误差绝对值小于 $10^{-7900}$。任取闭窗半径 $\rho$，各主层支移量在 $[0,S_i(\rho)]$，所以 $\Delta\le\max_i S_i(\rho)+10^{-7900}$。在 $\rho=10^{-14}$ 时，最大支移量约为 $0.000407801109207945$。在 $\rho=1.55\times10^{-14}$ 时约为 $0.000977114358992472$。复算同时给整个 $\lvert d\rvert\le0.001$ 的三支下界 $28.60931$。

在 $\lvert d\rvert=1.60\times10^{-14}$，$A_2-A_3\in(0.00104085,0.00104087)$。固定同一味联络及任一角方向，取 $\Delta>0.001$ 的首个越界半径的下确界。有限窗热迹的连续性和两个严格端界将该下确界夹在 $(1.55,1.60)\times10^{-14}$ 周内，其处 $\Delta=0.001$。这是从零出发的首次容差边界，证明只用整段上界与连续性。[有限热迹连续性 §3][stable-source] · [区间复算][replay]

## 四枚实际编号

按全部正非平凡零点纵坐标并计重数排序。对每枚，在下表给出的区间 $[j/2^{96},(j+1)/2^{96}]$ 的两端，FLINT 的临界带计数分别为 $n-1,n$，独立计算的 Hardy $Z$ 严格异号。由此区间唯一包含第 $n$ 枚零点，且该零点简单并处于临界线。将整个有理高度区间送入 $\vartheta_D=\arccos(1-D/1734)$ 的钟公式。首钟频率为 $(\vartheta_{724}-\vartheta_{244})/(2\pi)$，差钟频率为 $(\vartheta_{724}-\vartheta_{804})/(2\pi)$。在 $u(v_1+v_2)-j(4,3,2,1)/5$ 上分别复算五张归一化 theta，尾界小于 $3.09\times10^{-43}$。表中模下界同时覆盖五张，故每枚都给稳定相邻步对联络和每塔 $(3,0)$ 手征核。四枚的极差均由弱支减色支取得。[原编号证书][ordinals] · [相邻步对稳定性][real-stability] · [FLINT 临界带计数][count]

| 实际编号 | 高度区间分子 $j$ | $d$ 约值（周） | 五张 theta 模的严格下界 | $\Delta$ 的严格开区间 |
| ---: | ---: | ---: | ---: | ---: |
| 237 | 35763854680987855045059243918403 | $+0.000021773399016581$ | 0.1549 | $(3.73873528226,3.73873528228)$ |
| 315 | 44697429814379599281608982767459 | $+0.000853581434874541$ | 0.0043 | $(4.50068878754,4.50068878756)$ |
| 483 | 62594930165696643621719902728657 | $-0.000877282154301881$ | 0.2262 | $(4.50461555832,4.50461555834)$ |
| 754 | 89403453221717301168806008107584 | $+0.000746019698038474$ | 0.0198 | $(4.48020667141,4.48020667143)$ |

第 237 枚在这四枚中极差最小。1c11383be 已认证前 754 枚在 $\lvert d\rvert\le0.001$ 的命中恰为这四枚，所以此前缀中没有编号进入上文的小角容差窗。[原前缀普查][ordinals]

## 同一编号的角能损失

固定该编号的味联络 $A$，只改变 Wilson 角。写 $q_*(w)=w^{\mathsf T}G_0w$，其中 $G_0=I-\mathbf1\mathbf1^{\mathsf T}/5$。相对势热核系数满足 $|a_w|\le4k_w$，零角参考角色的正弦逐项为零。用 $1-\cos z\le z^2/2$ 并在标量上舍去质量衰减。以复标量系数 $1/(16\pi^2)$ 作共同单位，Dirac、完整标量家族和双重态的荷平方重数合计为 $8\cdot120+9\cdot120+8\cdot2\cdot3^2=2184$。绕行积分为 $\int_0^\infty k_w(\tau)\tau^{-3}d\tau=6/(\sqrt5\pi^6q_*(w)^4)$。[原费米子相对势 dd3e074][energy] · [周期模型全环面下界][model]

五步零和表示中径向壳在五位置换下不变。其二阶矩在四维零和空间是标量矩阵，迹等于壳上的 $q_*$ 之和。因为 $Q[e]=2$，沿 $e$ 的二阶矩给 $\sum_{w\ne0}(w\cdot e)^2q_*(w)^{-4}=\tfrac12\sum_{w\ne0}q_*(w)^{-3}$。直径 $j$ 壳有 $20j^3+10j$ 项且 $q_*\ge j^2/2$，故后一个和至多 $8(20\zeta(3)+10\zeta(5))$。于是

$$
0.0081858d^2<
\frac{V_A(de)-V_A(0)}{M_{\rm KK}^4}
\le \frac{819}{\sqrt5\pi^6}\,8(20\zeta(3)+10\zeta(5))\,d^2
<105d^2\qquad (0<\lvert d\rvert\le0.001).
$$

在 $d=0$ 时能差等于零。首个充分窗及扩大的充分窗中，任一命中编号在其自身联络上的无量纲角能损失分别至多 $1.05\times10^{-26}$ 和 $2.522625\times10^{-26}$。首次容差边界上的无量纲角能损失小于 $2.688\times10^{-26}$。表中四枚的严格能量上界依次为 $4.978\times10^{-8}$、$7.651\times10^{-5}$、$8.082\times10^{-5}$、$5.844\times10^{-5}$。这些量比较同一编号的角变化。跨编号真空比较还需要统一作用给出的味联络基线。[四维绕行矩与径向壳][hessian] · [区间复算][replay]

## 无条件密度与 RH 输入

固定 $\rho$，取全部稳定首钟与 $\lvert d\rvert\le\rho$ 的带。相邻步对的有限坏首钟来自五张 theta 的解析拉回，已公开的全实圈证书将坏集识别为 $u=0,1/2\bmod1$。移去有限条首钟竖线后，带仍有 Haar 面积 $2\rho$，边界零测。原双钟在所有实际纵坐标上按计重编号无条件等分布。其频率分离来自三个不同的虚二次域，逐字符的平均用 Landau 和式与 Ford–Zaharescu 离线计数界。整数剪切 $(x,y)\mapsto(u,d)$ 保持 Haar 测度。由此构造出按实际编号取样的带内集合，分别有自然密度 $2\times10^{-14}$ 和 $3.10\times10^{-14}$。这两个密度也分别是所需容差事件的下界。[原双钟等分布][haar] · [有限坏首钟][stable-source] · [精确稳定域][real-stability]

OMEGA MATH 所引的经典临界线结果及其冻结表提供 RH 输入。结合已有倍高窗盒计数，固定一个稳定首钟中心，每个充分高的 $(T,2T]$ 有至少 $c_0T/\log T$ 枚计重零点进入半宽 $O(1/\log T)$ 的零角盒。在固定模型上，主层损失的二阶界及 15f70e86a 的全热迹二阶支配给出 $\Delta=O((\log T)^{-2})$，角能损失也有同阶上界。当前仍缺将倍高窗结论用于定位首个容差命中编号的数值起算高度。四枚有限编号由各自的临界带计数和 Hardy $Z$ 认证。曝光、势差和密度的论证属于本实验的书面证明与区间复算。场谱、自旋、质量以及一圈有限窗沿用有效模型输入，从统一作用推导这些输入仍属开放问题。[OMEGA MATH 的 RH 证据范围][omega-math] · [冻结表][frozen-rh] · [已有倍高窗结果][rh-boxes]

## 复算

从公开 ZIP 解压，在解压目录使用 Python 3.12.13 和 python-flint 0.9.0，分别执行以下命令。两次运行均核对六份固定源的 SHA-256，使用 256 位外向球算术，并逐枚重算实际零点、theta 模和极差。标准输出各为 3496 字节，SHA-256 为 a60e52a77e22dbc32c0024d287e4173174397b54370b2b638f59baaeb3239182。两次退出均为零且标准错误为空。[公开复算包][archive] · [复算程序][replay]

~~~sh
python3 -B ch39-periodic-scalars-actual-zero-angle-tolerance.py
python3 -B -O ch39-periodic-scalars-actual-zero-angle-tolerance.py
~~~

[model]: ch39-periodic-scalars-zero-wilson-crossing.md
[ordinals]: ch39-zero-angle-ordinals-and-universal-gauge-spread.md
[stable-source]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[real-stability]: ch39-adjacent-serre-real-phase-separation.md
[fermions]: ch39-small-wilson-angle-excludes-all-common-matching-windows.md
[energy]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[haar]: ch39-actual-zero-native-gauge-threshold-resonance-density.md#haar-面积就是实际编号密度
[count]: https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros
[rh-boxes]: ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[omega-math]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[archive]: ../ch39-omega-math-replay.zip
[replay]: ch39-periodic-scalars-actual-zero-angle-tolerance.py
