# 真零点倍高窗中的 Wilson 能差与规范耦合极差

取原相邻步对 Serre 稳定交点 `(u_*,1/2)`、自旋 `0011`、规范零模和五个 Dirac 质量塔。固定 `M_KK=2×10^16 GeV` 及 `μ_*=6.6994323374…×10^14 GeV`，沿用原 1 TeV 中心输入及有限固有时一圈规范匹配。每枚实际零点以原双钟 `(u_n,d_n)=(x_n,x_n-y_n)` 读入其自身的味联络 $A(u_n)$。比较的是两个编号的读数，一个靠近半周交点，一个靠近同一味相位下的零角。[书稿 #5520][book] · [固定尺度交点][crossing] · [《OMEGA 统一》四问][omega]

**条件结论。** 在经典黎曼假设（RH）下，存在 $C,c>0$，使每个充分大的实数 $T$ 对应的 $(T,2T]$ 中，下列两个开盒各含至少 $cT/\log T$ 枚计重的实际正零点。盒的两坐标弧度半宽都是 $C/\log T$，中心分别为 $(2\pi u_*,\pi)$ 和 $(2\pi u_*,0)$。充分高时两盒互斥。对任一事先固定的无量纲连续函数 $B$，定义同一处方下的读数 $E(u,d)=B(u)+R(u,d)$，其中
$$
R(u,d)=\frac{V_F(A(u),de)-V_F(A(u),0)}{M_{\rm KK}^4},
\qquad e=(0,0,1,-1).
$$
对窗内任意半周盒命中 $p$ 和任意零角盒命中 $z$，$E(p)-E(z)$ 一致趋向同一个 $G_*=R(u_*,1/2)$。充分高时每一对都满足 $0.0392655<E(p)-E(z)<0.03934031$。相同两标尺下，半周盒内逆耦合极差为 $O(1/\log T)$，零角盒内则为 $\Delta_0+O(1/\log^2 T)$，其中
$$
4.84560008372453978<\Delta_0<4.84560008372453980.
$$
这是依赖模型与 RH 的书面推导。冻结的 RH 声明对应所用的临界线假设。盒计数调用公开数论论证，能差传递和规范极差使用下文的热核与群权推导。[RH 冻结声明][frozen-rh] · [倒对数盒计数][rh-boxes] · [交点势差区间][energy]

## 1. 每枚零点的味联络及相对势

令 $\vartheta_D=\arccos(1-D/1734)$。实际非平凡零点的正纵坐标 $\gamma_n$ 按重数排序，原相位按周数表示为
$$
(x_n,y_n)=\frac{\gamma_n}{2\pi}
 (\vartheta_{724}-\vartheta_{244},\vartheta_{804}-\vartheta_{244})\bmod 1,
\qquad (u_n,d_n)=(x_n,x_n-y_n).
$$
取 $u_*$ 的一个闭小邻域 $I$，包含于稳定区。源构造的解析 Serre 丛族在 $I$ 上可局部光滑识别。固定行列式后，线性化的无迹端同态联络 Laplacian 无平行核。椭圆隐函数定理和正则性给出光滑的 $A(u)$。物理取向下它自对偶，平坦扭转保持三个正手征零模并且负手征无零模。负手征正谱按 Dirac 层计入 $K_\theta(u,\tau)$，每个 $u$ 上的共同 Weyl 零模贡献在角差中消去。[交点构造与物理边界条件][crossing] · [稳定区的谱估计][rh-boxes]

写 $\sigma=(0,0,1/2,1/2)\equiv e/2$。按 $Q,U,D,L,E$ 排列，整数荷 $q_r=(1,-4,2,-3,6)$，外部色弱重数 $m_r=(6,3,3,2,1)$。沿用源 Dirac 行列式归一化并在每个 $u$ 自己的零角相减，
$$
R(u,d)=\frac1{8\pi^2}\sum_r m_r
 \int_0^\infty\bigl(K_{\sigma+q_r d e}(u,\tau)-K_\sigma(u,\tau)\bigr)
 \frac{d\tau}{\tau^3}.
$$
这里采用同一局部重整化处方。跨编号的基线 $B(u)$ 可以随 $u$ 变化，例如作为同一处方的零角项，假设它无量纲、连续且对所有编号预先给定为同一函数。能差源固定在 $A(u_*)$ 上。本次在每个点先取自身的角差，再比较两点含基线的读数。[Dirac 因子与局部反项][energy] · [全和乐相对势公式][hessian]

对每个固定 $\tau>0$，紧底流形上光滑椭圆族的热迹随联络和角色光滑变化。把平坦角色写成覆盖热核的绕行展开，
$$
K_\theta(u,\tau)=\sum_{w\in\mathbb Z^4}a_w(u,\tau)e^{2\pi i w\cdot\theta},
\qquad
|a_w(u,\tau)|\le4k_w(\tau),
\quad k_w(\tau)=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2 q_*(w)/\tau},
$$
其中 $q_*(w)=|w|^2-(\sum_i w_i)^2/5$。任意两个角色的 $w=0$ 项相消，剩余的热迹差统一受 $8\sum_{w\ne0}k_w(\tau)$ 支配。变量代换 $s=\pi^2q_*(w)/\tau$ 给
$$
\int_0^\infty k_w(\tau)\frac{d\tau}{\tau^3}
=\frac{6}{\sqrt5\,\pi^6q_*(w)^4}
\quad(w\ne0).
$$
由 $q_*(w)\ge |w|^2/5$ 和四维半径壳的点数增长，$\sum_{w\ne0}|w|^j q_*(w)^{-4}$ 在 $j=0,1,2$ 时有限。支配收敛给 $R$ 在 $I\times(\mathbb R/\mathbb Z)$ 上联合连续，且角方向至多二阶可逐项求导，导数的界对 $u$ 一致。平行四元数结构给 $a_w$ 实值，自伴性给 $a_{-w}=a_w$。对应的余弦在 $d_0=0,1/2$ 处的正弦因子逐项为零，因为 $2\sigma$、$q_r e$ 都是整数向量。于是 $\partial_dR(u,d_0)=0$，存在统一的 $L_R$ 使
$$
|R(u,d)-R(u,d_0)|\le L_R\operatorname{dist}_{\mathbb R/\mathbb Z}(d,d_0)^2 .
$$
此界控制同一 $u$ 内的角摆幅。它覆盖整个固有时积分，也适用于每枚命中自身的联络。[覆盖热核支配与实性][energy] · [二阶格和][hessian]

## 2. 两个盒之间的能差

公开倒对数计数先用代数钟相位的频率分离控制增长的字符频带，再在 RH 下以 Landau–Gonek 一致显式公式估计实际纵坐标的字符和，最后以 Vaaler 多项式给开盒计数下界。原 $(x,y)$ 和 $(u,d)$ 坐标都在源的量词内。分别取上述两中心即可，盒的计数无需独立性。对充分大的 $T$，$C/\log T<\pi/2$ 且两盒的 $u$ 都在 $I$。用周数写 $\epsilon=C/(2\pi\log T)$。设 $F(u)=B(u)+R(u,1/2)$，以 $\omega_F,\omega_B$ 表示它们在 $I$ 上的连续模。对任一对命中有
$$
|E(p)-E(z)-G_*|
\le \omega_F(\epsilon)+\omega_B(\epsilon)+2L_R\epsilon^2
\longrightarrow 0 .
$$
这里使用了 $R(u_z,0)=0$。固定交点证书给 $G_*$ 到所报开区间的两端都有严格正距离，故上述收敛把所有比较一并送进同一开区间。只凭 $B$ 连续，能差的总收敛速率由连续模约束。若选定的交点本身恰有实际编号，用精确的半周中心作 $p$，同一估计给每个充分高的窗口内都有实际编号能严格压低它的读数。若只要求存在低能竞争编号，则取足够小的固定半宽盒即可。原双钟的无条件 Haar 等分布给该固定盒正自然密度。这里 RH 增加的是逐倍高窗的计数与倒对数角精度。[逐倍高窗一致计数][rh-boxes] · [原双钟的固定盒等分布][crossing] · [能差区间][energy]

## 3. 零角的规范极差

令 $A_i=4\pi/g_i^2$ 表示三支逆耦合，下标顺序为 SU(5) 归一超荷、弱、色。这里的 $A_i$ 是标量耦合读数。记 $b=(M_{\rm KK}/\mu_0)^2$、$a=(M_{\rm KK}/\mu_*)^2$，其中 $\mu_0=1\,\mathrm{TeV}$。各塔曝光量和三支匹配式为
$$
W_r(u,d)=\frac12\int_a^b K_{\sigma+q_r d e}(u,\tau)\frac{d\tau}{\tau},
\qquad
A_i(u,d)=A_{{\rm SM},i}-\frac1{2\pi}\sum_r B_{r,i}W_r(u,d),
$$
其中 $A_{{\rm SM},i}=4\pi/g_i(\mu_0)^2-b_i^{\rm SM}\log(\mu_*/\mu_0)/(2\pi)$。$B_{r,i}$ 是单 Dirac 层的一圈系数。依整数荷奇偶把它们相加，得
$$
B_o=(8/15,8/3,4/3),\qquad B_e=(32/15,0,4/3),\qquad
B_o+B_e=(8/3,8/3,8/3).
$$
零角时所有塔的角色均为 $\sigma$，共享一个曝光量 $W_\sigma(u)$。因总权等分，五塔给各支的修正是同一个标量，故每对逆耦合之差等于 $A_{{\rm SM},i}-A_{{\rm SM},j}$，严格独立于 $u$。在精确半周交点，奇荷用角色 $0$，偶荷用 $\sigma$，源匹配给 $W_o-W_e=W_*>0$。交汇式于是固定了上述标准模型差值，
$$
A_{{\rm SM},i}-A_{{\rm SM},j}
=\frac{(B_{o,i}-B_{o,j})W_*}{2\pi}.
$$
因此零角的极差是 $\Delta_0=(32/15)W_* /(2\pi)$，最大支为弱，最小支为超荷。在 $(u_*,0)$，每支逆耦合等于半周交点的公共值 $A_*>38$ 加上 $B_{o,i}W_* /(2\pi)$。由连续性，零角小盒内三支也保持正值。[原一圈匹配及标尺][crossing] · [Arb 独立复算][replay]

在零角邻域，$K_{\sigma+q_r d e}(u,\tau)$ 关于 $d$ 为偶函数，因为 $a_w$ 实偶且 $2\sigma$ 整数。在固定的正有限固有时窗内，导数统一受控于
$$
\int_a^b\sum_{w\ne0}|w|^2 k_w(\tau)\frac{d\tau}{\tau}<\infty .
$$
例如用 $\tau^2\le b^2$ 把它界为 §1 全时间二阶格和的常数倍。各塔因此满足 $W_r(u,d)-W_r(u,0)=O(d^2)$，局部提升的 $d$ 以周数计，界统一于 $u$。三支逆耦合相对零角各变动 $O(d^2)$。最大减最小的极差变动至多为最大的单支变动的两倍，故零角盒内 $\Delta=\Delta_0+O(1/\log^2 T)$。半周盒则用源的稳定联络与有限窗 Lipschitz 估计得到 $\Delta=O(1/\log T)$。两盒均使用原光滑族，故每种表示都保持三个同手征零模。[有限窗与手征核][crossing] · [半周盒的规范精度][rh-boxes]

在这个一圈模型里，半周将两组塔分开，恰好补齐三条逆耦合原有的差。走到较低费米子能量的编号，五塔改为几乎等量地平移三条逆耦合，三条线的极差便接近 $4.84560008$。低能命中最终有严格非零的极差。若最小化的允许集合只含精确交点，这些低能编号在集合外，集合内部的能量排序仍待判定。比较只涉及原双钟上的半周和零角邻域。四维 Hessian 与其他二阶角的结论依赖额外连续和乐方向。[四维曲率的适用范围][hessian] · [其他二阶角与字符核][torsion]

能差结论的物理范围是原五塔费米子一圈相对势加同一连续零角基线。额外的角依赖作用、紫外带荷场、高圈项及电弱或引力真空需要独立输入。要把充分高的存在保证变成可定位的首批编号，还需数值化算术计数常数、定位稳定交点 $u_*$，并给出几何与基线的可用连续模。当前也无精确交点编号的存在证书。四个统一问题的第一性原理闭合仍为 $0/4$。[固定交点构造及适用范围][crossing] · [四问总账][omega]

## 4. 复算

用 Python 3.12.13 和 python-flint 0.9.0，在公开复算包解压目录运行。

~~~sh
python3 -B ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.py
~~~

脚本核对公开交点、能差、Hessian 和 RH 盒证书各自的文章与程序 SHA-256，然后运行四个原入口，逐一比对原报告的标准输出摘要并要求标准错误为空。原盒脚本的 110 枚真零点小高度复算使用不同中心及半宽，所报编号只验证该有限读数。主结论的起算高度仍未知。新增计算读取原场表，以整数与有理数精确重算各支群权，再以单线程 256 位 Arb 从原三个 1 TeV 耦合和一圈系数独立求 $W_*$、$\mu_*$ 和 $\Delta_0$。权重差公式和直接运行三支逆耦合都落在同一个严格十进制区间。优化模式以非零状态退出，以保留源证书使用的断言。实测正常入口退出 0，标准错误为空。含末行换行的标准输出为 1144 字节，SHA-256 为 `1ab9e71314451d1dfca04c328cc9481b133a8c552d82887294258be956c5f58d`。`-O` 入口退出 1。[本次复算程序][replay] · [公开复算包][archive]

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[crossing]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2846db9ef876133ae403d3df9fa9fdcabfc6ab9/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[rh-boxes]: https://github.com/the-omega-institute/trureturing-experiments/blob/f454a4630a07f7b64acc4226d0e6ccaba0e42f7c/experiments/ch39-omega-research/replay/ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md
[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[torsion]: ch39-fixed-crossing-wilson-two-torsion-obstruction.md
[replay]: ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.py
[archive]: ../ch39-omega-math-replay.zip
