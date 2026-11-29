# 临界体积系数把 Regge 曲率涨落放大为精确的平均体积主项

沿用八层有限 Regge 格和破缺希格斯模型。令 $v_*^2=-w/\lambda$，$\epsilon=\Gamma-\Gamma_c>0$，$\kappa=\beta-\xi v_*^2$。将平方边长写成 $q=a u$，其中 $\max_e u_e/q_e^0=1$。对所选定的窄形状域 $\mathcal U$ 定义
$$
C=\sup_{u\in\mathcal U}\frac{\max(0,\kappa S_R(u))^2}{4V(u)} .
$$
若 $\kappa\ne0$，则 $C>0$，并且
$$
\lim_{\epsilon\downarrow0}\epsilon\log Z(\Gamma_c+\epsilon)=C,\qquad
\lim_{\epsilon\downarrow0}\epsilon^2\langle V\rangle_{\Gamma_c+\epsilon}=C .
$$
因此给定很大的目标平均四体积 $\mathcal V$ 时，净体积系数所需的调节尺度为 $\epsilon\sim\sqrt{C/\mathcal V}$。常数取决于形状域和曲率权。若 $\kappa=0$，上述两个极限均为零，但平均体积仍发散。[严格归一阈值与曲率双符号](破缺希格斯势使有限Regge配分函数出现严格体积阈值.md) · [尺度和差商的符号复算](ch39-regge-critical-curvature-rate.py)

## 场积分对临界指数率的影响

在归一形状上记 $F=|H|^2-v_*^2$，它是在每个单纯形上至多二次的连续多项式。势配方后指数为
$$
-\epsilon a^2 V(u)+\kappa a S_R(u)-K_H
-\frac{\lambda a^2}{4V_*}\int F^2\,dV_u
-\xi a\sum_t\delta_t\int_t F\,dA_u .
$$
铰链项的绝对值至多 $c a\|F\|_{L^2(u)}$。这是固定格上的有限维迹不等式，归一形状属于一致非退化紧集，因而 $c$ 可一致选取。用平方项的一半吸收它仅损失常数。对 $a\ge1$，保留的半个平方项使场积分一致有界：在有界顶点场区域用其体积作界，在外部用 $\int F^2\ge c_1\sum_v|H_v|^4-c_2$ 和四次增长作界。此前的小尺度估计在 $0<a\le1$ 对 $0<\epsilon\le1$ 一致。因此，临界指数率的上界归结为有限形状范围上的尺度积分 $\int_1^\infty a^{M-1}\exp[-\epsilon a^2V(u)+\kappa aS_R(u)]da$。

对每个 $u$ 在 $a\ge0$ 上配方，驻点为 $\max(0,\kappa S_R(u))/(2\epsilon V(u))$。归一形状的体积有严格正下界，曲率有界，故上述积分被 $\exp(C/\epsilon)$ 乘一个 $1/\epsilon$ 的固定多项式控制。反向取任意正 $\delta<C$，在正测度的形状开集中使指数最优值大于 $(C-\delta)/\epsilon$。这可由形状的连续性和正曲率或负曲率方向取得；归一形状空间在整体缩放商的局部坐标下取开集。限制 $a$ 在各自驻点的一单位邻域，场仍在常真空场半径 $1/a$ 的管内。余项一致有界，场与尺度体积仅贡献幂次。令 $\delta\downarrow0$ 即得第一式。$\kappa=0$ 时使用同一上界和先前临界的幂次下界即可。

最后 $\log Z$ 关于 $\epsilon$ 凸，导数为 $-\langle V\rangle$。在 $(1-h)\epsilon,\epsilon,(1+h)\epsilon$ 取割线，对固定 $0<h<1$，$\epsilon^2\langle V\rangle$ 的下、上极限分别受 $C/(1+h)$ 和 $C/(1-h)$ 夹住，令 $h\downarrow0$ 即得第二式。整个论证使用有限几何系综和整体尺度自由度；它给出测量平均体积时的临界敏感性，净宇宙学系数的物理归一仍待从主作用确定。
