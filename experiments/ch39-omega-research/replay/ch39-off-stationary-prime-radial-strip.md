# 允许额外角力时，21.4 纳周内的半径稳定性

固定原两档物质谱、形状、物理体质量及参考 KK 尺度 $M_0$。在十九态联合素数标签热迹中，任取有限标签权重和单位相位，温比 $T\ge29/21$。只要 $|d|\le21.4\times10^{-9}$ 周，无需先对角取极小，就有
$$
 \frac{P(U+W)}{K M_0^{12}}<-5.04\times10^{-17},
 \qquad P=(D-4)(D-12),\quad D=\partial_{\log M}.
$$
这里 $U$ 为物质绕行势，$W$ 为标签热势，径向变化时固定角、相位、分布和 $T$，$\lambda=m/M$。这个角带包含第一、第二规范角窗。若新增作用在固定角的径向切片满足 $PE\le0$，即使它有角力，在带内任何满足 $DV=0$、$V\ge0$ 的点都仍有 $D^2V=PV-48V<0$。原局部势取 $aM^4+bM^8+cM^{12}$、$b\ge0$。[原塔谱的严格径向界](ch39-shell-statistics-radial-vacuum.md) · [原角基态及温比范围](ch39-universal-prime-angle-radial-gap.md)

## 为什么整套混合标签只需检查一枚的相位

写 $h=2|\sin\pi d|$，$s=h/(T\lambda)$。单标签 $p$ 的配分函数为 $Z_p=\sum_j(m_j/19)e^{s u_{pj}}$，其中 $m=(7,6,6)$，$u_{pj}=\cos(\phi_p+2\pi j/3)$。令 $L=\log Z$，
$$
 B(L)=12L-5sL'-s^2 L'',\qquad
 PW/(KM^{12})=T\lambda^2 B(L).
$$
对 $Z=\sum_p\eta_p Z_p$ 设倾斜份额 $w_p=\eta_p Z_p/Z$，$L_p=\log Z_p$。均值与条件方差公式给出精确恒等式
$$
 B(L)=\sum_p w_p B(L_p)
 -12\sum_{w_p>0}w_p\log(w_p/\eta_p)
 -s^2\operatorname{Var}_{w}(L'_p).
$$
相对熵与方差皆非负，单标签上界因此覆盖全体份额。不需要零点编号筛选或对素数的分布假设。[逐相位与振幅证书](ch39-off-stationary-prime-radial-strip.json)

当 $0<s\le1/4$，令 $\mu=L'_p(0)$。简并度给 $|\mu|\le1/19$，并有 $0\le L_p''\le1$。把 $12L_p-5sL_p'$ 展开为 $7s\mu+\int_0^s(7s-12u)L_p''(u)\,du$，积分只保留正核即得 $B(L_p)/s\le7/19+49s/24$。在其余闭振幅区间，重放程序对一个半圆与从 $1/4$ 到 $2\sin(21.4\pi\times10^{-9})/[(29/21)\lambda]$ 的振幅作区间覆盖。反射交换两条简并度为六的方向，故半圆足够。每个末格严格验证 $B(L_p)/s<1.69$，$s=0$ 时 $W=0$。于是 $PW/(KM_0^{12})\le1.69\lambda h$，扣除原重标量给出的 $1.14123\times10^{-14}$ 预算即得结论。在 $21.5$ 纳周存在单标签方位使热项超过这项保守预算，实际径向符号需用物质格和的更紧包围。[重放程序](ch39-off-stationary-prime-radial-strip.py)

## 固定电荷的四形式可以有角力

四紧维同尺度 $R\propto1/M$，外部四指标与内部 $r$ 指标的形式场，$0\le r\le4$，在四维给一个四形式。固定内部形状。四维 Einstein 框架中的八维体积元贡献 $R^{-4}$，四个逆外部度量给 $R^{16}$，内部逆度量给 $R^{-2r}$。因而正二次动能的系数按 $R^{12-2r}$ 伸缩。允许角依赖的正系数和轴子耦合，在固定通量电荷 $q$ 的支上消去四形式，包含相应固定电荷边界项，得到
$$
 E_q(M,d)=\tfrac12 f(d)\,[q-\theta(d)]^2(M/M_0)^{12-2r},\qquad f(d)>0 .
$$
固定角时 $s_r=12-2r$ 在 $[4,12]$，故 $PE_q=(s_r-4)(s_r-12)E_q\le0$。$\partial_dE_q$ 可以改变原角驻点。只要新构型仍在上述角带、塔谱与热迹保持原模型的径向依赖，任何有限组此类正项都无法补足径向亏额。相同的切片论证也允许磁性行列式参数依赖角，只要固定角时其已证半径尺度律成立。带外新平衡点、塔谱反作用及其他径向依赖各需独立验证。[内部通量与绕包尺度律](ch39-radius-flux-tension-exponents.md) · [完整磁性行列式](ch39-dbi-flux-radial-concavity.md)

~~~sh
python3 -B ch39-off-stationary-prime-radial-strip.py
~~~
