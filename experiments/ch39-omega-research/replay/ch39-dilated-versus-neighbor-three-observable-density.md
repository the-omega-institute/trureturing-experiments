# 满反馈下倍号参考的三项局部密度与相邻参考的分离

在原始镜像十三塔模型中，固定实际靶点 $a=99596$、$b=4194321$，两组的九味汤川反馈强度均为 $1$。从第 $n$ 和第 $2n$ 枚零点分别取参考塔时，存在一个固定相位坐标域。在其中，三项读数 $w,L,c=\alpha_\star^{-1}$ 的组间误差均小于 $\epsilon$ 的自然密度为 $C\epsilon^3+o(\epsilon^3)$，其中 $1.7488\times 10^{-13}\le C\le 1.8894\times 10^{-13}$。改用第 $n$ 和第 $n+1$ 枚参考时，对每个固定 $0<\epsilon<0.003465391773$，全参考域内三项近合的自然密度为零。RH 下所有充分大的相邻起号均被排除。第 39 章原四问仍开放。[满反馈横截证书](ch39-unity-feedback-common-three-observables.md) · [倍号等分布](ch39-dilated-zero-phase-independence.md)

## 固定坐标域

正非平凡零点纵坐标 $\gamma_n$ 按高度排列并按重数计。令 $\theta_j=\arccos(1-j/1734)$，$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，使用周数坐标
$$
x_n=\omega\gamma_n/(2\pi)\pmod 1 .
$$
在四角环面 $(\mathbb R/\mathbb Z)^4$ 上，归一 Haar 测度在周数坐标中就是四维 Lebesgue 测度。靶点 $i$ 在参考 $r_i=(u_i,v_i)$ 下的唯一物理窗根给出 $R_i(r_i)=(w_i,L_i,c_i)$，其中 $L_i=\log(Q_i/(1000\,\mathrm{GeV}))$。记 $F=R_a-R_b$，$z=(u_a,v_a,v_b)$，$\eta=u_b$。满反馈证书给出 $F(z_\star,\eta_\star)=0$，其中 $\eta_\star=0.249598824182$ 为精确有理数。在以此根为中心、各角偏移小于 $10^{-17}$ 周的邻域里，两组轻谱简单、阈值次序固定，各自的规范根均在已认证的参数盒内，所以 $R_i$ 光滑。源证书中的区间变分在该邻域内一致成立，给出
$$
A=D_zF=(\partial_{u_a}R_a,\partial_{v_a}R_a,-\partial_{v_b}R_b),
\qquad
-365955702\cdot10^{-12}\le\det A\le-338745826\cdot10^{-12}.
$$
[满反馈相位域与三列子式](ch39-unity-feedback-common-three-observables.md)

固定 $r=8\times10^{-18}$、$h=4\times10^{-18}$、$\rho=10^{-20}$。用证书中两张切向矩阵的整数区间以及精确矩阵
$$
P=10^{-3}
\begin{pmatrix}
-8267&-8874&13235\\
-140587&-28772&30651\\
159240&9534&4793
\end{pmatrix}
$$
可得 $\|I-PA\|_\infty<0.005$、$\|P\partial_\eta F\|_\infty<0.43$、$\|P\|_\infty<201$。这些范数取向量最大范数及其诱导的矩阵范数。第一界也使 $P$ 可逆。对每个 $\|y\|_\infty\le2\rho$、$|\eta-\eta_\star|\le2h$，在闭方盒 $\|z-z_\star\|_\infty\le r$ 上迭代
$$
G_{y,\eta}(z)=z-P\bigl(F(z,\eta)-y\bigr).
$$
沿 $z$ 方向积分第一界，再在 $z_\star$ 沿 $\eta$ 方向积分第二界，得
$$
\|G_{y,\eta}(z)-z_\star\|_\infty
\le 0.005r+0.43(2h)+201(2\rho)
=7.50\times10^{-18}<r.
$$
迭代是压缩映射，其唯一不动点满足 $F(z,\eta)=y$，并位于方盒内部。$\det A$ 远离零，隐函数定理使不动点 $z=z(y,\eta)$ 光滑，且局部解由唯一性拼合。因此 $\Phi=(F_1,F_2,F_3,u_b)$ 在该不动点分支上是坐标图，以 $(y,\eta)$ 为坐标，覆盖开砖 $(-2\rho,2\rho)^3\times(\eta_\star-2h,\eta_\star+2h)$。按 $(z,\eta)$ 排序，$\det D\Phi=\det A$。原来的角坐标顺序只差一个置换，Haar 体积使用绝对值。[精确区间复算](ch39-dilated-versus-neighbor-three-observable-density.py)

## 管体积与自然密度

令 $J=[\eta_\star-h,\eta_\star+h]$。在上述单一坐标图内，定义 $0<\epsilon\le\rho$ 的事件
$$
E_\epsilon=\Phi^{-1}\bigl((-\epsilon,\epsilon)^3\times J\bigr).
$$
$y=0$ 的截面是一条光滑相等曲线。它的两个端点由 $u_b=\eta_\star\pm h$ 截出，沿曲线 $du_b/d\eta=1$，两个截面均横截曲线。闭砖连同各面完全留在放大的坐标图内。边界是六个误差面与两个端面的逆像，每面均为零四维体积，故 $E_\epsilon$ 是 Jordan 可测管。

对每个固定 $\epsilon$，公版倍号等分布给出
$$
d(\epsilon)=\lim_{N\to\infty}\frac{1}{N}
\#\{1\le n\le N:(x_n,x_{2n})\in E_\epsilon\}
=\mu(E_\epsilon).
$$
这是对全临界带纵坐标的无条件结论。RH 下这些纵坐标均对应临界线零点。变量替换给出精确体积
$$
\mu(E_\epsilon)=\int_J\int_{(-\epsilon,\epsilon)^3}
\frac{dy\,d\eta}{\left|\det A\bigl(\Phi^{-1}(y,\eta)\bigr)\right|}.
$$
在固定的闭砖上，被积函数连续且严格为正。先取 $N\to\infty$，再缩小 $\epsilon$。令 $y=\epsilon v$，由一致连续性得到
$$
d(\epsilon)=C\epsilon^3+o(\epsilon^3),
\qquad
C=8\int_J\frac{d\eta}{\left|\det A\bigl(\Phi^{-1}(0,\eta)\bigr)\right|}.
$$
系数中的 $8$ 是容差单位立方体 $(-1,1)^3$ 的体积。周数归一已吸收弧度坐标下的 $(2\pi)^{-4}$。有 $|J|=8\times10^{-18}$，所以
$$
\frac{8|J|}{365955702\cdot10^{-12}}
\le C\le
\frac{8|J|}{338745826\cdot10^{-12}} .
$$
同一双界也包围每个 $0<\epsilon\le\rho$ 的 $d(\epsilon)/\epsilon^3$。因此任意正容差都有正下密度的实际起号满足三项近合，固定图中小容差的自然密度已由上式确定。这里让两组输出沿整段曲线互相接近，$J$ 与坐标域的尺度固定。满反馈证书中的两个相位方盒同时向共同输出 $R^\star$ 的见证点缩小，每个方盒的面积随半径平方缩小，单个盒对的乘积体积为四次量。两种事件的约束不同。[原方盒见证](ch39-unity-feedback-common-three-observables.md) · [实际纵坐标的乘积 Haar 极限](https://github.com/the-omega-institute/trureturing-experiments/blob/c1b942e4997cd7ea9bde493a5a48e38ab6bdeec7/experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.md)

每个固定正容差的局部命中集合都有最小起号，也有任意大的起号。等分布没有给出该最小起号的数值或有效上界。$y=0$ 的曲线本身为 Jordan 可测零体积集，落在这段曲线上的离散精确命中只有零密度这一结论。是否存在任何实际参考对精确三项相等仍待判定。

## 相邻编号的全参考域比较

公版点态区间证书在整个共同参考环面上给出
$$
L_a(r_0)-L_b(r_0)\ \ge\ \Delta_0,\qquad
\Delta_0=0.003465391773.
$$
该有号下界适用于两组各自的窗内根，覆盖各自强度为 $1$ 及环面接缝。另一份公版证书保证两组在每个参考相位各存在唯一根，因此上式对每个 $r_0$ 有定义。[共同参考的点态间隔](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md) · [全环面根存在与唯一](https://github.com/the-omega-institute/trureturing-experiments/blob/4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9/experiments/ch39-omega-research/replay/ch39-two-target-reference-existence-domain.md)

排序轻谱随参考双钟连续。可用厄米铅笔的连续性与能量方向严格单调性逐秩夹逼，包括轻层简并处的计重谱。参考阈值连续移动时，阶跃系数在 $L^1$ 中连续。在认证的逆耦合为正的流域内，连续依赖估计使末端规范残差也连续，重合阈值的开启数相加。对任意收敛的参考序列，闭参数窗中根的任一子列极限都是极限参考的根，唯一性使整个根序列收敛。故 $L_b$ 在紧环面上一致连续。[全角排序谱与阈值流](ch39-two-target-reference-existence-domain.md)

任取固定 $0<\epsilon<\Delta_0$。用周数坐标的最大范数诱导环面距离 $d_{\mathbb T^2}$。由一致连续性取 $\beta>0$，使 $d_{\mathbb T^2}(r_0,r_1)<\beta$ 时 $|L_b(r_0)-L_b(r_1)|<\Delta_0-\epsilon$。这给出 $L_a(r_0)-L_b(r_1)>\epsilon$。令 $K=\|\omega\|_\infty/(2\pi)>0$。若相邻起号出现三项近合，则
$$
\beta\le d_{\mathbb T^2}(x_n,x_{n+1})\le K(\gamma_{n+1}-\gamma_n).
$$
相邻高度差非负且望远镜求和为 $\gamma_{N+1}-\gamma_1$。因此这样的起号至多 $K(\gamma_{N+1}-\gamma_1)/\beta=O_\epsilon(N/\log N)$，由黎曼–冯·曼戈尔特计数公式得到全参考域内无条件密度零。

在 RH 下，Littlewood 界与计数反演给 $\gamma_n-g_n=O(1/\log\log n)$，平滑高度满足 $g_{n+1}-g_n=O(1/\log n)$。因此相邻双钟逐项趋近，某个充分大编号以后始终有 $d_{\mathbb T^2}(x_n,x_{n+1})<\beta$。一致尾部排除在这里使用 RH，例外起号的无条件密度零来自上面的总跨度估计。[RH 下的相邻相位估计](ch39-consecutive-zeros-joint-gauge-yukawa.md)

## 复算

短程序使用 Python 3 标准库和精确有理数。提供原满反馈程序的四行证书输出，含原末尾换行。程序首先校验原源码的 SHA-256 为 `39789c62f8059629be26b4721311aeb90190018f940c78b53373f2c8a314ae81`，证书输出为 `0470ca31fecb807319e645620f5beee52e443bfbc84de987a85b2caba090cb34`。随后用输出里的整数包围验证压缩映射、固定砖的覆盖和系数上下界。运行成功输出一行 JSON，其中 `C_bounds_e17` 为 `[17488,18894]`，端点以 $10^{-17}$ 为单位向外舍入。[原证书生成方法](ch39-unity-feedback-common-three-observables.md#复算) · [短复算程序](ch39-dilated-versus-neighbor-three-observable-density.py)

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-dilated-versus-neighbor-three-observable-density.py path/to/cert.jsonl
~~~
