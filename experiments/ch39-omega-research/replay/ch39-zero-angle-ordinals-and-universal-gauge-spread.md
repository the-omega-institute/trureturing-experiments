# 低角窗的实际正零点与固定尺度逆耦合极差

沿用原 1 TeV 中心输入、$M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}$、$\mu_*=6.6994323374144089\ldots\times10^{14}\,\mathrm{GeV}$、自旋 $0011$ 和五座带荷 Dirac 塔的有限固有时一圈处方。令 $d$ 为两钟差的最短有号提升，以周为单位。对任意满足源文光滑、物理自对偶、保联络且保行列式 $C_5$ 等变条件的荷三 $SU(2)$ 味联络，闭窗 $|d|\le1/1000$ 内三支逆耦合的极差 $\Delta$ 满足

$$
|\Delta-\Delta_0|<9.83\times10^{-47},\qquad
\Delta_0=4.84560008372453978785814656069\ldots .
$$

$\Delta_0$ 是在同一 $\mu_*$ 处只跑标准模型所得的极差。界与首钟 $u$ 无关。按重数编号的前 754 枚实际正零点中，恰有第 **237、315、483、754** 枚落入此窗。各编号自身的首钟给出稳定相邻步对 Serre 丛及光滑荷三自对偶联络，五个扭转各有手征核 $(3,0)$。其固定尺度逆耦合极差均大于 $4.8456$。[书库 #5520][book-pr] · [固定尺度与相邻步对][fixed] · [复算程序][replay]

## 1. 整窗谱隙

周期坐标为 $\mathbb R^4/\mathbb Z^4$，逆度量 $G_0^{-1}=I+\mathbf1\mathbf1^\mathsf T$。令 $e=(0,0,1,-1)$、$h=e/2$。自旋角色 $(0,0,1/2,1/2)\equiv h\pmod{\mathbb Z^4}$。按 $Q,U,D,L,E$ 排列的整数荷是 $q_r=(1,-4,2,-3,6)$，总角色为 $\theta_r=h+q_r d e$。当 $d=0$ 时五塔都用 $h$。在零角窗的有号提升下，$\|\theta_r-h\|_{G_0^{-1}}\le6\sqrt2/1000$。[自旋、角色与谱计数][fixed]

在 $h$ 处，将秩二味 Laplacian 的单位最低本征截面用 $R^2$ 旋转。配对的内积与外积给出角色 $(R^2)^*h\pm h$ 的两条标量线。各有四个半整数五步值，且有和为零的最短提升，因此归一化平方隙均为 1。设味基态的归一化平方质量为 $s$，源文 Gram 范数及梯度界给 $2\le B^2+4s$，其中 $B$ 是在体积概率测度下单位截面的点态范数上确界。Kato 给 $B^2\le e^{3s}\Theta(3)$，其中

$$
\Theta(T)=\sum_{n\in\mathbb Z^4}e^{-T(|n|^2+(\sum_i n_i)^2)}.
$$

Arb 检查 $e^{0.36}\Theta(3)+0.48<1.985$，故 $s>0.12$。这一步只用旋转、标量角色和热核。在同一联络上换角色，归一化协变导数 $\nabla/(2\pi)$ 只差一个范数为 $\|\delta\|_{G_0^{-1}}$ 的有界乘子。奇异值的 min–max 界逐层给

$$
s_k(\theta_r)>g:=\big(\sqrt{0.12}-6\sqrt2/1000\big)^2
=0.1141932246173203725643\ldots .
$$

自对偶性使负手征平方中的曲率 Clifford 项为零，负手征平方有两份味 Laplacian，故此界覆盖每个 Dirac 层的谱及重数。味基本与对偶由平行交替张量作酉线性识别，外部角色照场表各取一次。荷三排除负手征平行截面，指标给出三个正手征零模。正平方谱在两手征间配对，每个负手征正本征态计一个 Dirac 层。色和弱简并另计在群迹系数中。[Gram 与热迹 §§1–2][mass] · [谱单位、对偶味和指标][fixed]

## 2. 完整塔的有限曝光量

在周期一的坐标中 $s=m^2/M_{\rm KK}^2=\lambda/(4\pi^2)$。取 $\mu_0=10^3\,\mathrm{GeV}$ 和 $L_*=\log(\mu_*/\mu_0)$。物理固有时乘 $M_{\rm KK}^2$ 后的两端为 $a=(M_{\rm KK}/\mu_*)^2>891$、$b=(M_{\rm KK}/\mu_0)^2=4\times10^{26}$。每塔曝光量为 $W_r=\tfrac12\int_a^b K_r(\tau)\,d\tau/\tau$。秩四热核支配给 $K_r(5)\le4\Theta(5)<4.1$。复算枚举 $\max_i|n_i|\le8$ 的动量壳并以几何级数控制外壳。由正性可把有限积分的上端延拓至无穷来界定曝光量，因此

$$
0\le W_r<R:=\frac{4.1e^{-(891-5)g}}{2\cdot891g}
=2.3142275151110550723\ldots\times10^{-46}.
$$

以 $A_i=4\pi/g_i^2$ 且 $g_1=\sqrt{5/3}\,g_Y$ 定义三支逆耦合。每个 $B_{r,i}=4T_i(r)/3\ge0$，列和 $\sum_r B_{r,i}=8/3$。因此 $A_i=A_i^{\rm SM}-C_i$，其中 $C_i=\sum_r B_{r,i}W_r/(2\pi)\in[0,M)$ 且 $M=(8/3)R/(2\pi)<9.83\times10^{-47}$。每对逆耦合之差只改动 $C_i-C_j\in(-M,M)$，取最大成对差即得极差误差 $|\Delta-\Delta_0|<M$。在 $d=0$ 处，五塔曝光量完全相同，列和相等给出已公开的精确式 $\Delta=\Delta_0$。上式量化了从该等式延伸到有限闭窗的误差。[场表、群迹与积分归一化][window] · [零角等式与倍高窗渐近 §3][dyadic]

程序用精确给定的 $g(\mu_0)=(0.467453,0.63811,1.0583)$ 重算 $A_i^0=4\pi/g_i(\mu_0)^2$ 与标准模型一圈系数 $b_i^{\rm SM}=(41/10,-19/6,-7)$。按源固定尺度的两个差式消元，得到 $W_*=14.2714702736841574115\ldots$ 和 $L_*$。直接计算 $A_i^{\rm SM}=A_i^0-b_i^{\rm SM}L_* /(2\pi)$ 得 $A_2^{\rm SM}>A_3^{\rm SM}>A_1^{\rm SM}>0$，且三支在加塔后仍正并保持这一顺序。用固定尺度交点方程，标准模型极差也等于 $(B_{o,2}-B_{o,1})W_* /(2\pi)=(32/15)W_* /(2\pi)$，其中 $B_o$ 是 $Q,L$ 两塔权重和。[固定尺度消元 §4][fixed]

## 3. 编号、角窗和稳定性

令 $\vartheta_D=\arccos(1-D/1734)$。首钟是 $u_n=\gamma_n(\vartheta_{724}-\vartheta_{244})/(2\pi)\bmod1$，而 $d_n$ 是 $-\gamma_n(\vartheta_{804}-\vartheta_{724})/(2\pi)\bmod1$ 在 $[-1/2,1/2)$ 中的代表。这里 $\gamma_n$ 按全部正非平凡零点的纵坐标、含重数排序。脚本以单线程 192 位 python-flint 求各 $\gamma_n$ 的球，并在 $\gamma_n\pm2^{-30}$ 处求 $N(T)$，逐枚核对两端计数恰为 $n-1,n$ 且相邻隔离区间互不重叠。所有计数点低于 Platt–Trudgian 验证的 $3\times10^{12}$ 有限高度，因而无需全高度 RH。对每个角球，程序要求整个球严格在窗内或严格在窗外。前 754 枚均判定，闭窗两条边界在此前缀无命中。[Platt–Trudgian 定理 1][pt] · [复算程序][replay]

| 号 | $\gamma_n$ 约值 | $u_n$ 约值 | $d_n$ 约值（周） | 五张归一化 theta 模长共同严格下界 |
| ---: | ---: | ---: | ---: | ---: |
| 237 | 451.403308445389 | 0.607102471896 | $+0.0000217733990166$ | 0.1549 |
| 315 | 564.160879110786 | 0.002761490590 | $+0.000853581434875$ | 0.0043 |
| 483 | 790.059092364120 | 0.819204841534 | $-0.000877282154302$ | 0.2262 |
| 754 | 1128.430224613893 | 0.012637185999 | $+0.000746019698038$ | 0.0198 |

令 $w_i=v_i+v_{i+1}$。所有 $w_i-w_j$ 为本原整向量，$0<u_n<1$ 时五点互异。对 $P_n=u_n w_1=(u_n,u_n,0,0)$，在标记周期矩阵用 $R$ 不变特征 $(2\alpha;2\beta)=(1,1;1,0)$ 检查主极化的 1 级 theta。移位用 $P_n-j(4,3,2,1)/5$ 对应除子 $\Theta_j=\Theta_0+j(4,3,2,1)/5$。程序沿用辛坐标 $(p_1,p_2,q_1,q_2)=(x_1,x_2,x_3-x_4,x_4)$ 和带尾误差的归一化 theta。缩回基本域时去掉的因子处处非零。五张除子各自 $R$ 不变，检查轨道第一点就覆盖全轨道。按相邻步对稳定判据，四个轨道都给稳定丛，进而各自给源文物理取向下的荷三自对偶联络及上文的 $(3,0)$ 核。[稳定判据 §1][fixed] · [标记周期矩阵与 theta 复算][theta]

## 4. 真空势所需的输入与复算

公开的相对势比较从一个精确半周交点出发，在那个联络上改 Wilson 角至零。其定量结论使用半周交点方程给出的角色零轻谱。这里的低角极差只用 $[a,b]$ 上的热迹。要判定第 237 枚在其自身联络上的相对真空势，需要该联络的角色相关热迹积分，或足以控制全固有时加权差的谱或绕行界。把这种比较用于从同一主作用选择半周，还需要决定总 Wilson 势的额外项及其系数。本结果的几何部分沿用公开的书面证明，有限不等式和编号由 Arb 认证。[固定交点的费米子相对势][energy] · [半周的四维二阶变分][hessian]

在公开复算包的解压目录用 Python 3.12.13 和 python-flint 0.9.0 执行。脚本先检查引用的公开源文件 SHA-256。带优化选项运行会以非零状态退出。

~~~sh
python3 -B ch39-zero-angle-ordinals-and-universal-gauge-spread.py
~~~

从公开包解压复算退出 0，标准错误为空。标准输出含末行换行共 2116 字节，SHA-256 为 `9cc597f9f0f308648a6a6a932cd604014ca4ec6d684a630a64483aa978fd806e`。带 `-O` 复算退出 1。[公开复算包][archive]

[archive]: ../ch39-omega-math-replay.zip
[book-pr]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[pt]: https://arxiv.org/html/2004.09765v1#Thmthm1
[fixed]: ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[mass]: ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.md
[window]: ch39-uniform-collision-gauge-window-on-interior.md
[theta]: ch39-cyclic-serre-explicit-first-zero-theta.py
[energy]: ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[hessian]: ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[dyadic]: ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md#3-零角的规范极差
[replay]: ch39-zero-angle-ordinals-and-universal-gauge-spread.py
