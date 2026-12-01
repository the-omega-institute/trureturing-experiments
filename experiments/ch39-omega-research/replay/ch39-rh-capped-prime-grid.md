# 用 RH 逐号偏差界投影有理素数计数格

固定正有理数 $\varepsilon$。令 $Q=\log T$、$L=\log\log T$，在平滑计数的上升支用 $M(g_n)=n-\tfrac12$ 定义同编号中点。对闭窗 $J_T=\{n:T\le g_n\le2T\}$，把原有理预报 $\widehat H_n$ 投影到以 $g_n$ 为中心、半径 $R=(\pi/2+\varepsilon)/L$ 的区间。用内侧有理端点实现时，对充分大的 $T$，每一枚计重纵坐标 $\gamma_n$ 仍在投影区间内，且

$$
|H_n^*-\gamma_n|\le
\min\left\{|\widehat H_n-\gamma_n|,\frac{\pi+3\varepsilon/2}{L}\right\},
\qquad
\frac1{|J_T|}\sum_{n\in J_T}|H_n^*-\gamma_n|^2\ll Q^{-2}.
$$

$\pi/2$ 是从所用 $S(t)$ 界换算出的领先上界系数，最优性未证。第 39 章四问仍开放。[原计数格均方证明](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-prime-grid-quantile-height.md) · [公开研究图谱](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/README.md)

## 绝对编号、重数与闭窗

令 $\vartheta(t)=\Im\log\Gamma(\tfrac14+it/2)-\tfrac t2\log\pi$，其中对数伽马在右半平面解析并在正实轴取实值。令 $M=1+\vartheta/\pi$，$A(t)=\#\{n:0<\gamma_n\le t\}$。在零点纵坐标之外，辐角原理和连续选取的 $\log\Gamma$ 给出精确的黎曼–冯·曼戈尔特公式  $A=M+S$，$S$ 的辐角从 $2$ 沿 $2+it$ 到 $\tfrac12+it$ 延续。$M$ 的渐近常数为 $7/8$。因此 $A$ 从首枚正纵坐标计数，$g_n$ 解 $\vartheta(g_n)/\pi=n-\tfrac32$。这个半整数相位由绝对编号固定。[CCM，引言及式 (1)](https://arxiv.org/pdf/1309.1526v1) · [DLMF 5.11](https://dlmf.nist.gov/5.11)

取 $\gamma=\gamma_n$，令 $a_-=A(\gamma-)$、$a_+=A(\gamma)$。该高度的总重数为 $a_+-a_-$，对应的编号是 $a_-+1,\ldots,a_+$，所以 $n-\tfrac12\in[a_-+\tfrac12,a_+-\tfrac12]$。两侧分别有 $a_\pm=M(\gamma)+S(\gamma\pm)$。CCM 定理 2 给

$$
|S(t)|\le\frac14\frac{\log t}{\log\log t}
+O\left(\frac{\log t\log\log\log t}{(\log\log t)^2}\right).
$$

从非零点高度分别趋近 $\gamma$，同一连续上界适用于两个单侧值。取两端的最大值即可界住 $|M(\gamma)-(n-\tfrac12)|$。若只用论文在跳点定义的平均 $S(\gamma)$，会漏掉多重跳跃两端。这里通过第 39 章所用的经典 RH 冻结声明 D5/S3/Zeros/GRH.riemannHypothesis 实例化 CCM 定理 2 的 RH 前提。[CCM，定理 2，DOI](https://doi.org/10.1007/s00208-012-0876-z) · [冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

无条件 $S(t)=O(\log t)$ 加上 $M'(t)=\log(t/(2\pi))/(2\pi)+O(t^{-2})$，先把 $J_T$ 的全部真实高度夹在 $(T/2,3T)$。具体地，$A(T/2)<M(T)+1/2$、$A(3T)>M(2T)+1/2$，因为平滑计数差为 $\asymp TQ$。这也覆盖 $g_n=T$、$g_n=2T$ 以及 $\gamma_n$ 穿过窗端的情形。在 $[T/2,3T]$ 上，$M'=(Q+O(1))/(2\pi)$、$\log\log t=L+O(Q^{-1})$。中值定理给出统一界

$$
\sup_{n\in J_T}|\gamma_n-g_n|
\le \frac{\pi}{2L}+O\left(\frac{\log L}{L^2}+\frac{1}{QL}\right).
\tag{1}
$$

取 $T$ 充分大，使右侧至多 $(\pi/2+\varepsilon/2)/L$。按 $g_n$ 选号，分母为 $|J_T|=TQ/(2\pi)+O(T)$。

## 有理端点和终止

对有理 $T\ge32$，取 $B=\operatorname{bitlength}(\lceil T\rceil)$、$a=T/2$、$b=3T$、$m=\lceil(b-a)B\rceil$、$\Delta=(b-a)/m$。对 $t_j=a+j\Delta$、$0\le j<m$，计算

$$
F(t_j)=M(t_j)-\frac1\pi\sum_{\substack{p\ {\rm prime}\\p^{1000}\le T\ {\rm or}\ p\le5}}
\frac{\sin(t_j\log p)}{\sqrt p}.
$$

素数集由整数判断生成。认证球的半径小于 $2^{-30}$ 时取精确有理中点 $z_j$，设 $q_j=\lfloor 2^{20}z_j+1/2\rfloor$、$C_j=\lfloor q_j/2^{20}+1/2\rfloor$。两次取整对有理中点和精细有理码各自按半整数向上处理。一般格球的宽度足以认证下述误差；要认证真值的唯一细码，还须验证整个缩放球 $2^{20}F(t_j)+1/2$ 严格落入同一整数开区间 $(q_j,q_j+1)$。$|C_j-F(t_j)|\le1/2+2^{-21}+2^{-30}<1$。停止条件只涉及球宽，即便真实函数值恰在半整数或细网格中点也会终止。用 $\widehat H_n=a+\Delta\#\{j:C_j<n\}$ 预报，严格小于号保持绝对编号与重复码的含义。$\widehat H_n$ 非降，不要求原格表非降。[原有理协议和格码摘要](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-rational-prime-grid-height-block.md)

对 $z=1/4+it/2$，DLMF 5.11(ii) 的首个省略项界给 $|\psi(z)-\log z+1/(2z)|\le (2\sqrt2)/(12|z|^2)$。由 $|\Re\log z-\log(t/2)|\le1/(8t^2)$ 和 $|\Re(1/(2z))|\le1/(2t^2)$，得 $|\vartheta'(t)-\tfrac12\log(t/(2\pi))|\le1/t^2$，特别是 $t\ge10$ 时严格上升。以 $a,b$ 严格包住 $g_n$ 后，尝试认证两个内侧三等分点的严格符号。至多一点命中等号，故加精度总能缩短包围。脚本先用 128 位检查初始括号；只有两端符号均获认证才进入按需提高精度的三分步骤。初始检查失败会报错，尤其当某端与根过近时。它另行标出是否已认证整个 $g_n$ 包围都位于闭窗内。窗端恰为等号时，这个有限判据可留为未认证，式 (1) 的证明覆盖等号。[DLMF 5.11.2 及 §5.11(ii)](https://dlmf.nist.gov/5.11#ii)

取 $\delta=\min(1/(8B^2),\varepsilon/(16B))$。分别用宽至多 $\delta$ 的有理区间 $[g^-,g^+]$、$[R^-,R^+]$ 包围 $g_n$、$R$，令

$$
\ell_n=g^+-R^-,\qquad u_n=g^-+R^-,
\qquad H_n^*=\max(\ell_n,\min(u_n,\widehat H_n)).
$$

每端向内移动至多 $2\delta<\varepsilon/(2L)$，所以式 (1) 保证 $\gamma_n\in[\ell_n,u_n]$。有理投影与理想投影相差至多 $2\delta$，该数值界无条件。当目标在投影区间内，截断点处于输入与目标之间，故逐项有

$$
|\widehat H_n-\gamma_n|^2\ge
|H_n^*-\gamma_n|^2+|\widehat H_n-H_n^*|^2.
\tag{2}
$$

又 $|H_n^*-g_n|\le R$，与式 (1) 相加得到最大误差界。对式 (2) 求和直接继承原网格的无条件均方。这个继承用 RH 保证逐号包含，原网格证明使用无条件的计数和矩估计。[原网格证明，式 (1) 与 (9)](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-prime-grid-quantile-height.md)

对任意有限输入，令 $d_n=\operatorname{dist}(\gamma_n,[\ell_n,u_n])$。投影的 $1$-Lipschitz 性给出 $|H_n^*-\gamma_n|\le|\widehat H_n-\gamma_n|+d_n$，区间长度也给出 $|H_n^*-\gamma_n|\le u_n-\ell_n+d_n$。若有有限包含证书，便可代入 $d_n=0$。

## 有限高度可用的界

CCM 的渐近推论未给出可直接代入的 $\varepsilon$ 起算高度。有限编号可另用 Simonič 的显式 RH 界 $D(t)=(24/25)\log t/\log\log t$，适用于 $t\ge2\pi$。在 $t>2\pi$ 的跳点可从两侧取极限，在 $2\pi$ 仅从有效域右侧取极限。如果有理 $\ell,u>2\pi$ 满足 $M(\ell)+D(\ell)<n$、$M(u)-D(u)>n-1$，整数计数就认证了 $\gamma_n\in(\ell,u]$。脚本对所选投影端点做这两项检查。同法可认证更宽端点。Hasanalizade、Shen、Wong 的推论 1.2 给出无条件替代，将 $M(t)$ 换成 $\tfrac t{2\pi}\log(t/(2\pi e))$，将 $D(t)$ 换成 $0.1038\log t+0.2573\log\log t+9.3675$，适用于 $t\ge e$。有独立认证且绝对编号一致的有限高度包围时，也可在预报冻结后验证包含关系。本次算例只算显式 $S$ 界和预测，未读取实际高度或真标签。[Simonič，推论 1](https://arxiv.org/pdf/2010.13307v2) · [Hasanalizade、Shen、Wong，推论 1.2](https://arxiv.org/pdf/2107.06506v1)

## 相邻编号的规范根与汤川判定

固定模型和参考参数。令 $x(t)=\omega t/(2\pi)\bmod\mathbb Z^2$、$\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，其中 $\theta_j=\arccos(1-j/1734)$。环面用坐标圆周的最大距离，$V=\|\omega\|_\infty/(2\pi)$。规范事件可取指定闭高能窗有唯一两圈交点。联合事件再要求原零动量汤川读数 $J>0.49196$。若要同时输出两项判定，可用两条事件边界的并集。两个公开相位盒已认证有根及严格汤川下界。[全环面事件及边界](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-global-gauge-yukawa-natural-density.md) · [联合整盒证书](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-joint-gauge-yukawa-rh-density.md)

对 $n,n+k\in J_T$，用全部已认证端点构成 $I=[\min_{0\le j\le k}\ell_{n+j},\max_{0\le j\le k}u_{n+j}]$。若能认证整个 $x(I)$ 的事件标签相同，就输出这个共同标签，否则留为未决。阳性可用整盒的存在、全窗唯一性及严格汤川下界，阴性用相应事件失败的整区证明。取 $I$ 内有理参考点 $z$，另一个充分条件是 $x(z)$ 标签已认证且

$$
\operatorname{dist}(x(z),\partial E)>V\max_{t\in I}|t-z|.
$$

严格不等式保护闭包络端点。所有相位沿一条避开边界的连续路径，故标签恒定。这里 RH 通过式 (1) 把每个真实输入放入各自端点之间。若另有有限包含证书，同一规则可直接使用。

对任意 $k=o(Q)$，$g_{n+k}-g_n=O(k/Q)$，故整段离 $g_n$ 至多 $O(k/Q)+R=o(1)$，在起点上一致。边界余量够大的起点可用一次整区证明。已有连续窗工作给平滑和实际高度的留盒律。这里给出有理投影输出与实际输入共用的逐窗判定。原有理格若也落在 $I$ 内，可用同一证书，否则须扩张包络或使用下文的经验界。即使高度误差下降，一对相位仍有可能分处标签边界两侧。[既有相邻窗结果](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-consecutive-zeros-joint-gauge-yukawa.md)

## 饱和尺度、有理格的尾部与 Haar 平均

当原格输入低于下端点或高于上端点，投影值在该端点饱和。端点随 $n$ 走，故饱和约束每一枚的绝对偏移，邻号增量的绝对值上界是 $g_{n+1}-g_n+2R$。投影输出也可落在原等距格之外。以当地整数 Gram 间距 $(2\pi/Q)(1+O(1/Q))$ 计，半径约为 $(\tfrac14+\varepsilon/(2\pi))Q/L$ 个间隔。公开的有界 Gram 尺度结果约束为固定常数个间隔。由反三角不等式，该尺度的任意修正均保留原平滑预测的均方首项 $2\log\log N/(\log N)^2$。此处允许随高度增加的间隔数，再对已有低均方的素数格只截断尾部。平滑中点和绝对编号沿用已有定义。[已有有界 Gram 尺度研究](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-gram-scale-height-variance.md)

记 $\langle f\rangle=|J_T|^{-1}\sum_{n\in J_T}f_n$。要估计饱和频率，令 $B_0(t)=\lfloor M(t)+1/2\rfloor$，$\widehat A$ 为将格码 $C_j$ 增排后逐格赋值的右连续计数。对 $Z=A$ 或 $\widehat A$，相应高度 $z_n=\gamma_n$ 或 $\widehat H_n$ 都在 $[a,b]$ 内。将 $6|t-g_n|^5$ 在 $g_n,z_n$ 之间积分。对 $t\in[a,b)$，跨号集合为 $J_T\cap(\min(Z(t),B_0(t)),\max(Z(t),B_0(t))]$。积分端点的取值不影响结果。若 $r=|Z(t)-B_0(t)|\ge1$，跨号至多 $r$ 枚，每枚的平滑计数差至多 $r+1$，故 $|t-g_n|\ll(r+1)/Q$。于是

$$
\sum_{n\in J_T}|z_n-g_n|^6
\ll Q^{-5}\int_a^b |Z(t)-B_0(t)|^6\,dt .
\tag{3}
$$

对 $A$，$\int_a^b|S|^6\ll T(1+L)^3$ 来自 Selberg 型近似。Simonič、Trudgian、Turnage-Butterbaugh 的定理 5 式 (16) 取矩阶 $k=3$ 与固定参数 $\xi=1/88$，素数截点为 $U^{1/88}$，残差六次矩为 $O(U)$，引理 1 无条件供应零点密度前提。在 $U=T/2,T,2T$ 上使用此式即可覆盖。素数和的六次矩由展开立方、唯一分解及 $|\log(i/j)|\ge X^{-3}$ 对频率 $i\ne j\le X^3$ 得到 $O((T+X^6)(\sum_{p\le X}1/p)^3)$。上式的素数截点为 $X=U^{1/88}$，预测的素数截点为 $Y=\max(5,T^{1/1000})$，二者的六次幂均为 $o(T)$。对 $\widehat A$，同法有 $\int|F-B_0|^6\ll T(1+L)^3$。求导后系数平方和为 $\sum_{p\le X}(\log p)^2/p\ll Q^2$，所以 $\int|F'|^6\ll TQ^6$。逐格 Hölder 将左端常值化误差的六次矩界为 $\Delta^6\int|F'|^6$，取整另加有界偏差。将格值单调重排会减小对非降 $B_0$ 的六次矩代价。具体地，交换两个逆序格的值，对两个格上按同一相对位置配对的 $B_0$ 值应用凸代价 $|x-y|^6$ 的四点不等式，然后对格内位置积分。[Selberg 型矩，v1 定理 5 与引理 1](https://arxiv.org/pdf/2010.10675v1) · [原计数重排和逐格估计](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-prime-grid-quantile-height.md)

式 (3) 给出两个无条件六次矩 $\langle|z_n-g_n|^6\rangle\ll L^3/Q^6$。在足够高的窗里，发生截断要求 $|\widehat H_n-g_n|\ge R-2\delta\gg 1/L$，且 $H_n^*$ 处于 $\widehat H_n$ 与 $g_n$ 之间。所以

$$
\begin{aligned}
\langle\mathbf1_{\{H_n^*\ne\widehat H_n\}}\rangle
&\ll_{\varepsilon} L^9/Q^6,\\
\langle|H_n^*-\widehat H_n|^q\rangle
&\ll_{\varepsilon,q} L^{9-q}/Q^6\qquad(0<q\le6).
\end{aligned}
\tag{4}
$$

任何固定标签受投影改变的比例至多为第一条界，长度 $k+1$ 的标签串改变比例至多再乘 $k+1$，均无条件。由三角不等式和原网格均方，式 (4) 也给出投影后无条件的渐近均方 $O(Q^{-2})$。RH 支持的是式 (1)、式 (2) 的逐号契约，以及依靠式 (1) 的整窗证书。

对于边界由有限条可求长弧与有限点覆盖的固定事件 $E$，可定量界住高置信边界管。这个几何前提来自原模型的全局次解析性，也适用于两个已证相位盒。对 $\gamma,\widehat H$ 两列分别在 $n,n+k$ 处要求 $|z_j-g_j|\le s$。六次矩给不合格起点比例 $O(L^3/(Q^6s^6))$。两列本身非降，$H^*$ 逐点介于 $\widehat H$ 和 $g$ 之间，于是其余起点的各列整段高度均在 $[g_n-s,g_{n+k}+s]$。平滑钟落入半径 $\eta$ 的边界管的比例为 $O_E(\eta+1/Q)$，证明见下段。因此四列整段的标签有分歧或其中任一点距边界至多 $\eta$ 的起点比例至多

$$
O_E\left(\eta+Q^{-1}+k/Q+s+\frac{L^3}{Q^6s^6}\right).
\tag{5}
$$

取 $s=L^{3/7}/Q^{6/7}$。比例相对于 $n,n+k\in J_T$，其中 $k=o(Q)$。这是闭窗中的确定性例外比例，也可解释为均匀抽取起点的失败概率上界。无需各编号独立。逐号可证标签仍由上一节的包含证明给出。有限样本的数值置信度需要有效常数。

由 $\psi^{\prime}(z)=\sum_{m\ge0}(z+m)^{-2}$ 在 $z=1/4+it/2$ 处的虚部为负，得 $\vartheta^{\prime\prime}(t)=-\Im\psi^{\prime}(z)/4>0$。故上升支的同编号平滑间距递减。平滑钟的低频界可用原壳的三个虚二次平方类复查。$d(3468-d)$ 对 $d=244,724,804$ 的无平方因子部分分别为 $2\cdot13\cdot31\cdot61,\ 2\cdot7\cdot181,\ 2\cdot3\cdot37\cdot67$。各有独占素因子，故复合域的三个符号可独立翻转。$\alpha_d=e^{i\theta_d}$ 不能是单位根，因为 $\alpha_d+\alpha_d^{-1}=2-d/867$ 是非整数有理数。若 $0\ne v\in\mathbb Z^2$、$\|v\|_\infty\le H$，设 $\lambda=v\cdot\omega$。若 $e^{i\lambda}=1$，分别翻转 724 和 804 再相除，会推出 $\alpha_{724}^{2v_1}=\alpha_{804}^{2v_2}=1$。因此 $e^{i\lambda}\ne1$。乘 $1734^{4H}$ 清分母并取域范数，得到 $|\lambda|\ge2^{-7}1734^{-32H}$。在 $H=\lfloor Q/1024\rfloor$ 的频带内，平滑步长单调下降、$|\lambda(g_{n+1}-g_n)|<\pi$。对相邻指数作差后分部求和，$1/(e^{i\lambda(g_{n+1}-g_n)}-1)$ 的总变差及端点均为 $O(Q/|\lambda|)$，故归一非零谐波和为 $O(T^{-3/4})$。用峰值为一的两个平移 Fejér 核之积优控边长 $\asymp\eta$ 的小方盒，取带宽 $\asymp1/\eta$，每盒经验质量 $\ll\eta^2+T^{-3/4}$。边界管可用 $O_E(1/\eta)$ 盒覆盖。在 $\eta$ 大于固定倍数 $1/Q$ 时得到 $O_E(\eta)$，更窄的管扩到该最小尺度即可。[原壳钟的低频估计](https://github.com/the-omega-institute/trureturing-experiments/blob/746bc534fbfa5ff9480897b55752000da4ff966f/experiments/ch39-omega-research/replay/ch39-joint-phase-disagreement-rate.md)

对同一事件，把 $1_E$ 与归一化的 Fejér 核平方之二维乘积卷积，令带宽为 $H$ 的固定比例且落入已控频带。一维核界为 $O(H(1+H\|x\|)^{-4})$，因此期望位移 $O(1/H)$。卷积改变平滑样本平均的量至多各平移位移所对应的经验边界管质量，经积分为 $O_E(1/Q)$。有限的 $O(H^2)$ 个非零谐波总误差为 $O(H^2T^{-3/4})$，常数项为 $E$ 的 Haar 面积。应用 (5)，实际高度、原网格和投影后网格的单点通过率及 $k=o(Q)$ 的全窗通过率，均收敛到同一 Haar 面积，误差为 $O_E(k/Q+L^{3/7}/Q^{6/7})$。任意连续环面观测的共同 Haar 平均由固定频率消失及六次矩给出。Lipschitz 观测的投影前后平均差另由 (4) 界为 $O_\varepsilon(L^8/Q^6)$ 乘其 Lipschitz 常数。这里的统计结论使用固定壳钟及相应边界几何，无需 RH、单重性或 GUE。此处 Haar 是双角环面的归一测度，其他群上的推前分布取决于另行给定的映射。

## 不读真实标签的复算

在本目录用 Python 和 python-flint 0.9.0（FLINT 3.6.0）运行。程序独立重算计数格和投影，给出有理端点、绝对编号、格码摘要及有限包含证书。合成算例覆盖重数、两端截断、绝对整数阈值、半整数及三分点刚好命中根。模型的整盒物理证书见引文。

~~~sh
python3 -B ch39-rh-capped-prime-grid.py --self-test
python3 -B ch39-rh-capped-prime-grid.py --T 100 --epsilon 1/10000 --indices 41 41
python3 -B ch39-rh-capped-prime-grid.py --T 128 --epsilon 9 --indices 46 48
python3 -B ch39-rh-capped-prime-grid.py --T 32768 --epsilon 1/8 --indices 39425 39425
~~~

第一条核验 73125 个合成投影实例。第二条在闭窗内将 $\widehat H_{41}=124$ 向上投影到约 $124.060989226$，小半径的有限包含检查未通过。第三条的三个投影区间均通过 Simonič 界的有限检查。另用 mpmath 64 位十进制精度独立对拍 $T=100,128,257/2$ 的格码、平滑根包围及有理投影。第四条重算 1310720 行的整数格，计数 ASCII 摘要 0f5400462e8074164cda669ed14789766413843ccf13eb8c0eefa653e24cc311 与已公开摘要一致。此时 $\widehat H_{39425}=H^*_{39425}=262145/8$，有限包含检查未通过，故这一行只验证计算协议。第五批使用同一计数格，有限标签由已认证的实际高度与模型判官给出。CCM 的渐近式在本报告中没有可对第五批代入的起算值。核对的 CCM v1 PDF 的 SHA-256 为 6ad94674038e6a619ec1eaebecf83672374d56de8370a970797d7f47a77f8c16，Selberg 型矩论文 v1 PDF 为 aa78ceb922a96a0a75c87ee1739369cfae3931aef381609fcc681e2d4ce4aad7。[复算脚本](ch39-rh-capped-prime-grid.py)
