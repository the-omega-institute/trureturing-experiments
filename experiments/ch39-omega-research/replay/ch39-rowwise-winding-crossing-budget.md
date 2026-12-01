# 同编号逐行选择绕数时的 Wilson 异常比例

**书面推导（无条件，固定十三塔模型）。** 令 $\gamma_n$ 为全临界带中按高度及解析重数排列的正零点纵坐标。平滑高度 $g_n$ 取 $B(t)=1+\vartheta(t)/\pi$ 上升支的 $B(g_n)=n-\tfrac12$，其中 $\vartheta$ 是黎曼–西格尔相位。取原双钟 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$，$\theta_d=\arccos(1-d/1734)$，以 $v=\omega/(2\pi)$ 将弧度换成周。固定原十三塔、$13^4$ 周期格、闭合五链、单位色链和 Wilson 质量 $139/40$。参考角只进入该模型的规范计算，磁端的变量是目标双角。[原共同绕数问题（公开提交 73c74d0f）](https://github.com/the-omega-institute/trureturing-experiments/blob/73c74d0f/experiments/ch39-omega-research/replay/ch39-moving-winding-smooth-zeros.md) · [原完整核与 Schur 块](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

设 $S(z)=G^{-1}+K(z)$ 是 $1036$ 阶 Hermitian Schur 块，$F(z)=n_-(S(z))-518$ 在可逆域给完整磁核的净指数。固定有限倍角集 $J\subset\mathbb Z$，令 $R(z)=(F(kz))_{k\in J}$。对有限编号集合 $I$ 和实数 $M\ge0$，记

$$
e_I(M)=\frac{1}{|I|}\#\{n\in I:\exists h\in\mathbb Z,\ |h|\le M,\
R(hvg_n)\text{ 或 }R(hv\gamma_n)\text{ 有奇异分量，或两向量不同}\}.
$$

以下取 $I$ 非空。存在固定常数 $C_J$，使 $I=\{n:T\le\gamma_n\le2T\}$ 在充分大的 $T$ 上、每个 $M\ge1$ 都满足

$$
e_I(M)\le
\min\left\{1,\ C_J\left[
\frac{M^2}{\log T}
+\left(\frac{M^4\log\log T}{(\log T)^2}\right)^{1/3}
\right]\right\}. \tag{1}
$$

对于完整编号前缀 $I=\{1,\dots,N\}$，同一式以 $N$ 代替 $T$ 成立，可以调整固定常数。因而在 $M=o(\sqrt{\log N}/(\log\log N)^{1/4})$ 时，前缀内逐行异常比例趋零。每一行都可以在检查整批数据和所有倍角后独立选择 $h_n$。允许任意负绕数和零绕数。书中第 39 章原四问仍开放。

## 任意高度区间的奇异根数

令 $f(t)=\det S(vt)$。每条改边的整数地址 $(p,q)$ 在 $S$ 中只贡献常数项与 $e^{\pm i(p\omega_1+q\omega_2)t}$ 的项。每个行列式项从每个标量行恰取一个元素。在改边站 $u$ 上，令 $p_u=\max_{e\ni u}|p_e|$、$q_u=\max_{e\ni u}|q_e|$，站内有四个自旋行。于是展开得到

$$
f(t)=\sum_{\substack{|p|\le A\\|q|\le B_0}} c_{p,q}e^{i(p\omega_1+q\omega_2)t},
\qquad
A=4\sum_u p_u,\quad B_0=4\sum_u q_u.
$$

频率撞合时先合并，系数为零的频率可去掉。设 $D=(2A+1)(2B_0+1)$，取 $\Lambda\ge\max(1,A|\omega_1|+B_0|\omega_2|)$。则实际不同频率至多 $D$，绝对频率至多 $\Lambda$。不同频率的指数函数线性独立，因为在零处取各阶导数得到 Vandermonde 矩阵。实高度上 $f$ 为实值，故非零频率成共轭对。原点 $K(0)=0$，固定 $G^{-1}$ 可逆，所以 $f(0)\ne0$。这些界可用 425 条原改边验证。[改边地址与原点合同](ch39-free-torus-magnetic-cover.md#重放)

在任意长不超过 $1/\Lambda$ 的闭区间上，$f$ 的实根按解析重数计至多 $D-1$。对一对频率 $\pm\lambda$，取 $u(t)=\cos(\lambda(t-c))>0$，其中 $c$ 是区间中点。有

$$
(\partial_t^2+\lambda^2)w=u^{-1}\bigl(u^2(w/u)'\bigr)' .
$$

乘除严格正函数保存实根及其重数。广义 Rolle 定理给出每求一次导数至少保留原根数减一，重复根在同点保留降低一的重数，相邻异根之间至少新增一根。若常频存在，依次以 $\partial_t^2+\lambda^2$ 消去全部共轭对，最后留下非零常数。若常频缺席，留下一对频率，依次消去其余频率，最后的非零正弦型函数在这段至多有一个简单根。各次运算都保留最后一项的非零系数，因为不同正频率的平方不同。若有 $s$ 对，第一种给最多 $2s$ 根，第二种给最多 $2(s-1)+1$ 根，均比实际频率数少一。对任意长 $L$ 的闭区间 $H$，覆盖成至多 $\lfloor\Lambda L\rfloor+1$ 个这样的闭区间。公共端点重复计只会增大上界。退化闭区间也被一个短闭区间覆盖。

记 $m=\lfloor M\rfloor$，$P=\{|k|h:k\in J\setminus\{0\},\,1\le h\le m\}$，令 $\mathcal Z_P=\{t:f(dt)=0\text{ 对某个 }d\in P\}$。原核在双角同时反号时以反酉变换保持谱，故同一 $|kh|$ 只需计算一次。$h=0$ 或 $k=0$ 恒读可逆自由核。令 $\rho=D-1$。任意长 $L$ 的闭区间 $H$ 满足

$$
\#(\mathcal Z_P\cap H)\le
\rho\sum_{d\in P}(1+\lfloor\Lambda d L\rfloor)
\le\rho\left(|P|+\Lambda L\sum_{d\in P}d\right). \tag{2}
$$

并集按不同高度计。多个倍角共用一个根或一个根有较高重数，均由右端覆盖。$|P|\le m\,|\{|k|:k\in J,\ k\ne0\}|$，且 $\sum_{d\in P}d\le \tfrac12 m(m+1)\sum_{a\in\{|k|:k\in J,\ k\ne0\}}a$。空集合 $P$ 直接给异常数零。[原核的反号对称](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

## 高度邻域的逐行并集

令 $I$ 的每行至少一个高度端点位于同一个闭区间 $[a,b]$。取 $\eta>0$，长位移行满足 $|\gamma_n-g_n|>\eta$，其数至多 $\eta^{-2}V_I$，其中 $V_I=\sum_{n\in I}|\gamma_n-g_n|^2$。可用确数替代这项。其余行的高度闭线段位于 $H=[a-\eta,b+\eta]$。若端点有奇异分量，该闭线段含有对应的奇异端点。若可逆端点的向量不同，则某一分量的惯性沿线改变，由 Hermitian 谱的连续性，该闭线段中至少有一个对应根。长位移阈值取严格大于，等于 $\eta$ 的行仍保留在闭邻域内。于是短位移异常行的 $g_n$ 落在某个 $\tau\in\mathcal Z_P\cap H$ 的闭区间 $[\tau-\eta,\tau+\eta]$ 里。只用其存在性就能上界端点异常，中间越过后返回同一惯性的行也可能进入这项。

在 $[g_1,\max(g_1,b+2\eta)]$ 上取 $L_B$ 为 $B'$ 的上界。对任意上述闭邻域内的平滑行，最大与最小编号之差至多 $2\eta L_B$，因为平滑计数值彼此相差整数。因此每个闭邻域至多容纳 $1+\lfloor2\eta L_B\rfloor$ 行。连同 (2)，任意有限 $I$ 满足

$$
e_I(M)\le \min\!\left\{1,\
\frac{
V_I/\eta^2+
(1+\lfloor2\eta L_B\rfloor)\rho
\displaystyle\sum_{d\in P}(1+\lfloor\Lambda d(b-a+2\eta)\rfloor)
}{|I|}\right\}. \tag{3}
$$

这里零点纵坐标相等的编号各占一行，允许同一多重零点只取前缀内的部分编号。所有近邻计数用严格上升的 $g_n$ 列。$B'$ 可在右端用 Arb 认证，因为 $\operatorname{Re}\psi(1/4+it/2)$ 的部分分式级数在 $t>0$ 逐项单增。计数界 (3) 对每个有限输入成立，解析根数常数通常使小样本上的界饱和。若能直接证明某个 $g_n$ 邻域里的全部 $f(dt)$ 无根，可从有限候选中删除该短位移行。[平滑计数与端点认证](ch39-prime-clock-average-height-transport.md#九素数有限复算)

## 二阶位移矩与完整前缀

同编号全前缀的无条件二阶位移矩满足 $V_{[1,N]}/N\sim2\log\log N/(\log N)^2$。其证明由 Selberg 连续二阶矩、有序高度配对和计重的 Riemann–von Mangoldt 计数得到，适用于切在多重高度中间的前缀。这里可直接取其上界。若 $\gamma_n\in[T,2T]$，则 $V_I\le V_{[1,N(2T)]}\ll T\log\log T/\log T$，而 $|I|\asymp T\log T$。下端的跳跃至多 $O(\log T)$，因为计数公式的误差在左右极限均是 $O(\log T)$。所有这些估计对落在任一端点的零点有效。[无条件同编号二阶矩及截尾](ch39-gram-scale-height-variance.md#交叉编号截尾与高度换算)

将 $a=T,\ b=2T$ 代入 (3)。Stirling 公式给 $B'(t)=\log(t/(2\pi))/(2\pi)+O(t^{-2})$，故 $0<\eta\le1$ 时 $L_B\ll\log T$。于是 (3) 右端除去与 1 取小后至多

$$
C\frac{\log\log T}{\eta^2(\log T)^2}
+C_J m^2\left(\eta+\frac1{\log T}\right).
$$

取 $\eta=(\log\log T/(m^2(\log T)^2))^{1/3}$ 平衡第一项与 $m^2\eta$，对 $T$ 充分大及 $m\ge1$ 有 $0<\eta\le1$，得到 (1)。全部常数与 $M,\eta$ 及所选 $h_n$ 无关。渐近式的起算高度来自位移矩和 Stirling 估计。式 (3) 给独立的有限输入界。

完整前缀直接取 $[a,b]=[g_1,g_N]$，每一行的平滑端点都在其中。由反演 $g_N\sim2\pi N/\log N$，(2) 的总根数上界为 $O_J(g_N m^2)$，而 $L_B=O(\log N)$。以全前缀的二阶矩代入同一个优化，得 (1) 的 $N$ 版本，低处行也都在计算内。若 $M=o(\sqrt{\log N}/(\log\log N)^{1/4})$，两项均趋零。此界只用一维高度上的根数与平滑间距，适用于可能相交的全部倍角分支及任意逐号选取。

## 前 36 枚实际零点的确定性重放

固定 $J=\{1,2,3,4\}$。用九素数有限算式和全带计数 $N(116)=36$ 重算实际高度的 $2^{-36}$ 闭格，并用 $\log\Gamma$ 同宽包住全部平滑高度。程序以闭格的有理端点计算全前缀二阶位移矩区间。磁核重建采用固定源码的自由谱隙、改边地址摘要、逆误差和自由惯性认证。局部闭格的端点读数由 Arb 合同给出。[九素数全带计数](ch39-first36-nine-primes-to-wilson.md) · [平滑列](ch39-prime-clock-average-height-transport.md)

在 $M=1,\eta=1/32$ 的例中，只有第 29 行为短位移行。程序对该行的两端闭格认证四个倍角全部可逆、指数两两相同，故前缀的逐行异常比例至多 $35/36$。负绕数与零绕数也已包含。对 $M=75,\eta=1/8$ 的例，已有公开严格谱隙证书给出第 36 行在 $h=\pm75$ 处的实际向量 $(3,3,0,1)$ 及平滑向量 $(3,0,3,0)$。原高度证书的细格包含在本次全前缀重算的两格内。位移小于 $\eta$，所以对应的二、三、四倍角各在高度闭线段内遇到奇异点。至少一行落入全部奇异高度邻域的并集，且其真实端点标签确实分歧，给出该前缀 $e_{[1,36]}(75)\ge1/36$。[固定谱隙原证书](ch39-zero36-prime-smooth-winding.md) · [原谱隙证书的摘要核验](ch39-rh-smoothing-wilson-density.md#复算)

从原 425 条改边得 $(A,B_0)=(1876,1384)$，可取 $\Lambda=1421$ 与 $\rho=10{,}392{,}056$。频率按弧度计。对 $M=75$，去重后 $|P|=182$，$\sum_{d\in P}d=20709$。第 29 枚的四项指数均为零。其实际端的 Schur 隙下界依次为 $(9\cdot10^{-4},0.09,0.009,0.09)$，平滑端为 $(0.009,0.09,0.009,0.09)$。第 29 枚的有限上界使用端点比较，整段是否经过奇异高度未判定。

在 early-creek 工作树根执行，依赖 Python、python-flint 和 NumPy。复用已公开输入产生的原 17 行谱隙证书，无需生成新目录。[复算脚本](ch39-rowwise-winding-crossing-budget.py)

~~~sh
python3 -B \
  .cache/ch39-experiments-public/experiments/ch39-omega-research/replay/ch39-rowwise-winding-crossing-budget.py \
  .cache/ch39-sshx30-1796064143087/last-seven-smooth-nine-dec1-smooth.out
~~~
