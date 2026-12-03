# 任意时间间隔的三次磁热迹

取常曲率味线 $c_1(B_N)=e_{12}+Ne_{34}$，$N$ 为正整数。三个乘子各自取 $M=e^{2\pi iX}$ 或 $M^*$。书面推导给出全部八个有序词在任意正总热时的热迹。全同号词只在 $N=1,3$ 可非零，混号词只在 $N=1$ 可非零。对实标量源，混号词给出一次谐波，与三次谐波有不同的时间权。证明延用常曲率参考与固定坐标乘子。 [最低能带读数与实际零点](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md)

## 面积、质量与迹的约定

第二因子为周期一的平方环面 $(X,Y)$，度规 $A(dX^2+dY^2)$，其中 $A>0$ 是面积。第一因子面积为 $A_1$，乘子只作用在第二因子。取周期自旋和单位正荷。第二因子联络为 $(2\pi NX+\theta)dY$，物理磁场为 $b=2\pi N/A$。用 $H=m^2+\nabla^*\nabla$ 作为非负标量质量平方算子，记第二因子能级间距为 $\omega=2b=4\pi N/A$。在单位四体积的经典极小形状，$A_1=N^{-1/2}$、$A=\sqrt N$、$\omega=4\pi\sqrt N$。若动能改为 $c\nabla^*\nabla$，$c>0$，将 $\omega$ 与标量零点能 $b$ 分别换为 $2cb$ 与 $cb$。例如非相对论惯性质量进入 $c=1/(2m_{\rm in})$，它改变时间尺度。 [经典形状极小值](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md)

写 $X_\ell=(\ell-\theta/(2\pi))/N$ 与 $\xi=\sqrt{2\pi N}(X-X_\ell)$。$Y$ 的 Fourier 指标按 $\ell\bmod N$ 分成 $N$ 个扇区。$X\mapsto X+1$ 的过渡乘子为 $e^{2\pi iNY}$，故第 $\ell$ 分量在 $X+1$ 等于第 $\ell-N$ 分量在 $X$，且 $X_\ell-X_{\ell-N}=1$。按此拼接并吸收常数测度雅可比后，每个扇区在 $L^2(\mathbb R,d\xi)$ 上给出同一个振子。第 $j$ 个扇区的算符为
$$
H_j=m^2+\frac{\omega}{2}(-\partial_\xi^2+\xi^2),\qquad
M_j=e^{i(2\pi j-\theta)/N}\exp\!\left(i\sqrt{2\pi/N}\,\xi\right).
$$
因此形状因子中的 $k=\sqrt{2\pi/N}$ 与面积无关，面积通过 $\omega$ 进入有限温时间权。

令 $T>0$。第二因子标量配分函数为 $Z_2(T)=N e^{-T(m^2+b)}/(1-e^{-\omega T})$，此处把加性质量常数放在第二因子一次。若使用质量平方算子 $m^2+D^2$ 的一个 Pauli 自旋块，能量为 $m^2+\omega n+b(1-s)$，$s=\pm1$。其分母相同，分子替换为 $N e^{-T(m^2+b(1-s))}$。第一因子在原迹中乘其配分函数，完整 Dirac 自旋迹则将各块相加。乘子在第一因子和自旋空间上为恒等作用，各块的归一迹一致。下文的 $\langle W\rangle_T$ 为原迹除以同一空间上的 $Z(T)=\operatorname{Tr}e^{-TH}$。因此加性 $m^2$ 消去。只除以磁重数 $N$ 的读数为 $(Z(T)/N)\langle W\rangle_T$。 [Dirac 平方与自旋](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md)

## 有序词的闭式

取非负间隔 $t_1,t_2,t_3$，$\sum_i t_i=T>0$。将 $t_1,t_2,t_3$ 分别放在相邻乘子对 $12,23,31$ 之间。给定 $\epsilon_i\in\{1,-1\}$，置 $q=\epsilon_1+\epsilon_2+\epsilon_3$，$a=\pi/(2N)$，并写
$$
C(d)=\frac{\cosh(\omega(T/2-d))}{\sinh(\omega T/2)},\qquad C_0=C(0).
$$
精确归一迹为
$$
\begin{aligned}
&\frac{\operatorname{Tr}\big[M^{\epsilon_1}e^{-t_1H}
 M^{\epsilon_2}e^{-t_2H}M^{\epsilon_3}e^{-t_3H}\big]}{Z(T)}\\
&\quad=\mathbf1_{N\mid q}\,e^{-iq\theta/N}\,
 \exp\!\big[-a\{3C_0+
   2(\epsilon_1\epsilon_2 C(t_1)+\epsilon_2\epsilon_3 C(t_2)
       +\epsilon_3\epsilon_1 C(t_3))\}\big].
\end{aligned}
$$
这里 $M^{-1}=M^*$。奇次词的净次数是 $\pm3$ 或 $\pm1$，故通量条件分别为 $N\mid3$ 与 $N=1$。当 $\theta$ 的实数提升增加 $2\pi$ 时，磁扇区重新排列。非零迹中的 $q/N$ 是整数，闭式保持不变。

对正间隔，将三个 Mehler 核相乘并除以无插入时的振子配分函数。三个坐标的联合密度为中心高斯。对一对间隔为 $d$ 的坐标，先用热半群合并第三个坐标的两个核。二元密度正比于 $K_d(x,y)K_{T-d}(y,x)$，其中
$$
K_d(x,y)=\frac{\exp[-((x^2+y^2)\cosh(\omega d)-2xy)/(2\sinh(\omega d))]}
{\sqrt{2\pi\sinh(\omega d)}}.
$$
二元精度矩阵的对角为 $\coth(\omega d)+\coth(\omega(T-d))$，非对角为 $-\operatorname{csch}(\omega d)-\operatorname{csch}(\omega(T-d))$。直接取逆得对角 $C_0/2$、非对角 $C(d)/2$。三个坐标的高斯特征函数取向量 $k(\epsilon_1,\epsilon_2,\epsilon_3)$，故给出闭式中的指数。各扇区剩余相位的平均是
$\frac1N\sum_{j=0}^{N-1}e^{iq(2\pi j-\theta)/N}$，即闭式中的整数条件与相位。

零间隔取连续延拓，或把相邻乘子合并成对应的单个整数幂。在 $T>0$ 的闭间隔单形上，每个点至少有一段热时在其邻域保持正下界。循环迹中取该热因子在迹范数下连续，其他因子及其伴随在强算符拓扑下连续，从而得到边界极限。三个乘子同点时，振子因子为 $e^{-a q^2 C_0}$。若三个物理间隔都趋于无穷，则 $C_0\to1$ 且三个 $C(t_i)\to0$。此时各词振子因子趋于 $e^{-3\pi/(2N)}$，与三个独立的最低能带投影相符。$T=0$ 的恒等热算子具有无穷迹。

## 固定总热时的极值

记正振子因子为 $D$。当磁字符条件成立，$D=|\langle W\rangle_T|$。在被消去的扇区中，完整归一迹恒为零。设 $C_* = C(T/2)$。固定 $N,A,T$ 后，闭间隔单形上的锐界为

| 符号 | 最小 $D$ 与取等位置 | 最大 $D$ 与取等位置 |
| --- | --- | --- |
| 三个同号 | $e^{-9a C_0}$，三顶点 | $e^{-a(3C_0+6C(T/3))}$，唯一等间隔点 |
| 混号，$t_s$ 为两个同号乘子之间的间隔 | $e^{-a(5C_0-4C_*)}$，$t_s=0$ 且异号的两段均为 $T/2$ | $e^{-a C_0}$，至少一段异号间隔为零 |

同号时对 $\sum_i C(t_i)$ 用严格凸性。等间隔给出唯一最小和，三顶点给出最大和。混号时设另外两段为 $u,v$。固定 $t_s$，凸性和 $C(T-d)=C(d)$ 给出
$$
2C((T-t_s)/2)\le C(u)+C(v)\le C_0+C(t_s).
$$
右式仅在 $u=0$ 或 $v=0$ 取等。为使指数括号最大，令 $u=v=(T-t_s)/2$ 并最大化 $f(t_s)=C(t_s)-2C((T-t_s)/2)$。导数为 $C'(t_s)+C'((T-t_s)/2)$。两个双曲正弦的实参数之和为 $\omega(t_s-T)/2$，故 $t_s<T$ 时导数严格为负。这样得到表中的唯一最大指数位置。若要求三段都正而且两两不等，表中两端是可逼近的下确界和上确界。非零完整复迹的相位与间隔无关，实部乘的固定余弦若为负，其极值顺序反转。

在单位体积的经典极小形状比较相同物理时间时，$C(d)=(e^{-\omega d}+e^{-\omega(T-d)})/(1-e^{-\omega T})$ 随 $\omega$ 严格递减。因而同号因子在 $N=3$ 大于 $N=1$。上游素数 19 的标记读数除去最低能带衰减后，两个有限余弦和的归一化值满足 $S_3<S_1<0$。对高度 2048 内 1561 个正零点，在同号、固定相位原点及每扇区热归一化下，故对每个正总热时和每组公共间隔都有 $D_3 S_3<D_1 S_1<0$。其余正整数通量为零。有限余弦和沿用已公开的向外舍入证书。 [固定零点读数](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.json)

## 实源与 Duhamel 三阶

取静态实乘子 $V=\cos(2\pi X+\phi)=(e^{i\phi}M+e^{-i\phi}M^*)/2$，实源强度为 $\lambda$，并令 $Z_\lambda(T)=\operatorname{Tr}e^{-T(H+\lambda V)}$。$V$ 有界。对 Duhamel 有序积分的各正热段用 Schatten Hölder 不等式，指数取 $T$ 除以该段长度，得到归一化被积迹绝对值至多 $\|V\|^n$。零间隔用算符范数。各项的迹范数相对于 $Z(T)$ 由 $T^n\|V\|^n/n!$ 控制，因此可逐阶取迹。

三个实插入的归一迹是在闭式上对八个符号词求和，各词权重为 $e^{iq\phi}/8$。设 $\delta=\phi-\theta/N$，$D_{\rm s}$ 为同号振子因子，$D_1,D_2,D_3$ 为三种同号对位置的混号振子因子。配对整体变号的词后，实迹为
$$
\frac14\left(\mathbf1_{N\mid3}\cos(3\delta) D_{\rm s}
+\mathbf1_{N=1}\cos(\delta)(D_1+D_2+D_3)\right).
$$
带时变实幅 $h(s)$ 时，Duhamel 三阶保持三重时间排序，并给这一实迹乘 $h(s_1)h(s_2)h(s_3)$。带时变相位时，各词的源权改为 $\exp(i\sum_i\epsilon_i\phi(s_{4-i}))/8$，乘子顺序按 $s_3,s_2,s_1$ 排列。

静态源情形，从 $0<s_1<s_2<s_3<T$ 取 $t_1=s_3-s_2$、$t_2=s_2-s_1$。迹的循环性将两端空段合为 $t_3=T-t_1-t_2$。积分掉 $s_1$ 得因子 $t_3$。实迹在三个间隔上循环对称，因此在完整二维单形的积分中可将 $t_3$ 换为 $T/3$。定义 $I_{\rm s}$ 为 $D_{\rm s}$ 关于 $dt_1dt_2$ 的积分，$I_{\rm m}$ 为任一固定混号词的振子因子积分。三种混号因子的积分由换元相等。于是
$$
c_3=[\lambda^3](Z_\lambda/Z_0)=
-\frac{T}{12}\left(\mathbf1_{N\mid3}\cos(3\delta) I_{\rm s}
  +3\,\mathbf1_{N=1}\cos(\delta) I_{\rm m}\right).
$$
三阶导数为 $6c_3$。若所需的是 $-T^{-1}\log(Z_\lambda/Z_0)$ 的三阶系数，则为 $-(c_3-c_1c_2+c_1^3/3)/T$，其中 $c_j=[\lambda^j](Z_\lambda/Z_0)$。一阶迹在 $N>1$ 由磁字符消去，$N=1$ 一般保留相应的连通减项。

## 有限区间复算与第 39 章范围

复算取第 11431 枚实际正零点 $\gamma$，以 $\theta=\gamma\log19$ 写入平直和乐，以十九点贝伦德球壳已有差钟
$\phi=\gamma(\arccos(1-724/1734)-\arccos(1-244/1734))$
设定实源相位。选 $\omega T=2$、质量 $m=7/5$、第二面积 $A=\sqrt N$。取 $N=1,2,3,4$、$1:2:4$ 的全部六个间隔排列与八个符号词，直接组装并求逆三元 Mehler 精度矩阵，再与闭式逐词比较。复算另核对端点、重数、质量平移、标量与 Pauli 配分函数，以及实源配对。$T=2/\omega$ 在这组样本中随 $N$ 变化。前文的跨通量读数比较采用共同物理热时。 [实际零点与壳差钟](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-prime-holonomy-vortex-zero-mode-splitting.md)

用 python-flint 0.9.0。在复算包解压所得文件树根运行 `python3 prime-cubic-dynamics/heat-unequal/replay.py`，标准输出对应同目录的 JSON。程序将无量纲单形分成 4096 个等面积三角格，用 Arb 对每格的双曲函数和指数作向外包围。证书给出 $N=1$ 时 $c_3/T^3\in[0.006834557677,0.007921698632]$，$N=3$ 时 $c_3/T^3\in[-0.000073837346,-0.000070803383]$。这些是给定相位和总热时的有限区间。闭式、全间隔极值和 Duhamel 系数来自上文的书面推导。 [复算程序](replay.py) · [区间输出](replay.json)

该结果推进第二问中给定正通量参考后如何从同一个实乘子计算热响应。原作用仍需推导乘子与球壳矩阵的对应、源强度、共同相位测度、通量权重及规范反作用，并比较零通量、反向通量和放开形状后的真空。连续参考的手征计数与相互作用四维理论的镜像排除各有独立条件。第一问仍需共同作用给出规范交汇与希格斯极点质量，第三问仍需导出汤川层级、混合与质子寿命，第四问仍需导出无质量自旋二极点、牛顿常数和真空能。四问的共同作用验收仍为 0/4。
