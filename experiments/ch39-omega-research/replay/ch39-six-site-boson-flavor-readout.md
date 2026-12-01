# 六站吸引势的有限玻色子味读出

在相同的六站动能、固定两钟及 Berry 取向下，有限全局基态投影的归一化混态和每个旋转本征纯态的荷一均值均为零。充分强的吸引隔离出六维低带。可以在低带中按站点制备非零均值态，而任一低带态都具有严格为正的旋转不变二阶读数。以下是该有效模型的独立书面推导。 [固定的经典六站模型](https://github.com/the-omega-institute/trureturing-experiments/blob/d7a441587d5e320e50323de1891379159c937fc3/experiments/ch39-omega-research/replay/ch39-six-site-flavor-vacuum.md)

## 旋转选择定则

令六个 $x_j$ 为 $(1,5,29)$ 的全排列，按字典序从 0 编号。令 $\omega=e^{2\pi i/3}$，$Z_j=x_{j,1}+\omega^2x_{j,2}+\omega x_{j,3}$，$R$ 为 $\rho(x,y,z)=(y,z,x)$ 在 $N$ 粒子占据基上的置换。这里 $N\ge2$ 固定，$K=E^\dagger L_{b,w}^2E$ 是同一原壳磁拉普拉斯平方的六外站压缩。设

$$
H=d\Gamma(K)-U\sum_j n_j(n_j-1),\qquad U>0,\qquad
\hat Z=\frac1N\sum_j Z_j n_j,\qquad
z(\sigma)=\operatorname{Tr}(\sigma\hat Z)=\sum_j Z_j p_j,\quad
p_j=\operatorname{Tr}(\sigma n_j)/N .
$$

旋转保持原边距离、钟边方向和 Berry 行列式的符号。因此它保持 $L_{b,w}$ 及外站集合，$R$ 与 $H$ 交换。直接代入给 $Z_{\rho j}=\omega Z_j$，从而 $R^\dagger\hat Z R=\omega\hat Z$。对于 $R\sigma R^\dagger=\sigma$，迹的循环性给 $z=\omega z$，所以 $z=0$。全局基态投影 $P_{\mathrm{gs}}$ 是 $H$ 的谱投影，故 $\sigma=P_{\mathrm{gs}}/\operatorname{Tr}P_{\mathrm{gs}}$ 满足此条件，包含任意基态重数。若 $R\psi=\chi\psi$，则 $\lvert\psi\rangle\langle\psi\rvert$ 满足同一条件。特别地，简单基态必有 $z=0$。这些结论对任意吸引强度和任意两钟、取向成立。

有重根时，基态空间内不同旋转字符之间的相干项可能贡献 $z$。对 $R u=\chi_u u$、$R v=\chi_v v$，若 $\langle u,\hat Z v\rangle\ne0$，必有 $\chi_v=\omega\chi_u$。所有纯基态的 $z$ 都为零，当且仅当 $P_{\mathrm{gs}}\hat ZP_{\mathrm{gs}}=0$，因为复极化恒等式可由各向量的对角读数恢复任意矩阵元。任一旋转轨道上的三个 $p_j$ 相等已经足以消去 $z$，两个轨道的总权重仍可不同。

同一归一化单粒子态 $\psi$ 的 $N$ 重张量在 $H$ 上的每粒子期望恰为 $\psi^\dagger K\psi-U(N-1)\sum_j|\psi_j|^4$。这是经典 $\lambda=U(N-1)$ 的 Hartree 变分表达式。它在整个对称张量空间中只取了一类试态，因此其非零 $z$ 与有限基态投影的旋转选择定则相容。

## 六维低带和投影界

外站全图度为 10，六站之间的原边构成三个匹配。逐条数共同邻站，匹配对有 9 个，其余对有 6 个。于是 $K_{jj}=110$，匹配的 $|K_{ij}|$ 在 $[11,29]$ 中，其余的 $|K_{ij}|$ 至多为 6。外站拉普拉斯块为 $10I-A$，其中相位邻接矩阵 $A^2=I$。平方压缩还有半正定的内站返回项，所以 $K\ge81I$。按绝对行和估计得 $K\le163I$。这些计数和估计适用于任意钟相位及取向。 [边数据和距离定义的固定源码](https://github.com/the-omega-institute/trureturing-experiments/blob/d7a441587d5e320e50323de1891379159c937fc3/experiments/ch39-omega-research/replay/ch39-six-site-flavor-vacuum.py)

记 $P$ 为六个 $\lvert Ne_j\rangle$ 张成空间的投影，$Q=I-P$。在 $Q$ 上，给定总占据 $N$，$\sum_j n_j(n_j-1)$ 的最大值为 $(N-1)(N-2)$。把粒子从较小的非零占据移向较大的占据会增加该和，直到剩下 $(N-1,1)$。因此纯吸引项在 $Q$ 上比在 $P$ 上至少高 $\Delta=2U(N-1)$。取参考能量 $e_*=110N-UN(N-1)$，任取 $c\in\mathbb R$ 并记 $\kappa=\|K-cI\|$。定义

$$
g=2U(N-1)-N\min\{29,\ 110-c+\kappa\},\qquad
\beta=\|Qd\Gamma(K)P\|.
$$

因为 $\lambda_{\min}(K)\ge\max(81,c-\kappa)$，平移后的 $H'=H-e_*I$ 在 $Q$ 上满足 $A_Q=QH'Q\ge gI_Q$。同时 $PH'P=0$。单次跳跃只能从 $\lvert Ne_j\rangle$ 到达在 $j$ 留下 $N-1$ 粒子、在另站放一个粒子的占据态，振幅是 $\sqrt N K_{ij}$。$N\ge3$ 时不同起点的这些像互相正交。$N=2$ 时每个分站态最多收两列，用 $|u+v|^2\le2(|u|^2+|v|^2)$ 得

$$
\beta^2\le N s_N\min\{\kappa^2,985\},\qquad
s_2=2,\quad s_N=1\ (N\ge3),\qquad
985=29^2+4\cdot6^2 .
$$

按重数记能量为 $E_1\le E_2\le\cdots$。最小最大原理分别在 $P$ 和 $Q$ 上给 $E_6\le e_*$ 和 $E_7\ge e_*+g$。故 $g>0$ 时最低恰有一个秩六的带投影 $P_{\mathrm{lo}}$，带外谱隙 $E_7-E_6\ge g$。单用范数可取较弱的 $g\ge2U(N-1)-2N\kappa$，利用原壳则有 $g\ge2U(N-1)-29N$。对平移哈密顿量的二次型，用两块范数比较矩阵 $\left(\begin{smallmatrix}0&-\beta\\-\beta&g\end{smallmatrix}\right)$，得到

$$
e_*-\frac{\sqrt{g^2+4\beta^2}-g}{2}\le E_1\le E_6\le e_* .
$$

带宽至多 $\beta^2/g$，固定 $N,K$ 时随 $U$ 增大而趋零。对整个低带还有

$$
\|P_{\mathrm{lo}}-P\|^2\le\eta,\qquad
\eta=\frac12\left(1-\frac{g}{\sqrt{g^2+4\beta^2}}\right)
\le\frac{\beta^2}{g^2},\qquad \eta<\frac12 .
$$

为验证此角界，在低带内取单位向量 $u$，使 $s=\|Qu\|$ 最大。若 $s=0$ 则两投影相同。若 $s=1$，则 $u$ 的平移能量至少为 $g>0$，与低带能量非正矛盾。在 $0<s<1$ 时写 $u=t y+s x$，$x\in Q,y\in P$ 为单位向量，$t=\sqrt{1-s^2}$。$u$ 是低带内压缩 $Q$ 的极大本征向量。故对任意低带向量 $v$，$\langle x,v\rangle=s\langle u,v\rangle$ 且 $\langle y,v\rangle=t\langle u,v\rangle$。所以 $-s y+t x$ 正交于整个低带。令 $a=\langle x,A_Qx\rangle\ge g$，$b_0=\langle x,H'y\rangle$。由低带对 $H'$ 不变，

$$
0=\langle -s y+t x,H'u\rangle=st\,a+t^2 b_0-s^2\bar b_0 .
$$

因此 $b_0$ 为实数。由 $s^2a+2st b_0=\langle u,H'u\rangle\le0$ 得 $b_0<0$，再由上式得 $t^2>s^2$。于是 $2st/(t^2-s^2)=-2b_0/a\le 2\beta/g$，整理得 $s^2\le\eta$。同秩投影的差范数等于最大主角的正弦 $s$。具体地，把 $P$ 在低带上的限制作奇异值分解，各主角平面上的投影差的本征值为正负该角的正弦，最大值就是 $\|QP_{\mathrm{lo}}\|$。

## 选站条件均值和不变量

任一低带纯态或混态测量占据数时，粒子分散在至少两站的概率 $\operatorname{Tr}(\sigma Q)\le\eta$。这里测的是全体粒子同站的事件。一体约化密度矩阵的最大本征值是另一项量，例如六个 $\lvert Ne_j\rangle$ 的等权混合以概率一通过此事件，而其归一化一体密度矩阵为 $I/6$。

$P$ 限制在低带上可逆，因为 $\|QP_{\mathrm{lo}}\|<1$ 且两空间同为六维。每站 $j$ 有一条低带射线可选成单位向量 $\phi_j$，使 $P\phi_j$ 是 $\lvert Ne_j\rangle$ 的正倍数。亦可归一化 $P_{\mathrm{lo}}\lvert Ne_j\rangle$ 作为选站态。后一构造测得全体在 $j$ 的概率正好为 $\langle Ne_j,P_{\mathrm{lo}}Ne_j\rangle\ge1-\eta$。两种构造均有 $p_j\ge1-\eta$。由于各站 $|Z_j|=\sqrt{688}$，

$$
|z(\phi_j)|\ge\sqrt{688}(1-2\eta)
=\sqrt{688}\,\frac{g}{\sqrt{g^2+4\beta^2}}>0 .
$$

两种构造都随旋转移动至下一站。$z$ 的非零值来自选站制备，旋转平均后的均值为零。若 $g>6\beta/\sqrt7$，则 $\eta<1/8$。由六站在三条直线 $\operatorname{Im}(\omega^k z)=0$ 上的法向投影，最小非零绝对值为 $2\sqrt3$，最大为 $14\sqrt3$。沿锚站一侧，每条线的投影至少为 $\sqrt3[2(1-\eta)-14\eta]>0$。因此选站均值的 $\operatorname{Im}(z^3)$ 与相应单站的严格同号。 [经典相位直线与临界权重](https://github.com/the-omega-institute/trureturing-experiments/blob/d7a441587d5e320e50323de1891379159c937fc3/experiments/ch39-omega-research/replay/ch39-six-site-flavor-vacuum.md#三条-cp-不动线与等能轨道)

作为占据数对角算符，$\hat Z^\dagger\hat Z$ 在 $P$ 上恒为 688，在 $Q$ 上半正定。因此每个支持在低带内的态都满足

$$
688\ \ge\ \langle|\hat Z|^2\rangle\ \ge\ 688(1-\eta)>344 .
$$

上界由 $|\sum_j n_j Z_j/N|\le\sqrt{688}$ 得到。由于 $R^\dagger\hat Z^\dagger\hat ZR=\hat Z^\dagger\hat Z$，基态投影混态和旋转本征低态同时满足 $z=0$ 与这个正下界。把二阶读数按粒子对展开，单粒子自项固定为 $688/N$。不同粒子的归一化关联

$$
C_2=\frac{\sum_{i,j}\bar Z_i Z_j\,\langle n_i(n_j-\delta_{ij})\rangle}{N(N-1)}
\ \ge\ \frac{688(1-\eta-1/N)}{1-1/N}>0 .
$$

这个不变量为 CP 偶，测得的是同站聚集留下的粒子对关联。在选站条件均值上代入经典有效味顶角还需要指定顶角及制备过程。有限模型没有给出动力学的夸克、质量顶角或热力学极限。对于实钟背景，原反幺正 CP 保持同一哈密顿量，投影混态的任一 CP 奇自伴量均值为零。一般双钟背景的 CP 把 $w$ 送到 $\bar w$。原四问及从同一主联络导出实际 CKM 参数的问题依然开放。 [原模型的 CP 作用与有效味顶角](https://github.com/the-omega-institute/trureturing-experiments/blob/d7a441587d5e320e50323de1891379159c937fc3/experiments/ch39-omega-research/replay/ch39-six-site-flavor-vacuum.md#给定有效顶角的-jarlskog-不变量)

## 唯一性的条件与固定有限证书

对哈密顿量的一种 Perron–Frobenius 唯一性论证，需要占据跳跃图连通，且在某个对角相位规约后非对角元实且非正。单粒子图连通可推出固定粒子数下的跳跃图连通，站点余相位规约也可提升到占据基。原壳给出的普适匹配下界保证三条边，单凭这条下界不能断言所有钟的 $K$ 不可约。更不能从连通性推出这样的符号规约。环上矩阵元的乘积在相位规约下不变，若所有非对角跳跃实且非正，三角乘积必须是非正实数。

证书选择 $N=2$、$U=300$、$w=((3+4i)/5,(5-12i)/13)$，逐个检验两个 $b$。它从整数球面枚举 19 站、135 边和 6 外站。非零边 $01,02$ 的两个旋转轨道合起来连通全部六站。真实 $K_{01}K_{15}K_{50}$ 的虚部，$b=+1$ 在 $(-4.22,-4.21)$ 内，$b=-1$ 在 $(-37.35,-37.34)$ 内。任取三角之外的一站放置 $N-1$ 个旁观粒子，余下粒子沿 $0,1,5,0$ 移动，给出占据基中的同一环乘积。于是这些输入在任意占据基对角相位规约下都无法满足上述符号条件。下列独立谱计数仍认证这两个样例的基态简单。对整个钟环面的基态唯一性，这里保持未判。

| $k$ | 严格包围 $E_k$ 的开区间，两种 $b$ 共用 |
| --- | --- |
| 1 | $(-381.8460,-381.8458)$ |
| 2 | $(-381.4916,-381.4914)$ |
| 3 | $(-381.4275,-381.4272)$ |
| 4 | $(-380.2909,-380.2906)$ |
| 5 | $(-380.2891,-380.2888)$ |
| 6 | $(-380.1595,-380.1592)$ |
| 7 | $(180.6499,180.6502)$ |

复算用整数平方根向零截断 Berry 相位的实、虚部分量，单分量误差小于 $\epsilon=2^{-32}$，再精确乘以有理钟相位。六外站列共有 60 个近似项，对应的列矩阵误差算子范数小于 $16\epsilon$。由 $\|LE\|\le\sqrt{163}<13$，平方压缩的误差至多 $e_K=(26+16\epsilon)16\epsilon$。环乘积的误差至多 $2700e_K$，因为每因子模小于 30，逐个代换有三个误差项。两粒子哈密顿量的误差至多 $2e_K$。在未归一化的 21 维占据基，Gram 矩阵 $G$ 在双占据处为 2，在分站处为 1。对有理厄米矩阵 $G(H_{\mathrm{approx}}-t I)$ 作精确消元，负枢轴数等于能量低于 $t$ 的数目。分别在开区间端点向内移动 $2e_K$ 计数，再用特征值扰动界返回原端点。这一步只用有理运算。解析界给 $g\ge542$，并以 $\beta^2\le3940$ 得 $\eta<1/64$，所以所有六个低能方向的二阶读数严格大于 $2709/4$。

在本目录使用 Python 3.10 以上与 SymPy 复算。脚本直接实现固定源码的动能定义，几何枚举、占据空间构造和谱计数均可单独执行。 [精确证书](ch39-six-site-boson-flavor-readout.py)

~~~sh
python3 -B ch39-six-site-boson-flavor-readout.py
shasum -a 256 ch39-six-site-boson-flavor-readout.md ch39-six-site-boson-flavor-readout.py
~~~
