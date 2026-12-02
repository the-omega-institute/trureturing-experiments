# 两个最小迹自然双素数核的整数相干通道

第 9,246,927,185 枚正零点的 $(29,443)$ 核最少需要 **3** 个高斯整数通道。在 3 个通道下，最大实部或虚部整数系数的锐最小值是 **7**。第 17,407,131,733 枚的 $(31,389)$ 核对应结果为 **2** 个通道、系数 **15**。[原最小迹与零点证书](ch39-natural-integer-coherent-kernel.md)

## 矩阵见证

按 $p<q$ 排列两行，列向量是相干通道。求和时每列外积的权重为 1。

$$
U_1=\begin{pmatrix}1&1+i&2+i\\7+7i&-5+2i&-7+4i\end{pmatrix},
\qquad
U_2=\begin{pmatrix}3&2+3i\\3+14i&-15-10i\end{pmatrix}.
$$

$U_1$ 的两行平方范数为 $1+2+5=8$ 与 $98+29+65=192$。右上元为 $(7-7i)+(-3-7i)+(-10-15i)=-6-29i$。$U_2$ 的两行平方范数为 $9+13=22$ 与 $205+325=530$。右上元为 $(9-42i)+(-60-25i)=-51-67i$。左下元取相应共轭。另有 $\det U_2=-9-67i$，其平方范数为 $4570$。

两个核的行列式均严格为正，因此秩为 2，单列外积的秩至多为 1。两列时 $U$ 为方阵，$\det(UU^\dagger)=|\det U|^2$。$659$ 是模 4 余 3 的质数。高斯整数范数模 4 只取 $0,1,2$。即使将 $K_1$ 乘任意正整数 $m$，写 $m=2^k u$ 且 $u$ 为奇数，行列式变为 $4^k u^2\cdot659$。若两个整数平方之和被 4 整除，两个整数皆为偶数，所以可逐次除去 $4^k$。余下的二平方和应等于 $u^2\cdot659\equiv3\pmod4$，矛盾。

## 系数界的穷举

设两行为 $(w_1,\ldots,w_r)$、$(v_1,\ldots,v_r)$。在实、虚部绝对值均不超过 $B$ 的限制下，每列可同乘四次单位根，把首行非零元写成 $x+iy$ 且 $x>0,y\ge0$。这保持外积和系数界。置换列将首行按整数对排序。枚举首行平方范数之和为 $K_{11}$ 的所有这样的元组。最后一项 $w_r=x+iy$ 一定非零。

对前 $r-1$ 个第二行元，枚举实虚部在 $[-B,B]$ 且平方范数之和至多 $K_{22}$ 的全部元组。设
$R+iI=K_{12}-\sum_{j<r}w_j\overline{v_j}$。末项只能是
$$
v_r=\frac{xR+yI}{x^2+y^2}+i\frac{yR-xI}{x^2+y^2}.
$$
检查两个整除条件、系数界与整行平方范数即告完成。表中的计数是在首行化为上述形式并排序后所得的元组数。

| 核 | 最少通道数 | 较小界内的解数 | 所示界内的解数 |
| --- | ---: | ---: | ---: |
| $(29,443)$ | 3 | $B=6$ 时 0 | $B=7$ 时 5 |
| $(31,389)$ | 2 | $B=14$ 时 0 | $B=15$ 时 2 |

## 同一零点与十九态壳

冻结声明 $\mathrm{riemannHypothesis}:\mathrm{RiemannHypothesis}$ 给出非平凡零点的实部 $1/2$。正零点编号与高度包围来自原有限算术证书的全带计重和 Hardy 异号。沿用该证书的 $\alpha=p^{-1/2-i\gamma}$、$\beta=q^{-1/2-i\gamma}$，以及 $u,c,t$ 三行的指数 $(2,1,0)$，于是 $S_{j,:}=(\alpha^j,\beta^j)$。同一零点处恒有 $(SU)(SU)^\dagger=SKS^\dagger$，原 CKM 四角、平方质量差比和有号 $J$ 随之精确保留。JSON 按原尺度给出包围，例如两例的 $J$ 分别约为 $+3.2021039200101\times10^{-5}$ 与 $+3.3063189291900\times10^{-5}$。[冻结 RH](https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) · [《OMEGA MATH》的证据边界](https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology)

每个 $a+bi$ 都可由相位 $0,\pi/2,\pi,3\pi/2$ 的单位振幅相干相加得到。四种振幅的非负重复次数依次取 $\max(a,0),\max(b,0),\max(-a,0),\max(-b,0)$。在每个通道中先完成这一步，再取外积。重复次数可随核和通道改变。

原十九态壳每个态带固定的三循环角色，双边角色重数均为 $(7,6,6)$。在源初项固定为 1 时，归一化交叉项 $C=(b+ic)/\sqrt{ad}$，其中 $(a,b,c,d)=(K_{11},\Re K_{12},\Im K_{12},K_{22})$。同态角色产生的非负相干和必须落在 $C_3$ 角色三角形内。本次纯整数检查得 $(29,443)$ 核在三角形外，$(31,389)$ 核在三角形内。后者适用原三角色的可调正权构造。固定单份十九态等权且每列恒模时，$19^2|C|^2$ 必为整数，这两个核都违反该条件。$(31,389)$ 核还满足 $|\Re C|+|\Im C|>1$，排除每态单一四次单位根的凸混合。上述 $U_2$ 在取外积前已相干叠加各路径，因此仍实现该核。[固定十九态壳的角色与配对](ch39-nineteen-shell-source-coherence.md)

这里确定的是两个固定核的有限整数实现。原作用如何在校准前选定素数对、通道振幅、源强度和 Wilson 半周角，仍需要明确的生成律，以及在同一实际联络上对驻定、曲率和真空能的检验。[原 609 路由的独立真空判定](ch39-flavor-pair-609-vacuum.md)

## 重放

在复算目录或下载包解压根目录运行。程序使用 Python 3.10 及以上版本的标准库和整数运算，校验原 JSON 的 SHA-256 后复核矩阵、穷举界和十九态条件。编号、高度包围及 CKM 区间引用原输入证书。

~~~sh
python3 -B ch39-gaussian-integer-coherent-channels.py > recomputed.json
cmp ch39-gaussian-integer-coherent-channels.json recomputed.json
~~~

[复算程序](ch39-gaussian-integer-coherent-channels.py) · [整数证书](ch39-gaussian-integer-coherent-channels.json) · [下载复算包](../ch39-omega-math-replay.zip)
