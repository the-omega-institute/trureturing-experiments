# 两枚实际 ζ 零点上的二元 A4 标量行列式

在每个独立周期方向取两点，以两枚已认证差钟的有理包围为输入。固定七行标量共 168 个复分量时，第二枚与第一枚的完整有限行列式之比严格在 $(1.1361346220,1.1361346238)$，约为 $1.136134623$。给每行的无量纲质量平方加同一个量，零移量处的相对对数导数严格在 $(-365990106962,-365990102860)$。在整个非负共同移量域上，相对对数为正，其任意正有限阶质量导数严格交替。[有理复算][replay]

## 有限周期图与配对

令 $A_4=\{z\in\mathbb Z^5:\sum_i z_i=0\}$。逐坐标模二把 $A_4/2A_4$ 同构到偶重量的五位字。每个偶重量字可以从任一坐标减去其总和，得到一个整数和为零的提升。位置图取 $G=(\mathbb Z/2)^5/\langle(1,1,1,1,1)\rangle$，它的 16 个字符正由这些偶重量字 $n$ 标记。令 $S_i$ 是图上沿第 $i$ 个坐标的移位，字符 $n$ 上的特征值是 $(-1)^{n_i}$。两个方向的邻点在二元图上重合，正、反两步的扭转和给出系数 $2\cos(\pi\delta_i)$。因此取单位跃迁权重，质量与图的对角项合起来为 $h+10$，图算子及其字符读数为

$$
K=(h+10)I-2\sum_{i=1}^5\cos(\pi\delta_i)S_i,
\qquad
\lambda_n=h+\sum_{i=1}^5 2[1-(-1)^{n_i}\cos(\pi\delta_i)].
$$

这里 $h=m^2/M_{\rm KK}^2$。沿短根 $\delta=(qd,-qd,0,0,0)$，固定后三位并记其重量为 $k$。前两位的奇偶必须与 $k$ 相同。若 $k$ 为偶，前两位是 $00$ 或 $11$，两个读数为 $C\mp a$，其中 $C=h+4+4k$，$a=4\cos(\pi qd)$。若 $k$ 为奇，前两位是 $01$ 或 $10$，两读数均为 $C$。标量坐标和荷变换为

$$
u=2(1-\cos(2\pi d)),\qquad
u_q=2[1-T_{|q|}(1-u/2)],\qquad a^2=16-4u_q.
$$

有限模型直接用有理 $u$ 及 Chebyshev 多项式递推。设某一荷的坐标为 $v=u_q$，以 $s=16-4v$ 表示偶块的平方项。偶块可以直接用有理矩阵 $\left(\begin{smallmatrix}C&-s\\-1&C\end{smallmatrix}\right)$ 实现，内积矩阵为 $\operatorname{diag}(1,s)$。在本例的 $0<v<4$ 上，偶块可由相似变换写成对称矩阵，特征值为 $C\mp a$。每个奇块由两个标量 $C$ 组成。按 $k=0,1,2,3$ 的重数 $1,3,3,1$ 求积，得到单个复分量的 16 模行列式

$$
D_h(v)=[h(h+8)+4v][(h+8)(h+16)+4v]^3(h+8)^6(h+16)^2.
$$

复算逐个枚举后三位的八种字，在所有输入端点核对块乘积与闭式。行列式计入全部 16 模，同一行的弱维数、色维数及副本数相乘给出复分量数。

## 两枚输入与严格有理界

下表的有号 $d$ 盒和标量场表取自同一个固定版本的实际零点证书。证书用精确二进有理高度端点上的全临界带计数和 Hardy $Z$ 异号识别编号，再用有限次二分得到 $d$ 的包围。这里的 $u$ 是有限图的标量坐标，源证书中的同名字母记的是首钟相位。[实际零点证书][certificate] · [证书源][certificate-code]

| 次序 | 实际正零点编号 | 差钟 $d$ 的有理开盒（周） |
| --- | ---: | --- |
| 1 | 1665780304 | $(-9.33795355399,-9.33795355397)\cdot10^{-8}$ |
| 2 | 2852211511 | $(9.34152325953,9.34152325955)\cdot10^{-8}$ |

$M_{\rm KK}=2\cdot10^{16}\,\mathrm{GeV}$。七行的 $(q,\text{复分量数})$ 依次为 $(1,60),(-4,27),(2,27),(-3,30),(6,9),(1,12),(-4,3)$。前五行的 $m=10^9\,\mathrm{GeV}$，故 $h=1/(4\cdot10^{14})$。末两行 $m=h=0$。

从 $d$ 盒到 $v$ 盒只需有理运算。用 Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$。对 $\arctan(1/n)$，有限几何展开 $(1+t^2)^{-1}$ 后从 $0$ 积到 $1/n$，余项的符号给出相邻截断
$S_N(n)=\sum_{j=0}^{N-1}(-1)^j/[(2j+1)n^{2j+1}]$ 和 $S_{N+1}(n)$ 的双界。两处分别取 $N=18,6$。对每个荷，设 $[x_-,x_+]$ 是 $2\pi|qd|$ 的外包盒。$0<x_-<x_+<1$ 时，有限 Taylor 的带符号余项给出

$$
x_-^2-\frac{x_+^4}{12}
\;<\;
2-2\cos(2\pi qd)
\;<\;
x_+^2-\frac{x_-^4}{12}+\frac{x_+^6}{360}.
$$

脚本外向舍入到 $10^{-32}$ 的有理网格。对两枚输入各取荷一坐标盒的有理中点，用 $T_0=1,\ T_1(X)=X,\ T_{j+1}(X)=2XT_j(X)-T_{j-1}(X)$ 验证该中点生成的全部荷坐标都在各自的盒内。由此可直接生成两套同源的有理矩阵，且所得包围也覆盖源证书所给的真实角读数。

每行 $D_h(v)$ 在 $v>0$ 上为正且严格递增。若两处荷坐标盒为 $[v_1^-,v_1^+]$ 与 $[v_2^-,v_2^+]$，复算先验证 $v_1^+<v_2^-$，再用 $D_h(v_2^-)/D_h(v_1^+)$ 与 $D_h(v_2^+)/D_h(v_1^-)$ 作比值双界，按各行复分量数乘幂求积。图算子、两个代表、区间端点与最终比较全由有理数给出。解析符号用于把外部角度证书接到这些有理输入。

## 共同质量平方移量

设 $t$ 是对所有行同时施加的无量纲平方质量移量，$R(t)=\prod_r[D_{h_r+t}(v_{2,r})/D_{h_r+t}(v_{1,r})]^{N_r}$，其中 $N_r$ 为该行的复分量数。其一阶对数导数用 $R'(t)/R(t)$ 定义。求导只需偶块，奇块对两处相消。每行每处代入下式，再取第二处减第一处并乘 $N_r$ 求和

$$
\frac{\partial_hD_h(v)}{D_h(v)}
=\frac{2(h+4)}{h(h+8)+4v}
+\frac{6(h+12)}{(h+8)(h+16)+4v}
+\frac{6}{h+8}+\frac{2}{h+16}.
$$

对任意正整数 $j$，偶块的逆 $j$ 次幂迹为

$$
(C-a)^{-j}+(C+a)^{-j}
=\frac{2\sum_{\ell=0}^{\lfloor j/2\rfloor}
\binom{j}{2\ell} C^{j-2\ell}(a^2)^\ell}{(C^2-a^2)^j}.
$$

当 $C>0$ 且 $0\le a^2<C^2$ 时，分子正且随 $a^2$ 非减，分母正且严格递减，所以这个迹随 $a^2$ 严格递增。对 $t\ge 0$ 两处所有行均满足这些条件，第二处 $v$ 较大，故其逆幂迹严格较小。在 $\partial_t^j\log R$ 中，第二处减第一处的迹差乘以 $(-1)^{j-1}(j-1)!$。因此对每个正有限阶 $j$ 都有 $(-1)^j\partial_t^j\log R>0$，零阶的 $\log R>0$ 来自 $R>1$。这些符号和导数界可以用有理式检验，无需求值对数。

对于坐标支持互不相交的扭转根，固定其他位和每对的奇偶后，选择其他对的字符，再对当前偶对作 $C\mp a$ 配对。当前坐标只改变偶对的 $a^2$，奇对的贡献固定。在所有模均为正的域内，这给出行列式对每个独立坐标的递增性，以及逆幂迹的反向单调性。整个偶重量字符集含当前偶对，故完整乘积的单调性为严格。

## 复算与适用范围

在本目录用 Python 3 标准库运行。默认检查零移量处一至四阶的严格符号。传入命令行参数可指定更高的有限阶，例如 `--order 12`。

~~~sh
python3 -B ch39-finite-binary-a4-two-actual-zero-determinants.py
~~~

二元图是新选定的有限周期模型。连续周期标量塔的标尺匹配仍需确定同一格距下的归一、离散谱到连续谱的误差界，以及适用于两边的阈值或势减除。两枚差钟的行列式排序属于这 168 个标量分量，原五座 Dirac 塔、相互作用和主联络产生半周真空的条件仍待给定。[连续周期塔与相对势][certificate] · [全圆径向证书][radial]

《OMEGA MATH》引用经典分析层冻结的 RH 声明 <code>D5/S3/Zeros/GRH.riemannHypothesis</code>。该声明确定全局临界线定位，两枚实际编号及其差钟盒由已有的有限证书提供。这里给出有理矩阵及书面推导的 Python 复算，结论限于上述有限模型。在严格 OmegaMath 内部重构 ζ 谱理论仍是书中列出的开放问题。[OMEGA MATH 的证据说明][omega] · [经典分析层冻结记录][rh]

[replay]: ch39-finite-binary-a4-two-actual-zero-determinants.py
[certificate]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[certificate-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.py
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
