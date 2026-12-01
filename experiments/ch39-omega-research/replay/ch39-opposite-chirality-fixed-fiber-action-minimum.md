# 五个固定点纤维相同的反手征瞬子与最小 Yang–Mills 作用

在原生标记四环面 \(X=\mathbb R^4/\mathbb Z^4\) 上，使用 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)、原物理取向和同一个五步生成元 \(R\)。固定首枚实际零点的自由五点 Serre 瞬子在五个固定点上的 \(SU(2)\) 共轭类。允许全局等变丛随候选改变时，标准迹 Yang–Mills 作用的最小值是 \(16\pi^2\)，由一个荷 \(-2\) 的不可约反自对偶联络达到。原荷 \(+3\) 自对偶联络的作用为 \(24\pi^2\)。本文用书面证明和有限复算。 [固定共振源文 b4268aef][resonance] · [同提交复算][resonance-py] · [固定实验树 c93ba236][earlier] · [首枚实际零点的自由轨道][orbit]

## 1. 固定荷三参考解的五处纤维

写 \(v_j=e_{j+1}\)（\(0\le j\le3\)）、\(v_4=-\sum_{j=0}^3v_j\)，下标按模五取值。\(R v_j=v_{j+1}\)，且 \(\det(R^k-I)=5\) 对 \(1\le k\le4\) 成立。令 \(s=(-4,-3,-2,-1)^{\mathsf T}/5\)，则 \(Rs-s=e_1\)。因此固定点正好是 \(p_t=[ts]\)，\(t=0,1,2,3,4\)。记 \(\zeta=\exp(2\pi i/5)\)，纤维权 \(u\) 指 \(R\) 在纤维上直接作用为 \(\zeta^u\)，截面作用在自变量上使用 \(R^{-1}\)。下文 \(\pm u\) 表示一对无序权 \(\{u,-u\}\)。

在原构造的辅助复结构 \(J\) 中，复取向与物理取向相反。以 \(12,13,14,23,24,34\) 为分量序，主极化 \(f=(0,1,-1,0,1,0)\) 的复自交数为 \(2\)。令 \(L_0\) 是唯一对称且 \(R\) 不变的 \(f\) 类线丛，在 \(p_0\) 定规范使其纤维权为零。按 Appell–Humbert 乘子，模二精化在四个基向量上均取 \(1\)，而 \(R(ts)-ts=te_1\) 及 \(f(ts,te_1)=t^2/5\) 给出 \(L_0\) 的纤维权

$$
w_t=5\left(\frac{t+t^2/5}{2}\bmod 1\right)=3t^2\bmod5,\qquad
(w_t)=(0,3,2,2,3).
$$

复切权为 \(1,3\)，所以函数权为 \(4,2\)，自然典范线 \(K_X\) 的权为 \(1\)。全纯 Lefschetz 迹给 \(H^0(L_0^2)\) 的权 \(0,1,3,4\)，每权一次。 [归一化纤维权与 Lefschetz 迹][punctual-chars] · [全纯 Lefschetz 公式](https://annals.math.princeton.edu/1967/86-2/p01)

首钟轨道 \(Z=\{\tau v_j\bmod\mathbb Z^4\}\) 的首枚实际正零点相位为 \(\tau=0.92708282782569018223\ldots\) 周。已有外向区间证书验证五点中任四点对 \(L_0^2\) 的取值同构，并验证稳定性所需的 theta 避让。自由轨道上的 \(H^0(K_X L_0^2|_Z)\) 是正则表示。取值像的四个权来自 \(H^0(L_0^2)\) 加 \(1\)，故余核缺失权为 \(3\)，其对偶 Ext 线权为 \(-3\)。令 \(L=L_0\otimes\chi^r\)，其中 \(\chi(R)=\zeta\)。要让 Serre 扩张 \(0\to L^{-1}\to E_{+3}\to L I_Z\to0\) 的非零 Ext 类不变，需 \(-3-2r=0\bmod5\)，故 \(r=1\)。任四点取值同构使 Ext 类的五个局部分量均非零。固定两端后的扩张自同构由 \(\operatorname{Hom}(L I_Z,L^{-1})=H^0(L_0^{-2})=0\) 控制，因此不变类给出满足群律的提升。两端行列式字符相消，点集外的行列式平凡化跨有限集延拓。五个 \(p_t\) 均在 \(Z\) 外，那里正合列作为有限群表示分裂，故参考纤维权为 \(\pm(w_t+1)\)。复 \(c_2\) 的积分为 \(|Z|-2=3\)，即物理荷 \(k=\langle\operatorname{ch}_2(E),[X]_{\rm phys}\rangle=+3\)。任一满足同样自由轨道、四点取值及稳定条件的 Serre 输入沿用这套权。 [首枚实际零点的区间证书][orbit] · [同题复算][orbit-py]

## 2. 原生反定向等距与逐点拉回

用 \(A_a v_j=v_{aj}\) 定义 \(a=2,3\) 的整线性映射。由原步的唯一关系 \(\sum_jv_j=0\) 和 Gram 配对 \(G_0(v_i,v_j)=\delta_{ij}-1/5\)，步置换给出格等距。两个乘法置换各在非零的四个下标上是四循环，其行列式为 \(-1\)。在标记基中的矩阵及拉回二形式为

$$
\begin{aligned}
A_2&=\begin{pmatrix}
1&0&-1&0\\0&0&-1&1\\0&1&-1&0\\0&0&-1&0
\end{pmatrix},
& A_2^* f&=P,\\
A_3&=\begin{pmatrix}
1&0&0&-1\\0&0&1&-1\\0&0&0&-1\\0&1&0&-1
\end{pmatrix},
& A_3^* f&=-P,\qquad P=(1,0,0,1,0,1).
\end{aligned}
$$

逐基核对给 \(A_a R=R^a A_a\)。在覆盖空间直接算得 \(A_2s=3s+(2,2,1,1)^{\mathsf T}\) 和 \(A_3s=2s+(1,1,1,0)^{\mathsf T}\)。若取正号生成元 \(-s\)，两式整体取负，固定点下标仍乘 \(a^{-1}\)。更一般的原步置换 \(j\mapsto aj+b\) 是 \(R^b A_a\)，在固定点上与 \(A_a\) 相同。若再平移 \(cs\)，得到 \(\varphi_{a,b,c}=T_{cs}R^b A_a\)，仍有 \(\varphi_{a,b,c}R=R^a\varphi_{a,b,c}\)，其固定点下标映射为 \(t\mapsto a^{-1}t+c\)。若 \(\widetilde R\) 是源丛的提升，在拉回丛上令同一个底生成元 \(R\) 作用为 \((x,e)\mapsto(Rx,\widetilde R^{\,a}e)\)。所以原纤维指数 \(u\) 要乘 \(a\)，并且须在源点 \(p_{a^{-1}t+c}\) 读取。 [整数与有理矩阵复算][replay]

取原点的直切线四阶喷射 \(X_4(0)\)，在复线性仿射坐标 \((x,y)\) 的理想是 \((y,x^4)\)。四阶喷射的接触、局部自由性与稳定性已由原证书给出。为核对提升，二阶 theta 截面在对称原点框中全偶，所以取 \(x^3\) 系数的泛函消去取值像，且它在商环的 socle 上非零。其权条件是 \(2r+1+3\cdot4=0\bmod5\)，即 \(r=1\)。四阶喷射原文用拉回权，原文的 \(4\) 对应这里直接作用的 \(1\)。在 \(p_0\) 处，商 \(L I_Z\) 的两个极小生成元权为 \(1+2\) 与 \(1+4\cdot4\)，即 \(3,2\)。它们给出 \(E_{+2}|_{p_0}\) 的两权，因为秩二局部自由扩张向这个二维最小生成空间满射。其余四点仍取 \(\pm(w_t+1)\)。这样同一规范下的两份源数据只在 \(p_0\) 有别。 [61933acbd 四阶喷射][jet] · [本地四阶喷射复算][jet-py] · [荷二分类及纤维权][punctual]

取 \(b=c=0\)。下表每列在同一个标记点读数。第二行只改变所读取的源点，第四行才把源纤维权乘以相应的 \(a\)。

| 同一点的比较 | \(p_0\) | \(p_1\) | \(p_2\) | \(p_3\) | \(p_4\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 参考 \(E_{+3}\) 的权 | \(\pm1\) | \(\pm1\) | \(\pm2\) | \(\pm2\) | \(\pm1\) |
| \(A_2\) 读取的源点下标 | \(0\) | \(3\) | \(1\) | \(4\) | \(2\) |
| \(E_{+2}\) 在上一行源点的权 | \(\pm2\) | \(\pm2\) | \(\pm1\) | \(\pm1\) | \(\pm2\) |
| \(A_2^*E_{+2}\) 的权 | \(\pm1\) | \(\pm1\) | \(\pm2\) | \(\pm2\) | \(\pm1\) |

\(A_3\) 读取的源点下标为 \((0,2,4,1,3)\)，再乘 \(3\) 得到同一结果。另一个源见证是在 \(p_2,p_{-2}\) 各取 \(X_2=(y,x^2)\)。分类表中两处共同 socle 权为 \(3\)，取值的两个相关导数均非零，故存在两个坐标均非零的消去关系。两支点所需的 theta 平移中心不同，故该对稳定。它的源线扭转是 \(r=3\)，而源丛五点权仍为 \((\pm2,\pm1,\pm2,\pm2,\pm1)\)。对这两个源见证以及 \(a=2,3\)，额外平移参数 \(c=0\) 是唯一保持目标逐点表的选择。在线上，拉回后的附加字符是相对于 \(A_a^*L_0\) 的 \(ar\bmod5\)，其中第二个见证经 \(A_2\) 拉回恰为 \(1\)。在秩二丛上统一按同一个底生成元读取各自保行列式的五阶提升。整个提升若乘标量角色 \(\chi^d\)，保行列式要求 \(2d=0\bmod5\)，故只允许 \(d=0\)。 [局部代数、jet 与稳定性][punctual] · [逐点复算][replay]

## 3. 作用下界与手征

固定保取向的底作用和上述五处 \(SU(2)\) 共轭类。任取两个这样的光滑等变 \(SU(2)\) 丛 \(E,E'\)。在每个固定点周围取互不相交的等变小球。球上可用不变联络的径向平行输运，把丛等变地平凡化为以中心纤维为表示的乘积丛。同一点的纤维表示共轭，故两份球模型按一个固定的 \(SU(2)\) 共轭元等变识别。删掉小球，将 \(X\) 的补集和反取向的 \(X\) 补集沿对应球面作恒等粘合，并用球模型的识别粘合丛。群在两侧补集和粘合球面上的作用都自由，所以所得定向闭四流形 \(M\) 自由覆盖商流形 \(M/C_5\)，粘合丛 \(V\) 是商丛 \(\overline V\) 的拉回。

为核对陈数差，可先把两份联络在球模型中用不变截断函数改成平直乘积联络，使改动后的小球及粘合领口曲率为零。原闭环面上的陈数各自保持。粘合后的 Chern–Weil 积分由两个补集给出，第二份带负号。因此

$$
k(E)-k(E')=\langle\operatorname{ch}_2(V),[M]\rangle
=5\langle\operatorname{ch}_2(\overline V),[M/C_5]\rangle\in5\mathbb Z .
$$

最后一项为五的倍数，因为 \(SU(2)\) 丛的 \(\operatorname{ch}_2=-c_2\) 是整类。以 \(E_{+3}\) 为参考，全部候选满足 \(k\equiv3\bmod5\)。故 \(|k|\ge2\)，且 \(|k|\le2\) 只容 \(k=-2\)。这一切除证明允许任意具有所给五处纤维类的光滑等变丛，包括没有 Serre 表示的丛。 [Chern–Weil 理论，Bott–Tu 第 IV 章](https://doi.org/10.1007/978-1-4757-3951-0)

由 Hermitian–Yang–Mills 定理和稳定性，源荷二丛有光滑不可约自对偶 \(SU(2)\) 联络。行列式度量归一后的唯一性使已取的等变提升保持该联络。取 \(A_2\) 拉回后，底度量仍为 \(G_0\)，物理取向按原标记保持用于积分。反定向等距满足 \(*_{\rm phys} A_2^*=-A_2^* {*_{\rm phys}}\)，所以拉回联络反自对偶，且荷变为 \(-2\)。辅助复结构一起拉回为 \(J_a=A_a^{-1}JA_a\)，Kähler 形式为 \(A_a^*\omega\)，主极化为 \(A_a^*f\)。拉回的复结构定向现在与原物理取向一致，复 \(c_2\) 仍为 \(2\)。在 \(J_a\) 中 \(R\) 的复切权为 \((a,3a)\)，其有序代表在 \(a=2,3\) 时分别为 \((2,1),(3,4)\)。若另外要求在原来的反向定向 \(J\) 上取迹零 Hermitian–Yang–Mills 联络，其本原 \((1,1)\) 曲率在物理取向下必为自对偶，所以只能给 \(k\ge0\)。 [荷二联络的存在与归一化][jet] · [Uhlenbeck–Yau 主定理](https://doi.org/10.1002/cpa.3160390714)

按基本表示的 \(-\operatorname{tr}_{\mathbb C^2}\) 取内积，有

$$
\mathcal{YM}(A)=\|F_A\|_2^2\ge8\pi^2|k|.
$$

物理自对偶或反自对偶时等号成立。故在指定局部数据的候选中最小值为 \(16\pi^2\)，每一个达到该值的联络都有荷 \(-2\) 且反自对偶。若限制荷为正，最小作用为 \(24\pi^2\)，由所取荷 \(+3\) 参考联络达到。两份见证的物理 \(c_2\) 积分分别为 \(+2\) 和 \(-3\)，因此互相之间不存在覆盖底空间恒等映射的全局丛同构。若固定参考丛本身，作用的绝对极小为 \(24\pi^2\)。

每个绝对极小联络都是不可约的。若有平行线，酉性和行列式平凡给两条对偶平行线。每条线的曲率是闭的反自对偶形式，故归一后是整 \(c_1\) 的调和代表。平坦环面上该代表为常系数，标记基下的分量是整数。原生矩阵 \(S=\sqrt5\,*_{\rm phys}\) 在整二形式基下有整数元，所以有理向量满足 \(S u=-\sqrt5 u\) 必为零。于是两条线曲率都为零，与荷 \(-2\) 矛盾。 [原生 Hodge 星矩阵][jet] · [整数复算][replay]

用原 \(D^+\colon S^+\to S^-\) 的手征约定，反自对偶使正手征的 Weitzenböck 曲率项消失。自旋结构与平坦酉线只给和乐乘标量，不可约性排除正手征平行截面。指标为 \(-2\)，所以对基本表示及其对偶，加任一平坦酉线扭转及任一自旋结构，每个绝对极小元的连续核都是 \((n_+,n_-)=(0,2)\)。参考荷三联络相应为 \((3,0)\)。在指定五处局部数据下，无符号标准迹作用给出的极小元具有参考解的相反手征。这个比较在连续欧氏模型内成立。Wilson 加权作用及共同主联络导出的物理量仍需各自的论证。第三十九章 §33.9 四问仍开放。 [固定实验的手征约定][earlier] · [Atiyah–Singer 指标定理](https://annals.math.princeton.edu/1968/87-3/p07) · [《量子计算的几何直觉》§33.9][four-questions] · [《Omega 统一》§15.3][roadmap]

## 4. 复算

在本目录运行下列命令。脚本复用本地荷二分类以及固定源的算术例程，校验输入 SHA-256，以整数及有理数检验等距、反定向、固定点、Hodge 星、两份荷二纤维表、附加平移及最小荷的算术。另运行首零点和四阶喷射原证书，分别检查参考解和源见证的输入。联络存在、切除同余及作用不等式由上面的书面证明给出。 [复算程序][replay]

~~~sh
python3 -B ch39-cyclic-serre-explicit-first-zero-theta.py
python3 -B ch39-four-jet-weierstrass-cyclic-charge-two.py
python3 -B ch39-cyclic-serre-punctual-charge-two.py
python3 -B ch39-opposite-chirality-fixed-fiber-action-minimum.py
~~~

Python 3.12.13 下四条命令均退出 \(0\)，标准错误为空。首零点证书使用 python-flint 0.9.0。新脚本的标准输出含末尾换行共 \(1297\) 字节，SHA-256 为 `1bf1b137805cd2116f70c3e386a915ebcfecc8973cfe9600f23507c8f1dfe77c`。

[resonance]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[resonance-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[earlier]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md#4-两手征核应力和味稳定子
[orbit]: ch39-cyclic-serre-explicit-first-zero-theta.md
[orbit-py]: ch39-cyclic-serre-explicit-first-zero-theta.py
[punctual]: ch39-cyclic-serre-punctual-charge-two.md
[punctual-chars]: ch39-cyclic-serre-punctual-charge-two.md#2-线性化固定点和局部方程
[jet]: ch39-four-jet-weierstrass-cyclic-charge-two.md
[jet-py]: ch39-four-jet-weierstrass-cyclic-charge-two.py
[four-questions]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[roadmap]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标
[replay]: ch39-opposite-chirality-fixed-fiber-action-minimum.py
