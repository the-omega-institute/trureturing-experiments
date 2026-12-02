# 全接收端置换的内部 Dirac 核

在共同源、每个标记可路由到全部 29 汇且保留普通有标号张量空间时，要求内部 Dirac 算子对全 $S_{29}$ 等变。任取对易群作用的分次，核的锐下界是 $K=22\,406\,631\,069\,732\,323$。若再要求内部净指标为 $+1$，锐下界升为 $K+16=22\,406\,631\,069\,732\,339$。若只要求核全属正手征，$K$ 可达，指标为 $K$。单正手征与指标 $+1$ 无法同时满足。[路由输入][routing] · [整数复算][replay]

## 表示与锐性

取 $M=609$、$r=29$、$N=21M=12789$、$b=19^M$。令 $L=\mathbb C^{29}$ 为汇标签的置换表示。状态空间为 $V=L^{\otimes N}\otimes(\mathbb C^b)^{\otimes r}$，群同时重标记每个源标记的目标汇，并普通无符号置换 $r$ 个汇张量因子。每个汇因子有 $M$ 份十九态壳。

在分解 $V=\bigoplus_{\lambda\vdash29}S^\lambda\otimes\mathbb C^{m_\lambda}$ 中，令 $f^\lambda=\dim S^\lambda$。群不作用于重数空间，对易群的算子在每个等型块上只能作用于重数因子。记两种分次的重数为 $p_\lambda,q_\lambda$，差为 $d_\lambda=p_\lambda-q_\lambda$。自伴奇算子的两个非对角块互为伴随。跨分次的块若有秩 $a_\lambda$，两种核重数恰为 $p_\lambda-a_\lambda$、$q_\lambda-a_\lambda$。因此指标为 $\sum_\lambda f^\lambda d_\lambda$，而最小核维为 $\sum_\lambda f^\lambda|d_\lambda|$。把每块的 $\min(p_\lambda,q_\lambda)$ 对基向量做自伴交换可取到该值。允许的 $d_\lambda$ 恰满足 $d_\lambda\equiv m_\lambda\pmod2$、$|d_\lambda|\le m_\lambda$。

分次自由时取 $d_\lambda=0$ 或 $+1$，分别对应偶、奇重数，得到全正手征的最小核 $K=\sum_{m_\lambda\ \mathrm{odd}} f^\lambda$。若只要求循环子群 $C_{29}$ 等变，每个非恒等元素在 $L$ 上的迹为零，故在 $V$ 上也为零。各个一维角色的重数同为奇数 $29^{N-1}b^{29}$。此时锐下界为 29，取 15 正、14 负也可在 29 维核上得到指标 $+1$。

## 两条整数路径

- **钩长与路由分组。** Schur–Weyl 给出壳张量的初始重数 $s_\lambda(1^b)$。钩内容积公式给出二进赋值 $\sum_{(i,j)\in\lambda}v_2(b+j-i)-v_2(h_{ij})$。按路由词各位置标签相等的方式分组。$k$ 个不同标签对应 $S(N,k)$ 个集合分拆，每个给出稳定子为 $S_{29-k}$ 的单个传递置换模。与壳张量相乘后，每项用 Young 分支做 $k$ 次限制与 $k$ 次诱导，系数取第二类 Stirling 数的奇偶。
- **Jacobi–Trudi 与单步张量。** 取 $\det(h_{\lambda_i-i+j})$ 于 $\mathbb F_2$。负指标置零，非负指标由 Lucas 判据给出 $h_j=\binom{b+j-1}{j}\bmod2$，恰在 $j\mathbin{\&}(b-1)=0$ 时为一。每乘一次 $L$ 即从 $S_{29}$ 限制到 $S_{28}$ 再诱导回来。$L$ 的字符值皆为 $0,\ldots,29$ 内的整数，故 $\prod_{k=0}^{29}(L-k)=0$ 在整数表示环成立。模二得到 $L^{15}(L-1)^{15}=0$，再乘 $(L-1)$ 得 $L^{31}=L^{15}$。$N$ 可减至 21 次。
- **交叉核验。** 两法在全部 4565 个分拆上逐项一致。初始有 136 个奇重数，乘路由张量后有 1150 个。Specht 维数用钩长公式与 Young 分支计数交叉核对。另以 $S_3$ 普通字符内积检验 70 组小例，覆盖 $b=3,\ldots,9$ 与 $N=0,\ldots,9$。[整数复算][replay]

## 指标一多出的 16 维

因为 29 为素数，非钩形 $\lambda$ 的钩长全小于 29 时，$f^\lambda$ 被 29 整除。腿长为 $k$ 的钩形维数是 $\binom{28}{k}\equiv(-1)^k\pmod{29}$。奇重数分拆里有 12 个钩形，其中 5 个的维数为 $1\bmod29$，7 个为 $-1\bmod29$。

以 $u$ 表示核中钩形 Specht 表示的总副本数，计两种手征。秩公式给出 $u$ 为偶数且至少 12。每份钩形对指标的模 29 贡献可用 $+1$ 或 $-1$ 表示，所得整数和为偶数，绝对值至多 $u$。指标 $+1$ 所在同余类离零最近的偶数是 $-28$，故 $u\ge28$。在原锐下界的 12 份以外，至少再留 16 份。每份维数至少一，故核维至少 $K+16$。

达到式在符号表示的重数空间额外留 16 份。符号表示已是奇重数，并且 $L^{\otimes N}$ 的不变线与汇张量的反对称张量给出至少 $\binom b{29}\ge17$ 份。把这 17 份置于负手征，其余每个奇重数钩形留一份，方向选到各自对指标的余数为 $-1$。钩形的精确指标是 53,729,925。

余下 1138 个奇重数非钩形各留一份。把它们的维数除以 29 后，权重和为 772,642,446,512,440。要使总指标为一，应选负手征子集，其权重和须为 $(29\cdot772\,642\,446\,512\,440+53\,729\,925-1)/58=386\,321\,224\,182\,598$。达到式选了 124 个。复算程序按 $(f^\lambda/29,\lambda)$ 排序，预留最轻的 32 项，从重到轻选取其余项，再以 18 个指定小项补齐精确余数。逐项重算得到两种核维 $(11\,203\,315\,534\,866\,170,\ 11\,203\,315\,534\,866\,169)$，故指标为 $+1$，核维恰为 $K+16$。全局翻转分次给出指标 $-1$ 的达到式。[指标图][figure] · [子集见证][replay]

## 适用范围

若三份同手征几何零模来自原几何算子，并采用分次张量积的分离 Dirac 形式，则平方是两项非负平方之和，核为两个因子的核张量积。此时自由内部分次下的总核至少为 $3K=67\,219\,893\,209\,196\,969$。内部指标 $+1$ 的达到式给出该形式下的总指标 $+3$ 和总核 $67\,219\,893\,209\,197\,017$。固定这项几何指标与分离形式时，总指标恒为 3 的倍数。[几何三模输入][geometry]

这些数字量化把全部有标号路由自由度与全汇置换共同留作传播自由度的有限表示代价。粒子谱还需要由统一作用给出的物理分次、带荷内容、局域传播、平方算子与低能耦合。固定额外条件后，上述同一表示内的下界仍成立，达到式需要另行核对。投影、改换带符号张量规则或只保留较小的实际对称群会改变输入。

冻结 RH 提供非平凡零点的临界线位置。本核计数是有限整数证书，输入来自 Wilson 路由模型。把连续角盒落实到实际编号仍需要对相应窗口的零点计数与相位区间证书。物理作用能否实现上述全置换传播和所需谱依然开放。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限编号证书示例][zeros]

## 复算

在本目录或复算包解压目录运行 Python 3.9 或更新版本。程序使用标准库，输出核维、指标见证检验结果和逐分拆奇偶支撑的 SHA-256。

~~~sh
python3 -B ch39-full-receiver-dirac-kernel.py
~~~

[replay]: ch39-full-receiver-dirac-kernel.py
[figure]: ch39-full-receiver-dirac-kernel.svg
[routing]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[geometry]: ch39-three-family-cartan-native-metric-discriminant.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-two-fixed-mass-actual-zeros.md
