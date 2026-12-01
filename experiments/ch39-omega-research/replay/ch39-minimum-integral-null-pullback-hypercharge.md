# 五步四环面上按最小迹选择超荷拉回

在公开提交 33d7380518bf00d384d59afd3a896b5348af5751 的五步度量与短味零平面上，**非零整格、\(G\)-自伴、半正定的拉回中，唯一的最小迹算子是原来的 \(P=(E_3-E_4)\otimes(e^3-e^4)\)**。最小迹为 \(2\)，次小迹为 \(4\)。如果同时允许选长味线，且规则只读取无标记通量并满足 \(A_5\) 等变，长味线的最小迹为 \(6\)，所以仍唯一选出短味线和 \(P\)。以下为该模型前提下的书面推导与精确复算。[固定公开实验](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md)

## 候选类与有限性

记 \(\Lambda=\mathbb Z^4\)，\(T=\mathbb R^4/\Lambda\)，\(E_i\) 为标准基，\(e^i\) 为对偶基。五步为 \(d_i=E_i\)（\(i\le4\)）及 \(d_5=-\sum_iE_i\)。固定 \(G=I_4-J_4/5\)，短形式 \(u=e^{12}\) 的零平面为 \(N_u=\operatorname{span}_{\mathbb R}(E_3,E_4)\)。长形式 \(v=\sqrt5\,\star_Gu\) 的零平面为 \(N_v=N_u^{\perp_G}\)。这里的零平面指二形式的核。

对指定平面 \(N\)，在满足 \(A\Lambda\subseteq\Lambda\)、\(A\ne0\)、\(\operatorname{im}A\subseteq N\)、\(A^{\mathsf T}G=GA\succeq0\) 的线性环面自同态中最小化 \(\operatorname{tr}A\)。自伴使 \(A|_{N^{\perp_G}}=0\)，故 \(A=A|_N\circ\Pi_N\)，其中 \(\Pi_N\) 为实正交投影。对 \(B=G^{1/2}AG^{-1/2}\)，其谱非负且 \(\|B\|_2\le\operatorname{tr}B\)。\(G\) 的最小、最大特征值分别为 \(1/5,1\)，故 \(\|A\|_2\le\sqrt5\,\operatorname{tr}A\)。迹上界给出逐项有界的整数搜索。短平面有迹 \(2\) 的显式可行算子，检查迹至多 \(2\) 就能决定最优性。

## 短零平面

### 秩一分类

整矩阵的像线有本原格向量 \(z=aE_3+bE_4\)，其中 \(\gcd(a,b)=1\)。整性给出 \(A=z\otimes\lambda\)，\(\lambda\in\Lambda^*\)，因为像直线上的每个格向量都是 \(z\) 的整数倍。由 \(G\)-自伴性，\(\lambda\) 平行于 \(Gz\)。写 \(s=a+b\)，则

$$
5Gz=(-s,-s,5a-s,5b-s)^{\mathsf T},\qquad
g=\gcd(s,5a,5b)=\gcd(5,s).
$$

因此同向本原共向量为 \(\ell_z=5Gz/g\)（按对偶基读作行向量），而半正定性与非零性给出 \(A=mz\otimes\ell_z\)、\(m\in\mathbb Z_{>0}\)。取 \(t=a-b\)，则

$$
\operatorname{tr}A=m\frac{Q(a,b)}{g},\qquad
Q(a,b)=4a^2-2ab+4b^2=\frac{3s^2+5t^2}{2}.
$$

- \(g=1\) 时，\(Q=3(a^2+b^2)+(a-b)^2\)。整数单位向量给 \(Q=4\)，其余整数向量给 \(Q\ge6\)。
- \(g=5\) 且 \(s\ne0\) 时，\(|s|\ge5\)，故 \(Q/g\ge15/2\)，整性给 \(Q/g\ge8\)。取 \((a,b)=(3,2)\) 达到 \(8\)。
- \(s=0\) 时，本原性给 \((a,b)=\pm(1,-1)\)。两种符号产生同一矩阵 \(P\)，所有正整数倍的迹为 \(2m\)。

这枚举了迹至多 \(4\) 的全部秩一算子。除 \(P\) 外，它们是 \(2P\)、\(E_3\otimes(-e^1-e^2+4e^3-e^4)\) 和 \(E_4\otimes(-e^1-e^2-e^3+4e^4)\)。

### 秩二下界及取等

设 \(A|_{N_u}=M\)，在 \((E_3,E_4)\) 基下 \(M\) 为整数矩阵。短平面的 Gram 矩阵为 \(H=\frac15\left(\begin{smallmatrix}4&-1\\-1&4\end{smallmatrix}\right)\)，故 \(\Pi_uE_1=\Pi_uE_2=-(E_3+E_4)/3\)。因为 \(A\) 经 \(\Pi_u\) 分解，整性恰要求 \(M(1,1)^{\mathsf T}\in3\mathbb Z^2\)。模 \(3\) 时 \(M\) 杀掉非零向量 \((1,1)^{\mathsf T}\)，所以 \(3\mid\det M\)。秩二和半正定性给两个严格正的特征值，故

$$
\operatorname{tr}A=\operatorname{tr}M\ge 2\sqrt{\det M}\ge2\sqrt3>3.
$$

取 \(M=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\)，其特征值为 \(3,1\)，且 \(HM\) 对称。由它得到的整矩阵迹为 \(4\)。若 \(M=\left(\begin{smallmatrix}p&q\\r&s\end{smallmatrix}\right)\) 取到迹 \(4\)，置 \(t=q-r\)、\(h=q+r\)。自伴给 \(s-p=4t\)，因而 \(16-4\det M=15t^2+h^2\)。正行列式为 \(3\) 的倍数且至多 \(4\)，故 \(\det M=3\)，\(t=0,\ h=\pm2\)。行和被 \(3\) 整除只允许 \(h=2\)。这是唯一的秩二迹 \(4\) 见证。

$$
P=\begin{pmatrix}0&0&0&0\\0&0&0&0\\0&0&1&-1\\0&0&-1&1\end{pmatrix},
\qquad
A_{\operatorname{tr}=4,\ \mathrm{rank}=2}
=\begin{pmatrix}0&0&0&0\\0&0&0&0\\-1&-1&2&1\\-1&-1&1&2\end{pmatrix}.
$$

综上，迹 \(2\) 恰有一个解，迹 \(4\) 恰有四个解。若把实正交投影视为候选，\(P/2\) 的非整条目已展示环面格条件的作用。

## 二十个背景与长零平面

五步的两两内积满足 \(G(d_i,d_j)=\delta_{ij}-1/5\)，故偶置换给保向整等距 \(R\)。主动拉回 \(u'=R^*u\) 的零平面是 \(R^{-1}N_u\)，而 \(A\mapsto R^{-1}AR\) 双射地搬运全部候选并保持迹。短形式的非零面读数定位有向三角形 \(\{1,2,5\}\)。保持其取向并固定短形式的偶置换在三角形上只可作循环，补顶点不能互换。稳定子是 \(\langle(1\,2\,5)\rangle\simeq C_3\)，固定 \(N_u\) 上的每个向量。长形式及第三条形式由短形式、度量和取向决定，同一稳定子固定整组通量。于是通量轨道大小为 \(60/3=20\)，每个背景上的短平面最优解是同一 \(P\) 的搬运。公开实验对完整联络作拉回时另行搬运其平坦数据和磁势换框。[原双钟中的标记与稳定子](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md#五步标记和-a_5)

在 \(N_v\cap\Lambda\) 的整基 \((E_1-E_2,\,3E_1+E_3+E_4)\) 上，三循环的矩阵为

$$
C=\begin{pmatrix}-2&-3\\1&1\end{pmatrix},
\qquad \det(\lambda I-C)=\lambda^2+\lambda+1.
$$

只读无标记通量的等变规则在所选代表上必须与 \(C\) 对易。\(C\) 无实特征线。若 \(A|_{N_v}\) 的两个实特征值不同，\(C\) 会保持各自的特征线。由自伴性，余下情形只能是 \(A|_{N_v}=\alpha I\)，即 \(A=\alpha\Pi_v\)，其中 \(\alpha>0\)。系数和最小矩阵为

$$
\Pi_v=I-\Pi_u=\begin{pmatrix}
1&0&0&0\\0&1&0&0\\1/3&1/3&0&0\\1/3&1/3&0&0
\end{pmatrix},\qquad
3\Pi_v=\begin{pmatrix}
3&0&0&0\\0&3&0&0\\1&1&0&0\\1&1&0&0
\end{pmatrix}.
$$

整性恰要求 \(\alpha\in3\mathbb Z_{>0}\)，最小迹为 \(6\)。所以若允许任选一条磁零线丛，并在它的零平面内选择算子，只读通量的条件下仍由短线取得唯一的全局最小值 \(2\)。若还给规则完整标记或完整扭转联络，输入的稳定子可能缩小。此时单凭 \(A_5\) 协变不能要求该输入下的算子与这里的整个 \(C_3\) 对易。

### 长平面在带标记时也有迹二

长零格的向量写成 \(z=(a+3b,-a,b,b)\)，且 \(Gz=(a+2b,-a-b,0,0)^{\mathsf T}\)。若 \(\gcd(a,b)=1\)，则 \(Gz\) 本原，因为这两个非零位置的系数矩阵行列式为 \(1\)。所以秩一候选的最小倍数给

$$
\operatorname{tr}(z\otimes Gz)=|z|_G^2
=2a^2+6ab+6b^2=\frac{(2a+3b)^2+3b^2}{2}.
$$

这个正整数是偶数。等于 \(2\) 时的向量除整体符号外恰为 \(E_1-E_2,\ E_1-d_5,\ E_2-d_5\)。对应三枚迹 \(2\) 的秩一算子被 \(C_3\) 循环置换。任一秩二候选若迹不大于 \(2\)，其整限制的正行列式至少 \(1\)，算术几何均值迫使两个特征值同为 \(1\)。自伴迫使 \(A=\Pi_v\)，其三分之一条目排除整性。因此带标记时跨两平面共有四枚并列最小解，而固定短平面的唯一性与是否要求协变无关。

## 符号、格条件和原谱的适用范围

- **符号。** 换 \(z\) 为 \(-z\) 会同时反转 \(\ell_z\)，保留 \(P\)。允许负自伴算子时，\(-mP\) 使迹向下无界。若另行反转中心嵌入的符号并保留原味扭转，原 \(Q,d^c\) 同谱恒等式一般失效。例如在角 \((1/10,0)\) 上，反号后的短线周期字符分别为 \((0,1/10)\) 和 \((-3/10,2/10)\)，最低 \(D^2/(4\pi^2)\) 分别为 \(1/75\) 和 \(2/15\)。短零格逆 Gram 的最小特征值为 \(1\)，任一非零整数位移至少留下一维绝对值 \(7/10\)，故给出这两个最低值的都是零位移。这里检验的是角环面恒等式，角对是有理反例。
- **整性。** \(A\Lambda\subseteq\Lambda\) 是线性矩阵在原四环面上下降为自同态的准确条件。允许任意正有理或正实尺度时，取 \(\varepsilon P\) 令迹趋于 \(0\)，下确界不取到。若直接定义超荷角色，整数倍的 \((x-y)\ell\) 都能在钟角环面上定义。通过线性拉回来选择这些倍数才会用到本公设。加入常量平移时，短线沿零平面周期的和乐与基点无关。把钟角提升改为 \((x+m,y+n)\)，则下式的 \(\chi\) 只增加整角色 \((m-n)(e^3-e^4)\)。
- **同源超荷。** 令 \(d=E_3-E_4\)，\(\ell=e^3-e^4\)。沿 \(d\) 的和乐为 \(e^{2\pi i(x-y)}\)，其磁积分与过渡项都为零。选择公设给 \(P=d\otimes\ell\)，所以 \(P^*L_u\) 是平坦线，其角色为 \(\chi=(x-y)\ell\bmod\Lambda^*\)。按公开模型固定的中心嵌入 \(h\mapsto\operatorname{diag}(h^{-2}I_3,h^3I_2)\)，各权用 \(\mathcal H^{6Y}\)，给定原味联络后没有额外角参数。长平面上的超荷角色为零，因为 \(\ell|_{N_v}=0\)。[原实验的同源和乐与中心表示](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md#商群表示与实际三重核)

对原实验的味符号，\(Q\) 取 \((q,\epsilon)=(1,1)\)，\(d^c\) 取 \((2,-1)\)。短线上作用于钟角列向量的矩阵满足

$$
B_Q=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad
B_{d^c}=\begin{pmatrix}1&-2\\-2&1\end{pmatrix}
=-\begin{pmatrix}0&1\\1&0\end{pmatrix}B_Q.
$$

坐标交换并同时反号保持整数动量格和短平面谱二次型，同时交换两条短周期上的半整自旋角。周期自旋的两角均为零，故 \(Q,d^c\) 具有所有高度的短线简并。对任意整数 \(q\) 与味符号 \(\epsilon=\pm1\)，短线扭转行列式为 \(\epsilon(\epsilon+2q)\ne0\)。沿用原始钟频比无理、长线扭转与满秩线谱的证据，七个带荷权在每个正高度和全部 \(16\) 种自旋结构保有 \((3,0)\)。[原实验的谱公式](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md#两枚实际零点的首-landau-层以下谱)

固定数值证书已复算两枚实际零点 \(99596\)、\(4194321\)，两处累计计数分别为 \((99595,99596)\)、\((4194320,4194321)\)。在原实验的周期自旋及共同质量单位下，首两项非普适一圈投影跳量来自 \(e^c\) 与 \(Q+d^c\)，分别为 \((4/5,0)\) 与 \((-8/5,0)\)。\(L\) 的跳量为 \((-4/15,2/3)\)，与 \(e^c\) 的子式为 \(8/15\)。这里的全秩是给定输入下的分段一圈阈值响应。[原实验的一圈差及区间证书](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md#一圈规范差)

最小迹原则是新增的选择公设。它以固定五步度量、周期格、短味平面或无标记通量等变性为前提。原钟向味联络的注入、中心超荷嵌入与味符号仍取自公开模型。由同一主联络推出这条选择原则、绝对质量尺度和完整统一可观测量仍属开放问题，原书四问的第一性原理完成数仍为 \(0/4\)。[原书四问](../books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [统一专著证据边界](../books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录运行下列命令。第一条用 Python 标准库的整数和有理数输出低迹矩阵、六十次 \(A_5\) 搬运和超荷矩阵。第二条直接复用公开零点证书，由其核对固定依赖的 SHA-256，并使用单线程 Arb 区间复算实际零点与阈值。有限枚举的覆盖界见上述证明。[最小迹复算](ch39-minimum-integral-null-pullback-hypercharge.py) · [固定公开复算](https://github.com/the-omega-institute/trureturing-experiments/blob/33d7380518bf00d384d59afd3a896b5348af5751/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.py)

~~~sh
python3 -B ch39-minimum-integral-null-pullback-hypercharge.py
python3 -B ch39-hypercharge-from-native-short-flavor-line.py
~~~
