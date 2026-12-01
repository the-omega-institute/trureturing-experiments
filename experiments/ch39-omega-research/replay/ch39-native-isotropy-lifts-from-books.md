# 五步 Wilson 正谱在五角星环面上的局部字符

书中给定的自由五步 Wilson 核在三物种质量窗内有一个秩二 \(C_5\) 等变正谱丛。用实验给定的五角星主极化把位置环面识别到 Bloch 环面后，五处正谱纤维的权恰为 \(\pm(\ell(P_j)+1)\)。算法只使用核、质量窗和标记。原点归一的 theta 线给 \(\ell=(0,3,2,2,3)\)，其未平移的成对权可由 \(L_0\oplus L_0^{-1}\) 实现。现有物理味丛要采用 Wilson 正谱的权，还缺少一条把它的五处纤维作用与正谱联系起来的规则。两种公开荷二反例各保留四处读数而改变第五处。 [《Omega 统一》§7.2.2][five-book] · [《量子计算的几何直觉》§33.9.4 的左手正谱约定][positive-book] · [Serre 角色][family]

## 1. 次序、取向与两种环面

固定 `b4268aef0620204f39eb346a5c4f4520d944cd6e` 的秩五共振文及代码给出 \(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)、\(1234\) 物理取向、原短线及超荷。原三条味通量是 \(u=e^{12},\,v=\sqrt5\,*_{\rm phys}u,\,w=-u-v\)，新增对偶短线带六阶平坦扭转。固定 `c93ba23686a3890d7ccfe5c81ff18b636f90c038` 上的不可约连续例给出自对偶性、应力和手征约定，同树的类空极化研究给出七权阈值边界。原 \(R^*u\ne u\)，因为 \(u(v_1,v_2)=1\) 而 \(u(v_2,v_3)=0\)。早期 \(A_5\) 拉回同步搬运通量、补边和联络，得到协变族。固定共振背景的稳定子需要另外验证。 [秩五共振][resonance] · [源复算][resonance-py] · [早期不可约连续联络][early] · [同树类空阈值][spacelike] · [短线的搬运](ch39-hypercharge-from-native-short-flavor-line.md)

取列向量 \(v_i=e_i\ (1\le i\le4)\)、\(v_5=-\sum_{i=1}^4 e_i\)，\(Rv_i=v_{i+1}\)，下标模五。\(R^{\mathsf T}G_0R=G_0\)。非交换输运取有序 \(T_5=(T_1T_2T_3T_4)^{-1}\)，五项有序积为一。循环搬运整个五元组将闭合积作共轭，任意重排一般会改变积。固定背景能否在该搬运下由规范变换复原，是另一条方程。自由动量取 \(p_i=2\pi p(v_i)\) 且 \(\prod_i e^{ip_i}=1\)，旋转通过 \(p\mapsto p\circ R^{-1}\) 排列五个角。\(X=\mathbb R^4/\Lambda\) 是位置环面，\(X^\vee=\operatorname{Hom}(\Lambda,\mathbb R/\mathbb Z)\) 是动量环面。可直接复用的书中约定是上述有序闭合、正谱选择及物理 Clifford 取向。核对的相关书文和实验里未确认另有名称为 “AA” 的固定点纤维规则。 [五步核][five-book] · [原自由符号与磁链次序](ch39-native-five-step-species-three-vs-nine.md#同一个自由符号的质量相图) · [有序非交换与左手正谱][positive-book]

《量子计算的几何直觉》§32.5.3 的五边形与五角星给两个无向圆弧保真度，倍角互换 \((\varphi+1)/4\) 与 \((2-\varphi)/4\)。实验另给有向整形式 \(f(v_i,v_{i+2})=1,\ f(v_i,v_{i+1})=0\)。按 \(12,13,14,23,24,34\)，\(f=(0,1,-1,0,1,0)\)。同样的 \(G_0,R\) 还保留 \(h=(1,0,0,1,0,1)\)，\(ah+bf\) 的物理 Pfaffian 为 \(a^2-ab-b^2\)。\(f\) 的物理 Pfaffian 为 \(-1\)，以它为正的复取向是物理的反向。两复切线的权为 \(1,3\)，自然典范线权为 \(-1-3=1\bmod5\)。 [五角星的标量读数][pentagon-book] · [循环实验的整不变格及复结构](ch39-cyclic-five-step-orbit-serre-index.md)

取 \(\zeta=e^{2\pi i/5}\)。纤维用 \(R\) 正向送出，截面用 \((R\sigma)(x)=R_{\rm fib}\sigma(R^{-1}x)\)。令 \(s=(-4,-3,-2,-1)/5\)。\((R-I)s=e_1\) 且 \(|\det(R-I)|=5\)，所以 \(P_j=js\bmod\Lambda\)，\(j=0,1,2,3,4\) 是全部固定点。各 \(R^k\ne1\) 有同一固定集。主极化给 \(R\)-等变的同构
\[
\iota_f:X\longrightarrow X^\vee,\qquad
\iota_f(x)(n)=f(x,n)\bmod 1 .
\]
幺模性保证其逆在整格上有定义。\(f(s,e_i)=(1,1,-4,1)_i/5\)，故 \(\iota_f(P_j)\) 的五个步角均为 \(2\pi j/5\)。另一常用生成元 \(-s=(4,3,2,1)/5\) 只把顺序换成 \(-j\)。留出 \(P_1\) 的记号采用 \(s\)。 [首零点证书的标记][first] · [平坦和乐及对偶环面][family]

《Omega 统一》第二章的有序双侧四元数作用 \(q\mapsto a q\overline b\) 有共同的中心换号，带参考的自旋读数还可校准提升。原生卦门所在的 Hurwitz 单位群有 24 元，中心商是 12 元四面体旋转群，两群均无五阶元。书库锁把 trureturing 固定到 `9a55199d10c44245480ca1bb7c7110aa9a7e70bb`。本地冻结表核对了 `QuaternionModelAutomorphism.preserves_iff_exists_mul_mul`、`QuaternionHeapRecurrence.normSq_and_chebyshev`、`OmegaChebyshevHecke.lps_norm_five` 和 `LatticeReflectionPositivity4D.wilson_reflection_positivity`。它们分别讨论双侧保持作用、四元数递推、模方五和 Wilson 反射正性。书引 `TernaryComparisonIsomorphism.exists_unitQuaternion_equiv` 可在锁表找到，本地缓存缺少该模块冻结文件。以下提升的起点是可逐点计算的纤维作用。 [双侧旋子及中心符号][two-sided] · [卦门自旋读数][labeled] · [母公理的书中陈述][omega] · [自同构冻结表][freeze-auto] · [递推冻结表][freeze-rec] · [模方五冻结表][freeze-five] · [反射正性冻结表][freeze-wilson]

## 2. Theta 特征、线性化与平坦和乐

固定 \(f\) 后，对称线丛的半角色写作 \(\alpha(n)=(-1)^{q(n)}\)，其中 \(q(n+n')-q(n)-q(n')=f(n,n')\bmod2\)。循环要求四个 \(q(e_i)\) 相同且 \(q(v_5)=q(e_1)\)。由 \(\sum_{i<j}f(e_i,e_j)=1\)，四个值都为一。任意四值决定 \(q\)，所以十六个对称代表只有这个不变。用辛基 \((e_1,e_2,e_3,e_3+e_4)\) 得 theta 特征 \((2\alpha_\theta;2\beta_\theta)=(1,1;1,0)\)。 [首零点证书的辛基与特征][first] · [Appell–Humbert 纤维计算](ch39-cyclic-serre-punctual-charge-two.md#2-线性化固定点和局部方程)

取该线 \(L_0\) 在原点的提升为一。覆盖空间用 \((x,z)\mapsto(Rx,z)\)。格移 \(n\) 的酉过渡因子为 \(\alpha(n)e^{-\pi i f(x,n)}\)。旋转 \(js\) 后要反除 \(j e_1\) 的格移，故
\[
\zeta^{\ell(P_j)}=(-1)^j e^{\pi i j^2/5},\qquad
\ell(P_j)=3j^2\bmod5,\qquad
(\ell(P_j))_j=(0,3,2,2,3).
\]
同一全纯线丛的两个五阶提升之比是紧连通曲面上的常数 \(\zeta^r\)，于是可以乘全局角色 \(\chi^r\)，\(\chi(R)=\zeta\)。\(t_{as}^*L_0\) 在继承的提升下权为 \(\ell(P_{j+a})\)，再在原点归一是 \(3j^2+aj\)。任一不变平坦线在所有步上的和乐同为 \(m/5\) 周，原点归一后的固定点权是 \(-mj\)。结合后，任一同极化类的不变线丛及提升的表为 \(3j^2+aj+r\)。给整个 SU(2) 双重态同乘 \(\chi^r\) 使行列式变为 \(\chi^{2r}\)，只有 \(r=0\) 合格。给一对已指定的逆线乘相反字符则改变局部共轭类并保行列式。 [固定平坦角色及平移][family]

## 3. 从自由 Wilson 核构造局部作用

取书中的五步核，\(W(p)=5-\sum_i\cos p_i\)、\(b(p)=\sum_i v_i\sin p_i\)、\(m=139/40\)，令
\[
H(p)=\gamma_5\bigl(W(p)-m+i\gamma(b(p))\bigr),\qquad
\gamma_5=\gamma_1\gamma_2\gamma_3\gamma_4 .
\]
Clifford 体元用 \(1234\) 物理取向，\(\{\gamma_a,\gamma_b\}=2\delta_{ab}\)。自由 \(H^2=((W-m)^2+|b|^2)I\)，书中的质量窗提供全动量环面的正谱隙。定义
\[
E_{\rm B}(x)=\operatorname{im}\frac{1+H(\iota_f x)/\sqrt{H(\iota_f x)^2}}{2}.
\]
\(W\) 循环不变，\(b(Rp)=R b(p)\)。令 \(\widehat R\) 为覆盖 \(R\) 的五阶 Spin(4) 元，便有 \(H(Rp)=\widehat R H(p)\widehat R^{-1}\)。所以 \(\widehat R\) 在 \(E_{\rm B}\) 上给出秩二丛的真正五阶提升。这里使用书中左手一侧明确采用的正谱。 [质量窗][five-book] · [左手正谱投影][positive-book] · [自由符号复算](ch39-simplex-overlap.py)

取 Pauli 矩阵 \(X,Y,Z\)，在物理正交标架可用 \(\gamma=(X\otimes I,Y\otimes I,Z\otimes X,Z\otimes Y)\)。写 \(\Gamma_0=\gamma_5,\ \Gamma_a=i\gamma_5\gamma_a\)。其中 \(\Gamma_1,\Gamma_3\) 纯虚，\(\Gamma_0,\Gamma_2,\Gamma_4\) 为实。反线性算子 \(J_{\mathbb H}=\Gamma_1\Gamma_3\circ\mathrm{conj}\) 平方为 \(-I\)，并与这五个 Clifford 矩阵交换。它也与 Spin(4) 交换，因为 \(\Gamma_a\Gamma_b=\gamma_a\gamma_b\) 对 \(a\ne b\) 成立。因此每个谱平面都是一条四元数线，\(\widehat R\) 保持其 \(\mathrm{Sp}(1)=\mathrm{SU}(2)\) 标架结构。 [物理 Clifford 矩阵与取向](ch39-smooth-flux-index.py)

在两个复旋转平面取中心化角 \((2\pi/5,-4\pi/5)\)。连续半角提升五次为 \(-1\)，乘 Spin 中心的 \(-1\) 后得到五阶。权为 \((\pm1\pm(-2))/2+5/2\bmod5\)。由于复取向与物理取向相反，物理 Clifford \(\gamma_5=+1\) 对应两个符号同号，权 \(\pm2\)。\(\gamma_5=-1\) 对应异号，权 \(\pm1\)。周期自旋结构使平行标架中的 \(\widehat R\) 在全环面常值。另十五种周期符号不被 \(R\) 固定，因为 \(R-I\) 模二可逆。 [中心归一及物理 Dirac 标号][family] · [周期结构的唯一性][reduced]

在 \(\iota_f(P_j)\) 五个正弦相等，所以 \(b=0\)。\(W\) 于 \(j=0,\ \pm1,\ \pm2\) 分别为 \(0,\ (25-5\sqrt5)/4,\ (25+5\sqrt5)/4\)。在所定质量窗，\(W-m<0\) 恰于 \(0,\pm1\)，正谱在这些点取 \(\gamma_5=-1\)，另两点取 \(\gamma_5=+1\)。下表的 \(a=0,1,2\) 表示无序本征字符 \(\{\zeta^a,\zeta^{-a}\}\)。 [自由闭合核](ch39-native-five-step-species-three-vs-nine.md#同一个自由符号的质量相图)

| 对象 | \(P_0\) | \(P_1\) | \(P_2\) | \(P_3\) | \(P_4\) | \(c_2\) 模 5（复取向） |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 原点归一 \(L_0\oplus L_0^{-1}\) | 0 | 2 | 2 | 2 | 2 | 3 |
| Wilson 正谱 \(E_{\rm B}\) | 1 | 1 | 2 | 2 | 1 | 3 |
| Wilson 负谱 | 2 | 2 | 1 | 1 | 2 | 2 |
| 五点自由轨道的连续味丛 | 1 | 1 | 2 | 2 | 1 | 3 |
| 原点直 Lie 四阶喷射的连续味丛 | 2 | 1 | 2 | 2 | 1 | 2 |
| \(P_1\) 上 \((x^2,y^2)\) 的连续味丛 | 1 | 2 | 2 | 2 | 1 | 2 |

正谱表恰好给 \(\pm(\ell(P_j)+1)\)，在固定原点下只命中一个 \(\chi^r\) 平移，即 \(r=1\)。 这个偏移是与一对逆线局部字符的比较。把整个谱丛乘标量字符无法把原点的两个不同特征值同时化为一，因此从正谱归一回到原点平凡的表还需指定其他丛或另一项纤维数据。单用全空间的统一 Spin 作用得到两张常值半旋量表。负谱也有不恒定的权，但它不属于 \(L_0\) 的五张全局字符平移表。位置环面上的这项谱构造用到了给定的整极化 \(f\)，因为它给出 \(\iota_f\)。 [五点纤维与局部荷二见证](ch39-cyclic-serre-punctual-charge-two.md)

## 4. 定位公式与陈数

设 \(E\) 是此 \(X\) 上任意光滑等变行列式一复秩二丛，固定点权为 \((a_j,-a_j)\)。在 \(\mathbb F_5[u,u^{-1}]\) 中定位 Borel 等变上同调，\(u=c_1(\chi)\)。五点之外作用自由，商的有限维使其上同调被 \(u\) 的幂消去。固定点邻域的 Thom 类 Euler 因子是 \(u\cdot3u\)，而 \(c_2^{C_5}(E)|_{P_j}=-a_j^2u^2\)。Thom 逆及推前给
\[
k=\int_{X,\rm complex}c_2(E)\equiv -3^{-1}\sum_j a_j^2
=-2\sum_j a_j^2\pmod5.
\]
换成生成元 \(R^d\) 时分子分母同乘 \(d^2\)，所以陈数不受生成元重标影响。因 \(c_1=0\) 且物理取向相反，\(\int_{\rm phys}\operatorname{ch}_2(E)=k\)。对于 \(a_j=3j^2+aj+r\)，低于四次的幂和均为零且 \(\sum j^4=-1\bmod5\)，故平方和为 \(-9\bmod5\)，得到 \(k\equiv3\)。仿射权 \(r-mj\) 的平坦双重态给 \(k\equiv0\)。给定 theta 权表的局部检验仍同时允许所有满足同余式的整数候选，是否实现更高荷需另外求证。 [物理手征与陈数取向][early]

对自由谱丛本身可以定出整数。把 \(H\) 除以其模长，得到 \((W-m,b)/\sqrt{(W-m)^2+|b|^2}\) 到 \(S^4\) 的映射。这五个 \(\Gamma\) 张成无迹的 \(2\times2\) 四元数厄米矩阵，单位球的正谱投影给四元数射影直线 \(\mathbb H\mathbb P^1\) 的典范线，其 \(c_2\) 为生成元。负质量极的原像恰为三个轻锥，横截且同向。各处 \(b\) 的线性化都是同一个可逆矩阵乘 \(\cos(2\pi j/5)\)，四维行列式符号相同。于是 \(|k|=3\)。再用定位的模五区分两符号，得正谱 \(k=+3\)，补谱 \(k=-3\)。算法的整数三来自书中已选定的调节质量窗。若把质量改为原第一物种窗内的 $m=1/16$，同样的正谱算法及同一 $f,R$ 给 $(1,2,2,2,2)$，定位值为 $1$，且负质量极仅一处原像，故正谱荷为一。因此这一构造没有另选味丛陈数，但依赖书已经采用的三物种窗。若要解释该窗本身何以被主作用选中，仍有独立的动力学问题。 [自由锥、定向及质量窗](ch39-native-five-step-species-three-vs-nine.md#同一个自由符号的质量相图)

## 5. 连续味丛、反例与留出

固定首枚正零点的首钟轨道 \(Z=\{t v_i\}\)。四点取值同构和实际 \(G_0\) 下的斜率稳定性已由公开证书验证。对 \(L_0\) 使用全纯 Lefschetz 公式，截面作用的分母是 \((1-\zeta^{-k})(1-\zeta^{-3k})\)。以五个纤维权代入，一次截面权为 \(2\)，二次截面权为 \(0,1,3,4\)，缺权 \(2\)。自由轨道上 \(K L_0^2\) 的取值纤维构成正则表示，缺失方向的权为 \(1+2=3\)。给 \(L_0\) 与其逆线分别乘 \(\chi^r,\chi^{-r}\)，Ext 类不变当且仅当 \(1+2+2r=0\bmod5\)，唯一解是 \(r=1\)。五个固定点全在 \(Z\) 外，短正合列在这些点给逆权对 \(\pm(\ell(P_j)+1)\)。因此已经构造的连续味丛与 Wilson 正谱共享五点表。约化最小性结果另要求 \(R\) 保持 Serre 截面射线且零概形约化。在这些对中，长度三或四的固定点候选缺少满支撑 Ext 特征向量。长度五的自由轨道给 \(k=5-2=3\)。 [首零点 5e5fe96ff][first] · [首零点复算][first-py] · [约化最小性 61933acbd][reduced] · [连续角色推导][family]

原点的荷二见证使用直 Lie 喷射的理想 \((y,x^4)\)，局部坐标函数权是 \(4,2\)。取 \(x^3\) 系数的 Serre 留数，消灭二次 theta 的偶取值像且在 socle 非零。用正向纤维约定得到 \(r=1\)。在支点上商的两个极小生成元乘 \(L_0\) 后给 \(1+2=3,\ 1+4\cdot4=2\bmod5\)，其权即中间局部自由丛的权。稳定性来自 Weierstrass 处的直切线接触阶恰三，唯一可能的 theta 平移无法包含该四阶喷射。另一个见证在 \(P_1\) 取 \((x^2,y^2)\)，socle \(xy\) 同样允许 \(r=1\)，支点上的两个权是 \(3+1+2\cdot4=2,\ 3+1+2\cdot2=3\bmod5\)。任一光滑 theta 平移有非零线性项，因而无法包含它。两例均在相同度量和极化下稳定，行列式平凡并保联络，物理取向自对偶。长度四给 \(k=4-2=2\)。 [原点四阶喷射](ch39-four-jet-weierstrass-cyclic-charge-two.md) · [非约化局部分类](ch39-cyclic-serre-punctual-charge-two.md)

留出 \(P_0\) 时，原点荷二见证与 Wilson 正谱在另外四点完全相同。\(P_0\) 处分开 \(a_0=2\) 与 \(a_0=1\)。第二个见证以同样方式留出 \(P_1\)。一处改变 \(1\to2\) 使定位值改变 \(-2(2^2-1^2)\equiv-1\)。取周期自旋、无外加 SM 平坦线，稳定性和对偶消没给 \(H^0=H^2=0\)。用同一全纯 Lefschetz 分母，原点荷二的 \(H^1\) 权为 \(0,4\)，自由五点例为 \(0,2,4\)。物理正手征在奇 Dolbeault 度，再加周期平方根 \(K^{1/2}\) 的五阶权 \(3\)。两个连续正核的权集分别是 \(\{2,3\}\) 与 \(\{0,2,3\}\)。 [Dirac 与角色约定][family] · [全纯 Lefschetz 公式](https://annals.math.princeton.edu/1967/86-2/p01)

另复用了预先固定的算术留出。实际第 2–257 枚零点及同编号平滑中点，两侧各 256 例均通过任四点取值。以 \(2^{-20}\) 比较行列式余量，交叉表计数为 \(10,4,4,238\)。两边使用同一自由轨道规则，因而获得同一五点权表。算术留出检验轨道可实施性和余量，固定点留出辨别两种连续味丛。 [留出设计](ch39-cyclic-serre-zero-holdout-design.md) · [区间评分](ch39-cyclic-serre-zero-holdout-score.md)

## 6. 各种弱条件的反模型

- **标记格、度量、有序五步及单位规范链。** 在平凡 \(SU(2)\) 丛和平坦联络上令 \(R\) 作用为任意常数 \(\operatorname{diag}(\zeta^a,\zeta^{-a})\)。所有链均为单位，且协变并有序闭合。取 \(a=1,2\) 即得两种非平凡提升。它们在所有五点各自恒定。
- **同一框架旋转、中心归一及双侧四元数作用。** 周期 Spin 的两个半旋量给两张常值表，任一固定四元数侧作用也是常值表示。加入不变平坦规范和乐后可得到仿射权 \(r-mj\)。这些平坦双重态的 \(c_2=0\)，而目标二次权表给 \(3\bmod5\)。
- **已给主极化和对称线的同构类。** 五个全局线角色给五张不同的成对权表。即使已规定原点归一，逆线直和 \(L_0\oplus L_0^{-1}\) 的复取向陈数是 \(-f^2=-2\)，它有目标未平移权。若味丛单独给定，平凡味丛和局部喷射荷二丛都可与同一个 \(L_0\) 共存。
- **已给自由 Wilson 核的有隙性、五循环和秩二。** 正负谱都是有效秩二提升，且固定点表不同。采用正谱约定与 \(\iota_f\) 后核可以供给所需局部资料。它们在 Bloch 投影上确定，仍需检验目标味丛是否承载同样的作用。
- **再要求连续味丛稳定、不可约、行列式平凡、\(C_5\) 等变、物理自对偶。** 两个荷二例均满足，并在普通基本迹作用中饱和荷二能量界，逐点应力为零。唯一性只针对已指定的稳定丛，两个覆盖 \(R\) 的五阶行列式一提升之比必为同时是二次和五次单位根的标量。平移自由五点丛至另一个固定点还可保荷三，而循环其固定点表。 [约化假设的范围][reduced] · [荷二稳定性与作用](ch39-four-jet-weierstrass-cyclic-charge-two.md)

主联络需要给出覆盖同一 \(R\) 的味丛提升 \(\Phi:E\to E\)，以及从已定义的输运计算它在五个 \(P_j\) 的共轭类的规则。一个足够条件是物理味丛与 \(E_{\rm B}\) 在各固定点有等变纤维同构。这就能传递模五结论。要在整个连续或相互作用格点模型中选定味联络与手征测度，还需全局构造和动力学。上述反模型各自针对明确列出的条件。原第 39 章 §33.9 和《Omega 统一》§15.3 的规范及电弱、手征代数、味与质子、洛伦兹引力及暗能量四问仍开放。 [原书四问][open] · [统一总账第二问][open-omega]

## 7. 实际复算

在本目录运行标准库脚本，核对固定公开输入的 SHA-256，并复用原几何及局部喷射证书。程序也用高斯整数矩阵计算检验两张秩二谱平面所用的四元数结构。复算枚举五阶扭点、模二自旋和五种线字符，检查 25 种平坦和乐与全局字符组合、正负谱、两种荷二留出及所有非单位生成元下的定位同余。它用四条分圆环恒等式独立核对连续 \(H^1\) 角色。 [复算程序](ch39-native-isotropy-lifts-from-books.py)

~~~sh
python3 -B ch39-native-isotropy-lifts-from-books.py
~~~

新脚本退出 0，标准错误为空，标准输出（含末尾换行）共 1025 字节，SHA-256 为 `0a1664de02b81da5c60d513a5d45baccaea72ada530b4a2992bc218e42628e94`。

本次还在同一 worktree 实跑首零点、约化最小性、局部荷二、原点四阶喷射和两侧算术留出证书。五项均退出 0。固定秩五共振和自由轨道角色脚本也各自退出 0。外向区间留出的逐编号摘要为 `b32f3a138b314f2112a83392171998146fb0a98d3a8ab69a6db341d52e115cd0`。 [首零点证书][first-py] · [约化最小性脚本](ch39-cyclic-serre-minimal-reduced-equivariant-charge.py) · [局部荷二脚本](ch39-cyclic-serre-punctual-charge-two.py) · [四阶喷射脚本](ch39-four-jet-weierstrass-cyclic-charge-two.py) · [留出脚本](ch39-cyclic-serre-zero-holdout-score.py)

## 本地书文输入身份

以上书文链接便于定位，实际核对的是当前 worktree 对应文件的字节。其 SHA-256 如下。

- [quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md][positive-book] · `5af0140f22b3fabc22336793b8468e7fc6a0044dcc548b8defdee3438e323cc6`
- [quantum-geometry/zh/ch39-s29-constant-free-rational-axiom-omega.md][pentagon-book] · `c938175fb2e7c425d50b816fe77e2e2a2e1945a868a7a7f1794840aa878bb5ed`
- [quantum-geometry/zh/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md][omega] · `e89e7b8bd2823a5432608e2889ac7c04398cf611d70f05a15b9a072ff39179e5`
- [omega-unification/zh/ch02-quaternion-clocks-and-haar-zeros.md][two-sided] · `c5d87bace6da12c764241274e94d37f130c683bb4c424331ce9b594e171537ba`
- [omega-unification/zh/ch03-s04-s10-spinor-clocks-and-native-gate-readouts.md][labeled] · `56a2ba20c1d26552f3ba6c63ed9c405c73c7d55214d2e181fe0716f6555fb858`
- [omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md][five-book] · `630cb255320e565678dd64e3cecdb2af7701a9a3b2bc4726725f94fb65b19fe1`

[five-book]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-unification/zh/ch07-s02-lattice-weyl-and-taste-matching.md#L45
[positive-book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4
[pentagon-book]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s29-constant-free-rational-axiom-omega.md#sec-ch39-29-3
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md#thm-ch39-axiom-omega-complete-rank-five-isomorphism
[two-sided]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch02-quaternion-clocks-and-haar-zeros.md#sec-ou-2-1
[labeled]: https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch03-s04-s10-spinor-clocks-and-native-gate-readouts.md#spinor-ou-labeled-gate-spinor-readout
[open]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[open-omega]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
[resonance]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[resonance-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py
[early]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-native-nonabelian-instanton-three-modes.md
[spacelike]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.md
[first-py]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e5fe96ffd5292d280f1565bbd733ba82b82b54f/experiments/ch39-omega-research/replay/ch39-cyclic-serre-explicit-first-zero-theta.py
[reduced]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-serre-minimal-reduced-equivariant-charge.md
[family]: ch39-cyclic-serre-family-characters-and-ckm.md
[freeze-auto]: https://github.com/the-omega-institute/trureturing/blob/9a55199d10c44245480ca1bb7c7110aa9a7e70bb/Golden/Frozen/state/D5/S3/Quantum/AURICOmega/QuaternionModelAutomorphism.lean.json
[freeze-rec]: https://github.com/the-omega-institute/trureturing/blob/9a55199d10c44245480ca1bb7c7110aa9a7e70bb/Golden/Frozen/state/D5/S3/Quantum/Algebra/Comparison/QuaternionHeapRecurrence.lean.json
[freeze-five]: https://github.com/the-omega-institute/trureturing/blob/9a55199d10c44245480ca1bb7c7110aa9a7e70bb/Golden/Frozen/state/D5/S3/Quantum/AURICOmega/OmegaChebyshevHecke.lean.json
[freeze-wilson]: https://github.com/the-omega-institute/trureturing/blob/9a55199d10c44245480ca1bb7c7110aa9a7e70bb/Golden/Frozen/state/D5/S3/Quantum/Gauge/LatticeReflectionPositivity4D.lean.json
