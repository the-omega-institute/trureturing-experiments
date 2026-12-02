# 弱中心奇偶投影的有理手征权与荷三选择

固定 dedd836f 的五点纤维共轭类、平坦五步四环面、物理取向及味 \(SU(2)_F\) 基本表示的迹范数。原证据给出荷 \(+3\) 的 SD 与荷 \(-2\) 的 ASD 两份见证，且所有允许等变丛的荷满足 \(k\equiv3\bmod5\)。在本文新增的完整手征热迹读法中，用弱中心奇偶分组，将五个已有超荷的平方迹作为系数，得到 \((u,v)=(24,96)\)。除以共同因子 24 后，\(\eta=0\) 的作用在两个见证上的值为 \(1/2,19/3\)，差为 \(35/6>0\)。严格强制性与原同余定理遂选出荷 \(+3\) 的全部自对偶极小。原本的普适规范刚度对应的三因子等权读法则选 \(-2\)。这个条件模型的离散投影可在整个 \(G_6\) 上定义，物理费米子的原谱及反常完成仍要求独立的场表。 [原局部作用][local] · [原五场源][charges] · [本次有理复算][replay]

## 1. 中心商的恒等式

以固定的整数超荷 \(q=6Y_{\rm hyper}\) 为 \(U(1)\) 权，规定 \(z=e^{i\phi}\) 一周 \(2\pi\)。原嵌入为

\[
 \Phi(g_3,g_2,z)=\operatorname{diag}(z^{-2}g_3,z^3g_2)\in SU(5).
\]

像为 \(S(U(3)\times U(2))\)：给定两块 \(A,B\) 且 \(\det A\,\det B=1\)，任选 \(z^6=\det B\)，则 \(z^2A\in SU(3)\)、\(z^{-3}B\in SU(2)\)。核由 \(g_3=z^2 I_3,\ g_2=z^{-3}I_2,\ z^6=1\) 给出，即由

\[
 h=(\omega_3 I_3,-I_2,e^{i\pi/3}),\qquad \omega_3=e^{2\pi i/3}
\]

生成的 \(\mathbb Z_6\)。于是 \(G_6=(SU(3)\times SU(2)\times U(1))/\langle h\rangle\)。由于 \(h^3=(I_3,-I_2,-1)\)，商上有群元素恒等式

\[
 C=[I_3,-I_2,1]=[I_3,I_2,-1],\qquad C^2=1.
\]

它在矩阵模型中是 \(\operatorname{diag}(I_3,-I_2)\)，确为非单位的中心元。对任意不可约表示，设色三重性为 \(r\bmod3\)，弱中心权为 \(s\bmod2\)，整数超荷为 \(q\)。表示下降到 \(G_6\) 当且仅当 \(2r+3s+q=0\bmod6\)。这一条件在整个允许权格上蕴含 \(s=q\bmod2\)，故 \(\rho(C)=(-1)^q I\)。任取弱最高权 \(2j\)，其 \(s=2j\bmod2\)。直和上 \(C\) 测定相应的本征空间。

也可以直接在全余权格上验证。以周为单位，用色和弱的和为零对角坐标及 \(U(1)\) 坐标表示覆盖环面的 Lie 代数。商的周期格为覆盖周期格（色与弱整数和零坐标及整数 \(U(1)\)）再加 \(\mathbb Z\ell\)，其中

\[
 \ell=(1/3,1/3,-2/3;\ 1/2,-1/2;\ 1/6).
\]

该向量指数为 \(h\)，阶恰六。弱中心与超荷半周的提升差为 \((0,0,0;1/2,-1/2;-1/2)\)，减去 \(3\ell\) 后是 \((-1,-1,2;-1,1;-1)\)，属于覆盖周期格。这也是对任意合法权的整配对证明。若只指定 Lie 代数或改变超荷周期约定，则须另定全局群。 [原规范群矩阵表示及短线][charges] · [原八维场表][anomaly]

## 2. 相关手征投影及其谱

记内四维自旋手征算子 \(\Gamma=\Gamma_{\rm internal}\)，沿用原 \(D^+\colon S^+\to S^-\) 的标号。令五个规范表示分别张量味双重态或其平行等价的对偶，以及各自平坦超荷扭转。在任意 \(G_6\) 主丛的关联丛上，中心元 \(\rho(C)\) 是全局定义的平行厄米对合，因为与所有过渡函数和规范联络对易。内自旋手征同样是全局定义的平行厄米对合。取

\[
 P=\frac{1-\Gamma\rho(C)}2,\qquad \bar P=1-P.
\]

奇荷双态的 \(\rho(C)=-1\)，故 \(P\) 在 \(Q,L\) 上选 \(S^+\)，偶荷单态的 \(\rho(C)=+1\)，故在 \(U^c,D^c,E^c\) 上选 \(S^-\)。这是内禀分块，无需选择色、弱或味的基。它也适用于不能全局提升到覆盖群的 \(G_6\) 关联表示。模型的内 Dirac 算子为保规范表示的 Clifford 联络算子，无手征破缺零阶势。于是 \([D,\rho(C)]=0,\ \{D,\Gamma\}=0\)，以及

\[
 \{D,\Gamma\rho(C)\}=0,\quad DP=\bar P D,\quad [D^2,P]=0,\quad PDP=0 .
\]

\(D\) 与 \(\Gamma\rho(C)\) 反对易，\(D^2\) 与 \(P\) 对易。投影给出两个平方算子的自伴限制，原一阶自伴 Dirac 算子在两个扇区之间交换。具体地，对每个平方本征值 \(a>0\)，\(D/\sqrt{a}\) 是两个扇区相应本征空间间的互逆酉映射。每个固定扭转和表示内，正谱的重数逐层相同。对 \(a=0\) 则由指标决定选到哪边。若把投影用于二次作用，必须指定算子为完整 \(D^2\) 的压缩。单纯把一阶算子压缩为 \(PDP\) 得恒零，无法产生原动力学。若允许 Higgs 背景将弱双态与单态混合，或引入不满足上述反对易式的零阶项，必须针对实际算子重证这些关系。

在指定味见证上，每种平坦角色都有 \(n_+-n_-=k\)。因此每个规范表示每分量的热迹差是 \(H_{P,r}(t)-H_{\bar P,r}(t)=-(-1)^{q_r}k\)，即跨扇区算子 \(D\colon \operatorname{im} P\to\operatorname{im}\bar P\) 的指标。求和时，普通规范分量计数给 \((8-7)k=k\)，平方荷插入给 \((24-96)k=-72k\)。固定 \(+3\) 时 \((n_+,n_-)=(3,0)\)，固定 \(-2\) 时为 \((0,2)\)。通过 \(P\) 选到的零模按规范多重态计数如下。

| 味荷 | \(Q,L\) 的每种多重态 | \(U^c,D^c,E^c\) 的每种多重态 | 按色弱分量计 \(P,\bar P\) 的核维 |
| --- | ---: | ---: | ---: |
| \(+3\) SD | 3 | 0 | \(24,21\) |
| \(-2\) ASD | 0 | 2 | \(14,16\) |

原五个完整 Dirac 内算子的正谱及每个规范表示的零模是原四维场表的输入。\(P\) 可作为局部谱作用的插入并同时保留完整物理母场。若把 \(P\) 解释成删去费米子分量的物理场约束，在荷三背景将失去三个单态组。即使正质量谱仍能用一个扇区计数，每个保留的正层也需要互补扇区重建原八维 Weyl 的四维 Dirac 配对。

## 3. 二次迹、严格强制及完整线性区域

原五场按全左手记号取下表。这里 \(U^c,D^c,E^c\) 的规范表示为物理右手场的电荷共轭。超荷符号翻转对平方迹无影响。八维总手征、外四维手征、内四维手征与弱中心分组须分别指定。

| 规范表示 | \(d_3,d_2\) | \(q\) | \(d_3d_2 q^2\) | \(T_1\) | \(T_2\) | \(T_3\) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| \(Q\) | \(3,2\) | \(1\) | 6 | \(1/10\) | \(3/2\) | \(1\) |
| \(U^c\) | \(3,1\) | \(-4\) | 48 | \(4/5\) | \(0\) | \(1/2\) |
| \(D^c\) | \(3,1\) | \(2\) | 12 | \(1/5\) | \(0\) | \(1/2\) |
| \(L\) | \(1,2\) | \(-3\) | 18 | \(3/10\) | \(1/2\) | \(0\) |
| \(E^c\) | \(1,1\) | \(6\) | 36 | \(3/5\) | \(0\) | \(0\) |
| 奇荷总和 | | | 24 | \(2/5\) | \(2\) | \(1\) |
| 偶荷总和 | | | 96 | \(8/5\) | \(0\) | \(1\) |

定义 \(T_1=\operatorname{tr}((\sqrt{3/5}Y_{\rm hyper})^2)=d_3d_2q^2/60\)，\(T_2=d_3/2\) 对弱基础表示，\(T_3=d_2/2\) 对色基础或反基础表示，单态贡献为零。三个 \(T_i\) 均按每个固定归一生成元计，每个因子任意方向 \(t\) 的二次型是 \(T_i\|t\|^2\)。整个因子的谱作用可用归一生成元求和的 Casimir 插入给出相同的全局规范不变量，并按维数乘相应系数。若仅取每个因子的单生成元归一读数，应在平坦规范扭转背景下理解为该不变二次型的系数。

在平坦外规范扭转（包含共同自旋、所有固定 Wilson 角）上，内味 \(a_4\) 与扭转无关。在每一表示中用表内二次指标乘内味的手征完整热迹。若给每个固定生成元归一权 \(\lambda_i\ge0\)，在此相关投影下得到

\[
 u=\frac25\lambda_1+2\lambda_2+\lambda_3,\qquad
 v=\frac85\lambda_1+\lambda_3 .
\]

若外规范场也有非平曲率或混合作用，须计算实际热系数。原局部报告已给出固定酉曲率因子的无插入张量积公式。

将原归一味能量记为 \(Y=\mathcal{YM}/(8\pi^2)\)，勿与超荷 \(Y_{\rm hyper}\) 混淆。沿用 \(a_4^\pm=Y/3\pm k/2\) 和 \(Y\ge |k|\)，作用

\[
 S=\eta Y+u a_4^++v a_4^-=AY+Bk,\qquad
 A=\eta+(u+v)/3,\quad B=(u-v)/2 .
\]

记正荷和负荷的单位斜率分别为 \(c_\pm=A\pm B\)，严格强制要求 \(c_+>0,c_->0\)。在这一整个区域，对于任意符合五点条件的等变味丛，\(S\ge c_{\operatorname{sign}(k)}|k|\)，等号由相应 SD 或 ASD 联络达到。利用 \(k\equiv3\bmod5\) 和两份见证，可实现的绝对最小是 \(\min(3c_+,2c_-)\)。具体的两个强制面和比较面为

\[
\begin{aligned}
 6c_+ &=6\eta+\tfrac25\lambda_1+10\lambda_2+4\lambda_3,\\
 6c_- &=6\eta+\tfrac{38}5\lambda_1-2\lambda_2+4\lambda_3,\\
 6\Delta&=6(S(-2)-S(+3))
 =14\lambda_1-34\lambda_2-4\lambda_3-6\eta.
\end{aligned}
\]

在两个严格斜率半空间内，\(\Delta>0\) 独占荷 \(+3\) SD、\(\Delta<0\) 独占荷 \(-2\) ASD、\(\Delta=0\) 两类并列。这按极小类分类，容许同一荷内多个规范等价类。若仅 \(c_+=0\) 且 \(c_->0\)，则 \(A>0\)，作用最小值为零，极小恰为所有存在的正荷 SD 联络。原 \(+3\) 见证取到它。若仅 \(c_-=0\) 且 \(c_+>0\)，相同论证给负荷 ASD 联络。若两斜率同时为零，\(A=B=0\)，作用恒零。

若至少一个斜率为负，允许改变全局等变丛时作用下确界为 \(-\infty\)。从对应符号 \(\epsilon\) 的 SD 或 ASD 见证 \(k_0\) 开始，取 \(N\) 个自由 \(C_5\) 轨道，各点置互不重叠的小平坦球，避开五个固定点。每个球在径向规范先把原联络用截断改成内球平直，误差随球半径趋零。在内球用齐次符号 \(\epsilon\) 的单位荷 BPST 联络切除粘合，过渡函数的度给拓扑荷增量 \(\epsilon\)。单位 instanton 在无量纲能量上是 \(1\)，其奇异规范在远处的联络为 \(O(\rho^2/r^3)\)，曲率为 \(O(\rho^2/r^4)\)，\(\rho\) 是 instanton 尺度。固定截断半径并使 \(\rho/r\) 趋零，尾与截断环的能量误差为 \(O((\rho/r)^4)\)。将首球构造沿 \(C_5\) 作用搬到同轨道其他四球，保留固定点的原提升。对每个有限 \(N\) 选择足够小的半径及尺度，使总误差有绝对上界 \(1\)。于是 \(k=k_0+5\epsilon N\)，\(Y=|k_0|+5N+O(1)\)，作用按对应负斜率降到 \(-\infty\)。[单位荷联络与曲率][bpst]

对 \(\eta\in\mathbb R\)，\(\lambda_i\ge0\)，严格强制且选荷三的完整开面条件也可写成

\[
\begin{gathered}
 \lambda_2<\frac35\lambda_1,\qquad
 -\tfrac25\lambda_1-10\lambda_2-4\lambda_3
 <6\eta<
 14\lambda_1-34\lambda_2-4\lambda_3 .
\end{gathered}
\]

证明是上下界相容分别要求 \((72/5)\lambda_1-24\lambda_2>0\) 和 \((108/5)\lambda_1-36\lambda_2>0\)，二者等价。在该条件下，正斜率给较强的下界。因而任意允许的非负 \(\lambda_3\) 都可与适当的实 \(\eta\) 相容。若物理裸味动能限制为 \(\eta\ge0\)，则当且仅当

\[
 14\lambda_1>34\lambda_2+4\lambda_3+6\eta ,
\]

且其余权非负。这已经蕴含两个斜率为正。等号在严格强制部分是共极小面。特别地 \(\eta=0\) 时，需要 \(\lambda_1>(17\lambda_2+2\lambda_3)/7\)；若只有单生成元色、弱迹或两者的组合，无法进入此区域。

原书的普适圆弧迹刚度为所有生成元共用 \(\kappa_{\rm arc}\)，在标准 \(g_1=\sqrt{5/3}g_Y\) 坐标中三因子的每生成元一代迹均为 \(2\)，对应相等耦合边界。若把相同正权 \(\lambda\) 用于三个因子的每生成元归一读数，并将这三个读数各加一次，则 \((u,v)=(17\lambda/5,13\lambda/5)\)，差 \(\Delta=-4\lambda-\eta\)。若将同一每生成元权施于所有 \(1,3,8\) 个生成元并求和，则以本文的有效权坐标为 \((\lambda_1,\lambda_2,\lambda_3)=\lambda(1,3,8)\)，得到 \((72\lambda/5,48\lambda/5)\) 与 \(\Delta=-20\lambda-\eta\)。两种等权读法均在严格强制区选 \(-2\)（\(\lambda>0,\eta\ge0\)）。对任意相等 \(g_i\) 直接用公共 \(g_i^2\) 或公共 \(1/g_i^2\) 作权，结论同样成立。书中的共同刚度是规范二次动能边界，如何从它导出味谱作用的 \(\lambda_i,\eta\) 本身仍是物理输入。 [原普适圆弧迹刚度 §33.9][book] · [原八维补全的规范系数][anomaly]

## 4. 固定的超荷权模型

以原五荷的平方直接插入 \(P\)，取

\[
 \mathcal H_P(t)=\sum_r d_3(r)d_2(r)\,q_r^2
              \operatorname{Tr}_{S^{\epsilon_r}\otimes E_r}
              e^{-tD_r^2},\qquad
 \epsilon_r=\begin{cases}+&q_r\ {\rm odd},\\ -&q_r\ {\rm even}.\end{cases}
\]

这里 \(D_r^2\) 是原内 Dirac 平方限制，\(E_r\) 包括各自平坦扭转，外规范重数已独立计入。完整迹包含零模。规定局部作用为其常数项除以 24，规定 \(\eta=0\)。这等价于上式中 \((\lambda_1,\lambda_2,\lambda_3)=(5/2,0,0)\)，唯一比例和投影号均在模型定义处固定，无逐编号连续拟合参数。若交换投影号，则 \(u,v\) 交换，差变成 \((13-68)/6=-55/6\)。原完整 Dirac 迹不作相关投影时，每个表示在两个内手征的局部 \(a_4\) 系数相同，平方插入给 \((u,v)=(120,120)\)，并无手征偏置。

| 味见证 | \(a_4^+\) | \(a_4^-\) | \(S=a_4^++4a_4^-\) |
| --- | ---: | ---: | ---: |
| \(+3\) SD | \(5/2\) | \(-1/2\) | \(1/2\) |
| \(-2\) ASD | \(-1/3\) | \(5/3\) | \(19/3\) |

故 \(1/5<1/4<13/17\)，未除以 24 的作用差为 140。对归一权 \((1,4)\) 另加味动能时，严格强制且选 \(+3\) 的范围恰为 \(-1/6<\eta<35/6\)，含物理非负范围 \(0\le\eta<35/6\)。这里的 \(\eta\) 采用除以 24 后的同一归一。

对于任意固定角色，令 \(K_r(t)\) 是单手征扣除精确零模后的共同正谱迹。则 \(H_r^\pm(t)=K_r(t)+n_\pm^{(r)}\)。加权完整迹的局部选荷效应来自零模项。扣除全部零模后的常数项对两见证成为 \(-Y/6\)（每个单手征），归一权总和为 5，故两见证的正谱局部作用差变成 \(5/6-\eta\)。正谱局部项单独在 \(\eta=0\) 时沿任意存在的更高绝对荷 SD/ASD 方向越来越低，不能复用完整迹的严格强制证明。

固定两份光滑见证、扭转各自不随热时改变。加权完整有限时迹差的小热时极限为 \(35/6-\eta\)，因共同领先项相消且 \(a_2=0\)。大热时极限为 \(2\cdot4-3\cdot1-\eta=5-\eta\)。取 \(\eta=0\)，两个极限均严格为正。任一固定对在充分小及充分大热时都按相同次序排列。整个中间热时的次序需要实际正谱或热核界，统一的小热时边界还需要整个允许联络类的余项控制。

## 5. 八维 Weyl、反常与原场表的限制

原八维场表具体取全部五种左手记号表示的味双重态，具有同一个正八维手征。四加四分支满足 \(\Gamma_8=\Gamma_{\rm ext}\Gamma_{\rm internal}\)，在约定 \(\Gamma_{\rm ext}=+1\) 为外左手时，原正八维手征分解为外左内正及外右内负。荷三的所有五表示都留下外左手的三个零模，包括 \(U^c,D^c,E^c\)。把这三个多重态用物理右手共轭场来书写，改变了外手征及规范表示的记号，内手征谱及二次迹不随这种记号变化而改变。原味基本和对偶由平行交错式复线性等价，内指标同为 3。

一个反例已足以否定从旧约束自动推出 \(P\)。取原任一荷三光滑见证、任一 \(U^c\) 规范权与非零内正零模，配外左自旋即满足原正八维 Weyl 与全部 \(G_6\) 过渡条件。然而该分量的 \(C=+1\) 且 \(\Gamma_{\rm internal}=+1\)，故被 \(P\) 消去。中心商只约束规范中心与超荷之间的关系，原普通积自旋及规范群没有登记强制 \(\Gamma_{\rm internal}C=-1\) 的额外 Spin–规范群识别。源文的八维 Weyl 表和半周平坦线也未给这样的约束。采用它作为谱作用选择需要新增模型公设。如果坚持将它作为全部物理场的投影，含原八维 Weyl 约束时它等价于按弱中心固定外手征，但单态失去原零模，且一阶 Dirac 配对和完整场表须重建。

还可直接用有号超荷矩核对反常。对每代五个全左手记号场的奇、偶组分别有

| 组 | \(\operatorname{Tr}q\) | \(\operatorname{Tr}q^3\) | \(\operatorname{Tr}q^5\) |
| --- | ---: | ---: | ---: |
| \(Q,L\) | 0 | \(-48\) | \(-480\) |
| \(U^c,D^c,E^c\) | 0 | \(48\) | \(4800\) |

原同号八维 Weyl 味双重态的五次迹为 \(2(-480+4800)=8640\)。原报告采用两份反八维手征的味单态完整家族，局部 \(I_{10}=[\widehat A\operatorname{ch}(\mathcal R)(\operatorname{ch}(\mathcal D)-2)]_{10}=0\)，因为 \(\mathcal R=\mathbf{10}\oplus\overline{\mathbf5}\) 的一次、三次迹为零，\(\mathcal D\) 为味双重态。各新增场的平坦线不改变局部反常。旁观者为味单态，其固定平坦背景不提供本文的味曲率 \(a_4\) 项。

若保留同一全左手荷表，却试图为双态和单态赋相反八维 Weyl 符号，原味双重态的纯超荷五次迹成为 \(2(-480-4800)=-10560\)。原旁观者仍贡献 \(-8640\)，合计 \(-19200\)。这已足以排除此原反常完成，反向选择也须重验。若只保留 \(P\) 所选的荷三零模，则原三代的全左手规范表只剩 \(Q,L\)，四维 \(\operatorname{Tr}q^3=-144\)，不能形成原反常自由的四维三代。旧的有质量矢量型味单态旁观者没有这些缺失的零模。保留 \(P\) 作为局部谱作用的外加插入、同时保留原完整动力学场表，避免这项直接删场带来的反常变化，仍待从实际作用或测度导出该插入以及验证全局反常和相互作用格点。 [原反常完成的逐表示与根计算][anomaly]

## 6. 半周与实际零点的适用边界

该中心元恰好在原短线 Wilson 半周分出周期和反周期两组。原 \(\ell=e^3-e^4\)、\(\sigma=\ell/2\)，在 \(d=1/2\) 总平坦角色 \(\theta_q=(1+q)\ell/2\) 对 \(Q,L\) 为零，对 \(U^c,D^c,E^c\) 为 \(\ell/2\)。这些角色均不改变上述局部味系数和指标，所以局部选择与角 \(d\) 无关。原未加权行列式的 Wilson Hessian 也出现 \(24,96\)，因为两个角导数给出 \(q^2\)。在该式中，两项乘的是不同扭转下的有限时间热迹 Hessian。此链式法则不产生 \(\Gamma_{\rm internal}\rho(C)\) 的投影，也不产生局部 \(k\) 项。 [原 Wilson Hessian][hessian]

对于原已认证的固定半周交点味联络，保持原正谱行列式和原重数时，已公开一圈势差满足 \(0.0392655<(V_F(1/2)-V_F(0))/M_{\rm KK}^4<0.03934031\)。如果另规定把同一正谱行列式也以裸 \(q^2\) 直接加权，在这个固定见证上只有 \(Q,L\) 的谱发生改变，二者在两端各自同谱。普通重数 \(6+2=8\) 变成 \(6+2\cdot9=24\)，故相对势差恰乘三：

\[
 0.1177965<
 \frac{V_{F,q^2}(1/2)-V_{F,q^2}(0)}{M_{\rm KK}^4}
 <0.11802093 .
\]

若除以 24 归一，对应区间为 \((0.0049081875,0.00491753875)\)。此比较沿用源文的正谱、全部固有时、共同局部项相消与四维外动量归一化。将 \(P\) 只用于 \(a_4\) 插入时仍应采用原未加权的物理势差。两种比较均有更低的零角竞争点。原未加权的半周在短线方向有严格局部极小，在完整四维和乐环面上有三个负曲率方向。原普通周期标量的全角径向证书排除了其指定非零绕行物质势的有限半径极小。另一个公开模型提出正的高阶局部曲率作用作为径向输入，属于超出该物质径向证明的作用。 [固定交点相对势][wilson] · [原 Wilson Hessian][hessian] · [全圆径向证书][radial] · [额外径向曲率作用][curvature]

源 32a07d2 另给出两枚有计数和变号证书的实际零点，编号 \(1665780304,2852211511\)，在固定 \(M_{\rm KK}=2\cdot10^{16}\,\mathrm{GeV}\)、指定两档标量及 \(t=26.90320645\) 上，全顶汤川参数带的三支逆耦合绝对极差严格小于 \(0.0001421,0.0001090\)。它们是近零角的有限容差匹配。本文没有用这两个编号拟合投影或平方迹。对任何已证明的稳定 Serre 族成员，只要原五点纤维类成立，局部荷三选择就同样适用。源文引用 OMEGA MATH 的冻结 \(\mathtt{riemannHypothesis}\) 声明定位真实 ζ 零点纵坐标，首钟稳定性的实际编号判断及规范流仍各用自己的有限证书。RH 不提供以上谱作用系数、严格半周命中、角与半径的真空选择。 [实际零点的区间证书][zeros] · [OMEGA MATH 的 RH 证据说明][omega] · [冻结声明][rh]

第二问当前得到一个由五个固定电荷生成的、无逐编号连续拟合的局部连续条件模型。绝对极小的荷与内指标选为三，在把谱作用和原费米子动力学视为不同用途的前提下，每个原规范表示仍有三重内核。严格的原共同主联络目标还需要导出该投影号、独选超荷二次指标及完整热迹（含指标零模）作为动态权的机制，证明实际有限热时作用的选择与联合稳定性，再构造与原规范场相互作用且局域、无镜像加倍的四维手征格点理论。 [原第二问精炼要求][q2]

## 复算

在公开复算目录或完整 ZIP 解包根目录运行 Python 3.12 的标准库证书。程序核对四份固定源文件的 SHA-256，枚举模六合法中心特征、检验余权格周期差、计算三类二次迹和反常奇次矩、在线性系数的四条坐标射线上逐项核查整个锥的等式，并检查有限维正谱配对模型、两核分组及加权 Wilson 差界的有理变换。连续 Dirac、指标和变分性质由上述书面推导与原见证给出。

~~~sh
python3 -B ch39-weak-parity-chiral-heat-selection.py
python3 -B -O ch39-weak-parity-chiral-heat-selection.py
~~~

[local]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-local-chiral-heat-selects-charge-three.md
[charges]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-hypercharge-from-native-short-flavor-line.md
[anomaly]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-fixed-scale-crossing-eight-dimensional-anomaly-completion.md
[book]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice
[bpst]: https://doi.org/10.1016/0370-2693(75)90163-X
[wilson]: https://github.com/the-omega-institute/trureturing-experiments/blob/dedd836fa369734457b681a97216ec48fb1af1a4/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/ecb38812e741ddba3d505ef4ffe087c5b19aaafc/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus.md
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/ecb38812e741ddba3d505ef4ffe087c5b19aaafc/experiments/ch39-omega-research/replay/ch39-native-charge-three-positive-curvature-action.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-weak-parity-chiral-heat-selection.py
