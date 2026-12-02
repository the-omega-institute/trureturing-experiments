# 三支短线匹配角的额外 Dirac 塔必要整数门槛

固定五步四环面、原五座自旋 (0011) 的荷三基本 (SU(2)) 味 Dirac 塔、168 个两档普通周期复标量分量、零标量 VEV、(M=M_{
m KK}=2	imes10^{16},mathrm{GeV})。在每个固定稳定味联络上沿 (b=d(0,0,1,-1)) 变分，(d) 以周为单位。允许额外有限份同型 Dirac 塔，每份具有整数六倍超荷 (q=6Y)、色弱维数 (Dinmathbb Z_{ge1})、普通周期或二阶自旋角色、角无关的非负固定体质量。保持原覆盖核的自对偶与基本味秩假设。若额外塔的 (sum Dq^2le36)，完整一圈非零绕行物质相对势 (F(d)=[V(de)-V(0)]/M^4) 满足

[
F''(d)>0.0839quad (|d|le93.49	imes10^{-9}),qquad
operatorname{sgn}(d)F'(d)>0.0839|d|quad(0<|d|le93.49	imes10^{-9}).
]

故将小角作为独立连续 Wilson 模量时，在低、中、外三支非零近匹配角上得到一圈物质驻点的必要整数条件是 (sum Dq^2ge37)。此条件统一于所有允许的固定味联络、所有额外塔体质量和该类自旋角色。[原曲率及场表][curvature] · [三对连续全顶带交点][branches] · [复算][replay]

## 质量衰减的相对界

记 (q_*(w)=|w|^2-(sum w_i)^2/5, ell=w_3-w_4)，以及
[
S_J=sum_{0<operatorname{diam}(w,0)le J}ell^2 q_*^{-4},quad
S=S_infty,quad k=rac{3}{2sqrt5,pi^6}.
]
五个坐标平移类的置换平均使十对差平方有相同壳和，(sum_{i<j}(w_i-w_j)^2=5q_*)，故 (S_J=rac12sum_{0<operatorname{diam}le J}q_*^{-3})。直径 (j) 有 (20j^3+10j) 个代表，(q_*ge j^2/2)。积分尾给 (S-S_J<40/J^2+10/J^4)。8c908aef 的 (J=6) 枚举已有 (S_6>21)，本次复算只重查这 9030 个代表。

重档质量比 (eta=10^9/M=5	imes10^{-8})。以 (v=pi^2q_*/	au) 换元，质量绕行积分与无质量绕行积分之比为
[
r(w)=rac1{6}int_0^infty v^3e^{-v}e^{-eta^2pi^2q_*/v},dv,
qquad 0le1-r(w)lerac{eta^2pi^2q_*}{3}.
]
末界由 (1-e^{-x}le x) 得到。五个数落在直径 (j) 区间内，取区间中点作中心给 (q_*le5j^2/4)。令 (J=1000)，近壳的质量损失比例严格小于 (1.042	imes10^{-8})，外壳相对二阶矩严格小于
[
rac{S-S_J}{S}<rac{40/J^2+10/J^4}{21}<1.905	imes10^{-6}.
]
所有绕行以同一正二阶权求平均，其总损失不超过这两项之和。重标量的荷二矩为 1194，轻标量为 60。故重标量在 (kS) 单位下的曲率损失小于 0.002287。仅使用解析壳尾与 (J=6) 的下界，无需枚举 (J=1000)。

## 整数预算与非零角

沿用原费米行列式号、四维 Dirac 因子 2 及负手征覆盖核的秩 4 支配 (|a_w|le4k_w)。二阶角色只乘 (pm1)，基本味的平行四元数反酉给实绕行系数，(w) 与 (-w) 成对，新增每座塔的角势为偶函数。非负固定体质量乘 (e^{-	au(m/M)^2}le1)，所以每份新增塔的负零角曲率绝对界为 (8Dq^2 kS)。原五塔的对应界为 (960kS)。绝对二阶矩有限，保证整个角圆的 (C^2) 性与 (F'(0)=0)。[原覆盖核支配][fermion] · [一致二阶微分][variation]

令 (B=sum Dq^2)。当 (Ble36) 时，
[
rac{F''(0)}{kS}>1254-960-8B-0.002287
ge6-0.002287 .
]
原绝对系数荷矩为 (W_2=2214, W_4=40518)。在该整数预算内，每个带荷项 (Dq^2le36) 且 (Dge1) 强制 (q^2le36)。因此新增 (W_4le8cdot36cdot36)，完整 (W_2le2502, W_4le50886)。

对归一化势的二阶导数差应用 0b7f81b9 的近远壳估计。取角壳切分 (K=10^6)，有限近壳用 (1-cos xle x^2/2)，远壳用 (1-cos xle2)。在全部 (|d|le93.49	imes10^{-9}) 上，
[
rac{|F''(d)-F''(0)|}{kS}
le
rac{8(2pi)^2d^2W_4[20(1+log K)+10zeta(3)]+
2W_2(40/K^2+10/K^4)}{S}
<0.000002128 .
]
所用四阶壳和仅截到 (K)，远壳仍用二阶矩。复算取 (pi^2<10,log(10^6)<14,zeta(3)le5/4,S>21)。由此
[
F''(d)/(kS)>5.9977 .
]
又 (k>1/1500)，故 (F''(d)>0.0839)。从零角积分即得严格向外增势及向零角恢复力。单份 (D=1,q=6) 恰耗预算 36，也必失败。原 (Q,D,L) 表示各单独新增一座时，((q,D)=(1,6),(2,3),(-3,2)) 的预算分别为 6、12、18，都必失败。任意维数的单个 (q=1,2,-3) 塔分别至少需要 (Dge37,10,5) 才越过必要门槛。大荷数、更多表示或较高预算仅使该整数排除失去适用性，实际驻点还取决于带符号绕行核及质量。高阶平坦角色若产生非偶角势，零角斜率可以非零，需重新分析。相互作用势、纯规范绕行势及非独立平坦角变分也需各自的动力学条件。

## 三支算术角与四维代价

公开全顶带三对连续交点的 (10^9|d|) 闭盒分别为 ([2.230,2.241])、([6.817,6.833]) 和 ([93.38,93.45])。该书面介值及 Arb 证书在每个稳定首钟和每个实测顶初值上成立。外支另有全顶有限匹配闭带 ([93.325,93.49])，其中第 (1665780304) 和 (2852211511) 枚实际正零点的严格有号角盒分别为 (10^9din(-93.3795355399,-93.3795355397)) 和 ((93.4152325953,93.4152325955))。低、中支的任意固定正容差实际编号存在性由原三支双钟 Haar 计数及匹配流的连续性给出。此处沿用其存在性，低、中支的具体有限编号尚未由本次查阅的证据确定。上面的整个闭角区间证明覆盖这些支的所有实际近匹配角（包括正负反射），与编号、首钟、顶输入无关。新增物质还会改变规范流，因此原固定场表的匹配窗口须在新增谱上重验。[三支证书与 RH 密度][branches] · [有限外支零点隔离][zeros] · [外支全顶带][outer]

每一个完整四维 Dirac 多重态的 GUT 归一化 (U(1)_Y) 一圈系数（约定 (16pi^2,dg_1/dlogmu=b_1g_1^3)）增加
[
Delta b_{1,r}=rac43rac35 D_r(q_r/6)^2=rac{D_r q_r^2}{45}.
]
若从每座新增塔各计一个完整正谱四维 Dirac 层，必要的全激活系数代价为 (Delta b_1ge37/45)。若第 (r) 座塔在某一组被计入的层中有 (n_r) 个完整 Dirac 多重态，含味与简并度，代价为 (sum_r n_r D_rq_r^2/45)。计算某能标的热权有效系数时，(n_r) 应换成相应质量依赖权重之和，可能因高体质量或 KK 隙而受到强烈抑制。以上 37/45 界是每座塔贡献至少一个完整全激活 Dirac 层时的离散迹代价。原 Kato 因子 4 是覆盖负手征热核秩，不能再把它乘入每个单独四维 Dirac 层的迹。可能的手征 Weyl 零模按各自手征系数及其实际重数计算。完整质量谱、阈值窗与新增塔引入的味指标仍是模型输入。

《OMEGA MATH》引用的冻结 RH 声明确立非平凡零点的临界线位置。外支编号隔离采用实际带计数和 Hardy 变号，低、中支的计重逼近依赖双钟算术输入。本页门槛属于固定模型上的独立书面推导与有理数复算。它约束额外自由物质的一圈角力，完整统一仍需共同作用产生非零角、味背景、场表、稳定半径、相互作用及重验规范交点。[OMEGA MATH][omega] · [冻结 RH][rh]

## 复算

在本目录使用 Python 3 标准库。普通和优化模式使用相同严格检查。

~~~sh
python3 -B ch39-three-branch-dirac-integer-budget.py
python3 -B -O ch39-three-branch-dirac-integer-budget.py
~~~

[replay]: ch39-three-branch-dirac-integer-budget.py
[curvature]: https://github.com/the-omega-institute/trureturing-experiments/blob/8c908aef439f7319a6fc5152fc5cf7277eefc414/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-cross-background-angle-cost.md
[variation]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[branches]: https://github.com/the-omega-institute/trureturing-experiments/blob/61428a3130aab833f4d219372b55f739b693ce02/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-full-top-three-exact-crossings.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/54f3906dae3b5b91682c765e925c888fa573b88f/experiments/ch39-omega-research/replay/ch39-extended-stable-compact-density-with-two-physical-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
