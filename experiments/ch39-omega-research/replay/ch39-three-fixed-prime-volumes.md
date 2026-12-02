# 三只固定自然素数钟的跨零点味谱体积

取素数 \(p=2,3,5\)，各列为 \((1,\alpha_p,\alpha_p^2)^T\)，其中 \(\alpha_p=p^{-1/2-i\gamma_n}\)。逐高度允许重选相干核时，三列可以精确复现任意正谱与中央 CKM。要求四枚原规范候选共享同一核、平方基线与归一化时，四个源矩阵的体积各异。基线为零时，任意两枚都无法同时进入 1 TeV Table 2 的下型 Yukawa 边缘区间直积。[自然双素数五零点分类][two] · [Table 2][table2] · [有向证书][json]

## 中央值的最小源数

在字符顺序 \(0,1,2\) 写 \(S_n=(\alpha_p^j)_{j=0,1,2;\ p=2,3,5}\)。三个模 \(p^{-1/2}\) 两两不同，故任意实高度的 Vandermonde 矩阵都可逆。固定行相位和排序，把总体正归一化吸收入 \(K\)。对非简并目标 \(G>0\)，令其轻谱为 \(m_d^2\)，则

\[
G=bI+S_n K S_n^\dagger,\qquad
K_n=S_n^{-1}(G-bI)S_n^{-\dagger}.
\]

可逆合同保持惯性。固定 \(b<m_d^2\) 时，唯一 \(K_n\) 正定。取 \(b=m_d^2\) 时，唯一 \(K_n\) 为秩二的半正定矩阵。取 \(b>m_d^2\) 时，\(G-bI\) 有负特征值。

至多两列不能给 \(b<m_d^2\) 的满秩移位谱。若两列在 \(b=m_d^2\) 给出秩二移位谱，设其不同整数底为 \(p,q\ge2\)，共同列指数为 \(0,1,2\)。轻本征线的字符端点模平方比由 \((\overline{\alpha_p\alpha_q},-\overline{\alpha_p+\alpha_q},1)^T\) 给出，较大端点除以较小端点等于整数 \(pq\)。逐行重相位不改此比值。三个 PDG 行的所有较大除以较小的中央模平方比有向包围在 \(18.7595557184656\)、\(12415.84813370236\)、\(661.841267460350\) 附近，对应的整数间隔分别为 \((18,19)\)、\((12415,12416)\)、\((661,662)\)。任一字符排列、任意实高度和任意不同整数底均无法复现中央四角。单列的移位谱秩至多一。故在允许一个共同标量质量平方移位的连续幂模型中，精确复现中央 CKM 和非简并正谱的最小源数为三。五零点两钟分类允许角在闭盒内浮动，采用独立质量差比 \(1/2500\)。本节的下界固定中央角，可搭配任意非简并正谱。[两钟核线与闭盒][two] · [整数底中央距离][integer]

## 四枚规范候选的体积

记 \(\Delta_n=|\det S_n|^2=\prod_{p<q}|\alpha_q-\alpha_p|^2\)。给定同一 \(K>0\)、同一 \(b\) 以及同一正质量归一化 \(c\)，令 \(G_n=bI+c^2S_n K S_n^\dagger\)，则

\[
\frac{\det(G_n-bI)}{\det(G_m-bI)}=\frac{\Delta_n}{\Delta_m}.
\]

行重相位、字符排列、CKM 矩阵和核均约去。所有六对体积严格分离。因此同一个精确正谱在任何两枚都无法同时命中，只要共同基线严格低于该谱的轻特征值。若两处均取秩二的边界基线，普通行列式均为零。

| 实际零点编号 \(n\) | \(\Delta_n\)（约） |
| ---: | ---: |
| 8,533,062,591 | 0.221939465579422 |
| 9,246,927,185 | 0.462762758622137 |
| 11,261,467,729 | 0.531244344802143 |
| 17,407,131,733 | 0.000890224385130 |

每枚沿用 0ad0dd21 的 44 次 Hardy 二分内端点。复算逐枚核对内外端点的二进精确性及嵌套、原外端点的全临界带累计计重 \((n-1,n)\)、内端点的 Hardy \(Z\) 严格异号。连续性与总计重增量证明内盒有且仅有对应简单零点。该盒同时输入三个自然钟。冻结 RH 的 \(\texttt{D5.S3.Zeros.GRH.riemannHypothesis}\) 给出全局临界线位置。四个编号、端点和体积来自独立有限算术。把三个相位作为固定角色的味源、以及假定共同的 \(K,b,c\)，均是物理模型输入。[原规范窗和外端点][pairs] · [原 Hardy 内端点][stiffness] · [冻结 RH][rh] · [OMEGA MATH][omega]

## Table 2 的绝对区间与共同基线

使用 Antusch、Hinze 和 Saad 的 Table 2 在 \(\mu=1\,\mathrm{TeV}\) 栏的三个下型 Yukawa 边缘值。把误差直接解释为闭边缘区间，使用三者的外包直积。单位是无量纲 Yukawa。如果采用共同的质量换算因子 \(m_i=f y_i\)，则平方基线乘 \(f^2\)，行列式乘 \(f^6\)，比值保持不变。[原表][table2]

| 下型 | 中央值与边缘误差 | 使用的闭区间 |
| --- | --- | --- |
| \(d\) | \((1.35\pm0.02)10^{-5}\) | \([1.33,1.37]10^{-5}\) |
| \(s\) | \((2.68\pm0.03)10^{-4}\) | \([2.65,2.71]10^{-4}\) |
| \(b\) | \((1.401\pm0.009)10^{-2}\) | \([1.392,1.410]10^{-2}\) |

设各平方区间为 \([l_i^2,u_i^2]\)。对 \(0\le b<l_d^2\)，移位行列式的完整值域是闭区间 \([L(b),U(b)]\)，其中

\[
L(b)=\prod_i(l_i^2-b),\qquad U(b)=\prod_i(u_i^2-b).
\]

端点在同向三角点取得。沿直积对角连续变化即可达到任意中间值。令 \(R(b)=U(b)/L(b)\)，两枚的行列式检验可通过当且仅当 \(r_{nm}=\max(\Delta_n/\Delta_m,\Delta_m/\Delta_n)\le R(b)\)。四枚共同通过行列式检验当且仅当 \(\max_n \Delta_n/\min_n \Delta_n\le R(b)\)。这等价于共同正系数 \(\xi=c^6\det K\) 的区间交集 \(\bigcap_n[L(b)/\Delta_n,U(b)/\Delta_n]\) 非空。通过这项检验后，是否存在同一完整矩阵 \(K\) 仍需另证。

基线为零时，绝对行列式范围约为 \([2.40698564588,2.74042512986]10^{-21}\)，\(R(0)\simeq1.138529901312\)。最小的 \(r_{nm}\) 约为 \(1.147984220649\)，六对全部超界。各因子 \((u_i^2-b)/(l_i^2-b)\) 随 \(b\) 严格递增，故每对有唯一临界 \(b_*\in(0,l_d^2)\)。低于 \(b_*\) 排除该对，达到 \(b_*\) 时行列式端点相接，高于 \(b_*\) 时允许共同的行列式系数。

| \(n\) | \(m\) | \(\Delta_n/\Delta_m\) | 零基线最小相对 Yukawa 容差 | 抵消体积所需的 \(c_n/c_m\) | \(b_*\)（平方 Yukawa） |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,533,062,591 | 9,246,927,185 | 0.479596643084 | 6.11577343% | 1.130283300 | \(1.65437165949\,10^{-10}\) |
| 8,533,062,591 | 11,261,467,729 | 0.417772853021 | 7.26067907% | 1.156582537 | \(1.68113275084\,10^{-10}\) |
| 8,533,062,591 | 17,407,131,733 | 249.307331148 | 42.99949886% | 0.398606300 | \(1.76843310765\,10^{-10}\) |
| 9,246,927,185 | 11,261,467,729 | 0.871092112603 | 1.15001224% | 1.023267828 | \(2.22751632216\,10^{-11}\) |
| 9,246,927,185 | 17,407,131,733 | 519.827097923 | 47.85675827% | 0.352660523 | \(1.76867658263\,10^{-10}\) |
| 11,261,467,729 | 17,407,131,733 | 596.753305881 | 48.73853381% | 0.344641465 | \(1.76870543477\,10^{-10}\) |

表中相对容差给每一枚、每一种 Yukawa 同一个中央值分数 \(\varepsilon\)，即 \([(1-\varepsilon)y_i^0,(1+\varepsilon)y_i^0]\)。其零基线行列式宽比为 \(((1+\varepsilon)/(1-\varepsilon))^6\)，故最小值精确为 \((r_{nm}^{1/6}-1)/(r_{nm}^{1/6}+1)\)。四枚共同检验由最后一对限制。允许逐枚重标时，\(c_n/c_m=(\Delta_m/\Delta_n)^{1/6}\) 抵消固定基线上方的行列式差。这里 \(c_n\) 乘质量量纲的奇异值，等价的平方矩阵乘数比是 \((\Delta_m/\Delta_n)^{1/3}\)。共同重标不改变比值。

若只知道共同基线为正而未测其值，\(l_d^2=1.7689\,10^{-10}\) 已经允许移位行列式任意接近零。对 \(l_d^2\le b<u_d^2=1.8769\,10^{-10}\)，保留 \(K>0\) 的 Table 2 行列式范围为 \((0,U(b)]\)，任意有限体积比都通过这项检验。\(b\ge u_d^2\) 时单枚也无法以正定核进入该盒。若允许每个高度各选 \(b_n\)，即使要求完全同一精确谱，也能在行列式层面抵消任何有限正体积比。取共同 \(\xi>0\) 足够小，再逐一令 \(\prod_i(m_i^2-b_n)=\xi\Delta_n\)。左边在 \(0\le b_n<m_d^2\) 连续严格下降到零。由原作用固定平方基线和质量归一化、从同一物理作用导出完整核，以及验证候选的 Wilson 真空稳定性，仍是统一模型所需的独立输入与检验。[公开 Wilson 稳定性范围][stiffness]

## 复算

在复算目录或下载包解压根目录使用 Python 3.12 和 python-flint 0.9.0。程序以单线程 256 位 Arb 复核计重与 Hardy 符号，对体积、比例和尺度输出分母 \(10^{24}\) 的向外整数端点。基线临界值用有理比较夹住，Table 2 的原始十进端点按精确有理数使用。

~~~sh
python3 -B ch39-three-fixed-prime-volumes.py --compare ch39-three-fixed-prime-volumes.json
~~~

[程序][code] · [有向证书][json] · [下载包][archive] · [研究图谱][map]

[two]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[integer]: https://github.com/the-omega-institute/trureturing-experiments/blob/e1a100f5e0b4a9749ad5771b252132e82f83be20/experiments/ch39-omega-research/replay/ch39-dirichlet-light-column.md
[table2]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[stiffness]: https://github.com/the-omega-institute/trureturing-experiments/blob/0ad0dd21ab943162186ff0a8b0839c41c4b59f37/experiments/ch39-omega-research/replay/ch39-actual-phase-609-stiffness.md
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[code]: ch39-three-fixed-prime-volumes.py
[json]: ch39-three-fixed-prime-volumes.json
[archive]: ../ch39-omega-math-replay.zip
[map]: ../README.md#统一问题研究图谱
