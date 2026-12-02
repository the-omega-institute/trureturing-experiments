# 第 2,852,211,511 枚实际零点的等距素数幂味谱

固定这枚零点的真实相位及原 1 TeV 四角闭盒。两列分别允许选择任意正整数幂距，允许六种行排列、任意行重相位和任意 Hermitian 正定核 \(K\)。不同素数的 14,520 对不同底数全部排除。同一素数的 84 对不同幂也全部排除。六种排列共 87,624 项，味谱相容与未决均为零。唯一通过轻列分量筛的是 \(3^3,487\) 配反序排列，其 \(\delta\) 仍低于原闭盒至少 \(0.021662943080727\) 弧度。[区间结果][data] · [复算程序][code]

## 真实相位与模型输入

记 \(s=1/2+i\gamma\)，其中 \(\gamma\) 为按解析重数排序的第 \(2\,852\,211\,511\) 枚正 ζ 零点的高度。程序在外区间 \([1001884150.15625,1001884150.1875]\) 重新核对全临界带计数 \(2852211510,2852211511\)。外区间及原证书的精确二进内区间都重验 Hardy \(Z\) 由负变正。因计数增量为一，内区间隔离同一枚简单零点。高度约为 \(1001884150.170142599467515919227353638\)。冻结 RH 提供全局临界线结论。编号与相位由上述有限证书确定，符合《OMEGA MATH》的证据口径。[原零点证书][ordinal] · [冻结 RH][rh] · [算术证据范围][omega]

对 \(U=p^a,V=q^b\)，\(p,q\) 为素数且 \(a,b\ge1\) 为整数，取
\[
\alpha=U^{-s}=p^{-a/2}\exp(-ia\gamma\log p),\qquad
\beta=V^{-s}=q^{-b/2}\exp(-ib\gamma\log q),\qquad
S=\begin{pmatrix}1&1\\\alpha&\beta\\\alpha^2&\beta^2\end{pmatrix}.
\]
幅模和相位均使用同一真实高度。源互换可由 \(K\) 的共轭置换吸收，因此只需取 \(U<V\)。约定排列 \(\pi\) 依次写出 PDG 行 \(u,c,t\) 读取的字符指数。下型平方质量模型为 \(m_d^2 I+(m_b^2-m_d^2) S_\pi K S_\pi^*\)，上型质量轴非简并且对角。四角闭盒和正谱比是物理模型输入。[原 1 TeV 闭盒与约定][single-steps]

| \(\theta_{12}\) | \(\theta_{23}\) | \(\theta_{13}\) | \(\delta\) | \(\rho=(m_s^2-m_d^2)/(m_b^2-m_d^2)\) |
| --- | --- | --- | --- | --- |
| \([0.22622,0.22786]\) | \([0.04233,0.04317]\) | \([0.00369,0.00385]\) | \([1.116,1.162]\) 弧度 | \(1/2500\) |

## 轻列、乘积上界与完整筛选

当 \(U\ne V\) 时，\(\lvert\alpha\rvert\ne\lvert\beta\rvert\)，所以 \(S\) 列满秩。对每个 \(K>0\)，\(\ker(SKS^*)=\ker S^*\)，由 \(w=(\overline{\alpha\beta},-\overline{\alpha+\beta},1)^T\) 张成。令 \(R=1/\sqrt{UV}\)、\(D=\lvert\alpha+\beta\rvert\)。轻列三项平方模按自然次序为
\[
\frac{(R^2,D^2,1)}{1+R^2+D^2},\qquad
D^2=\frac1U+\frac1V+\frac{2}{\sqrt{UV}}\cos\bigl(\gamma\log(V/U)\bigr).
\]
PDG 首列的三个平方模在整个闭盒上都严格大于 \(1/40000\)。对字符 0 的平方模又有 \(R^2/(1+R^2+D^2)\le 1/(UV)\)，故可行项必有 \(UV<40000\)。枚举至 19,999 的全部 2,328 个素数幂已覆盖较大的底数。若同一素数的两幂相等，则两列相同，\(S_\pi KS_\pi^*\) 秩至多一，无法产生两个不同的正谱差。此退化排除适用于任意正步长。[原乘积界与正核反演][single-steps] · [整数幂域枚举][power-domain]

若轻列平方模匹配 PDG 的第一列，则逐行单位相位可把两条轻线对齐。记 PDG 矩阵为 \(W\)，\(G=W\operatorname{diag}(0,\rho,1)W^*\)，\(E\) 为使 \(EW_{\cdot d}\) 等于归一化 \(w_\pi\) 的对角相位，\(L=(S_\pi^*S_\pi)^{-1}S_\pi^*\)。于是 \(K=LEG E^*L^*>0\) 且 \(S_\pi K S_\pi^*=EGE^*\)。此恒等式给出任意 \(0<\rho<1\) 时的充分性，以下的轻列排除也独立于该范围内的 \(\rho\)。

第一级只比较字符 0 与字符 2 的平方模之比 \(1/(UV)\)。第二级将有向相位代入 \(D\)，以三项归一平方模和 PDG 闭盒逐行比较。第三步处理剩余排列的完整角盒。表中排除数按底数对与排列计。

| 情形 | 底数对 | 端点比排除 | 轻列分量排除 | 完整角盒排除 | 相容 | 未决 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 不同素数，两步长均为 1 | 9,744 | 57,984 | 480 | 0 | 0 | 0 |
| 不同素数，至少一步长大于 1 | 4,776 | 28,413 | 242 | 1 | 0 | 0 |
| 同一素数，两步长不同 | 84 | 502 | 2 | 0 | 0 | 0 |

第二级对三个分组的最小严格分离量分别大于 \(5.8249211617\times10^{-5}\)、\(8.5159390429\times10^{-5}\) 和 \(9.5162947530\times10^{-4}\)。另外对全部排列直接度量轻列平方模到 PDG 三个边际区间的 \(L^\infty\) 距离。排除距离为正的最近项如下，均为 \((2,1,0)\)。边际区间包住真实的联合角像，故该距离也给出到联合角像的下界。

| 情形 | 底数对 | 严格距离下界 |
| --- | --- | ---: |
| 两步长均为 1 | \(29,463\) | \(1.12717646667\times10^{-7}\) |
| 不同素数，至少一步长大于 1 | \(2^5,7^3\) | \(4.40429684999\times10^{-6}\) |
| 同一素数，两步长不同 | \(23,23^2\) | \(9.5162947530\times10^{-4}\) |

## 最接近的完整角盒候选

\((U,V)=(3^3,487)\)、\(\pi=(2,1,0)\) 是唯一落在三个边际区间内的排列。两个源的主相位约为 \((-2.675372535053397,-2.069633937854778)\) 弧度。将其轻列平方模按 \(u,c,t\) 写成 \((l_u,l_c,l_t)\)。给定 \(x=\theta_{23}\)、\(y=\theta_{13}\) 后，余下两角必须满足
\[
c_{12}=\frac{\sqrt{l_u}}{\cos y},\qquad
A=\sqrt{1-c_{12}^2}\sin x,\qquad B=\sqrt{l_u}\tan y\cos x,\qquad
f(A,B)=\cos\delta=\frac{A^2+B^2-l_t}{2AB}.
\]
归一化给出中间分量 \(l_c=1-l_u-l_t\)。程序用三个相接闭格得到统一的严格余量，也在全自由角矩形上验证 \(A,B>0\)、\(A^2-B^2+l_t>0\) 和 \(B^2-A^2+l_t<0\)。这两个符号分别给出 \(\partial_A f>0\)、\(\partial_B f<0\)。\(A\) 随 \(x\) 增、随 \(y\) 减，\(B\) 随 \(x\) 减、随 \(y\) 增，所以 \(f\) 的最小值在 \(x=0.04233,y=0.00385\) 达到。该角点的 \(\theta_{12}\) 约为 \(0.2272811838070834\)，在允许区间内。由此得到
\[
\cos\delta\ge 0.4586356778538187,\qquad
\delta\le 1.0943370569192728 < 1.116.
\]
有向角差 \(\delta_{\rm lo}-\delta_{\max}\) 落在 \([0.02166294308072728,0.02166294308072729]\) 弧度。固定此候选和其余三角闭盒，只移动 \(\delta\) 下端时，这个缺口是锐的。将下端移到上述精确角点的 \(\delta\) 后，轻列匹配和正核反演同时成立。[角窗与有向余量][data]

## 同一联络上的含义

原外支取稳定首钟 \(u\simeq0.660822441228651523\) 的光滑荷三 Serre 联络 \(A(u)\)，及同一实际零点的差钟 \(d\simeq+93.4152325955\) 纳周。在原五座 Dirac 塔、自旋 \(0011\) 与两档共 168 个周期复标量分量下，原外支精确交汇证书将顶初值限制在 \(y_t(1\,\mathrm{TeV})\in(0.86198,0.86213)\)，共同尺度包在 \([4.82961003526687,4.82961879347306]\times10^{14}\,\mathrm{GeV}\)。证书在固定 \(A(u)\) 和 \(d\) 后，取 \(D_{12}=0\) 的唯一尺度，利用 \(D_{23}\) 在上述顶初值两端的严格异号认证存在性。味谱排除固定同一编号，对这整个顶初值和尺度范围成立。在同一 \(A(u)\) 上，该规范交汇无法与本两列正核味谱同时实现。[原外支精确交汇][gauge]

长期统一问题仍需同一作用导出 HYM 背景、规范匹配输入、Wilson 真空及可行的味算符和核。原 609 路由的固定正占据在这个角另有严格向内斜率。这里的算术排除覆盖两列等距模型，其他味算符的生成有待共同作用给出。[外支 609 力界][ordinal]

## 复算

在复算目录或下载包解压根目录，使用 Python 3.12 与 python-flint 0.9.0。程序核对四项固定输入的 SHA-256，再检查零点、闭盒、完整整数域及每项有向判定。JSON 中近似区间的整数端点以 \(10^{24}\) 为分母，零点证书另用二进端点。[源码][code] · [证书][data] · [下载包](../ch39-omega-math-replay.zip)

~~~sh
python3 -B -O ch39-outer-zero-prime-power-ckm.py > recomputed.json
cmp ch39-outer-zero-prime-power-ckm.json recomputed.json
~~~

[code]: ch39-outer-zero-prime-power-ckm.py
[data]: ch39-outer-zero-prime-power-ckm.json
[ordinal]: https://github.com/the-omega-institute/trureturing-experiments/blob/624526bb522754eb9a254d33da522e8c51bf1aea/experiments/ch39-omega-research/replay/ch39-six-actual-gauge-flavor-closure.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/688242e13c1839bb6661f45864855ebe06b970bf/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[single-steps]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[power-domain]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee9736f028ff60e457d14de6d2701748e31e2053/experiments/ch39-omega-research/replay/ch39-natural-coherent-prime-powers-five-zeros.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
