# 实际零点的自然双源 CKM 需要额外相干相位

[7e56b2bad 的完整枚举][prior]留下三个可行三元组 $(1,29,431)$、$(9246927185,29,443)$、$(17407131733,31,389)$。三者都按 $(2,1,0)$ 将自然指数分给 PDG 的 $u,c,t$ 行。固定下型归一平方质量谱 $(0,1/2500,1)$，覆盖原 1 TeV 四角闭盒后，在两源常数项均为正实 1 的物理约定下，**三组都排除实对称正定核**。

## 源相位不变量

令 $S_{jp}=\alpha^j$、$S_{jq}=\beta^j$，其中 $j=0,1,2$，$\alpha=p^{-1/2-i\gamma_n}$、$\beta=q^{-1/2-i\gamma_n}$。用 $S_\pi$ 表示按 PDG 行重排的矩阵。对 $p<q$ 定义

$$
\mathcal I_{pq}=
\frac{\operatorname{Im}(S_{0p}K_{pq}\overline{S_{0q}})}
{\sqrt{|S_{0p}|^2 K_{pp}|S_{0q}|^2 K_{qq}}}.
$$

若 $S_\pi\mapsto S_\pi E$ 且 $K\mapsto E^\dagger K E$，其中 $E$ 是对角单位相位矩阵，质量矩阵和 $\mathcal I_{pq}$ 都保持不变。交换两素数列或同时共轭两源与核会翻转符号。在两源常数项均为正实 1 的规范基中，$\mathcal I_{pq}=\operatorname{Im}(K_{pq})/\sqrt{K_{pp}K_{qq}}$。实对称核要求 $\mathcal I_{pq}=0$。

## 四角闭盒的二维覆盖

沿用原闭盒（弧度）

$$
[0.22622,0.22786]\times[0.04233,0.04317]\times[0.00369,0.00385]\times[1.116,1.162]
$$

及 PDG 顺序 $(\theta_{12},\theta_{23},\theta_{13},\delta)$。令 $W$ 为 $S_\pi^\dagger$ 的单位核线，由 $(\overline{\alpha\beta},-\overline{\alpha+\beta},1)$ 按 $\pi$ 排列并归一化。模平方记作 $(U,C,T)$。在相容点，$|V_{ud}|^2=U$ 与 $|V_{td}|^2=T$ 逐点决定

$$
c_{12}=\sqrt{U/\cos^2\theta_{13}},\qquad
\cos\delta=
\frac{a^2+b^2-T}{2ab},\qquad
a=\sqrt{1-c_{12}^2}\sin\theta_{23},\quad
b=c_{12}\cos\theta_{23}\sin\theta_{13}.
$$

$C=1-U-T$ 随归一化恢复。全窗 $a,b>0$，$\delta$ 由正角支唯一给定。因此只需覆盖 $(\theta_{23},\theta_{13})$ 的有理闭矩形。回推的 $\theta_{12}$ 或 $\cos\delta$ 外包与各自轴盒严格不交时排除整格，其余取交集并计算矩阵区间。程序交替两轴二分，两个闭子格共用精确有理中点。保留格的区间计算容纳所有相容点，包括原窗边界。

轻列无零分量。所有可用的行重相位由 $D_{ii}=W_i/V_{id}$ 给出，整体单位相位不改变重构结果。计算用等价形式 $D_{ii}=W_i\overline{V_{id}}/|W_i|^2$。令 $\rho=1/2500$、$G=V\operatorname{diag}(0,\rho,1)V^\dagger$ 和 $L=(S_\pi^\dagger S_\pi)^{-1}S_\pi^\dagger$。因为 $LS_\pi=I$，核唯一，且

$$
K=L D G D^\dagger L^\dagger
 =\rho x_s x_s^\dagger+x_b x_b^\dagger,\qquad x_j=LDV_{\cdot j}.
$$

两列模的区别保证 $S_\pi$ 满列秩。$S_\pi L$ 是 $W^\perp$ 上的正交投影，因此 $S_\pi x_s=DV_{\cdot s}$、$S_\pi x_b=DV_{\cdot b}$，并有 $S_\pi K S_\pi^\dagger=DGD^\dagger$。这逐点恢复三条谱线、全部九个 CKM 模和有号 $J=\operatorname{Im}(V_{ud}V_{cs}\overline{V_{us}V_{cd}})$，而 $\det K=\rho/\det(S_\pi^\dagger S_\pi)>0$。证书给出所有保留格的 $K$ 分量、相位不变量、九项模平方和 $J$ 外包，并在各组靠近上界的内点另从重构 Gram 的谱投影和有向三边积读回谱和四角。

## 有向区间与上界见证

表中区间向外取整。保留格逐格给出严格负相位界及严格正的有号 $J$。

| $(n,p,q)$ | 检查格 | 保留格 | 排除格 | 未决 | $\mathcal I_{pq}$ 外包 | 靠近上界的可行值（约） |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| $(1,29,431)$ | 21,335 | 10,554 | 114 | 0 | $[-0.268613,-0.223186]$ | $-0.223683152589$ |
| $(9246927185,29,443)$ | 13,089 | 6,308 | 237 | 0 | $[-0.747678,-0.729583]$ | $-0.730083215961$ |
| $(17407131733,31,389)$ | 7,519 | 3,608 | 152 | 0 | $[-0.622121,-0.609205]$ | $-0.609690607954$ |

检查格计数还含内部二分节点。终止格完整覆盖各闭矩形。三组各自的上界与可行见证之差经证书验证严格小于 $0.0005$。最弱组是低编号对照 $n=1$。全体 $|\mathcal I_{pq}|>0.22318$。该组取有理自由坐标 $(\theta_{23},\theta_{13})=(108411/2560000,11809/3200000)$，由消元精确恢复另两角。

## 证据范围与复算

冻结 RH 条目提供临界线命题的来源。有限算术输入是三枚指定零点的高度证书。复算调用首枚零点及两枚高编号的全带计重、Hardy 异号和二分验证，并比对原公开高度盒。固定轴、双源形式、质量比和四角闭盒都是模型输入。依《OMEGA MATH》的证据边界，此处的 Arb 区间结论适用于该模型及三个证书编号。[冻结 RH][rh] · [证据边界][omega]

两个算术钟的实际相位，在正实常数项基准与实核条件下，无法复现指定窗口的有向 CKM。仍需从共同物理作用导出相干核和素数选择，并证明同一作用的 Wilson 真空选择。这一有限排除只约束上述双源模型中的相干相位。

使用 Python 3.12、python-flint 0.9.0，192 位精度及单线程。从复算目录执行以下命令。JSON 中区间的整数端点统一除以 $10^{18}$，二进高度盒及显式有理坐标各用自身标度。

~~~sh
python3 -B ch39-natural-two-source-cp-phase.py > recomputed.json
cmp ch39-natural-two-source-cp-phase.json recomputed.json
~~~

[复算源码](ch39-natural-two-source-cp-phase.py) · [有向区间与逐格统计](ch39-natural-two-source-cp-phase.json) · [下载复算包](../ch39-omega-math-replay.zip)

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
