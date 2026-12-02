# 局部零点窗的有限二进高度味计数

把 $T=2^k$ 与 $2T$ 之间的实际正零点按重数编号。在每枚锚只用左右各 $H$ 个编号的相对相位生成双素数味核。对于原 1 TeV CKM 闭盒与质量平方差比 $\rho\in[0.000396,0.000404]$，即使逐锚重选素数对、非负权和两条正强度，取 $H=3$、$k\ge750$ 时，成功比例严格小于一半。取 $k\ge37383$ 时严格小于百分之一。固定已知两组素数对可降低指数。比例分母是该高度窗全部计重零点，以下用显式零点计数式界定它。[已有逐锚宽度证明][prior] · [零点计数原文][arxiv]

## 相干弧与两个正特征值

沿用原模型。冻结定理 $\mathrm{riemannHypothesis}$ 给出实际非平凡零点的临界线位置。在锚 $\gamma_n$，设 $\alpha=p^{-1/2-i\gamma_n}$、$\beta=q^{-1/2-i\gamma_n}$，$S$ 的两列是 $(1,\alpha,\alpha^2)^t$ 与 $(1,\beta,\beta^2)^t$。令 $L=\log(q/p)$、$W_n=\gamma_{n+H}-\gamma_{n-H}$，并置
$$
C=\sum_{j=-H}^H w_j e^{iL(\gamma_{n+j}-\gamma_n)},\qquad
w_j\ge0,\quad \sum_j w_j=1.
$$
核及平方质量矩阵的非平凡部分为
$$
K=\begin{pmatrix}a^2&aC\\a\overline C&1\end{pmatrix},\quad
a>0,\qquad B=SKS^\dagger .
$$
共同正尺度、谱移量与行重相位或置换保持平方质量差比。若 $|C|=1$，核退化，给出 $\rho=0$。成功时 $B$ 有一个零特征值和两个正特征值 $\lambda_-\le\lambda_+$，$\rho=\lambda_-/\lambda_+$，因此
$$
c_0=\frac{24750000}{62549509801}
\le\frac{\rho}{(1+\rho)^2}
=\frac{a^2(1-|C|^2)\det(S^\dagger S)}{(\operatorname{tr}B)^2}.
$$
这里用到 $r/(1+r)^2$ 在 $[0,1]$ 递增。[模型及原闭盒][prior] · [冻结 RH][rh]

设 $s=LW_n$。为了排除 $W_n\le w$，只需处理 $s\le wL_{\rm up}<1$ 的情形。所有相对相位角落在一个长度为 $s$ 且包含 $0$ 的区间。把区间中点旋到实轴后，每项实部至少 $\cos(s/2)$，所以
$$
1-|C|^2\le\sin^2(s/2)\le s^2/4,\qquad
\Re C\ge 1-s^2/2.
$$
记 $A=1+p^{-1}+p^{-2}$、$D=1+q^{-1}+q^{-2}$、$r=1/\sqrt{pq}$。Gram 非对角元 $g$ 满足 $|g-1|\le r+r^2$。用算术几何平均和 $\Re(C\bar g)\ge\Re C-r-r^2$，得到
$$
\operatorname{tr} B=Aa^2+D+2a\Re(C\bar g)
\ge 2a\bigl(\sqrt{AD}+1-r-r^2-s^2/2\bigr).
$$
这一步对全部强度比一致。三个 $2\times2$ 子式分别含有因子 $\beta-\alpha$，其余因子为 $1,\alpha+\beta,\alpha\beta$。Cauchy–Binet 给出
$$
\det(S^\dagger S)=|\alpha-\beta|^2(1+|\alpha+\beta|^2+r^2)
=(X-y)(1+X+y+r^2),
$$
其中 $X=1/p+1/q$，$y=2\Re(\bar\alpha\beta)\in[-2r,2r]$。这个二次式是凹的。把顶点 $-(1+r^2)/2$ 夹到允许的 $y$ 区间，即得行列式上界 $D_{\rm up}$。取有理数 $r_{\rm up}>r$、$L_{\rm up}\ge L$、$b_{\rm lo}\le\sqrt{AD}+1-r_{\rm up}-r^2$。下式若成立，就排除了 $W_n\le w$。
$$
0<wL_{\rm up}<1,\qquad b_{\rm lo}-(wL_{\rm up})^2/2>0,\qquad
\frac{D_{\rm up}(wL_{\rm up})^2}
{16\bigl(b_{\rm lo}-(wL_{\rm up})^2/2\bigr)^2}<c_0 .
$$

## 轻列筛和有理宽度

$\ker S^\dagger$ 的轻线三个模长与 $(r,\sqrt{X+y},1)$ 成比例。记 PDG CKM 首列三个模平方为 $U,V,Z$，对应 $u,c,t$。闭盒角依次为 $[0.22622,0.22786]$、$[0.04233,0.04317]$、$[0.00369,0.00385]$、$[1.116,1.162]$ 弧度。复算从下式开始，正弦和余弦以交错 Taylor 多项式在有理端点外包。
$$
U=(c_{12}c_{13})^2,\qquad
Z=(s_{12}s_{23})^2+(c_{12}c_{23}s_{13})^2
-2s_{12}s_{23}c_{12}c_{23}s_{13}\cos\delta,\qquad V=1-U-Z .
$$
由于 $pq\ge6$、$|\alpha+\beta|^2<2$，轻线的末分量归一化后模平方大于 $6/19$。盒内 $V<0.06$、$Z<0.0001$，所以该分量只能对应 $u$。又有 $1/19<V/U<1/18$，因此 $r^2=1/(pq)$ 无法等于 $V/U$。余下唯一行序按 $u,c,t$ 读取源矩阵的 $2,1,0$ 次幂行，满足
$$
\frac1{pq}=\frac ZU,\qquad X+y=\frac VU .
$$
所有首列分量的模平方均大于 $1/40000$，乘积分量归一化后的模平方至多 $1/(pq)$，故 $pq<40000$。在全部 9,744 对中，先用 $Z/U$ 外包筛 $1/(pq)$，再将 $y$ 区间与 $[V/U]_{\rm interval}-X$ 相交。54 对通过这两道必要条件。这个集合允许逐锚换对，也包含无法同时达到全部角的候选。[原模型的轻线读出][light]

| 素数对域 | 相位约束 | $W_n$ 严格下界 $w$ | 所检各对的谱商上界（分母 $10^9$） |
| --- | --- | ---: | ---: |
| 全部 $pq<40000$ | 全相位 | $227/10000$ | 393855 |
| 全部 $pq<40000$ | CKM 轻列 | $291/2000$ | 395580 |
| $(29,443)$ | 全相位 | $9/40$ | 392750 |
| $(29,443)$ | CKM 轻列 | $161/500$ | 395432 |
| $(31,389)$ | 全相位 | $49/200$ | 392291 |
| $(31,389)$ | CKM 轻列 | $371/1000$ | 394899 |

分数复算用试除筛素数、用整数平方根向外包住平方根。对数先提取二的幂，使剩余 $x$ 落在 $[1,2]$。以 $z=(x-1)/(x+1)$ 计算 $2\sum_{j=0}^{11}z^{2j+1}/(2j+1)$，余项在 $[0,2z^{25}/(25(1-z^2))]$。六行谱商上界均小于 $c_0$。[复算代码][code] · [精确结果][data]

## 全高度窗的计数

设 $N(t)$ 计 $0<\gamma\le t$ 的非平凡零点，按解析重数。记 $a_0=N(T)$、$b_0=N(2T)$。高度窗 $T<\gamma\le2T$ 的锚编号为 $a_0+1,\ldots,b_0$。至多 $2H$ 个边界锚单列。其余锚的整个窗口都在该段内。每个 $W_n$ 是 $2H$ 个相邻间距之和，同一个间距至多记 $2H$ 次。计重顺序中的同高间距为零。因此
$$
\sum_{\rm interior}W_n\le2H(\gamma_{b_0}-\gamma_{a_0+1})\le2HT,\qquad
M\le2H+\left\lfloor \frac{2HT}{w}\right\rfloor .
$$
若窗口没有内段，$M\le2H$ 已足够。若 $T$ 或 $2T$ 是零点高度，其全部重数分别排除或计入。这个上界也适用于附加任意 Wilson 条件的子集。

Hasanalizade、Shen、Wong，*Counting zeros of the Riemann zeta function*，*Journal of Number Theory* **235** (2022), 219–241，Corollary 1.2，式 (1.5)，对所有 $t\ge e$ 给出
$$
\left|N(t)-\frac{t}{2\pi}\log\frac{t}{2\pi e}\right|
\le0.1038\log t+0.2573\log\log t+9.3675 .
$$
原文以 $0<\gamma\le t$ 定义计数，第 2 节用辐角原理，按解析重数。遇到零点高度也可由右连续计数和连续误差带从上方取极限。上式无条件成立。用 $\log\log t\le\log t$，每端误差严格小于 $\log t+10$。在 $T=2^k$，$k\ge20$ 时，两端误差和除以 $T$ 严格小于 $(2k+21)/2^k\le61/2^{20}<1/10000$。[出版 DOI][doi] · [原文第 2 节与推论 1.2][arxiv]

主项之差除以 $T$ 为 $((k+2)\log2-\log(2\pi)-1)/(2\pi)$。用 $\log 2>0.693147180$、$2\pi<6.283186$、$\log(2\pi)<1.837878$，得到
$$
\frac{N(2T)-N(T)}{T}>
D_k:=\frac{(k+2)\,0.693147180-1.837878-1}{6.283186}-\frac1{10000}.
$$
上述分子的有理下界在 $k\ge20$ 时为正。复算用 Machin 公式与交错反正切级数核对 $2\pi$ 的上界，并沿用同一对数区间。另一方面 $M/T\le 2H/w+2H/2^{20}=:A_H(w)$。满足 $D_k\ge m A_H(w)$ 即认证成功比例严格小于 $1/m$。下表每格给出满足该有理条件的最小整数 $k\ge20$，顺序为“一半／百分之一”。更高的二进窗也适用。

| 素数对域及相位约束 | $H=3$ | $H=4$ | $H=9$ | $H=609$ |
| --- | ---: | ---: | ---: | ---: |
| 全部 $pq<40000$，全相位 | 4,795 / 239,599 | 6,392 / 319,464 | 14,378 / 718,791 | 972,763 / 48,638,024 |
| 全部 $pq<40000$，CKM 轻列 | 750 / 37,383 | 999 / 49,843 | 2,245 / 112,143 | 151,767 / 7,588,203 |
| $(29,443)$，全相位 | 486 / 24,175 | 647 / 32,233 | 1,453 / 72,520 | 98,143 / 4,907,039 |
| $(29,443)$，CKM 轻列 | 340 / 16,893 | 453 / 22,524 | 1,016 / 50,675 | 68,579 / 3,428,833 |
| $(31,389)$，全相位 | 447 / 22,202 | 595 / 29,602 | 1,335 / 66,601 | 90,132 / 4,506,465 |
| $(31,389)$，CKM 轻列 | 296 / 14,663 | 394 / 19,549 | 882 / 43,982 | 59,522 / 2,975,969 |

例如固定 $(31,389)$、$H=3$、$k=296$ 时，直接比较
$$
\frac{298(0.693147180)-1.837878-1}{6.283186}-\frac1{10000}
\ \ge\ 2\left(\frac{6}{371/1000}+\frac6{2^{20}}\right).
$$
比较只需有理运算。由此认证 $(2^{296},2^{297}]$ 的成功数小于计重零点总数的一半，无需求出该窗的任何单个零点。这些高度给出充分条件，实际命中数和最早出现该比例的高度仍未测定。

## 证据与适用范围

这是以文献显式计数界为输入的有限有理证书。冻结 RH 用在临界线源振幅，双素数矩阵、局部相位正权和味盒属于模型输入。固定相干核的正密度计算在各高度保持同一个 $K$。这里每枚锚从自己的编号邻域生成 $K$。$D_k$ 随 $k$ 增长说明固定 $H$ 的比例为何趋零。已有逐点尾部论证另行使用 RH 上的渐近估计。已有 609 势在第 9,246,927,185 枚的 CKM 占据闭盒内给出更低能竞争角，第 17,407,131,733 枚则受负曲率排除。有限味筛给出统一动力学的一个必要条件，半周 Wilson 角的真空选择仍是开放问题。[固定核正密度][density] · [实际候选的真空边界][vacuum] · [OMEGA MATH 的证据边界][omega]

在 replay 目录用 Python 3 标准库复算，标准输出应与仓库 JSON 逐字节相同。

~~~sh
python3 -B ch39-dyadic-local-flavor.py | diff - ch39-dyadic-local-flavor.json
~~~

[prior]: ch39-local-zero-kernel-width.md
[light]: ch39-natural-coherent-two-prime-five-zeros.md
[code]: ch39-dyadic-local-flavor.py
[data]: ch39-dyadic-local-flavor.json
[doi]: https://doi.org/10.1016/j.jnt.2021.06.032
[arxiv]: https://arxiv.org/pdf/2107.06506
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[density]: ch39-frozen-kernel-wilson-density.md
[vacuum]: ch39-ckm-density-609-vacuum.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/2402fc09e93ec21c87524cf612d4c2296c403411/books/omega-math/en/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
