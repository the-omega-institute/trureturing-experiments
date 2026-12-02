# 固定双素数振幅后的三个实际零点留出

用实际正高度编号 8,533,062,591 和 1 TeV 的 CKM 中央输入 `(0.22704, 0.04275, 0.00377, 1.139)`、质量平方差比 `rho = 1/2500`，在指定参数盒内反演一组严格正的双列振幅。将这六个数冻结后，另外三个原五塔规范合格编号的质量平方差比分别偏离中央值约 64.19%、38.11%、14.24%，全部越过 1% 门。前两个的有号 CP 翻转，第三个仍为正且落在由原四角参考盒推出的有号 CP 区间下方。[原双投影与参考输入][equal] · [原逐号场表、端点和规范流][zeros]

## 两通道反演

令 $V$ 为标准参数化的 CKM，行按 $u,c,t$，列按 $d,s,b$。取 $x=\sqrt{\rho}\,V_{:s}$、$y=V_{:b}$。原上型质量轴在三个字符轴上按此顺序非简并对角。下型质量平方先减共同移量，再以最大谱差归一。取同号的 $z_p=e^{i\gamma\log p}$，第一列用素数 2，第二列用素数 3，字符指数依次为 $0,1,2$。相对相位为 $\eta=z_3/z_2=e^{i\gamma\log(3/2)}$。

$$
 a=\frac{x-\bar z y}{\sqrt{1+|z|^2}},\qquad
 b=\frac{y+zx}{\sqrt{1+|z|^2}} .
$$

这是两列的酉变换，故 $aa^\dagger+bb^\dagger=V\operatorname{diag}(0,\rho,1)V^\dagger$。用未归一化的乘积 $q_j=(y_j+zx_j)(\bar x_j-z\bar y_j)$。在 $a_j,b_j\ne0$ 时，第二列在第一列取实正的行相位下与 $B_j\eta^j$ 只差一个列全局相位，当且仅当两个独立通道

$$
 q_1\bar q_0\bar\eta,\qquad q_2\bar q_0\bar\eta^2
$$

都严格实正。两式虚部组成实二维方程 $F(z)=0$。在 $m$ 附近以实区间对 $DF(X)$ 求界，用固定可逆点矩阵 $R$ 得到 Krawczyk 像 $m-RF(m)+(I-RDF(X))(X-m)$。中心为 $0.00274262366-0.13374397195i$，双坐标半宽 $2\times10^{-6}$。区间算得像相对中心的坐标位移分别小于 $4.48\times10^{-9}$ 和 $8.63\times10^{-9}$，$I-RDF(X)$ 的最大绝对行和小于 $2.284\times10^{-5}$。因此 $z\mapsto z-RF(z)$ 为盒内自映压缩，盒中恰有一根。以该根继续收缩，得 $z\simeq0.00274262812336423-0.133743980533360i$。两个通道的实部分别约为 $1.51447\times10^{-8}$、$2.33837\times10^{-6}$，均由区间认证为正。

取 $A_j=|a_j|$、$B_j=|b_j|$。以下小数为显示值。留出复算传入同一根定义的六个区间，约化中的共同绝对钟是一个行对角酉变换，在 CKM 模和四元积 $J=\operatorname{Im}(V_{ud}V_{cs}\bar V_{us}\bar V_{cd})$ 中消掉。

| 固定列 | 归一后振幅近似 |
| --- | --- |
| $A$ | (0.004008913707850, 0.019999928344390, 0.132503861543419) |
| $B$ | (0.004290473730811, 0.042490633773971, 0.990253904829381) |

## 全圆质量单调性与有号 CP

余下矩阵是 $H(\eta)=AA^T+D_\eta BB^TD_\eta^\dagger$，其中 $D_\eta=\operatorname{diag}(1,\eta,\eta^2)$。令 $c_j=A_j B_j$、$r=\Re\eta$。两列模值比不相同，故在整圆秩为二。两列范数不同，故两枚正本征值 $\lambda_-<\lambda_+$ 也严格相异。其和固定为 $1+\rho$，乘积为 $P=\|A\|^2\|B\|^2-Q(r)$，其中

$$
 Q(r)=|c_0+c_1\eta+c_2\eta^2|^2
     =c_0^2+c_1^2+c_2^2+2c_1(c_0+c_2)r+2c_0c_2(2r^2-1).
$$

因为 $c_0c_2>0$，$Q'$ 的最小值在 $r=-1$，区间认证给出
$2c_1(c_0+c_2)-8c_0c_2>0.0002049854875456$。本征差 $\lambda_+-\lambda_-$ 随 $Q$ 严格增加，因此质量平方差比 $\lambda_-/\lambda_+$ 随 $r$ 严格下降。精确中央质量比仅在校准相位 $\eta_*$ 及其共轭取得。对同一行列顺序，

$$
 J=\frac{\operatorname{Im}(H_{01}H_{12}H_{20})}{P(\lambda_+-\lambda_-)}.
$$

共轭使 $J$ 反号。中央 $J\simeq 3.20629809503825\times10^{-5}$，故精确有号二元组 $(\rho,J)$ 在相对相位圆上只取于 $\eta_*$。[Jarlskog 恒等式][jarlskog]

## 固定列的逐号检验

表中端点是 Arb 认证的外包。程序使用原分母 $2^{44}$ 的整数端点，对每号复核全临界带计重累计值 $(n-1,n)$，再做 48 次严格异号二分。四枚内端点的 Hardy $Z$ 符号均为 $(-1,+1)$。逐号由同一高度盒独立计算直接相对钟及 $z_3\bar z_2$，并检查区间相容。此步骤从每个编号分离出一枚实际简单临界线零点。规范流栏沿用原全顶输入带 $[0.8573,0.8659]$ 的逐号严格上界。[精确二进端点和规范流][zeros]

| 正高度编号 | 质量平方差比 | 有号 $J$ | 原流 $\Delta$ 上界 |
| ---: | --- | --- | ---: |
| 8,533,062,591（校准） | $1/2500$（精确） | 约 $+0.0000320629809504$ | 0.000360069 |
| 11,261,467,729 | (0.0006566, 0.0006568) | (−0.00000458, −0.00000454) | 0.000788444 |
| 17,407,131,733 | (0.0002475, 0.0002477) | (−0.0000189, −0.0000187) | 0.000452556 |
| 9,246,927,185 | (0.0003429, 0.0003431) | (0.00002998, 0.00003002) | 0.000309079 |

1% 质量盒为 $[0.000396,0.000404]$。同一 1 TeV CKM 四角参考直积盒通过 $J=s_{12}c_{12}s_{23}c_{23}s_{13}c_{13}^2\sin\delta$ 推出 $J$ 的实际极值约为 $3.06341889503115\times10^{-5}$ 和 $3.35180803480379\times10^{-5}$。四个因子在各自角范围严格递增，故极值取在两个对角角点。第三样本通过 CP 的正号门，数值仍低于这个参考盒。校准点的成功来自同一编号对中央数据的反演。留出在固定字符顺序和固定振幅下给出了三个可检验的跨编号排除。[原 1 TeV 输入盒][input]

## 证据范围与复算

冻结 RH 给出所有非平凡零点的临界线位置。这里的实际编号和相位读数由有限 Arb 证书确定。解析单调性是上述两投影模型的 Gram 恒等式与区间不等式的推论。三个留出由先前的规范流合格集选定，排除的范围为这三个样本以及所写模型和容差。整个相对相位圆上的精确唯一性，允许高度候选 $\gamma_*+2\pi k/\log(3/2)$（$k\in\mathbb Z$，取正高度）。塔上其它候选是否为真实零点，及其是否通过原双钟规范条件，均须另证。[《OMEGA MATH》证据边界][omega] · [冻结 RH][rh]

两列振幅、字符指数与有效质量算符是物理模型输入。统一问题仍需从共同作用与所选真空导出振幅、相位进入 Yukawa 顶角的机制，并同时检验全味读数、严格规范匹配与质子衰变。[第三问][book]

在复算目录使用 Python 3.12、python-flint 0.9.0。程序以 192 位单线程重建指定根、检查两通道正号与直接 CKM Gram 重构，输出原高度和二分内端点、留出区间及单调性界。[复算程序][code] · [完整复算包][archive]

~~~sh
python3 -B ch39-frozen-prime-amplitude-holdouts.py
~~~

[archive]: ../ch39-omega-math-replay.zip
[code]: ch39-frozen-prime-amplitude-holdouts.py
[zeros]: ch39-three-scale-reflected-zero-pairs.md
[equal]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee6bce472c9cbc3b2944b824da1eb8df24a9e0b1/experiments/ch39-omega-research/replay/ch39-three-character-prime-clock-cp.md
[input]: ch39-two-prime-schur-ckm.md
[jarlskog]: https://doi.org/10.1103/PhysRevLett.55.1039
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[book]: https://github.com/the-omega-institute/trureturing-books/blob/f2ffbdbc34f6d73c3bc462e7770632d463fc364f/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#L99
