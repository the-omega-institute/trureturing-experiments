# 第 34 枚实际零点的闭合三色总指数见证

在原 $13^4$ 周期格、Wilson 质量 $139/40$ 和严格闭合第五链上，第 34 枚实际正零点给出三色幂 $(-25,0,25)$。颜色链逐边属于 $SU(3)$，原点的第一平面方格回路具有三个不同的颜色本征相位。完整表示 $Q,L,u^c,d^c,e^c$ 的净指数均为 $+3$，所有用到的 Wilson 核的谱隙均严格大于 $24998\cdot10^{-12}$。在色本征线分解中，$Q,d^c$ 的净指数集中在 $r=0$，$u^c$ 的净指数集中在 $r=25$。若要求每个夸克颜色分量各有净指数 $+3$，完整表示的目标向量为 $(9,3,9,9,3)$，该逐色目标仍开放。 [原五链几何](https://github.com/the-omega-institute/trureturing-experiments/blob/4806b0e73ab9fd8d27421762cc8401ff10b2ead6/experiments/ch39-omega-research/replay/ch39-closed-five-link-three-clock38.md) · [第 34 枚的平凡颜色基线](https://github.com/the-omega-institute/trureturing-experiments/blob/4806b0e73ab9fd8d27421762cc8401ff10b2ead6/experiments/ch39-omega-research/replay/ch39-real34-five-representation-indices.md) · [复算脚本](ch39-real34-color-singlet-witness.py)

## 色权、第五链与两个单态的间距

记双钟为 $A=(a,b)$，其中 $a=\gamma_{34}(\theta_{724}-\theta_{244})$、$b=\gamma_{34}(\theta_{804}-\theta_{244})$、$\theta_d=\arccos(1-d/1734)$。令 $z=e^{i(pa+qb)}$ 为地址 $(p,q)$ 的边线，共同超荷和对角弱链沿用同一个平方根。叠加颜色链 $\operatorname{diag}(z^{r_1},z^{r_2},z^{r_3})$。三幂和为零给出逐边行列式一。末边的整数地址是前四步地址和的负数，对每个色权及其共轭分别保持五链闭合。首方环地址为 $(2,0)$，三本征值为 $(e^{-50ia},1,e^{50ia})$。以完整高度区间独立求三对相位之差，其模的最小值严格大于 $0.712495415884$，因此该方环的颜色输运非中心。

令 $F(k)$ 为幂 $k$ 的全格净指数，定义在核可逆处。对自旋取 $J=\operatorname{diag}(i\sigma_2,i\sigma_2)$。Pauli 恒等式 $(i\sigma_2)\bar\sigma_j(i\sigma_2)^{-1}=-\sigma_j$ 保持跃迁中的 $i\sigma_j$ 及 $\gamma_5$，故逐站反幺正 $J$ 乘复共轭把 $H_k$ 变成 $H_{-k}$，给出 $F(-k)=F(k)$。在一个颜色权 $r$ 处，$Q$ 读 $F(r)+F(r+1)$，$u^c,d^c$ 分别读 $F(r+2),F(r-1)$。令 $s=r-1$，两个单态条件就是 $F(s)=F(s+3)=3$，而双重态条件是 $F(s+1)+F(s+2)=3$。$L,e^c$ 无颜色，分别读 $F(1)+F(2)$ 和 $F(3)$。

## 区间证书

首选三色的指数分解如下。$L,e^c$ 各只计一次。

| 颜色幂 | $Q$ | $u^c$ | $d^c$ |
| ---: | ---: | ---: | ---: |
| $-25$ | $0$ | $0$ | $0$ |
| $0$ | $3$ | $0$ | $3$ |
| $25$ | $0$ | $3$ | $0$ |
| 合计 | $3$ | $3$ | $3$ |

高度整数码为 $c=134226472257958000429592147$。复算把 Arb 的第 34 枚零点包围在 $[(2c-1)/2^{81},(2c+1)/2^{81}]$ 内。独立检查两个有理端点的 Arb 零点计数为 33 和 34。使用整段高度生成各边相位，两钟不作浮点舍入。自由算子的 $13^4$ 个 Fourier 纤维满足 $H_0^2>1/100$。每纤维自旋矩阵无迹且平方为标量，因此自由全格的负、正惯性各为 $57122$。

425 条改边落在 259 个不同格点上。令 $U$ 嵌入其自旋支撑，$G=U^*H_0^{-1}U$，$K_k$ 为带幂 $k$ 时的支撑扰动。Arb 矩阵乘法验证近似厄米逆 $X$ 的残差和 $\lVert X-G^{-1}\rVert_2$ 上界。支撑补块的可逆性由 $G$ 的可逆性给出，故自由和带幂算子共用补块的惯性。真正影响指数的两个 Schur 块为 $G^{-1}$ 和 $S_k=G^{-1}+K_k$。浮点本征向量给出正负子空间候选。用球算术对各候选子空间压缩带位移的 $X+K_k$ 并检查严格对角占优，然后扣除逆误差。负惯性与自由 Schur 负惯性之差给出 $F(k)$。

| 绝对幂 $k$ | Schur 负、正惯性 | $F(k)$ | 全格谱隙严格下界，单位 $10^{-12}$ |
| --- | --- | ---: | ---: |
| $0$ | $(518,518)$ | $0$ | $100000000000$ |
| $1,3,27$ | $(521,515)$ | $3$ | $24998$ |
| $2,23,24,25,26$ | $(518,518)$ | $0$ | $249874$ |

若 $s_k>0$ 是上述认证得到的 $S_k$ 谱隙下界，则支撑逆恒等式给出全格谱隙下界 $[10+100(20+400/s_k)]^{-1}$，其中 $\lVert H_0^{-1}\rVert<10$、$\lVert K_k\rVert\le20$。对这些带幂证书，表中的最小下界 $t=24998\cdot10^{-12}$ 满足 $t<s_k/40000$。各方向的 $|p|+|q|$ 上界为 $3,3,2,2,5$，正反向跃迁合计给出 $\|\Delta S_k\|_2\le30|k|\|\Delta A\|_\infty$。因为 $30\cdot27\cdot 10^{-6}<40000t$，该指数表还适用于原双钟各自平移至多 $10^{-6}$ 弧度的整个闭方盒。

## 浮点提名的范围

双向扫描检查了 $-512\le r\le512$，利用共轭对称只分解 $k=1,\ldots,514$，另计自由核。浮点 Bunch–Kaufman $LDL^*$ 惯性没有提名 $F(s)=F(s+3)=3$ 的颜色。对 131585 个无序零和三元组，也没有提名逐色 $+3$ 或完整 $(9,3,9,9,3)$ 的组合。完整 $(3,3,3,3,3)$ 有 82 个浮点候选，本次按最小 $\max_i |r_i|$ 再按整数三元组字典序选择 $(-25,0,25)$，严格核验其全部支撑线幂。在扫描表中有 24 个颜色使两个相隔 3 的幂同时呈正指数，例如 $r=6$ 的候选为 $(F(8),F(5))=(1,2)$。扫描的计数和最小性只属于候选表。

在连续相位环面上，若 $I(x)$ 是相位 $x$ 的单位线指数，则同时满足两个单态正三需要 $x\in \{I=3\}\cap(\{I=3\}-3A)$。实际整数幂还要求 $x=(r-1)A$。这两个集合的交及其与整数轨道的相交仍待判定。上述有限证书不需要第 34 枚高度的超越性、双钟的有理独立性或固定高度整倍角的等分布。

此实验在给定方盒和自由选择的颜色整数幂下给出净指数。它未给出主联络的规范阈值，也未导出逐色世代重数或轻模动力学。特别是若把三个弱单态指数直接延续为同一闭光滑四维自旋 Dirac 算子的规范扭曲指数，已有恒等式要求 $I_{e^c}-I_{u^c}+I_{d^c}$ 为偶数，本例给出 $3$。原四问仍开放。 [连续统单态恒等式](https://github.com/the-omega-institute/trureturing-experiments/blob/4806b0e73ab9fd8d27421762cc8401ff10b2ead6/experiments/ch39-omega-research/replay/ch39-sm-singlet-spin-index.md) · [原书四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在实验仓的 `experiments/ch39-omega-research/replay` 目录运行。已用 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0（FLINT 3.6.0）和 macOS Accelerate 完成。脚本在导入数值库之前设置 BLAS 单线程，并设置 FLINT 单线程。浮点扫描可用 SciPy 的 `zhetrf` 或 macOS Accelerate。

~~~sh
python3 -B -u ch39-real34-color-singlet-witness.py --colors -25 0 25 --target total-three
python3 -B -u ch39-real34-color-singlet-witness.py --scan 512
~~~

| 文件 | SHA-256 |
| --- | --- |
| `ch39-real34-color-singlet-witness.py` | `56094cb44ec968ba6acd9b75e458a8cd13c35d0ab769cb6f8adf79b47ea1d05e` |
| `ch39-real34-curved-color-powers.py` | `905ce50a99b8c6c62f0659e6a2bd097e382ee4ac3a7fde9ea8403f32685d0287` |
| `ch39-prime-two-zero-heights.u96be` | `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef` |
