# 原五链弱双重态的左右手完整谱在每个动量逐项配对

在 $13^4$ 周期格上，固定任意一对均匀弱钟相位、原五条 $SU(2)$ 链和任意实 Wilson 质量 $m$。在每个动量 $p$，八阶厄米 Wilson 核 $H_W(p)$ 的特征多项式都是偶函数。在核可逆的每个动量，完整无质量重叠 Dirac 算子 $D=I+\gamma_5\operatorname{sgn} H_W$ 的两个手征平方谱完全相同，包括零模及所有能级的重数。特别地，若原双重态给出三个同手征零模，对面手征在相同的动量上也逐一给出三个。齐次五链的完整 Dirac 作用无法单独挑出三个无镜像的手征零模。[原五步核](ch39-weyl-full-clock-endpoint.py) · [符号复算](ch39-symmetry-native-generation-chiral-pairing.py)

## 同一动量的 Wilson 正负谱

令 $p_5=-\sum_{j=1}^4p_j$，$Z_j=e^{ip_j}L_j$，其中 $L_j$ 依次为 $U,V,U^\dagger,V^\dagger,(UVU^\dagger V^\dagger)^\dagger$。记 $\operatorname{Re}Z=(Z+Z^\dagger)/2$、$\operatorname{Im}Z=(Z-Z^\dagger)/(2i)$。取五步单纯形方向 $v_j$ 在四维零和空间的正交归一坐标，$\gamma(v_j)=\sum_{\mu=1}^4v_{j\mu}\gamma_\mu$。原始正向跳跃为 $\gamma_5(\gamma(v_j)-I)\otimes Z_j/2$。加上伴随后得到
$$
i\gamma_5\gamma(v_j)\otimes\operatorname{Im} Z_j
-\gamma_5\otimes\operatorname{Re} Z_j .
$$
于是以 $\Gamma_\mu=i\gamma_5\gamma_\mu$、$\Gamma_5=\gamma_5$ 为五个厄米 Clifford 矩阵，可写
$$
H_W(p)=\sum_{\mu=1}^5\Gamma_\mu\otimes Y_\mu,\quad
Y_\mu=\sum_j v_{j\mu}\operatorname{Im}Z_j\quad(\mu\le4),\qquad
Y_5=(5-m)I_2-\sum_j\operatorname{Re}Z_j.
$$

每个 $Y_\mu$ 都是二阶厄米矩阵，在 $I_2,\sigma_x,\sigma_y,\sigma_z$ 中有四个实系数。把五行系数排成 $5\times4$ 实矩阵 $C(p)$。总存在实单位向量 $n\perp\operatorname{im}C(p)$，包括 $C(p)$ 降秩的情况。算子 $R=(\sum_\mu n_\mu\Gamma_\mu)\otimes I_2$ 是厄米酉对合。Clifford 关系直接给出
$$
 RH_W+H_WR=2I_4\otimes\sum_{\mu=1}^5n_\mu Y_\mu=0 .
$$
因此 $+\lambda$ 和 $-\lambda$ 在**同一动量**等重。核奇异时其零空间也为偶维，因为总维数为八。任一可逆纤维恰有四个正、四个负本征值。只要所有格动量处均可逆，坐标格重叠指数 $-\frac12\sum_p\operatorname{Tr}\operatorname{sgn}H_W(p)$ 就逐项为零。无需把联络沿有隙路径接回单位联络。这个证明只逐点选择 $n$，其结论也适用于连续 Bloch 动量。[五维标量与三个弱色列的相关分解](七个横截点决定右手的两只弱钟与威尔逊质量.md)

## 从 Wilson 惯性到任意轻谱窗

在可逆纤维写 $S=\operatorname{sgn}H_W$、$P=(I+S)/2$。取 $\operatorname{ran}P$ 的任一正交归一标架 $W$。由 $\operatorname{rank} P=4$，在 $\gamma_5=\operatorname{diag}(I_4,-I_4)$ 基中可以将 $W$ 写成两个方块 $\binom{X}{Y}$，并有 $X^\dagger X+Y^\dagger Y=I_4$。因为 $D^\dagger D=2I+\gamma_5S+S\gamma_5$，其两个手征块为
$$
 (D^\dagger D)_+=4XX^\dagger,\qquad
 (D^\dagger D)_-=4(I_4-YY^\dagger).
$$
方矩阵 $X$ 的 $XX^\dagger$ 与 $X^\dagger X$ 含重数等谱，零点也计入。由 $X^\dagger X=I-Y^\dagger Y$，并对方矩阵 $Y$ 使用同一性质，即得两块全部四个平方奇异值含重数相同。于是对任何指定轻谱窗，两手在每个动量的模数相同。挑出不同动量来凑三个零模也保留这项配对。

原先的四个极小背景通过有隙同伦得到了净指数零，其中两个非共线背景还经逐动量计算排除了成对零模。这次结论对任意均匀原链给出精确配对，同时允许存在成对零模。自由连续动量族的三个同向 Weyl 锥描述另一项可观测量。若把单个 Weyl 表示作为场内容输入，只量化所选的一个手征，本文关于完整 Dirac 空间的配对仍允许这种构造。由同一作用推出标准模型的手征表示及三代仍是开放问题。[四背景同伦与自由三锥](四个规范希格斯极小背景的五步重叠指数与三味质量窗.md) · [两个非共线背景的真实 Dirac 隙](两个非共线极小背景在十三格上均无成对重叠零模.md)
