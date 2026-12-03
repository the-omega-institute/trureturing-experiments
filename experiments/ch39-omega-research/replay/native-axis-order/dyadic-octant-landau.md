# 一个固定八分球探针读取二幂导子的单侧判据

在根空间的欧氏度量下，取角胞 \(K=I+e_1(0,1,1)\) 和中心胞 \(C=J-I\)，其中 \(J\) 是三阶全一矩阵。在第 \(m\ge1\) 次实验令 \(D=64^m\)，沿地址 \((000)^n(333)^{2m}\) 观测整数矩阵 \(M=K^{3n}C^{6m}\)。所有实验共用探针 \(y=(2,1,0)\)。整数 \(n\) 是角胞完整帧数，作为外加 \(\Lambda(n)\) 的自变量。该模型区分尺度、格坐标和旋转路径。[有序顶点](https://github.com/the-omega-institute/trureturing-experiments/pull/694) · [深度一的两个极因子](polar-order.md)

**几何。** \(C^2=I+J\)，且 \(J^2=3J\)。写 \(C^{2k}=I+b_kJ\) 得 \(b_0=0,\ b_{k+1}=4b_k+1,\ 3b_k+1=4^k\)。取 \(k=3m\) 得 \(b=(D-1)/3\)。于是 \(C^{6m}\) 在轴 \((1,1,1)\) 上倍增 \(D\)，在正交补上为恒等。其逆为 \(I-(b/D)J\)。\(b\) 为奇数。对任何整数向量 \(z\)，先用 \(K^{-3n}\) 得到整数坐标和 \(L_n(z)=z_1+(1-3n)(z_2+z_3)\)。\(M^{-1}z\) 的最小正公分母等于 \(D/\gcd(D,L_n(z))\)。选定的 \(y\) 满足 \(L_n(y)=3(1-n)\)，故 \(y\in M\mathbb Z^3\) 当且仅当 \(n\equiv1\bmod D\)。对每个 \(m\)，\(|D|_\infty|D|_2=1\)。

**执行。** 对标量整四元数 \((n-1,0,0,0)\)，用单位旋子和分母 \(2^{6m},2^{6m-1},\ldots,1\) 从上至下扫描。顶门可用恰当且仅当 \(D\mid n-1\)。若 \(n>1\) 且 \(r=v_2(n-1)\le6m\)，提取 \(2^r\) 后工作元的范数为奇数，表中含 \(r\)。此处可直接使用主仓 \(\texttt{select_gate}\) 的降序有限表结论。当 \(r>6m\) 时顶门的输出具有整商 \((n-1)/D\)，\(n=1\) 时输出为零。这两种情形由标量步的定义给出。原声明采用官方 Mathlib 后端。[有限表声明与输入条件](https://github.com/the-omega-institute/trureturing/blob/34252596f4f45f37c08ecdf0e250dd3cb0fbe6bc/D5/S3/Quantum/AURICOmega/OmegaFractranPhaseGate.lean)

**旋转。** 比较 \(U(K^{3n})\,U(C^3)^{2m}\) 和 \(U(K^{3n}C^{6m})\)，\(U\) 为右极分解中的正交因子。在[双帧实验](polar-order.md)的有序平面基中将 \(\operatorname{diag}(64,1)\) 换成 \(\operatorname{diag}(D,1)\)，角差为
\[
 \delta_D(x)=\arctan(3\sqrt2 x/2)-
 \arctan\!\frac{(2D+1)\sqrt2 x}{D+1+2(D-1)x}.
\]
其导数为 \(\sqrt2\) 乘以下列分式：
\[
 \frac{9(2D-1)(D-1)x^2+12(D^2-1)x-(D^2-1)}
 {(2+9x^2)\bigl((D+1+2(D-1)x)^2+2(2D+1)^2x^2\bigr)}.
\]
因此 \(x\ge1\) 时导数为正。记 \(W_D(n)=\delta_D(n+1)-\delta_D(n)\)。比较最高项并在单位区间积分给出
\[
 W_D(n)=c_Dn^{-2}+O_D(n^{-3}),\qquad
 c_D=\frac{\sqrt2(2D-1)(D-1)}{6(2D^2+1)}>0 .
\]

**数论。** 对固定的 \(D\)，令 \(B=c_D/\varphi(D)\) 并定义
\[
 E_D(x)=\sum_{\substack{n>x\\ n\equiv1\ ({\rm mod}\ D)}}\Lambda(n)W_D(n)-B/x.
\]
则模 \(D\) 的全体狄利克雷特征所对应的 \(L\) 函数，在开临界条带的所有零点实部为 \(1/2\)，等价于存在 \(A_D>0,X_D\ge2\) 使
\[
 E_D(x)\ \ge -A_D x^{-3/2}\log^2(2x)\quad(x\ge X_D).
\]
正向由固定模数下 GRH 的素数定理误差经部分求和得到。具体地，以 \(c_D n^{-2}\) 替换 \(W_D(n)\)，尾误差为 \(O_D(x^{-2}\log(2x))\)。对 \(\psi(x;D,1)=x/\varphi(D)+O_D(\sqrt x\log^2(2x))\) 应用到 \(n^{-2}\) 的部分求和，边项和导数积分的总误差均在所需范围。[固定模数估计](https://arxiv.org/abs/2301.13457)

反向将上式尾和的系数记为 \(a_n=\mathbf1_{n\equiv1\bmod D}\Lambda(n)W_D(n)\)，定义 \(F(s)=\sum a_n n^{-s}\)。利用 \(\chi(1)=1\) 及特征正交性，在 \(\Re s>-1\) 展开欧拉乘积得
\[
 F(s)=-B\sum_{\chi\bmod D}\frac{L'(s+2,\chi)}{L(s+2,\chi)}+H(s),
\]
其中 \(H\) 在 \(\Re s>-2\) 全纯，可由 \(\sum \log(n)n^{-3-\Re s}\) 作局部一致控制。尾误差的梅林变换为
\[
 M(s)=\int_1^\infty E_D(x)x^{-s-1}\,dx
      =\frac{F(0)-F(s)}{s}-\frac{B}{s+1}.
\]
\(s=0\) 处可去，\(s=-1\) 的主特征极点由中心项抵消。非平凡零点 \(\rho\) 移到 \(s_0=\rho-2\)。设全部特征在该点的零点总重数为 \(N>0\)，则 \(F\) 的留数为 \(-BN\)，\(M\) 的留数为 \(BN/s_0\)。各特征的零点具有相同的系数，公共零点仍可观测。

在下界成立的区间给 \(E_D\) 加上 \(A_Dx^{-3/2}\log^2(2x)\)，取该非负函数在 \([X_D,\infty)\) 的梅林变换。在 \(\Re s>-3/2\) 它只与 \(M\) 相差全纯项。若该半平面存在来自零点的极点，则非负变换的收敛横坐标 \(\alpha>-3/2\)，且 \(\alpha\le-1\)。Landau 定理要求实点 \(\alpha\) 为奇点。在此区域可能的实奇点都是简单极点，只可能有 \(\alpha=\beta-2\)，其中 \(1/2<\beta<1\) 是实零点。此时留数 \(BN/\alpha<0\)；沿实轴从右趋于 \(\alpha\) 时变换将趋于负无穷，与积分非负矛盾。故没有右半条带零点，由原始特征与其共轭的函数方程也排除左半条带零点。非本原特征的附加欧拉因子的零点位于实部零。这个下界推论容许在证明开始时保留实零点的可能性。只取上界时实极点的符号论证缺少这一矛盾。[Landau 实轴奇点引理](https://people.math.harvard.edu/~elkies/M229.22/lsx.pdf) · [原生 Chair44 的模八特例及其额外实轴估计](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7362754846)

令 \(m\) 遍历正整数，所有二幂导子的原始特征及平凡特征均由这些有限实验覆盖；\(A_D,X_D\) 可以依赖 \(D\)。这给出指定探针的等价判据。书面的极分解和梅林推导使用以上公式。[OmegaMath 源码](OmegaCentralDepth.lean)对任意自然数 \(k\) 证明 \(C^{2k}=I+b_kJ\) 以及行和 \(4^k\)。这两个根单独[空核重放](ReplayCentralDepth.lean)得到 188 个传递声明、0 公理。编译时在严格库路径中加入 [OmegaCentralBlock](OmegaCentralBlock.lean) 的构建目录。[整数程序](dyadic-probe.py)用三维余子式对照直接从高到低扫描的分母表。
