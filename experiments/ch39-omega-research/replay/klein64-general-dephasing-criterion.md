# 一般去相干矩阵下的判据 $\rho_{ii}>G(R)$：证明与反例

本文接着《量子计算的几何直觉》附录 J 第三节“逐拍穿喉的闭合帧：分类、失稳与对称保护”里“一般的去相干：分不开的才留得住”一段，下文的“书里”指这一节。那里的最强判据 $\rho_{ii}>G(R)$ 只对各对槽保留率相同的情形证过，一般的去相干矩阵没有判定；本文判定它。

本文由一位作者写成。第二位读者以找错为目的，读了第 0 至 7 节和第 9 至 12 节，逐步重推了其中的引理和定理；另一位读者同样读了第 8 节；两人各自另写程序核对。主线复核又用两个精确程序核对了两个反例。**结论是引理、定理和反例全部成立。** 指出的错误与含糊处都不影响这些结论：第 0 节有两条说过了头，第 7 节有一句浮点的数字不对，第 8 节有一个系数写错，还有几处证明少写一句，或者量词、记号不清。这些都已改正，按意见改过的地方在下文用“〔按复核改〕”标出；谁核过什么、用什么证据，见第 13 节。没有形式化，没有查文献。

**证据标注。** 〔推导〕自己推导，步骤写在本页。〔精确〕精确有理计算。〔区间〕带误差界的区间算术，或每一步向下、向上取整的整数上下界；一个比较在整个区间上成立才算成立，所以每个被检查的例子都是严格的。〔浮点〕只有浮点证据。〔未核〕没有检查。字母 A–P 指作者程序 `recheck.py` 的阶段，别的程序写出文件名，都列在第 14 节；写明“没有归档”的程序不在其中。

没有查阅外部文献。用到的外部事实都是标准的：舒尔乘积定理、赫尔德不等式、平方根的算子单调性、条件负定矩阵的欧氏表示（Schoenberg）、佩龙特征向量、标准复高斯变量的模平方服从指数分布。书里已证的两条直接引用：每条轨道收敛到单独一个闭合帧（那里的证明用到 Łojasiewicz 梯度不等式，是文献结果）；某一类的对角块有大于 $\tfrac12$ 的本征值时，轨道收敛到这一类的纯态（过半必胜）。

## 0. 结论

1. **第一步不成立。** $G(X+ww^{\!\top})\le G(X)+\lvert w\rvert^2$ 对一般的 $C$ 是假的， $X$ 占三个槽就有反例。反例处 $G$ 对任何范数都不是利普希茨的。其余各槽总共至多两个时成立。（定理 3、4、7）〔按复核改：原来写的是 $X$ 至多占两个槽时成立； $X$ 只占两个槽而 $w$ 还占着别的槽时没有判定，见第 11 节〕
2. **判据不成立。** 一般的 $C$ 下 $\rho_{ii}>G(R)$ 不保证落进槽 $i$，连同槽 $i$ 总共四个槽就有反例；反例里 $C_{ik}$ 可以任意小，问题出在其余各槽之间。一个可以手算核对的反例有 $52$ 个槽（第 7 节）。总共三个槽时判据对每个 $C$ 成立。（定理 3 的推论、定理 4）
3. **什么时候成立。** 矩阵 $(1/C_{jk})$ 条件负定，即 $C_{jk}=1/(1+\lvert x_j-x_k\rvert^2)$（$x_j$ 是欧氏空间里的点）时， $G$ 对范数 $\lVert\sqrt C\circ\,\cdot\,\rVert$ 是 1-利普希茨的，第一步和判据都成立。均匀情形、分类两值情形（任意多类、任意大小、任意 $c$）都在内。（定理 2）另一族条件由 $C$ 的划分分解给出，包括两位逐位去相干，和“不变号的概率至少一半”的随机变号（平移不变去相干的 $p_0\ge\tfrac12$）。（定理 3）
4. **第二步是自动的。** 只要第一步在其余各槽上成立，判据就对每个满足 $C_{ik}<1$ 的半正定扩充成立。 $C_{ik}$ 高于其余各槽之间的保留率也不要紧。（定理 1）
5. **对每个 $C$ 都能用的判据。** 书里的两列阶梯 $N_j(R)=N_0(Q^j(R))^{1/2^j}$（$N_0(R)=\max_k\sum_lC_{kl}^2R_{ll}$）、 $S_j(R)=\lambda_{\max}(Q^j(R))^{1/2^j}$，对每个 $C$ 都成立的最后一级是 $N_3$ 和 $S_4$： $\rho_{ii}>N_3(R)$ 或 $\rho_{ii}>S_4(R)$ 就够； $N_4$、 $S_5$ 及以后各级有反例。（定理 5）
   用倍数说：其余带权重的槽有 $n\ge2$ 个时， $\rho_{ii}\ge n^{1/26}G(R)$ 对每个 $C$ 都够。指数 $\tfrac1{26}$ 不能改小：对一切 $C$、一切这样的态都够用的倍数，下确界不小于 $0.386\,(n-1)^{1/26}$，所以也没有一个常数倍对所有槽数都够用。（定理 8）〔按复核改：原来写 $0.38$，也没有写清是对哪些态〕
6. **独立逐位去相干也不例外。** 每位保留率都是同一个 $\gamma$、 $0<\gamma<1$ 时，位数少则成立，位数够多则第一步和判据都不成立。例如 $\gamma=0.9$： $13$ 位以内成立， $24$ 位以上第一步不成立。（定理 4 的推论）〔按复核改：原来写 $\gamma<1$； $\gamma=0$ 时 $C=I$，任意位数都成立〕
7. **一类有几个槽时。** 正确的说法是： $\psi$ 是这一类里的单位矢， $\psi^{\!\top}\rho\psi$ 大于 $\psi$ 的正交补上那一块的 $G$，则归宿是这一类的纯态。只拿“其余各类的 $G$”来比是错的，有三个槽的精确反例。（定理 6）

没有解决的写在第 11 节。

## 1. 记号与基本事实

$C$ 实对称、半正定、对角元为一、各元非负。 $\circ$ 是按元相乘， $\sqrt C\circ$ 是按元乘以 $\sqrt{C_{jk}}$。 $Q(X)=(C\circ X)^2$， $G(X)=\lim_n(\operatorname{Tr}Q^n(X))^{1/2^n}$。 $X$、 $R$ 总是实对称半正定矩阵； $C$ 限制到所论的槽上仍记作 $C$。 $\rho$ 在槽 $i$ 与其余各槽上写成 $\rho=\bigl(\begin{smallmatrix}a&v^{\!\top}\\v&R\end{smallmatrix}\bigr)$， $w_k=C_{ik}v_k$， $x=\lvert w\rvert^2$。不归一化的一拍是

$$
a\mapsto a^2+x,\qquad R\mapsto Q(R)+ww^{\!\top},\qquad v\mapsto aw+(C\circ R)w .
$$

- 对称矩阵的内积 $\langle U,V\rangle=\operatorname{Tr}UV$， $\lVert U\rVert^2=\operatorname{Tr}U^2$； $\langle U,V\rangle_C=\sum_{jk}C_{jk}U_{jk}V_{jk}=\operatorname{Tr}U(C\circ V)$。
- $\mathcal L_N(Y)=\tfrac12(NY+YN)$。 $N\succ0$ 时 $\mathcal L_N^{-1}(H)=2\int_0^\infty e^{-uN}He^{-uN}\,du$，它把半正定矩阵送到半正定矩阵。
- 舒尔乘积定理的推论。（i） $P\succeq0$、 $X\preceq X'$ 时 $P\circ X\preceq P\circ X'$。（ii） $C\circ X\preceq\lambda_{\max}(X)I$。（iii） $P\succeq0$ 的对角元都为正、 $X\succ0$ 时 $P\circ X\succ0$。
- $G$ 的基本性质。设共 $n_0$ 个槽，则
  $$
  \max_jX_{jj}\ \le\ G(X)\ \le\ (\operatorname{Tr}Q^n(X))^{1/2^n}\ \le\ n_0^{1/2^n}G(X) .
  $$
  理由： $Q(X)_{jj}\ge X_{jj}^2$； $\operatorname{Tr}Q(X)\le\operatorname{Tr}X^2\le(\operatorname{Tr}X)^2$；对 $Y=Q^n(X)$ 有 $\operatorname{Tr}Y\le n_0\max_jY_{jj}\le n_0G(Y)$。所以收敛在有界集上一致， $G$ 对 $(C,X)$ 连续； $G(tX)=tG(X)$， $G(Q(X))=G(X)^2$，直和的 $G$ 是各块的最大值。
- 归一化的闭合帧指 $Q(X^*)=X^*\ne0$，这时 $G(X^*)=1$。书里迹为一的闭合帧 $\rho$（$\sigma=C\circ\rho$， $\sigma^2=\tau\rho$）对应 $X^*=\rho/\tau$。乘子是 $L(Y)=\sigma(C\circ Y)+(C\circ Y)\sigma$（$\sigma=C\circ X^*$）的特征值；径向 $X^*$ 的乘子是 $2$，归一化之后去掉这一个。
- $s(X)=\sup_Y\operatorname{Tr}\bigl((C\circ X)Y^2\bigr)\big/\sum_{jk}Y_{jk}^2/C_{jk}$， $Y$ 取遍在 $C_{jk}=0$ 处为零的对称矩阵。代入 $Y=\sqrt C\circ\Omega$，它就是书里那个算子 $\mathcal L_X(\Omega)=\sqrt C\circ\mathcal L_{C\circ X}(\sqrt C\circ\Omega)$ 的最大特征值。在归一化的闭合帧上， $2s(X^*)$ 是最大的乘子。由（ii）得 $s(X)\le\lambda_{\max}(C\circ X)\le\operatorname{Tr}X$。

## 2. 两条引理

**引理 1。** 记 $S=C\circ X$， $E(X)=\operatorname{Tr}XS=\sum C_{jk}X_{jk}^2$， $F(X)=\operatorname{Tr}S^3$， $f=F/E$。对任何 $C$ 和 $X\ne0$， $G(X)\ge f(X)>0$。

证明。记 $X_1=S^2$， $S_1=C\circ X_1$， $E_1=E(X_1)$， $F_1=F(X_1)$。 $F=\operatorname{Tr}S\,X_1=\langle X,X_1\rangle_C$，柯西—施瓦茨给出 $F^2\le EE_1$。 $E_1=\operatorname{Tr}S^2S_1\le(\operatorname{Tr}S^3)^{2/3}(\operatorname{Tr}S_1^3)^{1/3}$，即 $E_1^3\le F^2F_1$。两式合起来， $f(Q(X))=F_1/E_1\ge E_1^2/F^2\ge F^2/E^2=f(X)^2$。又 $\operatorname{Tr}S^2=\sum C_{jk}^2X_{jk}^2\le E$，所以 $f\le\lambda_{\max}(S)\le\operatorname{Tr}X$。于是 $f(X)^{2^n}\le f(Q^n(X))\le\operatorname{Tr}Q^n(X)$。∎ 〔推导〕；四条不等式在 400 对随机有理的 $(C,X)$ 上核对，阶段 E〔精确〕。

**引理 2。** 设 $\rho$ 是迹为一的闭合帧， $a=\rho_{ii}>0$， $R\ne0$。

- （甲）槽 $i$ 与其余的槽没有相干（$w=0$）时， $a=\tau$， $G(R)=\tau$。
- （乙） $w\ne0$ 时， $G(R)\ge\tau-a>0$；等号当且仅当 $\rho$ 是槽 $i$ 所在那一类的纯态。

所以槽 $i$ 自成一类而 $w\ne0$ 时， $G(R)>\tau-a$。

证明。 $\sigma=\bigl(\begin{smallmatrix}a&w^{\!\top}\\w&S\end{smallmatrix}\bigr)$， $S=C\circ R$。比较 $\sigma^2=\tau\rho$ 的各块： $a^2+\lvert w\rvert^2=\tau a$， $S^2+ww^{\!\top}=\tau R$。

（甲） $a=\tau$， $Q(R)=\tau R$，所以 $G(R)=\tau$。

（乙）记 $q=\tau-a>0$，则 $\lvert w\rvert^2=aq$； $e=w/\lvert w\rvert$， $h=e^{\!\top}Se$。 $\sigma\succeq0$ 的舒尔补给出 $S\succeq ww^{\!\top}/a=q\,ee^{\!\top}$，所以 $h\ge q$， $\operatorname{Tr}S^3\ge\lambda_{\max}(S)^3\ge h^3\ge q^2h$。又 $\tau E(R)=\operatorname{Tr}(S^2+ww^{\!\top})S=\operatorname{Tr}S^3+aqh$，所以
$$
f(R)=\frac{\tau\operatorname{Tr}S^3}{\operatorname{Tr}S^3+aqh},\qquad f(R)\ge q\iff(\tau-q)\operatorname{Tr}S^3\ge aq^2h\iff\operatorname{Tr}S^3\ge q^2h .
$$
最后一式成立，引理 1 给出 $G(R)\ge f(R)\ge q$。若 $G(R)=q$，则 $\operatorname{Tr}S^3=h^3$、 $h=q$，所以 $S=q\,ee^{\!\top}$， $\sigma=uu^{\!\top}$， $u=(\sqrt a,\sqrt q\,e)$， $\rho=\sigma^2/\tau=\sigma$。于是 $\rho_{jk}\ne0$ 处 $C_{jk}=1$， $\rho$ 支在一类上，是类内纯态。反过来，类内纯态的 $R=(1-a)ee^{\!\top}$ 满足 $C\circ R=R$， $G(R)=1-a=\tau-a$。∎ 〔推导〕；78 个精确有理的闭合帧、470 个（帧，槽）对，等号只出现在类内纯态，阶段 F〔精确〕。

## 3. 第二步是自动的

**定理 1。** 设 $N$ 是其余各槽上半正定矩阵的函数，连续、一次齐次，并且

- （N1） $N(Q(R)+ww^{\!\top})\le N(R)^2+\lvert w\rvert^2$；
- （N2） $N(R)\ge G(R)$。

槽 $i$ 自成一类而 $\rho_{ii}>N(R)$ 时，轨道收敛到 $E_{ii}$。

$N=G$ 时（N1）由第一步推出： $G(Q(R)+ww^{\!\top})\le G(Q(R))+\lvert w\rvert^2=G(R)^2+\lvert w\rvert^2$。所以**第一步在其余各槽上成立，判据就成立**，对 $C_{ik}$ 除了半正定和 $C_{ik}<1$ 没有别的要求。取 $N=\operatorname{Tr}$，（N1）、（N2）对每个 $C$ 都成立，得到的就是过半必胜；下面凡是“槽 $2$ 过半”的反例，最后一步用的正是它。

证明。 $R=0$ 时 $\rho$ 已是 $E_{ii}$ 的倍数。设各拍 $R_n\ne0$， $r=a/N(R)>1$。一拍之后
$$
r'\ge\frac{a^2+x}{N(R)^2+x},\qquad r'-1\ \ge\ \frac{r+1}{1+x/N(R)^2}\,(r-1)>0 ,
$$
所以 $r_n>1$ 恒成立。轨道收敛到一个闭合帧（书里已证），极限的各量仍记作 $a,w,R,\tau$。设 $R\ne0$。由连续性 $a\ge N:=N(R)\ge G(R)>0$。

- 若 $w=0$：引理 2（甲）给出 $N\ge G(R)=\tau=a$，所以 $N=a$， $x/N^2=0$。
- 若 $w\ne0$：把（N1）用在极限上， $\tau N=N(Q(R)+ww^{\!\top})\le N^2+a(\tau-a)$，即 $(N-a)(N-(\tau-a))\ge0$。引理 2（乙）给出 $N\ge G(R)>\tau-a$，所以 $N\ge a$，从而 $N=a>\tau-a$， $x/N^2=(\tau-a)/a<1$。

两种情形都有 $r_n\to1$，而 $r_n-1$ 每拍乘以的因子趋于至少 $2/(1+x/N^2)>1$。矛盾。所以 $R=0$，极限是 $E_{ii}$。∎ 〔推导〕

**类的版本。** 把“槽 $i$ 自成一类”换成“$\psi$ 是类 $K$ 里的单位矢， $a=\psi^{\!\top}\rho\psi$， $R_\psi$ 是 $\rho$ 在 $\psi$ 的正交补上的压缩”，结论换成“轨道收敛到 $K$ 的一个纯态”，证明照旧：类内转动与一拍交换（书里的协变性），可以设 $\psi$ 是一个基矢 $e_i$，这时其余的槽是删去 $K$ 的一个槽以后剩下的槽， $C$ 不变；唯一的差别是引理 2（乙）的等号可以出现，而它出现时极限正是 $K$ 的纯态。〔推导〕

## 4. 由 $s(X)^2\le s(Q(X))$ 到第一步

**引理 3。** 若对所有 $X\succeq0$ 有 $s(X)^2\le s(Q(X))$，则 $s(X)\le G(X)$，并且
$$
\lvert G(X)-G(X')\rvert\ \le\ \lVert\sqrt C\circ(X-X')\rVert ,\qquad G(X+ww^{\!\top})\le G(X)+\lvert w\rvert^2 .
$$

证明（与书里均匀情形相同， $D_\eta^{1/2}$ 换成 $\sqrt C\circ$）。 $s(X)^{2^n}\le s(Q^n(X))\le\operatorname{Tr}Q^n(X)$ 给出第一式。沿线段 $X_0=X+t(X'-X)$， $X_n=Q^n(X_0)$，记 $U_n=\sqrt C\circ\dot X_n$。由 $\dot X_{n+1}=2\mathcal L_{C\circ X_n}(C\circ\dot X_n)$， $U_{n+1}=2\sqrt C\circ\mathcal L_{C\circ X_n}(\sqrt C\circ U_n)$，这个自伴半正定算子的范数是 $2s(X_n)\le2G(X_0)^{2^n}$。连乘得 $\lVert U_n\rVert\le2^nG(X_0)^{2^n-1}\lVert U_0\rVert$。令 $\Phi_n=\lVert\sqrt C\circ X_n\rVert^{1/2^n}$。 $\operatorname{Tr}X_{n+1}\le\sum C_{jk}(X_n)_{jk}^2\le(\operatorname{Tr}X_n)^2$ 说明 $G(X_0)\le\Phi_n\le(\operatorname{Tr}X_n)^{1/2^n}\to G(X_0)$，而 $\lvert\dot\Phi_n\rvert\le(G(X_0)/\Phi_n)^{2^n-1}\lVert U_0\rVert\le\lVert U_0\rVert$。积分并令 $n\to\infty$。最后 $\lVert\sqrt C\circ ww^{\!\top}\rVert\le\lvert w\rvert^2$。∎ 〔推导〕

由 $G$ 对 $C$ 的连续性，使 $G$ 在这个意义下 1-利普希茨的 $C$ 构成闭集。

## 5. 第一个充分条件： $1/C$ 条件负定

**定理 2。** 设 $C_{jk}>0$，并且 $(1/C_{jk})$ 条件负定： $\sum_j\xi_j=0$ 时 $\sum_{jk}\xi_j\xi_k/C_{jk}\le0$。等价地， $C_{jk}=1/(1+\lvert x_j-x_k\rvert^2)$， $x_j$ 是欧氏空间里的点。则对所有对称矩阵 $A$、 $Y$
$$
2\operatorname{Tr}(AY^2)-\operatorname{Tr}\bigl(A^2(C\circ Y^2)\bigr)\ \le\ \sum_{jk}\frac{Y_{jk}^2}{C_{jk}} ,\tag{M}
$$
从而 $s(X)^2\le s(Q(X))$，引理 3 的结论成立，第一步成立，判据成立。对判据来说，这里的 $C$ 只需是其余各槽上的那一块（定理 1）；定理 3 也一样。

**（M）推出 $s(X)^2\le s(Q(X))$。** 记 $S=C\circ X$， $N_C(Y)=\sum Y_{jk}^2/C_{jk}$。在（M）里取 $A=\lambda S$，对 $\lambda$ 取最优，得 $(\operatorname{Tr}SY^2)^2\le N_C(Y)\operatorname{Tr}(S^2(C\circ Y^2))$。而 $\operatorname{Tr}(S^2(C\circ Y^2))=\operatorname{Tr}((C\circ Q(X))Y^2)\le s(Q(X))N_C(Y)$。取 $Y$ 为 $s(X)$ 的极大点。

**（M）的证明。**

1. 取一个基点 $x_o$，令 $t_j=1+2\lvert x_j-x_o\rvert^2+\varepsilon$（$\varepsilon>0$）， $T=\operatorname{diag}(t_j)\succ0$， $K_{jk}=\tfrac12(t_j+t_k)-1/C_{jk}=2\langle x_j-x_o,x_k-x_o\rangle+\varepsilon$。 $K\succeq0$，对角元为正。于是 $Y/C=\mathcal L_T(Y)-K\circ Y$。
2. 又 $2\operatorname{Tr}AY^2=\langle Y,2\mathcal L_A(Y)\rangle$， $\operatorname{Tr}(A^2(C\circ Y^2))=\langle Y,\mathcal L_{C\circ A^2}(Y)\rangle$。所以（M）对固定的 $A$ 和一切 $Y$ 成立，等价于
   $$
   \langle Y,K\circ Y\rangle\le\langle Y,\mathcal L_N(Y)\rangle\quad\text{对一切 }Y,\qquad N=T-2A+C\circ A^2 .
   $$
   两边是 $A$ 的多项式，只需对可逆的 $A$ 证。
3. 令 $B=T-A$， $X=(K\circ C)\circ A^2$。由（iii）， $X\succ0$。直接展开， $\mathcal L_T(N)-B^2=\mathcal L_T(C\circ A^2)-A^2$，它的 $(j,k)$ 元是 $(A^2)_{jk}\bigl(\tfrac12(t_j+t_k)C_{jk}-1\bigr)=(A^2)_{jk}C_{jk}K_{jk}$，所以
   $$
   \mathcal L_T(N)=B^2+X .
   $$
   右边正定， $T\succ0$，所以 $N=\mathcal L_T^{-1}(B^2+X)\succ0$。
4. 令 $L=\mathcal L_N^{-1}(B^2)\succeq0$，即 $NL+LN=2B^2$。于是 $(N+L)^2=(N-L)^2+4B^2\succeq4B^2$。平方根算子单调， $N+L\succeq2\lvert B\rvert\succeq2B$。
5. $\mathcal L_N(T)=\mathcal L_T(N)=B^2+X$，所以 $\mathcal L_N^{-1}(X)=T-L\preceq T+N-2B=C\circ A^2$。
6. 由（i）， $K\circ\mathcal L_N^{-1}(X)\preceq K\circ C\circ A^2=X$。
7. 映射 $\mathcal T(Z)=K\circ\mathcal L_N^{-1}(Z)$ 保半正定，并且 $\mathcal T(X)\preceq X$、 $X\succ0$。所以 $-X\preceq Z\preceq X$ 推出 $-X\preceq\mathcal T(Z)\preceq X$： $\mathcal T$ 把一个以原点为内点的有界凸集送进自己，谱半径不超过一。 $\mathcal T=\mathcal K\mathcal L_N^{-1}$（$\mathcal K(Y)=K\circ Y$）与自伴算子 $\mathcal L_N^{-1/2}\mathcal K\mathcal L_N^{-1/2}$ 相似，后者的特征值因此都不超过一，即 $\mathcal K\preceq\mathcal L_N$。这就是第 2 步要的。∎

〔推导〕；第 1–6 步的每条等式和不等式在 260 组随机有理的 $(C,A)$ 上精确核对，（M）的推论在 6000 组随机有理的 $(C,X,Y)$ 上精确核对，阶段 H〔精确〕。第一步 499 例、利普希茨界 499 例、判据 150 例，阶段 I〔区间〕，没有例外。

复厄米矩阵也一样。把 $H$ 换成实对称的 $\bigl(\begin{smallmatrix}\operatorname{Re}H&-\operatorname{Im}H\\\operatorname{Im}H&\operatorname{Re}H\end{smallmatrix}\bigr)$， $C$ 换成每个槽重复两份的矩阵（$1/C$ 仍条件负定），（M）的两边都恰好加倍；引理 3 的证明不变。〔推导〕

**哪些 $C$ 在内。**〔推导〕

- 分类两值情形：类内 $1$，类间 $c$。 $\sum\xi_j=0$ 时 $\sum\xi_j\xi_k/C_{jk}=-(1/c-1)\sum_{\text{类}}(\sum_{j\in\text{类}}\xi_j)^2\le0$。任意多类、任意大小、任意 $c\in(0,1]$ 都在内； $c=0$ 时 $G$ 是分块对角部分的最大本征值，直接成立。每类一个槽就是均匀情形。
- $C_{jk}=\int_0^\infty e^{-u}e^{-u\lvert x_j-x_k\rvert^2}du$：以距离平方为速率的连续去相干，运行一段指数分布的随机时间。
- 把若干槽重复几份（类里有几个槽）、取一部分槽，条件都保持。

**这个条件有多紧。**〔推导〕，具体数字阶段 L〔精确〕。

- *两团槽。* 团内保留率 $c_A$、 $c_B$，团间保留率 $\gamma$，每团 $m$ 个槽。 $C$ 对一切 $m$ 半正定，当且仅当 $\gamma\le\sqrt{c_Ac_B}$，即不超过几何平均。第一步对一切 $m$ 成立，当且仅当 $\gamma\le2/(1/c_A+1/c_B)$，即不超过调和平均。充分：两团取两个正单形，放在互相正交的空间里，中心重合，两团之间的距离平方是 $\tfrac{m-1}{2m}(1/c_A+1/c_B-2)\le1/\gamma-1$，再把两个中心拉开。必要：两团各自的相干闭合帧的直和有乘子 $\gamma(\hat s_A+\hat s_B)$， $m\to\infty$ 时 $\hat s\to1/c$，乘子趋于 $\gamma(1/c_A+1/c_B)>2$，再用定理 7。例：两团各 $20$ 个槽， $c_A\approx0.6050$， $c_B\approx0.9048$，调和平均 $0.7251$， $\gamma=0.7538$ 时精确的闭合帧有乘子 $2.0345$。
- *一团加一个槽。* $c_A=1$ 时界是 $2c/(1+c)$。 $c=\tfrac12$、团有 $m$ 个槽时，条件负定恰到 $\gamma=2m/(3m-1)$， $\gamma>2m/(3m-2)$ 时第一步不成立（$C$ 半正定还容得下这样的 $\gamma$，当且仅当 $m\ge5$）。
- 槽少时条件负定不是必要的，见定理 3。

## 6. 第二个充分条件：划分分解

对槽的一个划分 $P$，也用 $P$ 记矩阵“同块为一、异块为零”， $r_P$ 是块数。 $J$ 是一块的划分， $I$ 是每块一个槽的划分。

**定理 3。** 设 $C=w_JJ+w_II+\sum_Pw_PP$（$P\ne J,I$）， $w_I,w_P\ge0$，总和为一，并且
$$
w_J+\frac2{n_0}\,w_I\ \ge\ \sum_Pw_P\Bigl(1-\frac2{r_P}\Bigr) .
$$
（$w_J$ 可以为负。）则对一切对称的 $A$、 $\Omega$，记 $M=\tfrac12(A\Omega+\Omega A)$，
$$
\sum_{jk}C_{jk}M_{jk}^2\ \le\ \operatorname{Tr}\bigl(A^2(C\circ\Omega^2)\bigr) ,\tag{$*$}
$$
从而 $s(X)^2\le s(Q(X))$，第一步和判据成立。

证明。（$*$）推出后一半：取 $A=C\circ X$， $\Omega=\sqrt C\circ Y$， $Y$ 是 $\mathcal L_X$ 的最大特征值 $s$ 的单位特征向量；左边是 $\lVert\mathcal L_X(Y)\rVert^2=s^2$，右边是 $\langle Y,\mathcal L_{Q(X)}(Y)\rangle\le s(Q(X))$。

（$*$）对 $C$ 线性，逐个划分算。 $P_j$ 是第 $j$ 块上的投影， $E_j=\Omega P_jA-AP_j\Omega$， $\Xi=\sum_jE_j=\Omega A-A\Omega$。则
$$
\operatorname{Tr}\bigl(A^2(P\circ\Omega^2)\bigr)-\lVert P\circ M\rVert^2=\tfrac12\sum_j\lVert E_j\rVert^2-\tfrac14\lVert P\circ\Xi\rVert^2 .
$$
理由：左边第一项是 $\sum_j\lVert\Omega P_jA\rVert^2$； $\lVert E_j\rVert^2=2\lVert\Omega P_jA\rVert^2-2\operatorname{Tr}(\Omega P_jA)^2$； $\sum_j\operatorname{Tr}(\Omega P_jA)^2=\operatorname{Tr}(P\circ(A\Omega))^2$，而 $A\Omega=M-\tfrac12\Xi$， $M$ 对称、 $\Xi$ 反对称，所以它等于 $\lVert P\circ M\rVert^2-\tfrac14\lVert P\circ\Xi\rVert^2$。

$P=J$ 时右边恰是 $\tfrac14\lVert\Xi\rVert^2$。 $P=I$ 时 $\Xi$ 的对角元为零，右边是 $\tfrac12\sum\lVert E_j\rVert^2\ge\lVert\Xi\rVert^2/(2n_0)$。一般的 $P$ 由 $\sum\lVert E_j\rVert^2\ge\lVert\Xi\rVert^2/r_P$，右边不小于 $-\tfrac14(1-2/r_P)\lVert\Xi\rVert^2$。加权求和。∎ 〔推导〕；恒等式 300 例、（$*$）在边界上 3000 例，阶段 G〔精确〕。

（$*$）传给主子块： $A$、 $\Omega$ 在别的槽上取零就行。所以条件可以对全部槽验（$n_0$ 是全部槽数），也可以只对其余各槽验。

**用得上的情形。**〔推导〕，换算公式阶段 G〔精确〕。

- *其余三个槽 $j,k,l$。* 条件等价于 $1-C$ 满足三角不等式，即 $C_{jk}+C_{jl}\le1+C_{kl}$，三种次序都要成立。
- *两位逐位。* 总在内： $C=\bigotimes_b(c_bJ+(1-c_b)I)$ 的各项权重非负，非平凡的划分都只有两块。
- *随机变号。* 每步以概率 $p_a$ 把 $\rho_{jk}$ 乘以 $\epsilon^a_j\epsilon^a_k$（$\epsilon^a_j=\pm1$）， $p_0$ 是不变号的概率： $C=\sum_ap_a\,\epsilon^a(\epsilon^a)^{\!\top}=(2p_0-1)J+2\sum_{a\ne0}p_aP_a$，每个 $P_a$ 至多两块。所以 $p_0\ge\tfrac12$ 就够，槽数任意。
- *$k$ 位串上平移不变。* $C_{xy}=\sum_ap_a(-1)^{a\cdot(x\oplus y)}$。把 $\min_{a\ne0}p_a$ 那一份并成 $I$，条件放宽成 $p_0+2^{k-1}\min_{a\ne0}p_a\ge\tfrac12$。
- *三位逐位。* 上一条成为 $\prod(1+c_b)+4\prod(1-c_b)\ge4$。三位相同时约是 $c\le0.1452$ 或 $c\ge0.5308$（$(1+c)^3+4(1-c)^3=4$ 的两个根是 $0.14525$ 和 $0.53071$，〔浮点〕）。一位没有读出时是 $(1+c_1)(1+c_2)\ge2$；两位没有读出时总成立。

**推论。** 连同槽 $i$ 总共三个槽时， $C$ 在其余两个槽上是均匀的，所以判据和它的类版本对每个 $C$ 成立。〔推导〕

两个条件互不包含。 $C=(0.55,0.55,0.1)$（三个槽）满足定理 3，不满足定理 2： $1/C-1$ 的平方根不满足三角不等式。两位逐位也是这样： $1/C$ 在特征 $(-1)^{z_1+z_2}$ 上的系数是正的。反过来，六类、每类至少两个槽、 $c=0.35$ 的两值矩阵满足定理 2，不在定理 3 的范围内：这时 $w_I=0$，其余划分都比分类粗，两类同块的比例至少是 $(6/r_P-1)/5=\tfrac25-\tfrac35(1-2/r_P)$，所以 $c\ge w_J+\tfrac25(1-w_J)-\tfrac35w_J=\tfrac25$。〔推导〕

**注记（复厄米矩阵）。**〔按复核改：新加。第二位读者推出，修订时从头重推〕 态是复厄米矩阵、 $C$ 仍是实矩阵时，定理 3 用同样的条件照样成立。转置换成共轭转置，（$*$）左边的 $M_{jk}^2$ 换成 $\lvert M_{jk}\rvert^2$； $A$、 $\Omega$、 $M$ 是厄米矩阵， $E_j$、 $\Xi$ 是反厄米矩阵。

- *恒等式不变。* 记 $Z_j=\Omega P_jA$， $E_j=Z_j-Z_j^*$，则 $\lVert E_j\rVert^2=2\lVert Z_j\rVert^2-2\operatorname{Re}\operatorname{Tr}Z_j^2$，而 $\operatorname{Re}\sum_j\operatorname{Tr}Z_j^2=\operatorname{Re}\operatorname{Tr}\bigl(P\circ(M-\tfrac12\Xi)\bigr)^2=\lVert P\circ M\rVert^2-\tfrac14\lVert P\circ\Xi\rVert^2$，因为厄米矩阵与反厄米矩阵之积的迹是纯虚数。
- *$P=J$ 和一般的 $P$* 只用到 $\Xi=\sum_jE_j$，不变。
- *$P=I$ 要补一步*，因为 $\Xi$ 的对角元不再是零。记 $a_j$、 $\omega_j$ 为 $A$、 $\Omega$ 的第 $j$ 列， $a_j^*\omega_j=x_j+\mathrm iy_j$（$x_j,y_j$ 是实数）， $t_j=\lvert a_j\rvert^2\lvert\omega_j\rvert^2-x_j^2\ge y_j^2$。 $E_j=\omega_ja_j^*-a_j\omega_j^*$，算得 $\lVert E_j\rVert^2=2(t_j+y_j^2)$， $\Xi_{jj}=-2\mathrm iy_j$，所以恒等式的右边恰是 $\sum_jt_j$。厄米矩阵 $\mathrm iE_j$ 的秩至多是二，特征值是 $-y_j\pm\sqrt{t_j}$，它的正部和负部的迹是 $\sqrt{t_j}\mp y_j$。又 $\sum_jy_j=\operatorname{Im}\operatorname{Tr}A\Omega=0$，所以 $\mathrm i\Xi=\sum_j\mathrm iE_j$ 是两个半正定矩阵之差，两者的迹都是 $\sum_j\sqrt{t_j}$。于是 $\lVert\Xi\rVert^2\le2\bigl(\sum_j\sqrt{t_j}\bigr)^2\le2n_0\sum_jt_j$，右边仍不小于 $\lVert\Xi\rVert^2/(2n_0)$，常数不变。

后一半也照旧：引理 1、2、3 和定理 1 的证明逐字适用于厄米矩阵，内积取实部 $\operatorname{Re}\operatorname{Tr}UV$。定理 1 引用的“每条轨道收敛到单独一个闭合帧”，用第 5 节末的加倍归到实的情形，这时 $C$ 换成每个槽重复两份的矩阵。〔推导〕；恒等式、 $P=I$ 的各式和（$*$）在边界上各 300 例，元素取高斯有理数〔精确，`revision_checks.py`〕。

## 7. 反例

机制一句话：其余各槽里取两块势均力敌、互不相干的东西；槽 $i$ 同时与两块有相干，一拍就在两块之间造出相干；这份相干每拍乘以 $\mu$，而槽 $i$ 的领先（$\ln(a/G)$）每拍只乘以 $2$。 $\mu>2$ 时，领先足够小，两块就先联合起来。均匀情形里同样的构造只给出 $\mu\le c(1+1/c)=1+c<2$，所以那里没有这种事。

**设定。** 其余的槽是槽 $2$ 和一团 $\mathcal B$（$m$ 个槽，团内保留率 $c$）。 $\gamma_k=C_{2k}>0$（$k\in\mathcal B$）。 $\hat\rho$ 是 $\mathcal B$ 上各元非负的归一化闭合帧， $\hat\sigma=C\circ\hat\rho$， $X^*=1\oplus\hat\rho$， $G(X^*)=1$。 $\Gamma=(I+\hat\sigma)\operatorname{diag}(\gamma)$ 有正的单位特征向量 $\hat y$，特征值 $\mu>2$。记 $\beta=\ln2/\ln\mu<1$， $\gamma_{\min}=\min\gamma_k$， $c_{\min}$ 是 $C$ 在其余各槽上的最小元。

**定理 4。**

- （甲）第一步不成立： $w=\sqrt{\theta/2}\,(1,\hat y)$， $0<\theta\le1$ 时， $G(X^*+ww^{\!\top})\ge1+\kappa\theta^\beta$， $\kappa=\tfrac14\ln(1+\gamma_{\min}^2/4)$，而 $\lvert w\rvert^2=\theta$。
- （乙）判据不成立：取 $C_{12}=p$， $C_{1k}=p\gamma_k$（对任何 $0\le p\le1$ 都半正定）， $K=4/c_{\min}^2$， $p\le1/(2(K+2))$， $p\le c_{\min}/2$； $X^*$ 非奇异。初态 $a=1+\varepsilon^2$， $v=\varepsilon(1,\hat y)$， $R=X^*$。 $\varepsilon$ 足够小时它半正定， $a>G(R)=1$，而槽 $1$ 的权重趋于零。

证明。所有的量各元非负，一拍对各元单调。

（甲）记槽 $2$ 的对角元为 $\alpha$，槽 $2$ 与 $\mathcal B$ 的相干为 $y$。 $\alpha\ge1$、 $\mathcal B$ 块逐元不小于 $\hat\rho$ 这两件事逐拍保持，所以 $y_{n+1}\ge\Gamma y_n$， $y_n\ge\tfrac\theta2\mu^n\hat y$， $\alpha_{n+1}\ge1+\lvert\gamma\circ y_n\rvert^2$。取最小的 $n$ 使 $\theta\mu^n\ge1$，则 $\alpha_{n+1}\ge1+\gamma_{\min}^2/4$， $\ln G\ge2^{-(n+1)}\ln(1+\gamma_{\min}^2/4)$，而 $2^{n+1}<4\theta^{-\beta}$。

（乙）半正定：槽 $1$ 的格拉姆向量取 $p\,g_2+\sqrt{1-p^2}\,g_\perp$。不归一化地迭代， $w_n$ 是槽 $1$ 的 $C_{1k}v_k$， $\lvert w_n\rvert\le p\lvert v_n\rvert$。

- 只要 $\lambda_{\max}(R_n)<K$、 $a_n\le2$，就有 $\lvert v_{n+1}\rvert\le(2+K)p\lvert v_n\rvert\le\tfrac12\lvert v_n\rvert$。由 $\ln a_{n+1}\le2\ln a_n+\lvert w_n\rvert^2$ 得 $\ln a_n\le2^{n+1}\varepsilon^2$。
- $y_1\ge p^2\varepsilon^2\gamma_{\min}\hat y$，所以 $y_n\ge p^2\varepsilon^2\gamma_{\min}\mu^{n-1}\hat y$， $\lambda_{\max}(R_n)\ge\lvert y_n\rvert$。
- 设 $T$ 是第一个 $\lambda_{\max}(R_T)\ge K$ 的拍。 $T\le n_1+2$， $n_1=\ln\bigl(K/(p^2\varepsilon^2\gamma_{\min})\bigr)/\ln\mu$，所以 $2^T\varepsilon^2=O(\varepsilon^{2(1-\beta)})\to0$， $a_T\le2$。
- 逐元有 $Q^n(R)\ge c_{\min}^{2(2^n-1)}R^{2^n}$，所以 $G(R)\ge c_{\min}^2\lambda_{\max}(R)$， $G(R_T)\ge4$， $r_T=a_T/G(R_T)\le\tfrac12$。
- 此后 $G(R')\ge G(Q(R))=G(R)^2$， $\lvert w\rvert^2\le p^2\lvert v\rvert^2\le p^2a\lambda_{\max}(R)\le p^2aG(R)/c_{\min}^2$，所以 $r'\le r(r+p^2/c_{\min}^2)\le\tfrac34r$。 $r_n\to0$，槽 $1$ 的权重不超过 $a/\operatorname{Tr}R\le r$。∎ 〔推导〕

**具体的块（精确）。**

| | $c$ | $\hat\rho$ 的对角元、非对角元 | $\gamma$ | $\mu$ |
| --- | --- | --- | --- | --- |
| 两个槽 | $41/50$ | $25/41,\ 1000/1681$ | $9539/10000$ | $410177/205000\approx2.000863$ |
| 六个槽 | $1/2$ | $5/9,\ 4/9$ | $7637/10000$ | $7637/3750\approx2.036533$ |

$Q(\hat\rho)=\hat\rho$、 $C$ 半正定且非对角元都在 $0$ 与 $1$ 之间、 $\Gamma$ 的特征值、完整线性化的特征值，阶段 A〔精确〕。

**直接的证书。** 不用上面的渐近估计，逐拍算到底。

- 第一步，三个槽： $w=(2^{-110},2^{-113},2^{-113})$， $\ln G(X^*+ww^{\!\top})\ge1.0000051\,\lvert w\rvert^2$ 且 $G>1+\lvert w\rvert^2$，228 拍。51 个槽（$c=\tfrac14$， $\gamma=0.514$）：差商 $(G(X+ww^{\!\top})-G(X))/\lvert w\rvert^2$ 在 $\lvert w\rvert^2\approx10^{-20}$ 处不小于 $5186$，在 $10^{-40}$ 处不小于 $1.09\times10^8$。阶段 B〔区间〕。
- 判据，**八个槽**：六个槽的块， $C_{12}=\tfrac1{50}$， $C_{1k}=\tfrac{7637}{500000}$， $a=1+3\cdot10^{-12}$， $v_2=\tfrac1{500}$， $v_k=\tfrac1{3500}$， $R=X^*$， $G(R)=1$ 精确。第 36 拍槽 $2$ 的权重是 $0.500063$，已经过半，轨道落进槽 $2$。同一个 $\rho$ 抹掉槽 $1$ 的相干，槽 $1$ 就赢（直和的胜负）：是它自己的相干让它输的。
- 判据，**四个槽**：两个槽的块， $C_{12}=\tfrac1{50}$， $a=1+2^{-236}$， $v_2=2^{-105}$， $v_k=2^{-108}$。第 233 拍槽 $2$ 的权重是 $0.505764$。
- 定理 4（乙）证明里的每条估计沿两条具体轨道核对（六个槽的块 $p=\tfrac1{40}$、 $\varepsilon=2^{-300}$，599 拍；两个槽的块 $p=\tfrac1{16}$、 $\varepsilon=2^{-10000}$，19998 拍）。以上阶段 C〔区间〕。

**可以手算核对的例子。**〔按复核改：新加，第二位读者给出〕 $52$ 个槽，下面 $3\le k<l\le52$，态没有归一化：
$$
\begin{gathered}
C_{12}=\tfrac1{20},\quad C_{1k}=\tfrac1{40},\quad C_{2k}=\tfrac{49}{100},\quad C_{kl}=\tfrac7{31},\\
\rho_{11}=1+\tfrac1{5000},\quad\rho_{22}=1,\quad\rho_{kk}=\tfrac12,\quad\rho_{12}=\tfrac45,\quad\rho_{1k}=\tfrac4{25},\quad\rho_{2k}=0,\quad\rho_{kl}=\tfrac{31}{98}.
\end{gathered}
$$

- *$G(R)=1$。* $C_{kl}\rho_{kl}=\tfrac1{14}$，所以 $R$ 单独走一拍以后，团的对角元是 $\tfrac14+49\cdot\tfrac1{196}=\tfrac12$，非对角元是 $2\cdot\tfrac12\cdot\tfrac1{14}+48\cdot\tfrac1{196}=\tfrac{31}{98}$。于是 $Q(R)=R$， $\operatorname{Tr}Q^n(R)=26$， $G(R)=\lim_n26^{1/2^n}=1<\rho_{11}$。
- *$\rho$ 半正定。* 团里与均匀矢正交的方向上是 $\tfrac12-\tfrac{31}{98}=\tfrac9{49}>0$。均匀矢上 $R$ 的本征值是 $\tfrac12+49\cdot\tfrac{31}{98}=16$， $R$ 在 $\rho$ 里的舒尔补是 $1.0002-0.8^2-50\cdot0.16^2/16=1.0002-0.64-0.08=0.2802>0$。
- *$C$ 半正定。* 团里与均匀矢正交的方向上是 $1-\tfrac7{31}>0$。在槽 $1$、槽 $2$ 和团的单位均匀矢上，槽 $2$ 与均匀矢的 $2\times2$ 块行列式是 $\tfrac{374}{31}-50\cdot0.49^2=0.0595\ldots>0$，整个 $3\times3$ 行列式是 $\tfrac{46}{775}>0$。
- *轨道。* 第一拍里，槽 $1$ 在槽 $2$ 与团之间造出相干 $\tfrac1{20}\cdot\tfrac45\cdot\tfrac1{40}\cdot\tfrac4{25}=1.6\cdot10^{-4}$；它对槽 $2$ 的领先（对角元之比减一）从 $0.0002$ 变成约 $0.0012$，因为 $\lvert w\rvert^2=0.0024$ 大于 $w_2^2=0.0016$。以后几拍里，相干每拍约乘 $\tfrac{49}{100}(1+4)=2.45$（$4$ 是 $C\circ R$ 在团的均匀矢上的本征值），领先每拍只约翻一倍。逐拍用整数算，没有舍入：

| 拍 | 0 | 6 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 槽 $1$ 的权重 | $0.0370$ | $0.0402$ | $0.0514$ | $0.0704$ | $0.1230$ | $0.2598$ | $0.3989$ | $0.4112$ |
| 槽 $2$ 的权重 | $0.0370$ | $0.0387$ | $0.0449$ | $0.0570$ | $0.0995$ | $0.2442$ | $0.4448$ | $0.5483$ |

第 13 拍槽 $2$ 的权重是 $0.548267\ldots$，已经过半，轨道落进槽 $2$（过半必胜）。 $\rho_{11}-1$ 换成 $\tfrac1{4000}$，槽 $1$ 就赢（第 13 拍 $0.512341\ldots$）。〔精确，`nice_exact.py`、`check52.py`、`revision_checks.py`，三份程序不共用代码〕

同一个例子说明，书里的阶梯作为整列不能照搬到一般的 $C$。 $Q(R)=R$，所以 $N_j(R)=N_0(R)^{1/2^j}$， $S_j(R)=S_0(R)^{1/2^j}$（$N_j$、 $S_j$ 的定义见第 8 节），而 $N_0(R)=1+50\cdot0.49^2\cdot\tfrac12=7.0025$， $S_0(R)=16$：两列从第 14 级起都小于 $\rho_{11}$，槽 $1$ 仍然输。〔推导；精确，`revision_checks.py`〕

*数字的来历。* 团有 $j^2+1$ 个槽、团内保留率是 $\tfrac{2j}{j^2+2j-1}$ 时，对角元 $\tfrac12$、非对角元 $\tfrac{j^2+2j-1}{4j^2}$ 的矩阵是归一化的闭合帧， $\hat\sigma$ 在均匀矢上的本征值是 $\tfrac{1+j}2$〔推导〕。 $j=7$ 是上面的例子， $j=5$、 $10$ 给出下表里的 $28$ 和 $103$ 个槽。三例都有 $\rho_{22}=1$、 $\rho_{2k}=0$、 $G(R)=1$ 精确：

| 槽数 | $C_{kl}$ | $\rho_{kk}$、 $\rho_{kl}$ | $C_{2k}$ | $C_{12}$、 $C_{1k}$ | $\rho_{12}$、 $\rho_{1k}$ | $\rho_{11}-1$ | 槽 $2$ 过半 | $\rho_{11}-1$ 换成这个数，槽 $1$ 赢 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | $\tfrac9{16}$ | $\tfrac49$、 $\tfrac{32}{81}$ | $\tfrac{51}{64}$ | $\tfrac1{64}$、 $\tfrac1{64}$ | $\tfrac1{81}$、 $\tfrac1{729}$ | $10^{-11}$ | 第 31 拍， $0.505112\ldots$ | $4\cdot10^{-11}$ |
| 28 | $\tfrac5{17}$ | $\tfrac12$、 $\tfrac{17}{50}$ | $\tfrac9{16}$ | $\tfrac1{40}$、 $\tfrac1{80}$ | $\tfrac45$、 $\tfrac4{25}$ | $\tfrac1{60000}$ | 第 16 拍， $0.522663\ldots$ | $\tfrac1{50000}$ |
| 103 | $\tfrac{20}{119}$ | $\tfrac12$、 $\tfrac{119}{400}$ | $\tfrac5{12}$ | $\tfrac1{12}$、 $\tfrac5{144}$ | $\tfrac45$、 $\tfrac2{15}$ | $\tfrac1{1000}$ | 第 12 拍， $0.506216\ldots$ | $\tfrac1{900}$ |

八个槽的一例只有三种保留率，静态事实精确，轨道是上下界〔区间，`nice8.py`、`revision_checks.py`〕；另两例全程是整数〔精确，`nice_exact.py`、`revision_checks.py`〕。

同一族里能输掉的领先随槽数变大。下面每行是一个有证书的态（阶段 D〔区间〕）；它们只是下界，没有证明是最大的。

| 槽数（含槽 $1$） | 4 | 8 | 12 | 22 | 52 | 102 | 1002 | $10^4+2$ | $10^5+2$ | $10^6+2$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $a/G(R)-1$ | $2^{-236}$ | $5\cdot10^{-11}$ | $6\cdot10^{-8}$ | $7\cdot10^{-6}$ | $2.6\cdot10^{-4}$ | $8.7\cdot10^{-4}$ | $1.3\%$ | $5.3\%$ | $10.3\%$ | $18.5\%$ |

随机取样为什么没找到。一，参数窗口窄：四个槽时，两槽团与槽 $2$ 的保留率 $\gamma$ 要在 $2/(1+\hat s)$ 与半正定的上限 $\sqrt{(1+c)/2}$ 之间（$\hat s$ 是 $\hat\sigma$ 的最大本征值）； $c=0.82$ 时是 $0.95349$ 到 $0.95394$〔推导〕。二，领先要极小。〔按复核改：原来写四、五、六个槽约 $2^{-225}$、 $2^{-83}$、 $2^{-58}$，都小于双精度能分辨的相对差；三个数都偏小，后半句对六个槽不对〕 这一族里可输的领先，四个槽约到 $2^{-198}$，五个槽约到 $2^{-79}$，六个槽约到 $2^{-52}$〔浮点，`lead2.c`〕：前两个远小于双精度能分辨的相对差，第三个正在边上。没有定理用到这些数。五个槽的数换三个种子都在 $2^{-78.99}$ 上下〔浮点，归档时重跑〕。

很接近这些数的态有证书。下表里 $C_{1k}=C_{12}C_{2k}$， $\rho_{22}=1$， $\rho_{2k}=0$，团是归一化的闭合帧， $G(R)=1$ 精确〔静态事实精确，轨道区间，`revision_checks.py`；参数由第二位读者给出〕。所以上面那张领先的表里，四个槽的 $2^{-236}$ 可以换成 $2^{-200}$。

| 槽数 | $C_{kl}$ | $\rho_{kk}$、 $\rho_{kl}$ | $C_{2k}$ | $C_{12}$ | $\rho_{12}$、 $\rho_{1k}$ | $\rho_{11}-1$ | 槽 $2$ 过半 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 4 | $\tfrac{61}{72}$ | $\tfrac{36}{61}$、 $\tfrac{2160}{3721}$ | $0.961046$ | $\tfrac1{2000}$ | $2^{-80}$、 $2^{-84}$ | $2^{-200}$ | 第 194 拍， $0.501763\ldots$ |
| 5 | $\tfrac{11}{15}$ | $\tfrac{50}{99}$、 $\tfrac{175}{363}$ | $0.90676$ | $\tfrac1{1000}$ | $12\cdot10^{-8}$、 $11\cdot10^{-9}$ | $2^{-80}$ | 第 75 拍， $0.503150\ldots$ |
| 6 | $\tfrac{13}{20}$ | $\tfrac{25}{52}$、 $\tfrac{75}{169}$ | $0.85877$ | $\tfrac1{1000}$ | $7\cdot10^{-4}$、 $7\cdot10^{-5}$ | $2^{-53}$ | 第 48 拍， $0.502443\ldots$ |

反例不是孤立的点。 $a>G(R)$ 是开条件（$G$ 连续），某一拍某个槽过半也是开条件，所以每个反例在 $(C,\rho)$ 里都带着一个开邻域。〔推导〕

**推论（独立逐位去相干）。** 每位保留率都是 $\gamma\in(0,1)$， $C$ 是各位之积。取串 $0$ 作槽 $2$， $m$ 个只含一个 $1$ 的串作 $\mathcal B$：团内保留率 $\gamma^2$，乘子 $\gamma(1+\hat s_m(\gamma^2))\to\gamma+1/\gamma>2$。槽 $1$ 取另外翻转 $\ell$ 位的串， $C_{1k}=\gamma^\ell C_{2k}$， $p=\gamma^\ell$ 可以任意小。所以对每个 $0<\gamma<1$，位数够多时第一步和判据都不成立。〔推导〕〔按复核改：原来写 $\gamma<1$〕例： $\gamma=1/\sqrt2$，12 位时有精确的闭合帧（对角元 $\tfrac{11}{36}$、非对角元 $\tfrac5{18}$），乘子 $\tfrac{17}{6\sqrt2}\approx2.00347$，第一步不成立；再加 11 位，23 位时判据不成立（$a=1+2^{-18000}$，第 17970 拍 $\lambda_{\max}(R)\ge16$，此后 $a/G(R)\le0.2342$）。阶段 K〔精确、区间〕。

位数少的时候成立： $p_0=\bigl(\tfrac{1+\gamma}2\bigr)^k$， $\min_{a\ne0}p_a=\bigl(\tfrac{1-\gamma}2\bigr)^k$，定理 3 的条件是 $\bigl(\tfrac{1+\gamma}2\bigr)^k+\tfrac12(1-\gamma)^k\ge\tfrac12$，左边随 $k$ 递减。两头合起来（阶段 K〔区间〕）：

| 每位保留率 $\gamma$ | $0.5$ | $1/\sqrt2$ | $0.8$ | $0.9$ | $0.95$ | $0.99$ | $0.999$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 第一步和判据成立，位数不超过 | 2 | 4 | 6 | 13 | 27 | 138 | 1385 |
| 第一步不成立，位数不少于 | 35 | 12 | 14 | 24 | 44 | 204 | 2004 |

$\gamma\to1$ 时两行分别约为 $2\ln2/(1-\gamma)$ 与 $2/(1-\gamma)$〔推导〕：令 $\delta=1-\gamma$， $m=\kappa/\delta$，乘子展开成 $2+(1-2/\kappa)\delta^2+O(\delta^3)$。第二行用的是“串 $0$ 对单 $1$ 串”这一族，这一族对任何 $\gamma$ 都至少要 $12$ 位〔浮点〕。两行之间没有判定。

## 8. 对每个 $C$ 都成立的判据：阶梯走到哪一级，和最好的倍数

〔按复核改：本节换过字母，一个字母在本节里只有一个意思，内容不变；程序注释里的旧字母见第 14 节末。〕

$N_0(R)=\max_k\sum_lC_{kl}^2R_{ll}$， $S_0(R)=\lambda_{\max}(R)$， $N_j(R)=N_0(Q^j(R))^{1/2^j}$， $S_j(R)=S_0(Q^j(R))^{1/2^j}$。均匀情形里它们就是书里的两列阶梯。例如 $S_1(R)=\lambda_{\max}(C\circ R)$， $S_4(R)$ 是把 $R$ 单独走四拍以后的最大本征值开十六次方。

$Q(R)_{kk}=\sum_lC_{kl}^2R_{kl}^2\le R_{kk}N_0(R)$，所以 $N_0(Q(R))\le N_0(R)^2$；同样 $S_0(Q(R))\le S_0(R)^2$。两者都在 $\operatorname{Tr}R$ 的固定正倍数与 $\operatorname{Tr}R$ 之间。所以对每个 $C$，两列都单调下降，极限都是 $G(R)$。

**本节的记号。** $j$ 只作拍数和级次； $k,l,b$ 是槽， $i$ 是判据所说的槽。 $n_0$ 是全部槽数， $n$ 是其余带权重的槽数， $m$ 是团 $\mathcal B$ 的槽数。 $\lVert\cdot\rVert_\infty$ 是算子范数， $\lVert\cdot\rVert$ 仍是平方和的平方根， $\operatorname r(\cdot)$ 是谱半径。 $\operatorname r(ZZ')=\operatorname r(Z'Z)$；半正定矩阵的算子范数等于谱半径。 $\Delta_h=\operatorname{diag}(h)$， $\Delta_{(b)}=\operatorname{diag}(C_{1b},C_{2b},\dots)$。 $P=P_0=C\circ X$， $P_{j+1}=C\circ P_j^2$，即 $P_j=C\circ Q^j(X)$。 $\psi$ 是单位矢， $K_\psi=C\circ\psi\psi^{\!\top}\succeq0$。写 $C=HH^{\!\top}$， $\eta_k$ 是 $H$ 的第 $k$ 行（竖写），是单位向量， $C_{kl}=\langle\eta_k,\eta_l\rangle$。 $\mathcal J:e_k\mapsto\eta_k\otimes e_k$ 是等距，对任何矩阵 $Z$、 $Z'$ 有
$$
C\circ Z^{\!\top}Z'=\bigl((I\otimes Z)\mathcal J\bigr)^{\!\top}(I\otimes Z')\mathcal J .\tag{8.1}
$$
所以 $\lVert C\circ Z\rVert_\infty\le\lVert Z\rVert_\infty$， $Z\mapsto\lVert C\circ Z^{\!\top}Z\rVert_\infty^{1/2}$ 是半范数， $\lVert C\circ Z^{\!\top}Z'\rVert_\infty^2\le\lVert C\circ Z^{\!\top}Z\rVert_\infty\lVert C\circ Z'^{\!\top}Z'\rVert_\infty$。

**引理 5（$G$ 的几个下界）。** 设 $X\succeq0$， $P=C\circ X$。

- （甲） $h$ 是复向量， $hh^*\preceq C$，则 $\lVert\Delta_{\lvert h\rvert}P\Delta_{\lvert h\rvert}\rVert_\infty\le G(X)$。例如 $h=H\xi$， $\lvert\xi\rvert\le1$；特别地 $h$ 可以是 $C$ 的一列（$\xi=\eta_b$）。
- （乙） $D\succeq0$， $\operatorname{Tr}D=1$， $\chi_k=\eta_k^{\!\top}D\eta_k$，则 $\lVert\Delta_{\sqrt\chi}P\Delta_{\sqrt\chi}\rVert_\infty\le G(X)$。
- （丙） $\bigl\lVert C\circ\bigl(P(C\circ uu^{\!\top})P\bigr)\bigr\rVert_\infty\le\lvert u\rvert^2G(X)^2$。
- （丁） $\bigl\lVert C\circ\bigl(P(C\circ uu^{\!\top})\bigr)\bigr\rVert\le\lvert u\rvert^2G(X)$。
- （戊） $\rho=\bigl(\begin{smallmatrix}a&v^{\!\top}\\v&R\end{smallmatrix}\bigr)\succeq0$， $w_k=C_{ik}v_k$，则 $\lVert C\circ ww^{\!\top}\rVert_\infty\le a\,G(R)$。

证明。（甲）记 $\varphi(X)=\lVert\Delta_{\lvert h\rvert}(C\circ X)\Delta_{\lvert h\rvert}\rVert_\infty$。舒尔乘积定理给出 $C\circ P^2\succeq(hh^*)\circ P^2=\Delta_hP^2\Delta_h^*$，而 $C\circ Q(X)=C\circ P^2$。 $h$ 的相位只是两边乘对角酉矩阵，不改变范数，所以
$$
\varphi(Q(X))\ge\lVert\Delta_{\lvert h\rvert}^2P^2\Delta_{\lvert h\rvert}^2\rVert_\infty=\lVert P\Delta_{\lvert h\rvert}^2\rVert_\infty^2\ge\operatorname r(P\Delta_{\lvert h\rvert}^2)^2=\varphi(X)^2 .
$$
$\lvert h_k\rvert^2\le C_{kk}=1$，所以 $\varphi(X)\le\operatorname{Tr}X$。于是 $\varphi(X)^{2^j}\le\varphi(Q^j(X))\le\operatorname{Tr}Q^j(X)$，令 $j\to\infty$。

（乙）*先证差一个对数因子的版本。* 记左边为 $\beta$； $\chi_k=0$ 的槽对左边没有贡献，可以删去。取单位矢 $\psi$ 使 $\psi^{\!\top}\Delta_{\sqrt\chi}P\Delta_{\sqrt\chi}\psi=\beta$。 $\xi_0$ 是标准复高斯向量， $\xi=D^{1/2}\xi_0$， $h=H\xi$。这时 $\mathbb E\lvert\xi\rvert^2=\operatorname{Tr}D=1$， $\lvert h_k\rvert^2=\chi_k\gamma_k$，每个 $\gamma_k$ 服从均值为一的指数分布。下面三件事不发生的概率依次不超过 $\tfrac13$、 $\tfrac13$、 $\tfrac14$：

- $\lvert\xi\rvert^2\le3$；
- 所有 $\gamma_k\ge\tfrac1{3n_0}$；
- $\sum\psi_k^2/\gamma_k\le4(1+\ln3n_0)$，求和只取 $\gamma_k\ge\tfrac1{3n_0}$ 的项（它的期望不超过 $\int_{1/3n_0}^\infty e^{-\gamma}\,d\gamma/\gamma\le1+\ln3n_0$）。

合计小于一，所以有一个 $\xi$ 使三件事都成立。取 $\psi'_k=\sqrt{\chi_k}\,\psi_k/\lvert h_k\rvert$，则 $\Delta_{\lvert h\rvert}\psi'=\Delta_{\sqrt\chi}\psi$， $\lvert\psi'\rvert^2=\sum\psi_k^2/\gamma_k$。对 $h/\lvert\xi\rvert$ 用（甲）：
$$
\beta=\psi'^{\!\top}\Delta_{\lvert h\rvert}P\Delta_{\lvert h\rvert}\psi'\le\lvert\psi'\rvert^2\lvert\xi\rvert^2G(X)\le12(1+\ln3n_0)\,G(X) .
$$
*再去掉因子。* 把 $(C,X,D)$ 换成 $M$ 重张量积。 $Q(X^{\otimes M})=Q(X)^{\otimes M}$，所以 $G$ 变成 $G(X)^M$， $\beta$ 变成 $\beta^M$， $n_0$ 变成 $n_0^M$： $\beta^M\le12(1+\ln3+M\ln n_0)\,G(X)^M$。开 $M$ 次方，令 $M\to\infty$。

（丙）记 $A=C\circ uu^{\!\top}$。对单位矢 $\psi$， $\psi^{\!\top}(C\circ PAP)\psi=\operatorname{Tr}(P^{1/2}K_\psi P^{1/2})(P^{1/2}AP^{1/2})$。由柯西—施瓦茨和齐次性，只需证 $\lvert u\rvert=1$ 时 $\theta^2:=\operatorname{Tr}APAP\le G(X)^2$。

$A=\Delta_uHH^{\!\top}\Delta_u$。令 $\Gamma=H^{\!\top}\Delta_uP\Delta_uH\succeq0$，则 $\operatorname{Tr}\Gamma^2=\theta^2$。设 $\theta>0$， $\Xi=\Gamma/\theta$， $D=\Xi^2$，于是 $\operatorname{Tr}D=1$。令 $Y=H\Xi H^{\!\top}$，则 $\theta=\operatorname{Tr}\Xi\Gamma=u^{\!\top}(Y\circ P)u\le\lVert Y\circ P\rVert_\infty$。再令 $\mathcal S=(\Xi\otimes I)\mathcal J$， $\mathcal T=(I\otimes P)\mathcal J$，直接算得
$$
\mathcal S^{\!\top}\mathcal T=Y\circ P,\qquad\mathcal T^{\!\top}\mathcal T=C\circ P^2,\qquad\mathcal S^{\!\top}\mathcal S=\Delta_\chi,\quad\chi_k=\eta_k^{\!\top}D\eta_k .
$$
$Y\circ P\succeq0$，所以
$$
\theta^2\le\operatorname r(\mathcal S^{\!\top}\mathcal T)^2=\operatorname r(\mathcal T\mathcal S^{\!\top})^2\le\lVert\mathcal T\mathcal S^{\!\top}\rVert_\infty^2=\operatorname r(\mathcal S^{\!\top}\mathcal S\,\mathcal T^{\!\top}\mathcal T)=\lVert\Delta_{\sqrt\chi}(C\circ P^2)\Delta_{\sqrt\chi}\rVert_\infty\le G(Q(X))=G(X)^2 .
$$
最后一个不等号是对 $Q(X)=P^2$ 用（乙）。

（丁） $C\circ(P(C\circ uu^{\!\top}))$ 的第 $b$ 列是 $u_b\Delta_{(b)}P\Delta_{(b)}u$。由（甲），它的长度不超过 $\lvert u_b\rvert\lvert u\rvert G(X)$。平方求和。

（戊） $C\circ\rho\succeq0$ 给出 $ww^{\!\top}\preceq a\,(C\circ R)$。 $\lVert C\circ ww^{\!\top}\rVert_\infty=\lVert\Delta_wH\rVert_\infty^2$ 是 $\lvert\Delta_wH\xi\rvert^2=\lvert\Delta_hw\rvert^2$（$h=H\xi$， $\xi$ 是实的单位向量）的最大值，而 $\lvert\Delta_hw\rvert^2=\lVert\Delta_hww^{\!\top}\Delta_h\rVert_\infty\le a\lVert\Delta_h(C\circ R)\Delta_h\rVert_\infty\le a\,G(R)$。∎ 〔推导〕；五条和（丙）中间的一步各在 227 到 300 组随机有理的例子上用精确的半正定检验核对，比值都到 $1.000000$ 为止，阶段 P〔精确； $G$ 的上界来自区间〕。另有浮点爬山，没有超过 $1$ 的〔浮点，程序没有归档〕。

**引理 6。** 对每个 $C$， $F=N_0,N_1,N_2,S_0,S_1,S_2,S_3$ 都满足 $F(X+ww^{\!\top})\le F(X)+\lvert w\rvert^2$（$X\succeq0$）。

证明。*$N_0,N_1,S_0,S_1,S_2$。* 它们都满足三角不等式，在 $ww^{\!\top}$ 上都不超过 $\lvert w\rvert^2$。 $N_0$、 $S_0$、 $S_1$ 显然。 $N_1(X)=\max_b\bigl(\sum_{kl}C_{bk}^2C_{kl}^2X_{kl}^2\bigr)^{1/2}$ 是加权欧氏范数的最大值。 $S_2(X)=\lVert C\circ P^2\rVert_\infty^{1/2}$， $P=C\circ X$，由（8.1）是半范数。

*$N_2$ 和 $S_3$。* 可以设 $\lvert w\rvert=1$。记 $B=C\circ ww^{\!\top}$， $V=C\circ\mathcal L_P(B)$， $z_b=\Delta_{(b)}P\Delta_{(b)}w$。则
$$
N_2(X)^4=\max_k\operatorname{Tr}\Delta_{(k)}^2P_1^2,\qquad S_3(X)^4=\lambda_{\max}(C\circ P_1^2)=\max_{\lvert\psi\rvert=1}\operatorname{Tr}K_\psi P_1^2 .
$$
沿 $X+tww^{\!\top}$（$0\le t\le1$）， $\dot P=B$， $\dot P_1=2V$，对固定的 $K\succeq0$ 有 $\tfrac{d}{dt}\operatorname{Tr}KP_1^2=2\operatorname{Tr}K(P_1V+VP_1)\le4(\operatorname{Tr}KP_1^2)^{1/2}(\operatorname{Tr}KV^2)^{1/2}$。所以只要证：在路径的每一点上， $K$ 取任何一个 $\Delta_{(k)}^2$（对 $F=N_2$）或任何一个 $K_\psi$（对 $F=S_3$）时， $\operatorname{Tr}KV^2\le F^2$， $F$ 取同一点的值。

*由此得到引理。*〔按复核改：原来写成“$(F^4)'\le4F^3$，即 $F'\le1$”，没有交代不可微的点和 $F>0$〕 $F^4$ 是各个 $\pi_K(t)=\operatorname{Tr}KP_1^2$ 的最大值，每个 $\pi_K\le F^4$，所以 $\pi_K'\le4\pi_K^{1/2}F\le4F^3$。对 $t_1<t_2$，取在 $t_2$ 达到最大的那个 $K$ 积分， $F^4(t_2)\le F^4(t_1)+\int_{t_1}^{t_2}4F^3\,dt$。 $X\ne0$ 时 $F\ge G\ge\max_kX_{kk}>0$， $F$ 又连续，所以 $F(t)-t$ 不增，取 $t=0,1$ 就是引理。 $X=0$ 时两列单调下降， $F(ww^{\!\top})$ 不超过 $N_0(ww^{\!\top})$ 或 $S_0(ww^{\!\top})$，都不超过 $\lvert w\rvert^2$。

（a） $\operatorname{Tr}KV^2\le\max_b\lvert z_b\rvert^2$。因为 $V=\tfrac12(U+U^{\!\top})$， $U=C\circ(PB)$ 的第 $b$ 列是 $w_bz_b$。 $K=\Delta_{(k)}^2\preceq I$ 时， $\operatorname{Tr}KV^2\le\lVert V\rVert^2\le\lVert U\rVert^2=\sum_bw_b^2\lvert z_b\rvert^2$。 $K=K_\psi$ 时， $\operatorname{Tr}KV^2=\psi^{\!\top}(C\circ V^2)\psi$，由（8.1）它的平方根是 $\lvert(I\otimes V)\mathcal J\psi\rvert$，对 $V$ 是半范数：在 $U$ 上不超过 $\sum_b\lvert\psi_bw_b\rvert\lvert z_b\rvert\le\max_b\lvert z_b\rvert$；在 $U^{\!\top}$ 上的平方是 $\sum_bw_b^2\,\psi^{\!\top}(C\circ z_bz_b^{\!\top})\psi\le\max_b\lvert z_b\rvert^2$，因为 $C\circ z_bz_b^{\!\top}\preceq\lvert z_b\rvert^2I$。

（b） $\lvert z_b\rvert\le F(X)$。引理 5（甲）给出 $\lvert z_b\rvert\le\lVert\Delta_{(b)}P\Delta_{(b)}\rVert_\infty\le G(X)$，而 $G\le F$，因为两列阶梯都单调下降到 $G$。（路径上别的点把 $X$ 换成 $X+tww^{\!\top}$。）∎ 〔推导〕；每一环在 220 组随机有理的 $(C,X,w)$ 上精确核对； $N_2$、 $S_3$ 的不等式另在 250 组随机例子和 3000 个“一个槽加一团”（最多 $10^{40}$ 个槽，团内保留率低到 $10^{-20}$）的态上核对，阶段 O〔精确、区间〕。

**定理 5。** 对每个 $C$： $C_{ik}<1$，并且 $\rho_{ii}>N_3(R)$ 或 $\rho_{ii}>S_4(R)$ 时，轨道落进槽 $i$。前面各级 $N_0,N_1,N_2$、 $S_0,\dots,S_3$ 更大，当然也够。 $N_4$、 $S_5$ 和以后各级都不再对每个 $C$ 成立。

证明。设 $F$ 是引理 6 里的一个， $F_+(R)=F(Q(R))^{1/2}$ 是它的下一级。 $F_+\le F$，所以
$$
F_+(Q(R)+ww^{\!\top})\le F(Q(R)+ww^{\!\top})\le F(Q(R))+\lvert w\rvert^2=F_+(R)^2+\lvert w\rvert^2 ,
$$
即 $F_+$ 满足（N1）；（N2）是单调下降。用定理 1， $F=N_2$、 $S_3$ 给出 $N_3$、 $S_4$。

反例：槽 $1$、槽 $2$ 和 $m$ 个槽的一团 $\mathcal B$，团内保留率 $c$， $C_{12}=p$， $C_{1k}=q$， $C_{2k}=g$（$k\in\mathcal B$）。记 $\tilde c^{\,2}=c^2+(1-c^2)/m$。 $R=1\oplus R_{\mathcal B}$， $R_{\mathcal B}$ 的各元都相等， $N_0(R_{\mathcal B})=\tilde c^{\,2}\operatorname{Tr}R_{\mathcal B}<1$，所以 $G(R)=1$； $v_2^2\approx fa$， $v$ 在团上各元相等， $\lvert v_{\mathcal B}\rvert^2\approx(1-f)\,a\operatorname{Tr}R_{\mathcal B}$（$g$ 和 $v$ 的开方向下取整到有理数）。 $C$ 和 $\rho$ 都半正定，非对角的 $C$ 都在 $0$ 与 $1$ 之间。

| 失效的一级 | $m$ | $c$ | $g/\sqrt c$ | $p$ | $q/c$ | $N_0(R_{\mathcal B})$ | $f$ | $a$ | 这一级的值 | 结局 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $S_5$ | $10^{22}$ | $5\cdot10^{-12}$ | $0.95$ | $0.31$ | $2$ | $0.98$ | $0.9$ | $1.02$ | $S_5(R)\le1.00454$ | 第 8 拍槽 $2$ 过半 |
| $N_4$ | $10^{25}$ | $10^{-12}$ | $0.94$ | $0.34$ | $2.5$ | $0.25$ | $0.85$ | $1.3$ | $N_4(R)\le1.27927$ | 第 5 拍槽 $2$ 过半 |

两列都单调下降，所以以后各级同样失效。∎ 〔推导〕；两个反例阶段 O〔区间〕，另一位读者用整数重算，拍数和权重一致〔精确，`cloud_exact.py`〕。随机的 $C$、 $a=\min(N_3,S_4)(R)+10^{-6}$ 的 150 条轨道全部落进槽 $i$，阶段 O〔区间〕；前几级另见阶段 J。

$N_4$ 的那个例子同时有 $S_5(R)\le1.27805<1.3$，所以它一个例子就否定两列〔精确，`cloud_exact.py`、`check_n4.py`、`revision_checks.py`〕。不靠数值例子的证明见本节末的注记一。〔按复核改：新加〕

团还可以小一些。〔按复核改：原来只有浮点的数量级，而且偏大〕 同一族里， $S_5$ 在 $m=3.6\cdot10^{20}$ 时已经失效（$a=1.0001$， $S_5(R)\le1.00000001$，第 8 拍槽 $2$ 的权重是 $0.570467\ldots$）， $N_4$ 在 $m=5.7\cdot10^{23}$ 时已经失效（$a=1.2115$， $N_4(R)\le1.211419$，第 6 拍槽 $2$ 的权重是 $0.515089\ldots$）〔精确，`smaller_clouds.py`、`revision_checks.py`，参数在程序里〕。这一族里的搜索分别停在约 $3.1\cdot10^{20}$ 与 $5.0\cdot10^{23}$〔浮点，程序没有归档〕。一般最少要多少个槽没有定出。

每类只有一个槽时， $N_0$ 不大于书里把 $c$ 换成 $c_{\max}$ 的领先必胜所用的量 $c_{\max}^2\operatorname{Tr}R+(1-c_{\max}^2)\max_kR_{kk}$，所以 $N_0$ 判据已经不弱于它， $N_3$、 $S_4$ 更强。〔修订时补上“每类只有一个槽”：书里的那一条本来就只对这种情形陈述〕

**定理 8。** 设 $n\ge2$ 是其余带权重的槽数。

- （甲）对每个 $C$： $C_{ik}<1$、 $\rho_{ii}\ge n^{1/26}G(R)$ 时，轨道落进槽 $i$。若 $C$ 在其余各槽上满足 $C\succeq\kappa J$（$J$ 的各元为一， $0<\kappa<1$），则 $\rho_{ii}\ge\kappa^{-1/13}G(R)$ 也够，这个倍数与槽数和态都无关。
- （乙）指数不能改小，也没有对所有槽数都够用的常数。设 $c=4/\sqrt{n-1}\le1.7\cdot10^{-5}$， $\Lambda=(1.7\cdot10^{-5}/c)^{1/13}\ge1$（$\Lambda\approx0.386\,(n-1)^{1/26}$），则存在非对角元都在 $(0,1)$ 里的 $C$ 和半正定的 $\rho$， $\rho_{ii}=\Lambda G(R)$，而槽 $i$ 的权重趋于零。这些例子里 $C_R\succeq\kappa J$（$C_R$ 是 $C$ 在其余各槽上的那一块）， $\kappa=0.078\,c$， $\Lambda\ge0.35\,\kappa^{-1/13}$，所以（甲）里 $\kappa$ 的指数也不能改。

**够用的倍数按什么增长。**〔按复核改：原来的末句量词不清〕 记 $\Lambda_*(n)$ 为下面这种倍数 $\Lambda$ 的下确界：对一切 $C$ 和一切其余带权重的槽恰有 $n$ 个的态， $C_{ik}<1$ 且 $\rho_{ii}\ge\Lambda G(R)$ 时轨道都落进槽 $i$。则
$$
0.386\,(n-1)^{1/26}\ \le\ \Lambda_*(n)\ \le\ n^{1/26}\qquad(n\ge2).
$$
右边是（甲）。左边： $c\le1.7\cdot10^{-5}$ 就是 $n-1\ge55\,363\,321\,800$，这时用（乙）， $(1.7\cdot10^{-5}/4)^{1/13}=0.38618\ldots$； $n$ 更小时左边小于 $1$，而 $\Lambda_*(n)\ge1$，因为没有相干、 $\rho_{ii}<G(R)$ 的态里槽 $i$ 总是输（直和的胜负）。比值 $\Lambda_*(n)/n^{1/26}$ 是否趋于一个常数，没有证。〔推导〕；几个数〔精确，`thm8b_exact.py`、`revision_checks.py`〕。

（甲）的证明。归一化使 $G(R)=1$，记 $a=\rho_{ii}>1$， $X=Q(R)$， $W=\lvert w\rvert^2$， $B=C\circ ww^{\!\top}$， $d=\min(a,W)$， $\nu=n^{1/4}$。一拍之后槽 $i$ 的对角元是 $a^2+W$，其余的块是 $R_1=X+ww^{\!\top}$， $G(X)=1$。带权重的槽不会变多： $R_{kk}=0$ 时 $R$ 的第 $k$ 行和 $v_k$ 都是零，下一拍的第 $k$ 个对角元仍是零〔按复核改：补上这一句〕。所以下面用到的各个块里，带权重的槽都不超过 $n$ 个。由定理 5，只需证 $S_4(R_1)<a^2+W$。

*记号。* $\lVert P_j\rVert_\infty^2=\lambda_{\max}(Q^{j+1}(X))\le\operatorname{Tr}Q^{j+1}(X)\le n\,G(Q^{j+1}(X))=n$，所以 $\lVert P_j\rVert_\infty\le\nu^2$。 $T_0=C\circ R_1=P_0+B$， $T_{j+1}=C\circ T_j^2$， $Q^4(R_1)=T_3^2$，所以 $S_4(R_1)^4=\lVert T_3\rVert_\infty^{1/2}$。引理 5（戊）和 $\lVert B\rVert_\infty\le\operatorname{Tr}B=W$ 给出 $\lVert B\rVert_\infty\le d$。

*第一层。* $T_1=P_1+E$， $E=U+U^{\!\top}+B_1$， $U=C\circ(P_0B)$， $B_1=C\circ B^2$。把 $P_0B$ 写成 $(B^{1/2}P_0)^{\!\top}B^{1/2}$，（8.1）和引理 5（丙）给出
$$
\lVert U\rVert_\infty^2\le\lVert C\circ(P_0BP_0)\rVert_\infty\lVert C\circ B\rVert_\infty\le Wd .
$$
又 $\lVert B_1\rVert_\infty\le d^2$。

*第二层。* $T_2-P_2=C\circ(P_1E+EP_1)+C\circ E^2$。下面前两条各有一个转置，要算两次。

- $\lVert C\circ(P_1(U+U^{\!\top}))\rVert_\infty\le\lVert C\circ P_1^2\rVert_\infty^{1/2}\lVert U+U^{\!\top}\rVert_\infty\le\lVert P_2\rVert_\infty^{1/2}\cdot2\sqrt{dW}\le2\nu\sqrt{dW}$。
- $Be_k$ 是 $B$ 的第 $k$ 列， $C\circ(P_1B_1)=\sum_kC\circ\bigl(P_1(C\circ Be_k(Be_k)^{\!\top})\bigr)$。对 $Q(X)$ 用引理 5（丁）， $\lVert C\circ(P_1B_1)\rVert\le\sum_k\lvert Be_k\rvert^2=\operatorname{Tr}B^2\le dW$。
- $\lVert C\circ E^2\rVert_\infty\le\lVert E\rVert_\infty^2\le(2\sqrt{dW}+d^2)^2$。

*第三层。* 由（8.1）的半范数， $\lVert T_3\rVert_\infty^{1/2}\le\lVert C\circ P_2^2\rVert_\infty^{1/2}+\lVert T_2-P_2\rVert_\infty$，第一项是 $\lVert P_3\rVert_\infty^{1/2}\le\nu$。合起来
$$
S_4(R_1)^4\le\nu\bigl(1+4\sqrt{dW}\bigr)+6dW+4d^2\sqrt{dW}+d^4 .\tag{8.2}
$$

*收尾。* $d\le W$，所以后三项不超过 $6W^2+4W^3+W^4$。条件 $a\ge n^{1/26}$ 就是 $\nu\le a^{13/2}$。展开 $(a^2+W)^4$，只需证 $a>1$、 $W\ge0$ 时
$$
a^{13/2}\bigl(1+4\sqrt{\min(a,W)\,W}\bigr)<a^8+4a^6W+6(a^4-1)W^2+4(a^2-1)W^3 .\tag{8.3}
$$
记 $s=\sqrt a>1$， $\delta=W/a$， $\varsigma=1+s+\dots+s^7$。（8.3）成为
$$
s^{13}+4s^{15}\min(\delta,\sqrt\delta)<s^{16}+4\delta s^{14}+6\delta^2s^4(s-1)\varsigma+4\delta^3s^6(s^4-1) .
$$

- $\delta\le\tfrac34$： $s^{16}-s^{13}=s^{13}(s-1)(s^2+s+1)>3s^{14}(s-1)\ge4\delta s^{14}(s-1)$。
- $\tfrac34\le\delta\le1$：两边之差除以 $s^{11}(s-1)$，不小于 $s^4-3s^3+s^2+\tfrac{27}8\varsigma/s^7$。 $s\ge2.62$ 时 $s^2-3s+1>0$。 $s<2.62$ 时 $s^4-3s^3+s^2=(s-2)^2(s^2+s+1)-4\ge-4$，而 $\tfrac{27}8\varsigma/s^7>\tfrac{27}8(1+s^{-1}+s^{-2}+s^{-3})>5.3$。
- $\delta\ge1$， $s\le1.3$： $4s^{15}\sqrt\delta-4\delta s^{14}\le4\delta s^{14}(s-1)$，而 $3\varsigma>7s^7>2s^{10}$，所以它小于 $6\delta^2s^4(s-1)\varsigma$。
- $\delta\ge1$， $s\ge1.3$：令 $\epsilon=1-s^{-3}$，则 $s^{13}=(1-\epsilon)s^{16}$， $4s^{15}\sqrt\delta\le\epsilon s^{16}+4\delta s^{14}/\epsilon$。剩下要证 $4\delta s^{14}/(s^3-1)<6\delta^2(s^{12}-s^4)+4\delta^3(s^{10}-s^6)$。右边不小于 $\delta(6s^{12}+4s^{10}-6s^4-4s^6)>6\delta s^{12}$，因为 $2s^6>3+2s^2$；而 $2s^2<3(s^3-1)$。

*$\kappa$ 的版本。* $C\succeq\kappa J$ 时，引理 5（甲）取 $h=\sqrt\kappa\,\mathbf 1$，得 $\kappa\lVert C\circ Z\rVert_\infty\le G(Z)$（$Z\succeq0$），所以 $\lVert P_j\rVert_\infty\le1/\kappa$，上面的 $\nu$ 换成 $\kappa^{-1/2}$。∎

〔推导〕；（8.2）在 300 个随机态和 1500 个“一个槽加一团”（最多 $10^{130}$ 个槽）的态上核对；任意的 $C$、 $a=n^{1/26}G(R)$、相干取到半正定边界附近的 973 条轨道全部落进槽 $i$；（8.3）在 20000 个点上核对，证明里的各个数精确核对。阶段 P〔区间、精确〕。

（乙）的证明。槽 $1$、槽 $2$ 和 $m=n-1=16/c^2$ 个槽的团 $\mathcal B$。 $C_{12}=p=\tfrac7{25}$， $C_{2k}=g=\tfrac{24}{25}\sqrt c$， $C_{1k}=q=c\sqrt\Lambda$，团内 $c$。半正定只需 $3\times3$ 的 $\bigl(\begin{smallmatrix}1&p&q\\p&1&g\\q&g&c\end{smallmatrix}\bigr)$ 半正定；它的行列式是 $q\bigl(\tfrac{336}{625}\sqrt c-q\bigr)>0$，因为 $q/\sqrt c=\sqrt{c\Lambda}$，而 $c\Lambda\le c\Lambda^{13}=1.7\cdot10^{-5}$。

$\tilde c^{\,2}=c^2+(1-c^2)/m\in[c^2,\tfrac{17}{16}c^2]$。 $e_{\mathcal B}$ 是 $\mathcal B$ 上的均匀单位矢。取 $R=1\oplus R_{\mathcal B}$， $R_{\mathcal B}=e_{\mathcal B}e_{\mathcal B}^{\!\top}/\tilde c^{\,2}$。 $N_0(R_{\mathcal B})=\tilde c^{\,2}\operatorname{Tr}R_{\mathcal B}=1$，所以 $G(R)=1$。取 $\rho_{11}=\Lambda$， $v_2=\sqrt{\Lambda/2}$， $v_{\mathcal B}=\sqrt{\Lambda/2}\,e_{\mathcal B}/\tilde c$； $v_2^2+\tilde c^{\,2}\lvert v_{\mathcal B}\rvert^2=\Lambda$，所以 $\rho\succeq0$。

以下不归一化地走四拍。 $a$、 $\alpha$ 是槽 $1$、槽 $2$ 的对角元， $y$ 是槽 $2$ 与 $\mathcal B$ 的相干的长度， $R_{\mathcal B}$ 指当前一拍的块， $\mathsf L=\tilde c^{\,2}\operatorname{Tr}R_{\mathcal B}$， $\omega=\tilde c\lvert v_{\mathcal B}\rvert$， $\ell=e_{\mathcal B}^{\!\top}R_{\mathcal B}e_{\mathcal B}$， $\ell_C=e_{\mathcal B}^{\!\top}(C\circ R_{\mathcal B})e_{\mathcal B}$。各量都非负，由对称性，
$$
\begin{aligned}
a'&=a^2+p^2v_2^2+(q/\tilde c)^2\omega^2,&\alpha'&=\alpha^2+g^2y^2+p^2v_2^2,\\
y'&=gy(\alpha+\ell_C)+p\,(q/\tilde c)\,v_2\,\omega,&\omega'&=q\,\omega(a+\ell_C)+pg\tilde c\,v_2\,y,\\
\mathsf L'&\le\mathsf L^2+\tilde c^{\,2}g^2y^2+q^2\omega^2,&&
\end{aligned}
$$
$v_2^2\le a\alpha$， $q/\tilde c\le\sqrt\Lambda$， $c\ell\le\ell_C\le1.0001\,\mathsf L/c$， $\ell'\ge\ell_C^2$。

*上界。* 从 $a=\Lambda$、 $\alpha=\mathsf L=1$、 $v_2^2=\omega^2=\Lambda/2$、 $y=0$ 出发。 $c\Lambda^{13}=1.7\cdot10^{-5}$ 而 $\Lambda\ge1$，所以 $c,c\Lambda,\dots,c\Lambda^{12}$ 也都不超过 $1.7\cdot10^{-5}$。用这一点逐拍代入：

| 拍 | $a/\Lambda^{2^j}\le$ | $\alpha\le$ | $\omega^2/\Lambda^{j+1}\le$ | $\mathsf L\le$ | $y\,c^{(j-1)/2}\Lambda^{-3/2}\le$ |
| --- | --- | --- | --- | --- | --- |
| $j=1$ | $1.54$ | $1.04\Lambda$ | $0.51$ | $1.0001$ | $0.14$ |
| $j=2$ | $3.01$ | $1.21\Lambda^3$ | $0.52$ | $1.0003$ | $0.136$ |
| $j=3$ | $9.87$ | $1.77\Lambda^7$ | $0.53$ | $1.0008$ | $0.132$ |
| $j=4$ | $100$ | | | $1.01$ | |

*下界。* 下标是拍数。 $c^2\ell_{j+1}\ge(c^2\ell_j)^2$ 给出 $\ell_{C,j}\ge(16/17)^{2^j}/c$。于是 $y_1=p\,(q/\tilde c)\Lambda/2\ge0.1358\,\Lambda^{3/2}$， $y_2\ge gy_1\ell_{C,1}\ge0.1154\,\Lambda^{3/2}c^{-1/2}$， $y_3\ge gy_2\ell_{C,2}\ge0.0869\,\Lambda^{3/2}c^{-1}$， $\alpha_4\ge g^2y_3^2\ge0.0069\,\Lambda^3/c$。〔按复核改： $y_2$ 的系数原来写成 $0.115$，由它推不出下一步的 $0.0869$，只得到 $0.0866$； $0.96\cdot0.1358\cdot(16/17)^2=0.11548\ldots$， $0.96\cdot0.1154\cdot(16/17)^4=0.08692\ldots$〔精确，`revision_checks.py`〕〕

*收尾。* 令 $\hat a=a/\alpha$， $\hat{\mathsf L}=\mathsf L/\alpha$。由 $v_2^2\le a\alpha$、 $\lvert v_{\mathcal B}\rvert^2\le a\operatorname{Tr}R_{\mathcal B}$、 $g^2y^2\le\alpha'$，
$$
\hat a'\le\hat a(\hat a+p^2+\Lambda\hat{\mathsf L}),\qquad \hat{\mathsf L}'\le\hat{\mathsf L}^2+\tilde c^{\,2}+q^2\hat a\hat{\mathsf L} .
$$
$\hat a\le\tfrac14$、 $\Lambda\hat{\mathsf L}\le\tfrac14$ 时 $\hat a'<\tfrac35\hat a$， $\Lambda\hat{\mathsf L}'\le\tfrac14$，所以 $\hat a\to0$，槽 $1$ 的权重趋于零。第四拍上 $\hat a_4\le100\,c\Lambda^{13}/0.0069<\tfrac14$， $\Lambda\hat{\mathsf L}_4\le150\,c<\tfrac14$。

*$\kappa$。* 对槽 $2$ 上的数 $\zeta_2$ 和 $\mathcal B$ 上的向量 $\zeta_{\mathcal B}$，记 $\zeta_+=\mathbf 1^{\!\top}\zeta_{\mathcal B}$， $C_R-\kappa J$ 的二次型不小于 $(1-\kappa)\zeta_2^2+2(g-\kappa)\zeta_2\zeta_++(c-\kappa)\zeta_+^2$，它半正定当且仅当 $c-g^2\ge\kappa(1+c-2g)$；左边是 $0.0784\,c$，所以 $\kappa=0.078\,c$ 可以。∎ 〔推导〕；各拍的上下界和收尾条件沿 400 条轨道核对， $c$ 从 $4^{-8}$ 到 $4^{-140}$， $\Lambda$ 从 $1$ 到上面的边界值，阶段 M〔区间； $y_2$ 的系数查的是较弱的 $0.115$〕，另一位读者用 300 条整数轨道重算〔精确，`thm8b_exact.py`〕。

常数很保守。直接算出的例子（阶段 M〔区间〕， $G(R)=1$ 精确，槽 $2$ 过半）：

| $a/G(R)$ | $3/2$ | $2$ | $3$ | $10$ | $100$ | $1000$ |
| --- | --- | --- | --- | --- | --- | --- |
| 槽数 | $6.9\cdot10^{10}$ | $2.8\cdot10^{14}$ | $1.8\cdot10^{19}$ | $5.2\cdot10^{33}$ | $2.6\cdot10^{61}$ | $1.3\cdot10^{89}$ |

槽数很多时，这一族里输掉的倍数还可以更接近上界： $n=23c^{-2}+1$， $c=10^{-10},10^{-20},10^{-40},10^{-60}$ 时， $\rho_{ii}=0.55\,n^{1/26}G(R)$ 仍然输（阶段 P〔区间〕；另一位读者重算，归宿一致〔区间，`losers_exact.py`〕）。在这些 $n$ 上，上下界只差不到两倍。同一位读者还有更高的倍数： $n-1=10^{15},10^{20},10^{30},10^{40},10^{60},10^{100}$ 时， $0.65$、 $0.63$、 $0.59$、 $0.58$、 $0.59$、 $0.60$ 倍的 $n^{1/26}G(R)$ 仍然输〔区间，`losers_exact.py`，只有这一位算过〕。

*槽数少时。* （8.2）对具体的 $n$ 给出更小的倍数。 $(a^2+W)^4$ 与（8.2）右边之差在 $1\le a\le8$、 $\nu\le1.4a^{13/2}$ 时对 $a$ 递增： $W\le a$ 时右边不含 $a$； $W\ge a$ 时右边对 $a$ 的导数不超过 $W(2.8a^{11/2}+6+10a+4a^2)$，左边的不小于 $24a^3W(a^2+W)\ge W(24a^5+24a^4)$。 $a\ge n^{1/26}$ 时用定理本身。所以只要对一个 $a$ 和所有 $W$ 核对差为正，更大的 $a$ 也行（阶段 P〔区间〕）。第一行抄自第 7 节：

| 槽数（含槽 $i$） | 4 | 8 | 12 | 22 | 52 | 102 | 1002 | $10^4+2$ | $10^5+2$ | $10^6+2$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 有输掉的例子， $\rho_{ii}/G(R)-1$ 是 | $2^{-236}$ | $5\cdot10^{-11}$ | $6\cdot10^{-8}$ | $7\cdot10^{-6}$ | $2.6\cdot10^{-4}$ | $8.7\cdot10^{-4}$ | $1.3\%$ | $5.3\%$ | $10.3\%$ | $18.5\%$ |
| 一定赢， $\rho_{ii}/G(R)-1$ 不小于 | $3.8\%$ | $6.7\%$ | $8.4\%$ | $10.7\%$ | $14.1\%$ | $16.8\%$ | $26.5\%$ | $37.3\%$ | $49.3\%$ | $62.6\%$ |

四个槽的 $2^{-236}$ 可以换成 $2^{-200}$，见第 7 节。〔按复核改：新加〕

**注记一（定理 8（乙）的那一族自己就否定 $N_4$ 和 $S_5$）。**〔按复核改：新加。另一位读者推出，修订时从头重推；作者之外两人各推过一遍〕 取（乙）的 $C$ 和 $\rho$， $c\le3.6\cdot10^{-26}$（$n-1=16/c^2\ge1.24\cdot10^{52}$ 就够）。这时 $\rho_{ii}=\Lambda$ 大于 $N_4(R)$、 $S_5(R)$ 和以后各级，而槽 $i$ 输。所以定理 5 否定的一半不需要上面的数值例子。

证明。这里的 $R=1\oplus R_{\mathcal B}$ 是初态的那一块，让它单独走（没有槽 $1$）。槽 $2$ 与 $\mathcal B$ 之间一直没有相干， $Q^j(R)=1\oplus Q^j(R_{\mathcal B})$。记 $\mathsf L^{(0)}_j=\tilde c^{\,2}\operatorname{Tr}Q^j(R_{\mathcal B})$， $\ell^{(0)}_j=e_{\mathcal B}^{\!\top}Q^j(R_{\mathcal B})e_{\mathcal B}$；上标 $(0)$ 提醒这不是带着槽 $1$ 的那条轨道。 $Q^j(R_{\mathcal B})$ 各元非负，团内的槽可以任意置换，所以各对角元相等；又 $\sum_{l\in\mathcal B}C_{kl}^2=1+(m-1)c^2=m\tilde c^{\,2}$。于是 $\mathsf L^{(0)}_j=N_0(Q^j(R_{\mathcal B}))$， $\mathsf L^{(0)}_0=1$， $\mathsf L^{(0)}_{j+1}\le\bigl(\mathsf L^{(0)}_j\bigr)^2$，从而 $\mathsf L^{(0)}_j\le1$。

- $N_4(R)^{16}=N_0(Q^4(R))=\max\{1+g^2\mathsf L^{(0)}_4/\tilde c^{\,2},\ g^2+\mathsf L^{(0)}_4\}\le1+g^2/c^2=1+\tfrac{576}{625}\cdot\tfrac1c<\tfrac1c$。最后一步只要 $c<\tfrac{49}{625}$。
- $S_5(R)^{16}=\lambda_{\max}(C\circ Q^4(R))=\max\{1,\lambda_{\max}(C\circ Q^4(R_{\mathcal B}))\}$。 $Q^4(R_{\mathcal B})$ 半正定，非对角元不超过对角元 $\mathsf L^{(0)}_4/(m\tilde c^{\,2})$，所以
  $$
  \lambda_{\max}(C\circ Q^4(R_{\mathcal B}))\ \le\ \frac{1+(m-1)c}{1+(m-1)c^2}\,\mathsf L^{(0)}_4\ \le\ \frac{\mathsf L^{(0)}_4}c\ \le\ \frac1c .
  $$
- $\Lambda^{16}=(1.7\cdot10^{-5}/c)^{16/13}>1/c$ 就是 $c^3<(1.7\cdot10^{-5})^{16}$， $c\le3.6\cdot10^{-26}$ 时成立。

两列单调下降，以后各级更小。∎

它也说明了为什么恰好停在 $N_3$、 $S_4$。 $c^2\ell^{(0)}_0\ge\tfrac{16}{17}$， $c^2\ell^{(0)}_{j+1}\ge\bigl(c^2\ell^{(0)}_j\bigr)^2$，所以 $\ell^{(0)}_3\ge(\tfrac{16}{17})^8/c^2$， $N_3(R)^8\ge g^2\ell^{(0)}_3\ge\tfrac{576}{625}(\tfrac{16}{17})^8/c$， $S_4(R)^8\ge c\,\ell^{(0)}_3\ge(\tfrac{16}{17})^8/c$；与上面同样的上界给出 $N_3(R)^8$、 $S_4(R)^8\le1/c$。在这一族里， $N_3$、 $S_4$ 是 $c^{-1/8}$ 的量级， $N_4$、 $S_5$ 不超过 $c^{-1/16}$。够用的倍数夹在中间，是 $c^{-1/13}$ 的量级：由（乙）， $\Lambda>0.42\,c^{-1/13}$ 倍仍会输；由（甲）的 $\kappa$ 版本， $1.22\,c^{-1/13}$ 倍以上一定赢。而 $8<13<16$。

〔推导〕； $c=4^{-43},4^{-44},4^{-50},4^{-70}$ 四例的各级精确、轨道区间〔`revision_checks.py`〕；另一位读者的八例里，从 $c=4^{-40}$ 起已经如此〔区间，`unify.py`〕。例如 $c=4^{-43}$（$n-1\approx9.6\cdot10^{52}$）时 $\Lambda=42.12\ldots$， $N_4(R)=39.02\ldots$， $S_5(R)=39.05\ldots$，第 5 拍槽 $2$ 过半。

**注记二（复厄米矩阵）。**〔按复核改：新加。另一位读者推出，修订时逐条重推〕 态是复厄米矩阵、 $C$ 仍是实矩阵时，本节的结论照样成立。转置换成共轭转置， $w_b^2$、 $\psi_k^2$ 换成模的平方； $C$、 $H$、 $\mathcal J$、 $\Delta_{(b)}$ 仍是实的，（8.1）照旧。逐条看：

- 引理 5（甲）（乙）只用到 $P$ 半正定。（乙）的 $D$ 取厄米矩阵， $\chi_k=\eta_k^{\!\top}D\eta_k$ 仍是非负实数。
- 引理 5（丙）是唯一要动的一处。 $A=C\circ uu^*$， $\Gamma=H^{\!\top}\Delta_u^*P\Delta_uH$， $\Xi=\Gamma/\theta$ 都是厄米矩阵。 $\eta_l^{\!\top}\Xi\eta_k=\eta_k^{\!\top}\overline\Xi\eta_l$，所以 $\theta=\operatorname{Tr}\Xi\Gamma=u^*\bigl((H\overline\Xi H^{\!\top})\circ P\bigr)u$： $Y$ 和 $\mathcal S$ 里的 $\Xi$ 要换成它的复共轭 $\overline\Xi$，不换时这个等式不成立。 $\chi_k=\eta_k^{\!\top}\Xi^2\eta_k$ 是实数，不变，其余照旧。
- 引理 5（丁）的第 $b$ 列是 $\overline{u_b}\Delta_{(b)}P\Delta_{(b)}u$；（戊）照旧。
- 引理 6 里 $\tfrac{d}{dt}\operatorname{Tr}KP_1^2=4\operatorname{Re}\operatorname{Tr}KP_1V$， $U$ 的第 $b$ 列是 $\overline{w_b}z_b$，其余照旧。
- 定理 8（甲）只用到（8.1）、引理 5 和定理 5；定理 5 和定理 8 还用到定理 1 的厄米版本，见第 6 节末。（乙）和各个反例是实的，也是复情形的反例。

〔推导〕；（丙）换成 $\overline\Xi$ 以后的五条恒等式和（丁）的列各在 120 组随机的高斯有理数例子上成立，不换时 120 组里有 93 组不成立〔精确，`revision_checks.py`〕。

## 9. 一类有几个槽

**定理 6。** 设 $K$ 是一类， $\psi$ 是 $K$ 里的单位矢， $R_\psi$ 是 $\rho$ 在 $\psi$ 的正交补（包括 $K$ 的其余部分）上的压缩。若 $\psi^{\!\top}\rho\psi>N(R_\psi)$， $N$ 满足（N1）、（N2），则轨道收敛到 $K$ 的一个纯态。 $N$ 可以取 $N_3$ 或 $S_4$（定理 5），对每个 $C$ 都行； $\psi^{\!\top}\rho\psi\ge n^{1/26}G(R_\psi)$ 也够， $n\ge2$ 是删去 $K$ 的一个槽以后剩下的槽数（定理 8（甲）的证明不变，最后一步用这里的 $N=S_4$）；删去 $K$ 的一个槽以后的 $C$ 满足定理 2 或定理 3 时，可以取 $N=G$。

这是定理 1 的类版本。〔推导〕两值的 $C$、 $N=G$ 取样 120 例，任意的 $C$、 $N$ 取 $N_0,N_1,S_1,S_2$ 的最小值 120 例，类的对角块都出现大于 $\tfrac12$ 的本征值，阶段 N〔区间〕。

**“类的对角块的最大本征值大于其余各类的 $G$”不够。** 三个槽，类 $\{1,2\}$ 与 $\{3\}$，类间保留率 $\tfrac12$，
$$
\rho\propto\begin{pmatrix}10&0&0\\0&8&8\\0&8&9\end{pmatrix} .
$$
类 $\{1,2\}$ 的最大本征值是 $10$，其余只有槽 $3$， $G=9$。不归一化地迭代，槽 $1$ 的对角元依次是 $100,\ 10^4,\ 10^8$，槽 $3$ 的是 $97,\ 10565,\ 120673306$；第四拍槽 $3$ 过半，归宿是槽 $3$。阶段 K〔精确〕。原因： $K$ 的另一个方向（槽 $2$）与槽 $3$ 有相干，帮了槽 $3$，所以必须把它算在对手一边。

## 10. 必要条件

**定理 7。** 设 $X^*$ 是其余各槽上的归一化闭合帧，有乘子大于 $2$，最大的乘子记为 $\mu$。

- （甲）有一个向量 $w$，对任意常数 $\Lambda$ 都有任意小的 $t>0$ 使 $G(X^*+tww^{\!\top})>1+\Lambda t$。所以第一步不成立， $G$ 对任何范数都不是利普希茨的。
- （乙）若 $X^*$ 非奇异，则可以添一个槽 $i$（$C_{ik}>0$，可以任意小）和一个半正定态，使 $\rho_{ii}>G(R)$ 而槽 $i$ 的权重趋于零。

所以对固定的其余各槽上的 $C$：第一步成立 $\Rightarrow$ 判据对每个满足 $C_{ik}<1$ 的单槽扩充成立 $\Rightarrow$ 每个主子块上每个非奇异闭合帧的乘子都不超过 $2$。两个箭头能不能倒过来，没有判定。

证明。*准备。* $L=\mathcal A\mathcal C$， $\mathcal A(Z)=\sigma Z+Z\sigma$ 与 $\mathcal C(Y)=C\circ Y$ 都自伴半正定，所以 $L$ 的特征值非负， $L$ 对半正定的双线性型 $\langle\,,\rangle_C$ 自伴。 $L$ 可对角化：设 $(L-\lambda)^2Y=0$， $W=(L-\lambda)Y$，则 $\langle W,W\rangle_C=\langle Y,(L-\lambda)W\rangle_C=0$，所以 $C\circ W=0$， $L(W)=0$； $\lambda\ne0$ 时由 $L(W)=\lambda W$ 得 $W=0$； $\lambda=0$ 时 $W=\mathcal A\mathcal CY$， $\langle\mathcal CY,\mathcal A\mathcal CY\rangle=\langle Y,\mathcal CW\rangle=0$，也得 $W=0$。取一个范数使 $\lVert L\rVert=\mu$， $\Pi$ 是到 $\mu$ 的特征空间的谱投影。各 $ww^{\!\top}$ 张成全部对称矩阵，所以有 $w$ 使 $Y'=\Pi(ww^{\!\top})\ne0$； $\langle Y',Y'\rangle_C>0$，否则 $C\circ Y'=0$， $L(Y')=0$。

*引理 4。* 设 $X^{(0)},X^{(1)},\dots$ 满足 $Q(X^{(k)})=X^{(k-1)}$， $\lVert X^{(k)}-X^*\rVert\le c_0\delta\mu^{-k}$， $X^{(0)}=X^*+\delta'(Y'+E)$， $\delta/\mu\le\delta'\le\delta$， $\lVert E\rVert\le e$。 $\delta$、 $e$ 足够小时 $G(X^{(0)})>1$。

令 $Z_k=X^{(k)}-X^*$， $b_k=\langle X^*,Z_k\rangle_C$。 $L$ 对 $\langle\,,\rangle_C$ 自伴， $L(X^*)=2X^*$，所以 $b_{k-1}=2b_k+\operatorname{Tr}\sigma(C\circ Z_k)^2\ge2b_k$， $b_0\ge2^kb_k\ge-\text{常数}\cdot\delta(2/\mu)^k\to0$，即 $b_0\ge0$。引理 1 的 $F$、 $E$ 在 $X^*$ 处相等（$\operatorname{Tr}\sigma^3=\operatorname{Tr}X^*\sigma$），展开得
$$
F(X^{(0)})-E(X^{(0)})=b_0+\tfrac32\langle Z_0,L(Z_0)\rangle_C-\langle Z_0,Z_0\rangle_C+\operatorname{Tr}(C\circ Z_0)^3\ \ge\ \delta'^2\bigl[(\tfrac32\mu-1)\langle Y',Y'\rangle_C-O(e+\delta)\bigr]>0 .
$$
所以 $G(X^{(0)})\ge F/E>1$。

*（甲）。* 设对某个 $\Lambda$ 和所有足够小的 $t$ 有 $G(X^*+tww^{\!\top})\le1+\Lambda t$。固定小的 $\delta$， $X_{n,k}=Q^{n-k}(X^*+\delta\mu^{-n}ww^{\!\top})$。偏差 $Z$ 每拍满足 $Z'=L(Z)+(C\circ Z)^2$， $\lVert(C\circ Z)^2\rVert\le\text{常数}\cdot\lVert Z\rVert^2$，归纳得 $\lVert X_{n,k}-X^*\rVert\le c_0\delta\mu^{-k}$， $X_{n,0}=X^*+\delta\mu^{-n}L^n(ww^{\!\top})+O(\delta^2)$。取子列使每个 $k$ 的 $X_{n,k}$ 收敛，极限满足引理 4 的条件， $e=O(\delta)$，所以极限 $X^{(0)}$ 的 $G$ 大于一。可是 $G(X_{n,0})=G(X^*+\delta\mu^{-n}ww^{\!\top})^{2^n}\le(1+\Lambda\delta\mu^{-n})^{2^n}\to1$， $G$ 又连续。矛盾。

*（乙）。* 令 $\hat c=C\mathbf 1/\sqrt{\mathbf 1^{\!\top}C\mathbf 1}$（$X^*$ 只占一个主子块时， $\mathbf 1$ 换成这一块的示性向量，扩充仍对全部的槽半正定；这时大于 $2$ 的乘子也要取在这一块之内，因为 $v$ 要在 $X^*$ 的值域里，初态才半正定〔按复核改：补上后半句〕），在 $X^*$ 的槽上各元为正、不超过一， $C\succeq\hat c\hat c^{\!\top}$，所以 $C_{ik}=p\hat c_k$（$0<p\le1$）给出半正定的扩充。取 $a=1+\varepsilon^2$， $R=X^*$， $v_k=\varepsilon w_k/\hat c_k$，则第一拍后 $R_1=X^*+p^2\varepsilon^2ww^{\!\top}$。只要 $\lVert R_n-X^*\rVert\le1$、 $a_n\le2$，就有 $\lvert v_{n+1}\rvert\le\vartheta\lvert v_n\rvert$， $\vartheta=\text{常数}\cdot p$，从而 $\ln a_n\le2^n\cdot O(\varepsilon^2)$。取定 $\delta$， $N$ 是第一个使 $\delta'=p^2\varepsilon^2\mu^{N-1}\ge\delta/\mu$ 的拍。第 $n\ge1$ 拍添进 $R$ 的是 $u_nu_n^{\!\top}$， $u_n$ 的分量是 $C_{ik}v_k$，长度不超过 $p\vartheta^n\lvert v_0\rvert$；它们到第 $N$ 拍合计贡献 $\delta'\cdot O(\vartheta^2)$，所以 $R_N=X^*+\delta'(Y'+O(\vartheta^2)+o(1))+O(\delta^2)$。又 $2^N\varepsilon^2=O(\varepsilon^{2-2\ln2/\ln\mu})\to0$，所以 $\varepsilon\to0$ 时 $a_N\to1$、 $v_N\to0$。先取 $p$ 小（并且 $p^2n_0\le\tfrac14$），再取 $\delta$ 小，令 $\varepsilon\to0$ 取子列， $R_{N-k}$ 的极限满足引理 4 的条件，所以 $(a_N,v_N,R_N)\to(1,0,X^{(0)})$， $G(X^{(0)})>1$。从直和 $1\oplus X^{(0)}$ 出发，有限拍以后 $b=\max_kR_{kk}\ge4$ 而 $a=1$；由连续性， $\varepsilon$ 足够小时原来的轨道在某一拍有 $a/b\le\tfrac12$。此后 $a'\le a^2+p^2a\operatorname{Tr}R\le a^2+p^2n_0ab$， $b'\ge b^2$，所以 $a'/b'\le\tfrac34\,a/b$，槽 $i$ 的权重趋于零。∎ 〔推导〕

一致性检查：68 个精确的、 $1/C$ 条件负定的闭合帧，乘子都不超过 $2$（精确的半正定检验），阶段 N〔精确〕。两团各 40 个槽加槽 $i$（81 个槽）的例子， $a=1+2^{-1200}$，第 1178 拍以后 $a/G(R)\le0.0509$，阶段 L〔区间〕。

## 11. 没有解决的

1. **充要条件。** 第一步成立的 $C$ 已知包含定理 2、定理 3 的两族（和它们的极限），必要条件是所有闭合帧的乘子不超过 $2$。中间没有合上。
2. **三位逐位的中间范围**（三位相同时约 $0.1453<c<0.5307$）。没有证明，也没有反例。（M）的比值在 11 组三位参数上做了 32522 次局部极大化，上确界都是 $1.0000000000$；另有 103539 个闭合帧，乘子都不超过 $2.000000000$〔浮点，程序没有归档〕。这些数字的分量有限：每个闭合帧都使（M）取等（取 $A=Y=C\circ X^*$）〔推导〕，取等的点很多，直接极大化容易停在那里。第二位读者换了一种做法，让前几个特征值停在一附近，把下一个往上推：九组三位参数、 $14376$ 个起点，没有超过一的；同一程序在三个已知（M）不成立的 $C$ 上都找到超过一的比值， $1.0123$、 $1.0150$、 $1.0176$〔浮点，`m_probe.py`〕。（$*$）在 $c=(0.3,0.3,0.9)$、 $(0.1,0.3,0.6)$、 $(1,0.3,0.3)$ 处不成立〔精确，`revision_checks.py`，见证的矩阵由第二位读者找到〕，所以定理 3 的路走不到头，需要直接证（M）。〔按复核改：原来只有前两处，而且只是浮点；第二种搜索是新加的〕
3. **逐位去相干的门槛。** 第 7 节那张表两行之间没有判定。四位到六位的（M）浮点上没有超过一（七组参数，每组 114 到 1664 次局部极大化）；七位以上没有查。
4. **最好的倍数里的常数。** 指数 $\tfrac1{26}$ 已经定了（定理 8），常数没有定： $n$ 大时只证了 $\Lambda_*(n)/n^{1/26}$ 在 $0.386$ 与 $1$ 之间，它是否趋于一个常数也没有证。槽数少时差得更远：八个槽时可输的领先只知道不小于 $5\cdot10^{-11}$、不超过 $6.7\%$。
5. **少槽时的阶梯。** $N_4$、 $S_5$ 最少要多少个槽才会失效没有定出；第 8 节的反例里，团最小的分别有 $5.7\cdot10^{23}$ 和 $3.6\cdot10^{20}$ 个槽。靠后的级次早得多就失效：第 7 节 $52$ 个槽的例子里，两列从第 14 级起都失效。〔按复核改〕
6. 定理 7（乙）对奇异、并且不沿槽分块的闭合帧没有证。
7. **$X$ 只占其中两个槽， $w$ 还占着别的槽。** 其余各槽有三个以上时，这种情形的第一步没有证明，也没有反例。 $C\circ X$ 是对角矩阵时成立： $G\le\lambda_{\max}(C\circ\,\cdot\,)$ 给出 $G(X+ww^{\!\top})\le\lambda_{\max}(C\circ X)+\lambda_{\max}(C\circ ww^{\!\top})\le\max_jX_{jj}+\lvert w\rvert^2=G(X)+\lvert w\rvert^2$〔推导〕。其余的情形只有第二位读者的搜索，没有找到反例〔浮点，程序没有归档〕。〔按复核改：新加〕
8. **复厄米的态。** 定理 1、3 见第 6 节末，定理 2 见第 5 节，定理 5、8 见第 8 节注记二；本文的反例都是实的，也是复情形的反例。定理 6、7 的复版本没有逐条推过。〔按复核改：新加〕

## 12. 走不通的路

- *放大空间里的对称化。* 把 $C\circ X=\sum_\alpha D_\alpha XD_\alpha$ 写到放大的空间里，得到的仍是 $s(X)^2\le s(Q(X))$ 这类不等式；一般的 $C$ 下它是假的，否则引理 3 会推出第一步。
- *分类两值情形先走的几条。* （$*$）只管到类数少或 $c$ 大。为类数多、 $c$ 小的情形试过几条矩阵不等式，下面三条都不成立〔浮点〕； $P$ 是取分块对角部分， $I(H;N)=\langle H,\mathcal L_N^{-1}(H)\rangle$。（一） $S=\tfrac12(YP(Y)+P(Y)Y)$， $I(S;P(Y^2))+I(S;Y^2)\le2\lVert P(Y)\rVert^2$：类数趋于无穷的模型里，块的阶数为三就有反例。（二）把（M）拆成两类两类的比较：所需的符号下比值到 $1.40$。（三） $\lVert P(Y)\rVert^2\le\operatorname{Tr}\bigl((1-c)Y^{-2}+cP(Y^2)^{-1}\bigr)^{-1}$：比值到 $4.99$。定理 2 的证明绕开了它们。
- *引理 5（丙）的逐拍加倍。* 固定单位矢 $u$， $A=C\circ uu^{\!\top}$， $P'=C\circ P^2$。若 $(\operatorname{Tr}APAP)^2\le\operatorname{Tr}AP'AP'$ 恒成立，（丙）立刻得证；可是三个槽就有反例，比值 $1.0000463$，阶段 P〔精确〕。所以证明绕道（乙）和张量积。

## 13. 独立复核

作者之外有三方各用自己的程序核对过：第二位读者读第 0 至 7 节和第 9 至 12 节，另一位读者读第 8 节，主线复核只核两个反例。按意见修订时，新加和改动的句子又都重新推过或算过一遍，程序是 `revision_checks.py`，下表记作“修订时”。“重推”指从头推一遍。下表没有写到的数字，只有作者的程序核过。

| 内容 | 作者之外谁核过，用什么证据 | 程序 |
| --- | --- | --- |
| 定理 1 | 第二位读者重推；书里“每条轨道收敛到单独一个闭合帧”当作已知 | |
| 引理 1、2 | 第二位读者重推；随机的有理例〔精确〕 | `random_exact.py` |
| 引理 3、4，定理 7 | 第二位读者重推 | |
| 定理 2 的七步、欧氏表示、哪些 $C$ 在内 | 第二位读者重推；每一步随机的有理例〔精确〕 | `random_exact.py` |
| 第 5 节“这个条件有多紧”里的数字 | 第二位读者重算〔浮点〕 | `misc_numbers.py` |
| 定理 3、用得上的情形、推论 | 第二位读者重推；恒等式和（$*$）〔精确〕 | `random_exact.py` |
| 定理 4 | 第二位读者重推；证明里的估计沿三条长轨道，第 10 节 $81$ 个槽的一条〔区间〕 | `long_orbits.py` |
| 第一步的三槽反例， $51$ 个槽的差商， $23$ 位的例子 | 第二位读者〔区间〕 | `first_step.py`、`misc_numbers.py` |
| 八个槽、四个槽的反例 | 第二位读者：静态事实〔精确〕，轨道〔区间〕 | `cex.py` |
| 可输领先的表，十个槽数 | 第二位读者、另一位读者：静态事实〔精确〕，轨道〔区间〕 | `table_rows.py`、`losers_exact.py` |
| $52$ 个槽的例子 | 第二位读者、主线复核、修订时，都〔精确〕；主线复核用完整的 $52\times52$ 矩阵核了三拍 | `nice_exact.py`、`check52.py`、`revision_checks.py` |
| $28$、 $103$ 个槽的例子 | 第二位读者、修订时，都〔精确〕 | `nice_exact.py`、`revision_checks.py` |
| 三种保留率的八个槽 | 第二位读者、修订时：静态事实〔精确〕，轨道〔区间〕 | `nice8.py`、`revision_checks.py` |
| 领先 $2^{-200}$、 $2^{-80}$、 $2^{-53}$ | 第二位读者（程序没有归档）、修订时：静态事实〔精确〕，轨道〔区间〕 | `revision_checks.py` |
| 逐位去相干的表和渐近 | 第二位读者：表〔区间〕，渐近重推，“至少 $12$ 位”〔浮点〕 | `bits_table.py` |
| 引理 5、6，定理 5 肯定的一半，定理 8（甲） | 另一位读者重推；（8.3）和少槽的表第二行〔精确〕 | `small_table.py` |
| 定理 5 的两个反例 | 另一位读者两例〔精确〕，主线复核 $N_4$ 的一例〔精确〕 | `cloud_exact.py`、`check_n4.py` |
| 较小的两个团 | 另一位读者、修订时，都〔精确〕 | `smaller_clouds.py`、`revision_checks.py` |
| 定理 8（乙） | 另一位读者重推； $300$ 条轨道〔精确〕；倍数 $\tfrac32$ 到 $1000$ 的表和 $0.55\,n^{1/26}$〔区间〕 | `thm8b_exact.py`、`losers_exact.py` |
| 第 8 节注记一 | 另一位读者推导，八例〔区间〕；修订时重推，四例的各级〔精确〕 | `unify.py`、`revision_checks.py` |
| 复厄米的两处注记 | 第 6 节末由第二位读者推导，第 8 节注记二由另一位读者推导；修订时都重推，恒等式〔精确〕 | `revision_checks.py` |
| 定理 6 和类的三槽反例 | 第二位读者重推；反例〔精确〕 | `random_exact.py` |
| （$*$）在三位逐位的三处不成立 | 第二位读者（程序没有归档）、修订时，都〔精确〕 | `revision_checks.py` |
| 第 12 节“逐拍加倍”的三槽反例 | 另一位读者〔精确，程序没有归档〕 | |

**仍然只有一人核过的。**

- *只有作者：* 第 11 节的 $32522$ 次局部极大化、 $103539$ 个闭合帧和四到六位的搜索，第 12 节的比值 $1.40$ 与 $4.99$，都是〔浮点〕；`recheck.py` 里随机取样的各项。
- *只有第二位读者：* 四、五、六个槽可输领先的极大值（`lead2.c`；归档时改正了它的一处舍入毛病，见第 14 节），（M）换一种做法的搜索（`m_probe.py`）， $X$ 只占两个槽时第一步的搜索（没有归档），都是〔浮点〕。
- *只有另一位读者：* $0.58$ 到 $0.65$ 倍 $n^{1/26}G(R)$ 仍然输的六例〔区间，`losers_exact.py`〕，团的槽数约 $3.1\cdot10^{20}$ 与 $5.0\cdot10^{23}$〔浮点，没有归档〕。

**三方都没有核的。** 书里“每条轨道收敛到单独一个闭合帧”的证明，以及它引用的 Łojasiewicz 不等式的原文。这一条各处都当作书里已证来用。

## 14. 文件与重放

作者的程序是 [klein64-general-dephasing-criterion/recheck.py](klein64-general-dephasing-criterion/recheck.py)。读者、主线复核和修订时的程序在 [klein64-general-dephasing-criterion/review/](klein64-general-dephasing-criterion/review/)，只收第 13 节点名的和它们要导入的。下面的命令从实验仓根目录运行。程序都不读写文件，不联网，内存不超过 100 MB。

~~~sh
# 作者：全部阶段；只跑其中几个阶段时在后面写字母，例如 B C
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/recheck.py

# 主线复核
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/check52.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/check_n4.py

# 修订时；只跑其中几个部分时在后面写数字，例如 2 5
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/revision_checks.py

# 第二位读者
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/cex.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/first_step.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/table_rows.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/long_orbits.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/misc_numbers.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/bits_table.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/random_exact.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/nice8.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/nice_exact.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/m_probe.py 0
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/m_probe.py 1
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/m_probe.py 2
gcc -O2 experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/lead2.c -o /tmp/lead2 -lm
/tmp/lead2 2 1 150
/tmp/lead2 3 1 150
/tmp/lead2 4 1 150

# 归档时：改正前的 lead2.c 报出可输领先的两个五槽态，其实都是槽 1 赢
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/lead2_spurious.py

# 另一位读者
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/cloud_exact.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/smaller_clouds.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/thm8b_exact.py 300
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/small_table.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/losers_exact.py
python3 -B experiments/ch39-omega-research/replay/klein64-general-dephasing-criterion/review/unify.py
~~~

用时是在一台四核、同时有别的任务的机器上量的。重跑用的版本是 Python 3.13、python-flint 0.9.0、mpmath 1.3.0、numpy 2.5.3、scipy 1.18.1、sympy 1.14.0。

| 程序 | 核对什么 | 标准库以外的依赖 | 用时 |
| --- | --- | --- | --- |
| `recheck.py` | 阶段 A–P：定理 4 的例子（A–D），引理 1、2（E、F），定理 3（G），定理 2（H、I、L），定理 5（J、O），类与逐位（K、N），定理 8 与引理 5（M、P） | python-flint | 1.5 分钟 |
| `check52.py` | $52$ 个槽的例子 | 无 | 3 秒 |
| `check_n4.py` | $N_4$、 $S_5$ 同时失效的 $10^{25}$ 个槽的例子 | 无 | 1 秒内 |
| `revision_checks.py` | 修订时新加和改动的数字与恒等式，八个部分 | 无 | 1.5 分钟 |
| `cex.py` | 八个槽、四个槽的反例 | 无 | 1 秒 |
| `first_step.py` | 第一步的三槽反例；导入 `gbound.py`、`cex.py` | mpmath | 3 秒 |
| `table_rows.py` | 可输领先的表；导入 `reduced.py` | mpmath | 1 秒内 |
| `long_orbits.py` | 第 7、10 节的四条长轨道 | python-flint、mpmath | 20 秒 |
| `misc_numbers.py` | 第 5 节的数字， $51$ 个槽的差商， $23$ 位的例子 | mpmath | 5 分钟 |
| `bits_table.py` | 逐位去相干的表和渐近 | mpmath、numpy | 2 秒 |
| `random_exact.py` | 引理 1、2，定理 2、3，类的反例；导入 `reduced.py` | python-flint | 1 秒 |
| `nice8.py` | 三种保留率的八个槽；导入 `cex.py` | numpy | 1 秒 |
| `nice_exact.py` | $28$、 $52$、 $103$ 个槽；导入 `exact_orbit.py`、`reduced.py` | python-flint | 1 秒 |
| `m_probe.py` | （M）在三位逐位的搜索〔浮点〕；限时，起点数和对照里找到的比值随机器变化 | numpy、scipy | 每个 9 分钟 |
| `lead2.c` | 可输领先的极大值〔浮点〕；参数是团的槽数、种子、秒数 | C 编译器 | 每个 2.5 分钟 |
| `lead2_spurious.py` | 改正前的 `lead2.c` 报出可输领先的两个五槽态：领先取十六个值，都是槽 $1$ 过半〔区间〕 | python-flint | 2 秒 |
| `cloud_exact.py` | 定理 5 的两个反例 | 无 | 1 秒内 |
| `smaller_clouds.py` | 较小的两个团；导入 `cloud_exact.py` | 无 | 1 秒内 |
| `thm8b_exact.py` | 定理 8（乙）的各条界，参数是轨道数；导入 `cloud_exact.py` | 无 | 20 秒 |
| `small_table.py` | （8.3）和少槽的表第二行 | sympy、mpmath | 12 秒 |
| `losers_exact.py` | 第 8 节的倍数表， $0.55$ 倍和更高的倍数，少槽的表第一行；导入 `cloud_exact.py` | mpmath | 1 秒内 |
| `unify.py` | 注记一；导入 `cloud_exact.py`、`losers_exact.py` | 无 | 1 秒内 |

`recheck.py`、`check52.py`、`check_n4.py`、`revision_checks.py`、`random_exact.py`、`thm8b_exact.py`、`small_table.py`、`lead2_spurious.py` 的末行以 `RESULT:` 开头，写明是否全部通过；其余的程序把每一项的数字和结论打印出来。

**作者程序的改正。**〔按复核改〕 原稿的程序给矩阵乘缩放因子时，乘的是 $1/t$ 的中点，对数里加的却是 $\ln t$，相差的一次舍入没有计入误差界（函数 `bscale`、`lam_encl`；`rung_ball` 里原有的一处补偿随之删去）。现在两边用同一个数。阶段 C 的一个标签由 `n_1 + 1` 改成 `n_1 + 2`，与定理 4 的证明一致。改后完整重跑， $118$ 项检查全部通过，写进本文的数字不变。

**`lead2.c` 的改正。**〔归档时改〕 归档前重跑时发现，原来的 `lead2.c` 在 $v_2$ 不小的态上会报出假的可输领先。槽 $1$ 和槽 $2$ 每拍都得到同一项 $(pv_2)^2$， $v_2$ 是一的量级时它比领先大约二十个数量级；原程序把两个槽的权重分别迭代，领先就丢在舍入里。五个槽、种子 $3$ 时，它报的是 $2^{-74.2}$（$v_2=0.777$），不是 $2^{-79}$。取两组这样的参数（数字写在核对程序里），原程序报的可输领先是 $2^{-76}$ 与 $2^{-77}$；用区间算术重算，领先从 $10^{-40}$ 到 $10^{-2}$ 取十六个值，每一个都是槽 $1$ 过半，所以都是槽 $1$ 赢〔区间，`lead2_spurious.py`〕。现在的程序把两个槽的权重之差单独迭代， $\delta'=\delta\,(a_1+a_2)+m\,(w_{\mathcal B}^2-g^2y^2)$（$a_1$、 $a_2$ 是两个槽的权重， $w_{\mathcal B}=qv_{\mathcal B}$， $y$ 是槽 $2$ 与团的相干），在这两组参数上不再报出可输的领先；步长也改成扩展精度（原来是双精度的乘积再转成扩展精度）。改后种子 $1$ 的四条命令（四、五、六个槽与一百万个槽）末行都与改前逐字相同；五个槽种子 $1$、 $2$、 $3$ 的结果是 $2^{-78.992}$、 $2^{-78.990}$、 $2^{-78.991}$〔浮点〕，第 7 节引的三个数没有变。这个程序仍是限时的随机搜索，印出的是搜到的最大值，不保证是极大值。

**没有归档的程序。** 作者找反例、试不等式用的浮点程序，第 11、12 节的浮点统计来自它们；两位读者的浮点搜索，除了 `lead2.c` 和 `m_probe.py`。

**第 8 节换过的字母。**〔按复核改〕 程序的注释里还有旧字母或程序自己的记号，对照如下。

| 出处 | 旧 $\to$ 新 |
| --- | --- |
| 阶梯 | 级次 $m\to j$；槽的下标 $j,k\to k,l$ |
| 引理 5（甲） | 函数 $f\to\varphi$；拍数 $k\to j$ |
| 引理 5（乙） | 左边 $s\to\beta$； $y_k\to\chi_k$；单位矢 $b\to\psi$； $x\to\psi'$；高斯向量 $g\to\xi_0$；槽数 $n\to n_0$；张量幂的次数 $m\to M$ |
| 引理 5（丙）（丁） | $B\to K_\psi$； $\kappa\to\theta$； $K\to\Gamma$； $y\to\chi$； $\Delta_b\to\Delta_{(b)}$ |
| 引理 6 | $M\to P_1$； $W\to B$； $\Delta_b\to\Delta_{(b)}$ |
| 定理 5 的反例 | $\theta\sqrt c\to g$； $C_{1k}\to q$； $t\to N_0(R_{\mathcal B})$ |
| 定理 8（甲） | $F\to B_1$； $t\to\delta$； $\lambda\to\epsilon$； $B_k\to Be_k$ |
| 定理 8（乙） | $u\to e_{\mathcal B}$； $s\to\ell_C$； $\mathsf T\to\operatorname{Tr}R_{\mathcal B}$； $r\to\hat a$； $h\to\hat{\mathsf L}$； $x$、 $z$、 $\varsigma\to\zeta_2$、 $\zeta_{\mathcal B}$、 $\zeta_+$；拍的下标 $k\to j$ |

`recheck.py` 的阶段 O 里，`D_b`、`eta_b`、`W`、`M` 是现在的 $\Delta_{(b)}$、 $z_b$、 $B$、 $P_1$；阶段 P 里，`y`、`t`、（8.2）的 `N` 是现在的 $\chi$、 $\delta$、 $\nu$。`thm8b_exact.py` 里的 `s`、`u` 是现在的 $\ell_C$、 $e_{\mathcal B}$；`unify.py` 里的 `L_k` 是注记一的 $\mathsf L^{(0)}_j$，`s_4` 是 $R$ 单独走到第四拍时的 $\ell_C$。
