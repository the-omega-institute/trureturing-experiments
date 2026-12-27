# 四开关值是不是上确界：类 $\mathcal H$ 中恰好是，类 $\mathcal G$ 的上界降到 $0.04065$

本说明接续同目录的 `radial-cone-four-switch-family.md`（下称“四开关说明”），回答它第 13 节的三个问题：类 $\mathcal H$ 的上确界是否恰为四开关值；类 $\mathcal G$ 的上界 $\frac{407}{10000}$ 能否降低；类 $\mathcal H$ 之外还能排除哪些图。四开关说明里的 $q_*$ 在这里写作 $q_{\mathrm s}=0.0403288278\ldots$。

**结论。** 第 1 至 6 条都假设三张端点表精确成立。

1. 〔推导；有限项用精确算术核对〕每个端点至多接一条 $y>z$ 的边、其余的边都是同射线型 $(x,y,y)$ 时，$q<q_{\mathrm s}$。这一类的上确界恰是 $q_{\mathrm s}$，有限图取不到。
2. 〔推导；有限项用有理数精确核对〕近端点的边任取锥边、其余的边都是同射线型、每个近端点还可以接一条锥叶臂时，$q<\frac{813}{20000}=0.04065$。原来的界是 $0.0407$。
3. 〔推导；系数用整数精确核对〕在第 2 条的图里，若只有一个端点接两条以上 $y>z$ 的边，另两个端点除了与它相连的边以外各至多接一条，没有叶臂，则 $q<\frac{809}{20000}=0.04045$。
4. 〔推导；$27$ 项精确核对〕若隐藏点之间的边都是同射线型，并且有一个端点只接同射线型的边，则 $q\le\frac3{80}$。另两个端点接多少条 $y>z$ 的边都可以。
5. 〔推导〕把第 1 条的图里的边换成由锥边串并联成的两端网络，第 1 条仍成立，只要顶替同射线型边的网络合起来还是同射线型。这样的图可以有任意多条不碰端点的 $y>z$ 的边。
6. 〔推导〕所以读数高于 $q_{\mathrm s}$ 的图，把串并联网络化成单边以后，要么有一个端点接至少两条 $y>z$ 的边，要么有不碰端点的 $y>z$ 的边。若隐藏点之间的边都是同射线型，则三个端点都接 $y>z$ 的边，并且有一个至少接两条。
7. 〔浮点〕搜索仍没有找到读数高于 $q_{\mathrm s}$ 的图。类 $\mathcal G$ 的上确界可能就是 $q_{\mathrm s}$，没有证明。
8. 全部有限图的区间没有变，上确界仍在 $[q_{\mathrm s},\frac{91}{2000}]$ 中。

```
全部有限图                                                  q ≤ 91/2000    没有变
 ├─ 类 G：近端点的边任意，其余同射线型，可带叶臂            q < 0.04065    第 3 节
 │    ├─ 类 G1：一个端点任意多条 y>z 的边，另两个至多一条   q < 0.04045    第 4 节
 │    │    └─ 类 H：每个端点至多一条                        sup q = q_s    第 2 节
 │    └─ 有一个端点没有 y>z 的边（不带叶臂）                q ≤ 3/80       第 5 节
 └─ 类 H 的边换成串并联网络，可含不碰端点的 y>z 的边        q < q_s        第 6 节
```

## 1. 记号

沿用四开关说明的记号。十二条射线分三个陪集，边权 $(x,y,z)$ 依次用于同射线、异陪集、同陪集异射线，$x\ge y\ge z\ge0$、$x+z\ge2y$，没有外场。对一对端点，$\Lambda=s_0-\frac13s_2$，$M=\frac12(3(s_0+s_2)-1)$。三张表即每对端点 $\Lambda=\frac1{25}$、$M=\frac1{100}$。$q$ 是三端同陪集且两两异射线的概率。

$p_*=0.32502765798\ldots$ 是 $288t^3-2255t^2+7625t-2250$ 唯一的实根，

$$
q_{\mathrm s}=\frac{91932}{554415625}\,p_*^2-\frac{141839}{106447800}\,p_*+\frac{14457173}{354826000}=0.040328827841588139008\ldots
$$

它是四开关说明结论 1 中三次方程的根〔精确〕。

**图类。** 形如 $(x,y,y)$ 的边叫作同射线型。

- $\mathcal H$：至多三条边不是同射线型，而且它们可以分给不同的端点，每条都接在分到的端点上；它们可以连着两个端点。
- $\mathcal G_0$：两个非端点之间的边都是同射线型，碰端点的边任取锥边。
- $\mathcal G$：把 $\mathcal G_0$ 中一张图的三个端点改称近端点，各接一条锥叶臂，以三个叶子为新端点。叶臂可以取 $(1,0,0)$，所以 $\mathcal H\subset\mathcal G_0\subset\mathcal G$。

**三种核与宿点。** $\mathsf I=(1,0,0)$，$\mathsf J=(1,1,1)$，$\mathsf K=(2,1,0)$，下标是它所在的一对点。每条锥边是它们的非负组合：$(x,y,z)=(x+z-2y)\mathsf I+z\mathsf J+(y-z)\mathsf K$。逐点乘幂是 $\mathsf K^n=\mathsf K+(2^n-2)\mathsf I$，$n\ge1$。四开关说明 9.1 把端点 $t$ 的一条 $y>z$ 的边换成一个宿点 $g$：$g$ 经一条 $\mathsf K$ 边连 $t$，经一条同射线型的边连原来的另一端，$t$ 与原来的另一端之间再加一条同射线型的边。$z=0$ 时 $g$ 与另一端并成一点。

## 2. 类 $\mathcal H$ 的上确界恰是 $q_{\mathrm s}$

**定理 1。** 〔推导；三次型的系数由 `radial-cone-class-h-exact-certificate.py` 在 $\mathbb Q(p_*)$ 中精确核对，符号用球算术判定〕$\mathcal H$ 中的有限图若三张表精确成立，则 $q<q_{\mathrm s}$。

四开关说明的命题 13 给出 $\mathcal H$ 中三张表精确成立、读数任意接近 $q_{\mathrm s}$ 的图。所以

$$
\sup_{\mathcal H}q=q_{\mathrm s},
$$

上确界不被任何有限图取到。

**定理 2（三张表只近似成立）。** 〔推导，两个常数由同一程序严格核对〕对 $\mathcal H$ 中任何有限图，不要求三张表成立，

$$
q\le q_{\mathrm s}+500\sum_{\{t,s\}}\Bigl\lvert\Lambda_{ts}-\frac1{25}\Bigr\rvert+350\sum_{\{t,s\}}\Bigl\lvert M_{ts}-\frac1{100}\Bigr\rvert .
$$

所以 $\mathcal H$ 中一列图的三张表若趋于目标，读数的上极限不超过 $q_{\mathrm s}$。

### 2.1 已有的部分

四开关说明 10.1 把 $\mathcal H$ 中的图化成六个标记点：端点 $a,b,c$，宿点 $x,y,z$。$ax$、$by$、$cz$ 是 $\mathsf K=(2,1,0)$ 边，其余的边都是 $1+w\mathsf I$，$w\ge0$，$w=\infty$ 表示两端并成一点。展开以后，开边集把六个标记点连成 $203$ 种划分之一。记 $p(P)\ge0$ 为划分 $P$ 的权，$m_P>0$ 为 $Z$ 中 $p(P)$ 的系数，$w_P=m_Pp(P)$，并归一成 $\sum_Pw_P=1$。$P$ 自己的读数与两个数记作 $q_P$、$\Lambda_{ts,P}$、$M_{ts,P}$，它们是固定的有理数，而

$$
q=\sum_Pq_Pw_P,\qquad \Lambda_{ts}=\sum_P\Lambda_{ts,P}w_P,\qquad M_{ts}=\sum_PM_{ts,P}w_P .
$$

四开关说明的引理 12：任取标记点的划分 $R$，把 $R$ 的每块并成一点，在所得图的随机簇测度下

- `pos`：$\{i\sim j\}$ 与 $\{k\sim l\}$ 正相关；
- `neg`：给定 $i\not\sim k$，$\{i\sim j\}$ 与 $\{k\sim l\}$ 负相关；
- `self`：给定 $i\not\sim k$，$\{i\sim j\}$ 与 $\{i\sim l\}$ 正相关。

划分 $P$ 在这个测度下的权正比于 $p(P)\,12^{\lvert P\vee R\rvert}$，所以每条不等式都是 $w$ 的一个二次型 $B(w)\ge0$。

### 2.2 证书的形状

四开关说明用的是二次证书：$\ell(w)(\bar q-q)$ 加上三张表的倍数，等于系数全为正的二次型加上 $\sum\mu_iB_i$。这种证书在 $\bar q=q_{\mathrm s}$ 时不存在〔浮点〕，门槛约高出 $1.7\times10^{-7}$。这里再乘一个线性因子，改用三次型。

把 $203$ 个划分分成三组，$L_g(w)$ 是第 $g$ 组的 $w_P$ 之和：

- $L_1$：`abcxyz`、`abxyz|c`、`axyz|b|c`、`a|bxz|c|y` 与它们在三个端点的置换下的像，共 $10$ 个；
- $L_2$：`a|b|c|xyz`；
- $L_3$：`a|b|c|x|y|z` 与其余全部，共 $192$ 个。

所以 $L_1+L_2+L_3=1$。对 $g=1,2,3$ 取线性函数 $\ell_g$、$\beta_{g,ts}$、$\gamma_{g,ts}$ 与若干条不等式的乘子 $\mu_{g,i}>0$，令

$$
Q_g(w)=\ell_g(w)\sum_P(q_{\mathrm s}-q_P)w_P+\sum_{\{t,s\}}\Bigl[\beta_{g,ts}(w)\sum_P\bigl(\Lambda_{ts,P}-\tfrac1{25}\bigr)w_P+\gamma_{g,ts}(w)\sum_P\bigl(M_{ts,P}-\tfrac1{100}\bigr)w_P\Bigr]-\sum_i\mu_{g,i}\sum_\sigma B_i^\sigma(w),
$$

$\sigma$ 取遍三个端点的六个置换，宿点随端点一起换。再令

$$
\Phi(w)=L_1Q_1+L_2Q_2+L_3Q_3 .
$$

数据在 `radial-cone-class-h-exact-certificate.json`。三组依次用 $3$、$11$、$14$ 条不等式，合计 $28$ 条，都属于 `pos` 与 `neg` 两族。

**哪些系数为零，哪些为正。** 称下面 $12$ 个划分为支撑：`a|b|c|x|y|z`（记 $U$）、`a|b|c|xyz`（$S$）、`a|bxz|c|y` 的 $3$ 个像（$A$）、`axyz|b|c` 的 $3$ 个像（$B$）、`abxyz|c` 的 $3$ 个像（$W$）、`abcxyz`（$V$）。四开关族的极限律恰好只用这 $12$ 个：$U$、$S$、$A$、$B$ 之外，两个端点开关同时打开给 $W$，三个给 $V$。在这个极限律上 $q=q_{\mathrm s}$，三张表成立，所以 $\Phi$ 与每个 $B_i$ 的贡献之和为零；证书必须在支撑上处处取等。

程序核对〔精确〕：

1. 只含支撑变量的三次单项式有 $102$ 个轨道，$\Phi$ 在每一个上的系数都恰为零。
2. 其余每个三次单项式的系数都为正。设 $s,s'$ 在支撑上，$k,k',k''$ 不在支撑上。
   - $w_sw_{s'}w_k$：$2793$ 个轨道，逐个核对。
   - $w_sw_kw_{k'}$ 的系数是 $Q_{g(s)}[k,k']+Q_3[s,k]+Q_3[s,k']$（$k=k'$ 时是 $Q_{g(s)}[k,k]+Q_3[s,k]$），$w_kw_{k'}w_{k''}$ 的系数是若干 $Q_3[\cdot,\cdot]$ 之和，因为不在支撑上的 $k$ 都属于 $L_3$。所以只要 $Q_g[k,k']>0$（$g=1,2,3$，共 $9795$ 个）与 $Q_3[s,k]>0$（$462$ 个）。
3. 全部 $\mu_{g,i}>0$；$\ell_g$ 的系数都不小于零；$P$ 属于第 $g$ 组时 $\ell_{g}$ 在 $P$ 处的系数严格为正。

$60$ 个乘子由 $60$ 个支撑单项式的系数为零这一线性方程组在 $\mathbb Q(p_*)$ 中解出，其余是有限小数；方程组可逆，所以没有舍入。

### 2.3 定理 1 的证明

先证 $q\le q_{\mathrm s}$。由定义，

$$
\sum_gL_g\ell_g\,(q_{\mathrm s}-q)+\sum_{\{t,s\}}\Bigl[\sum_gL_g\beta_{g,ts}\bigl(\Lambda_{ts}-\tfrac1{25}\bigr)+\sum_gL_g\gamma_{g,ts}\bigl(M_{ts}-\tfrac1{100}\bigr)\Bigr]=\Phi(w)+\sum_gL_g\sum_i\mu_{g,i}\sum_\sigma B_i^\sigma(w)\ge0 .\tag{1}
$$

三张表成立时方括号为零。$\ell_g\ge0$，而 $P$ 所在的组 $g(P)$ 满足 $\ell_{g(P)}(P)>0$，所以 $\sum_gL_g\ell_g\ge\sum_P\ell_{g(P)}(P)\,w_P^2>0$。于是 $q\le q_{\mathrm s}$。

再证不能取等。设 $q=q_{\mathrm s}$，则 (1) 的右边为零，特别地 $\Phi(w)=0$。$\Phi$ 的系数都非负，而不在支撑上的 $k$ 的 $w_k^3$ 系数是 $Q_3[k,k]>0$，所以 $w_k=0$：图里只出现支撑上的 $12$ 个划分。支撑上的划分的块数是 $6$（只有 $U$）、$4$、$3$、$2$、$1$，没有 $5$〔精确〕。

先把权为无穷的边两端并成一点。

*情形一：并掉以后六个标记点两两不同。* 关掉全部边得到 $U$。若某个开边集给出的划分不是 $U$，从它开始逐条关边，直到全部关掉。关一条边至多把一个簇分成两个，标记点的块数每次至多加一，从不超过 $4$ 增到 $6$ 途中必经过 $5$。每个开边集的权都为正，所以块数为 $5$ 的划分有正权，矛盾。若只出现 $U$，则 $\Lambda_{ts}=0\ne\frac1{25}$，矛盾。

*情形二：并掉以后有标记点重合。* 关掉其余全部的边得到的划分记作 $R$，$R\ne U$。它有正权，所以 $R$ 在支撑上；其余出现的划分都比 $R$ 粗。

- $R=S$。支撑上比 $S$ 粗的划分是 $S$、$B$、$W$、$V$，它们的三个 $\Lambda_{ts,P}$ 都不小于 $\frac1{25}$，三个同时等于 $\frac1{25}$ 的只有 $S$〔精确〕。三张表要求平均值都等于 $\frac1{25}$，所以只出现 $S$。但 $M_{ts,S}=\frac1{25}\ne\frac1{100}$，矛盾。
- $R$ 是 $A$、$B$、$W$、$V$ 之一。这时有一对端点，它的 $\Lambda_{ts,P}$ 在支撑上每个等于 $R$ 或比 $R$ 粗的划分处都不小于 $\frac15$〔精确〕，平均值不会是 $\frac1{25}$，矛盾。

所以 $q<q_{\mathrm s}$。$\square$

### 2.4 定理 2 的证明

令 $\mathcal L=\sum_gL_g\ell_g$，$\mathcal B_{ts}=\sum_gL_g\beta_{g,ts}$，$\mathcal C_{ts}=\sum_gL_g\gamma_{g,ts}$，它们都是 $w$ 的二次型。由 (1)，

$$
\mathcal L\,(q-q_{\mathrm s})\le\sum_{\{t,s\}}\Bigl[\lvert\mathcal B_{ts}\rvert\,\bigl\lvert\Lambda_{ts}-\tfrac1{25}\bigr\rvert+\lvert\mathcal C_{ts}\rvert\,\bigl\lvert M_{ts}-\tfrac1{100}\bigr\rvert\Bigr].
$$

只需 $w\ge0$ 时 $500\,\mathcal L\pm\mathcal B_{ts}\ge0$、$350\,\mathcal L\pm\mathcal C_{ts}\ge0$。由对称性取 $\{t,s\}=\{a,b\}$。程序对四个对称矩阵各给出一个正向量 $v$，并用球算术核对：每一行的对角元乘 $v_i$，大于这一行其余负元的绝对值乘 $v_j$ 之和。把矩阵写成“对角元与负元”加“其余的正元”，前一部分经对角缩放后严格对角占优，所以正定；后一部分逐项非负。因此二次型在 $w\ge0$ 上为正。$\square$

两个常数没有取到最好。第二位读者用球算术核对，同一判据在 $391$ 与 $274$ 处也通过；只看划分 `abz|cxy` 一处，比值就是 $390.360\ldots$ 与 $273.198\ldots$，所以对这份证书不能再小。第二份核对程序打印的 $444.8$ 与 $314.5$ 是它的迭代判据通过的常数，不是最小值：那里的幂迭代不收敛时判为不通过。

### 2.5 核对

- `python3 radial-cone-class-h-exact-certificate.py`（python-flint，约 $5$ 秒）。逐项核对 2.2 至 2.4 的有限项：$\mathbb Q(p_*)$ 中的精确算术判零，$400$ 位球算术判号。四次改坏对照都以 `RESULT: FAILED`、退出码 $1$ 结束：`--break=qbar` 把 $q_{\mathrm s}$ 减去 $10^{-12}$；`--break=sign` 把一条不等式反号；`--break=mult` 把解出的一个乘子乘以 $1+10^{-12}$；`--break=table` 把目标 $\frac1{25}$ 加上 $10^{-9}$。
- `python3 radial-cone-class-h-exact-second-check.py`（只用 numpy 与标准库，约 $30$ 秒）。另行写出，不与上一份共用代码。A：不用对称性，双精度算出全部 $203^3$ 个有序三次系数，支撑上的 $1728$ 个都是舍入误差，其余 $8363699$ 个为正，最小 $6.475\times10^{-6}$（这是把一个有序三元组的三种放法相加后的数；按单项式的真实系数，最小是 $4.63\times10^{-6}$，在立方项 `(ax|by|cz)³` 处）。B：模三个 $2^{61}$ 附近的素数解出 $60$ 个乘子，再核对 $364$ 个支撑单项式的系数都为零。C：$60$ 张随机的 $\mathcal H$ 类图，由边权直接对射线求和得到律，核对划分展开、$10080$ 个不等式的值与恒等式 (1)。三次改坏对照 `--break=ineq`、`--break=cert`、`--break=root` 都以 `RESULT: FAILED`、退出码 $1$ 结束。

## 3. 类 $\mathcal G$：$q<0.04065$

**定理 3。** 〔推导；有限项由 `radial-cone-same-ray-core-stepwise-bound.py` 用有理数精确核对；引用标准的 FKG 不等式〕$\mathcal G$ 中的图若三张端点表精确成立，则

$$
q<\frac{813}{20000}=0.04065 .
$$

六个表值各偏离目标至多 $10^{-7}$ 时，结论不变。

四开关说明的证明只问一个开边集里有没有链。这里再问两件事：链的每条臂是紧是松，一共有几个链带紧臂。这样就能用两条概率不等式：两个端点的星不会互相排斥；拿掉一个链以后，剩下的部分不会更容易出现紧臂。八个线性不等式轮流夹紧两个概率，最后得出矛盾。$L$ 与 $A_t$ 的定义在 3.2。

```
第 1 至 3 步   三条叶臂都有 1−i_t < 0.06
     │
第 4 步        P(L) < 0.49
     │ 引理 6 (2)，l = 0.49
第 5 步        P(A_t) > 0.083，t = a, b, c
     │ 引理 6 (1)，x = 0.083；引理 6 (2)，l = 0.49
第 6 步        P(L) < 0.315
     │ 引理 6 (1)，x = 0.083；引理 6 (2)，l = 0.315
第 7 步        P(A_t) > 0.1053，t = a, b, c
     │ 引理 6 (1)，x = 0.1053；引理 6 (2)，l = 0.315
第 8 步        矛盾
```

### 3.1 钉住端点

按四开关说明 9.1 换成宿点以后，只剩两种边：权为 $1+w\mathsf I$ 的同射线型边，与从近端点出发的 $\mathsf K$ 边。权为无穷的边已经并点，权为零的边已经删去。$\mathsf K$ 边的另一端可以是宿点，也可以是与宿点并在一起的任何点，包括另一个近端点；两端都是近端点时，算在其中一个名下。

给全部 $\mathsf K$ 边排定一个次序。对顶点集 $X$，$H_t(X)$ 是从 $t$ 出发、另一端在 $X$ 里的 $\mathsf K$ 边的集合。$t\in X$ 或 $H_t(X)\ne\varnothing$ 时，说 $X$ 碰第 $t$ 组。

把三个近端点钉在同一条射线 $o$ 上。这时一条 $\mathsf K$ 边只是它另一端的射线 $s$ 的函数，$\mathsf K(o,s)=\mathsf L(s)+\mathsf I(s)$：$\mathsf I(s)$ 只在 $s=o$ 处为 $1$，$\mathsf L(s)$ 在 $s=o$ 与八条异陪集射线上为 $1$，其余为 $0$。一个构形是 $(\omega,\sigma)$：$\omega$ 是打开的同射线型边，$\sigma$ 是取了 $\mathsf I$ 那一项的 $\mathsf K$ 边，称它们是亮的。$\omega$ 的连通分支叫簇。簇 $X$ 含近端点，或者有亮的 $\mathsf K$ 边进入 $X$ 时，它的射线只能是 $o$，说 $X$ 被钉住。对簇的射线求和，构形的权是

$$
\psi(\omega,\sigma)=\prod_{e\in\omega}w_e\ \prod_X\kappa(X),\qquad
\kappa(X)=\begin{cases}1,&X\text{ 被钉住};\\ 9,&X\text{ 没被钉住，但有 }\mathsf K\text{ 边进入};\\ 12,&\text{其余}.\end{cases}
$$

$\mathbb P$、$\mathbb E$ 是 $\psi$ 归一化以后的概率与期望。

**引理 4。** $\psi$ 满足 FKG 格条件。所以两个增事件正相关；在一个减事件的条件下，增事件的概率不增。

*证明。* 打开一条两端在不同簇里的边 $e$，权除 $w_e$ 以外还乘以 $\kappa(X\cup Y)/\kappa(X)\kappa(Y)$。两簇都被钉住时它是 $1$。至少一簇既不含近端点、也没有 $\mathsf K$ 边进入时，它是 $\frac1{12}$。其余情形是 $\frac19$。两端已在同一簇时只乘 $w_e$。点亮一条 $\mathsf K$ 边，在它进入的簇已被钉住时乘以 $1$，否则乘以 $\frac19$。先打开别的边，或先点亮别的 $\mathsf K$ 边，簇只会变大，“有 $\mathsf K$ 边进入”与“被钉住”只会由否变是，所以这些因子只增不减。$\psi$ 处处为正，两个坐标的情形足以推出格条件。$\square$

至少碰两个组的簇叫作链。链 $X$ 碰第 $t$ 组时，它的第 $t$ 条臂分两种：$t\in X$，或者 $H_t(X)$ 里除次序最前的一条以外还有亮的，就说这条臂是紧的；否则是松的。

设链 $X$ 的臂型为 $v\in\{0,1,2\}^3$，$0$ 表示不碰，$1$ 表示松，$2$ 表示紧。令 $\theta_0=1$、$\theta_1=\mathsf K$、$\theta_2=\mathsf I$，

$$
k_v(r_a,r_b,r_c)=\sum_s\prod_t\theta_{v_t}(r_t,s),\qquad \hat k_v=\frac{k_v}{k_v(o,o,o)} .
$$

**引理 5。** 三个近端点的联合律正比于 $\sum_{(\omega,\sigma)}\psi(\omega,\sigma)\,\hat V_{\omega,\sigma}$，其中 $\hat V_{\omega,\sigma}=\prod_{\text{链 }X}\hat k_{v(X)}$。

*证明。* 固定 $\omega$，各簇分开求和。设 $n_t=\lvert H_t(X)\rvert$。$t\in X$ 时第 $t$ 组给出 $\mathsf I\,\mathsf K^{n_t}=2^{n_t}\mathsf I$；$t\notin X$ 而 $n_t\ge1$ 时给出 $\mathsf K^{n_t}=\mathsf K+(2^{n_t}-2)\mathsf I$。所以 $X$ 的因子是各 $k_v$ 的非负组合，紧臂的系数是 $2^{n_t}$ 或 $2^{n_t}-2$，松臂的系数是 $1$。

再数 $\sigma$。松臂对应 $H_t(X)$ 里至多只有最前的一条亮，有两种取法。紧臂在 $t\in X$ 时有 $2^{n_t}$ 种，在 $t\notin X$ 时有 $2^{n_t}-2$ 种。$m$ 条臂全松时，$\kappa(X)$ 对这些取法求和得 $9+(2^m-1)=2^m+8=k_v(o,o,o)$。至少一条臂紧、有 $m_1$ 条松臂时，每种取法 $X$ 都被钉住，合计是紧臂的系数之积乘以 $2^{m_1}=k_v(o,o,o)$。两边一致。至多碰一个组的簇只给出常数 $12$、$2^n+8$ 或 $2^n$，也一致。$\square$

### 3.2 两条概率不等式

记以下事件。

- $L$：有一个链带紧臂。
- $A_t$：有一个链碰三个组，它的第 $t$ 条臂是紧的。$B_t$ 是另外两个 $A$ 的并。
- 对一对近端点 $p$，$K_p$：有一个链恰碰 $p$ 的两个组，一条臂紧，一条臂松。

再记 $n$ 为带紧臂的链的个数。链变大时，$H_t(X)$ 里原来不是最前的亮边仍然不是最前的，所以紧臂仍然是紧的。于是 $L$、$A_t$、$B_t$ 都是增事件。

**引理 6。**

1. $\mathbb P(A_t\cap B_t)\ge\mathbb P(A_t)\,\mathbb P(B_t)$。
2. $(1-\mathbb P(L))\,\mathbb P(K_p,\,n\ge2)\le\mathbb P(L)\,\mathbb P(K_p,\,n=1)$。

*证明。* 第 1 条是引理 4。证第 2 条。设 $N_p$ 是 $K_p$ 里那种链的个数。固定一个顶点集 $X$、它内部的开边与进入它的亮边，考虑“$X$ 恰是一个簇，而且是这样的链”。在这个条件下，$X$ 以外的部分服从 $\psi$ 在“碰到 $X$ 的边全关、进入 $X$ 的 $\mathsf K$ 边全不亮”之下的条件律，因为权分成内外两部分的乘积。这是减事件。$n\ge2$ 就是 $X$ 以外还有带紧臂的链。这个事件含在 $L$ 里，由引理 4，它的条件概率不超过 $\mathbb P(L)$。对 $X$ 求和，$\mathbb E[N_p;n\ge2]\le\mathbb P(L)\,\mathbb E[N_p]$，移项得

$$
(1-\mathbb P(L))\,\mathbb E[N_p;n\ge2]\le\mathbb P(L)\,\mathbb E[N_p;n=1].
$$

$n=1$ 时 $N_p\le1$，$n\ge2$ 时 $\mathbf 1[N_p\ge1]\le N_p$，所以可以把 $N_p$ 换成 $K_p$ 的指示函数。$\square$

令

$$
h_p(l)=(1-l)\,\mathbf 1[K_p,n\ge2]-l\,\mathbf 1[K_p,n=1],\qquad j_t(x)=\mathbf 1[A_t\cap B_t]-x\,\mathbf 1[B_t].
$$

由引理 6，$\mathbb P(L)\le l$ 时 $\mathbb E\,h_p(l)\le0$；$\mathbb P(A_t)\ge x$ 时 $\mathbb E\,j_t(x)\ge0$。

### 3.3 只有有限个律要看

链的个数没有上限，但 $\hat V$ 总是有限个函数的凸组合。两端函数写成在同射线、异陪集、同陪集异射线处的三个值：

$$
\mathsf Q=(1,\tfrac23,\tfrac23),\quad \mathsf Q^2=(1,\tfrac49,\tfrac49),\quad \hat{\mathsf K}=(1,\tfrac12,0),\quad \hat{\mathsf K}^2=(1,\tfrac14,0),\quad \mathsf I=(1,0,0).
$$

三端函数 $\hat F=F/16$，$F$ 见四开关说明 9.3。$V$ 是三端同射线的指示函数。各种链的 $\hat k_v$ 如下。

| 碰的组 | 臂 | $\hat k_v$ |
| --- | --- | --- |
| $t,s$ | 都松 | $\mathsf Q_{ts}$ |
| $t,s$ | 一紧一松 | $\hat{\mathsf K}_{ts}$ |
| $t,s$ | 都紧 | $\mathsf I_{ts}$ |
| 三组 | 都松 | $\hat F$ |
| 三组 | 只有 $t$ 紧 | $\hat{\mathsf K}_{ts}\hat{\mathsf K}_{tu}$ |
| 三组 | $t,s$ 紧，$u$ 松 | $\mathsf I_{ts}\hat{\mathsf K}_{tu}$ |
| 三组 | 都紧 | $V$ |

乘积满足下面的凸组合关系，每条都可以在三个或十二个类上直接验证：

$$
\begin{gathered}
\mathsf Q\,\mathsf Q^2=\tfrac23\mathsf Q^2+\tfrac13\mathsf I,\quad
\mathsf Q^2\mathsf Q^2=\tfrac49\mathsf Q^2+\tfrac59\mathsf I,\quad
\mathsf Q\,\hat{\mathsf K}=\tfrac23\hat{\mathsf K}+\tfrac13\mathsf I,\quad
\mathsf Q^2\hat{\mathsf K}=\tfrac49\hat{\mathsf K}+\tfrac59\mathsf I,\\
\mathsf Q\,\hat{\mathsf K}^2=\tfrac23\hat{\mathsf K}^2+\tfrac13\mathsf I,\quad
\mathsf Q^2\hat{\mathsf K}^2=\tfrac49\hat{\mathsf K}^2+\tfrac59\mathsf I,\quad
\hat{\mathsf K}\,\hat{\mathsf K}^2=\tfrac12\hat{\mathsf K}^2+\tfrac12\mathsf I,\quad
\hat{\mathsf K}^2\hat{\mathsf K}^2=\tfrac14\hat{\mathsf K}^2+\tfrac34\mathsf I,\\
\hat F^3=\tfrac38\hat F^2+\tfrac58R,\qquad R\hat F=\tfrac12R+\tfrac12N,\qquad N\hat F=\tfrac58N+\tfrac38V,
\end{gathered}
$$

其中 $R=\frac1{20}\mathbf 1[\text{三端同陪集}]+\frac5{32}D+\frac{19}{20}V$，$N=\frac5{128}D+V$，$D$ 是“恰有两端同射线，第三端异陪集”的指示函数。乘积里有一个 $\mathsf I_{ts}$ 时，$t,s$ 同射线，另两对上的函数合成一对；有两个时就是 $V$。

把链一个一个乘上去，用这些关系拆开，得到 $701$ 个函数。拆开不改变 $A_a,A_b,A_c$、三个 $K_p$ 与 $\min(n,2)$ 这些标记。从空构形出发，标记与函数的组合一共 $2931$ 种。程序逐层扩充到不再增加为止，并核对每个函数乘以 $20$ 种 $\hat k_v$ 的每一种，都等于清单里函数的凸组合，共 $14020$ 个乘积〔精确〕。

### 3.4 叶臂

归一化的叶臂是 $i_t\mathsf I+\frac{j_t}{12}\mathsf J+\frac{k_t}{10}\mathsf K$，系数非负，$i_t+j_t+k_t=1$。取三个叶子射线的函数 $\Lambda^\circ_p=\lambda_p-\frac1{25}$、$M^\circ_p=\mu_p-\frac1{100}$，$\lambda=(1,0,-\frac13)$、$\mu=(1,-\frac12,1)$ 依次是同射线、异陪集、同陪集异射线处的值。再取

$$
e=\frac1{24}-\frac1{20000}-\frac{17}{200}\bar\lambda+\frac{73}{300}\bar\mu-\mathbf 1[\text{三端同陪集且两两异射线}],
$$

$\bar\lambda$、$\bar\mu$ 是 $\lambda_p$、$\mu_p$ 对三对端点的平均。它比四开关说明 9.3 的函数少 $\frac1{20000}$。

对一个构形，用 $\langle f\rangle$ 记“近端点的权为 $\hat V$，再各经一条叶臂”时 $f$ 的和。三张表精确成立就是 $\mathbb E\langle\Lambda^\circ_p\rangle=\mathbb E\langle M^\circ_p\rangle=0$。这时

$$
\mathbb E\langle e\rangle=\Bigl(\frac{407}{10000}-\frac1{20000}-q\Bigr)\,\mathbb E\langle1\rangle .
$$

### 3.5 八步

设三张表精确成立而 $q\ge0.04065$，求矛盾。这时 $\mathbb E\langle e\rangle\le0$。给三个端点换名，使 $1-i_c$ 最大。简记

$$
T[\beta,\beta';\gamma,\gamma']=\beta\langle\Lambda^\circ_{ab}\rangle+\beta'\langle\Lambda^\circ_{ac}+\Lambda^\circ_{bc}\rangle+\gamma\langle M^\circ_{ab}\rangle+\gamma'\langle M^\circ_{ac}+M^\circ_{bc}\rangle ,
$$

它的期望为零。下面八个式子在每个构形、在所给范围里的每组叶臂上都为正。

| 步 | $1-i$ 的范围 | 恒正的式子 | 最小值 |
| --- | --- | --- | ---: |
| 1 | $c$ 在 $[0.95,1]$，其余在 $[0,1]$ | $\langle e\rangle+T[0.040702,-0.033509;-0.051813,0.06538]$ | $2.5\times10^{-3}$ |
| 2 | $c$ 在 $[0.8,0.95]$，其余在 $[0,0.95]$ | $\langle e\rangle+T[-0.041023,0.017221;-0.013683,0.017355]$ | $5.0\times10^{-3}$ |
| 3 | $c$ 在 $[0.06,0.8]$，其余在 $[0,0.8]$ | $\langle e\rangle+T[0.056938,-0.027654;0.038861,-0.025921]$ | $2.5\times10^{-2}$ |
| 4 | 都在 $[0,0.06]$ | $0.49-\mathbf 1[L]+0.288775\langle e\rangle+T[0.004005,0.004005;-0.007078,-0.007078]$ | $1.4\times10^{-3}$ |
| 5 | 同上 | $\mathbf 1[A_c]-0.083+0.262353\langle e\rangle+T[0.004627,-0.003599;-0.004252,0.004198]+0.980392\,(h_{ac}+h_{bc})(0.49)$ | $3.4\times10^{-4}$ |
| 6 | 同上 | $0.315-\mathbf 1[L]+0.625654\langle e\rangle+T[0.00233,0.00233;-0.004305,-0.004305]+1.147189\sum_ph_p(0.49)-0.111522\sum_tj_t(0.083)$ | $8.7\times10^{-4}$ |
| 7 | 同上 | $\mathbf 1[A_c]-0.1053+0.151681\langle e\rangle+T[0.004738,-0.003846;-0.00301,0.003978]+0.733832\,(h_{ac}+h_{bc})(0.315)-1.055\,j_c(0.083)-0.032224\,(j_a+j_b)(0.083)$ | $2.3\times10^{-4}$ |
| 8 | 同上 | $\langle e\rangle+T[-0.000558,-0.000558;0.000559,0.000559]+0.622466\sum_ph_p(0.315)-0.637099\sum_tj_t(0.1053)$ | $1.9\times10^{-4}$ |

逐行取期望。$\langle e\rangle$ 的期望不超过零，$T$ 的期望为零；用到的 $h$ 期望不超过零，$j$ 期望不小于零而前面是负号。

- 第 1 至 3 行左边的期望不超过零，与恒正矛盾。所以 $1-i_c<0.06$，由 $c$ 的取法，三条叶臂都有 $1-i_t<0.06$。
- 第 4 行给出 $\mathbb P(L)<0.49$。
- 第 5 行给出 $\mathbb P(A_c)>0.083$。这时三条叶臂的范围相同，换名以后 $\mathbb P(A_a)$、$\mathbb P(A_b)$ 也是。
- 第 6 行给出 $\mathbb P(L)<0.315$，第 7 行与换名给出 $\mathbb P(A_t)>0.1053$，$t=a,b,c$。
- 第 8 行左边的期望不超过零，与恒正矛盾。

所以 $q<0.04065$。

为什么只需有限次核对。每个式子对三条叶臂的系数逐条是仿射的，所以最小值在范围的顶点上：$1-i\in[\mathit{lo},\mathit{hi}]$ 的顶点是 $i=1-\mathit{lo}$ 与 $i=1-\mathit{hi}$，余下的份额全归 $j$ 或全归 $k$。每个式子对 $\hat V$ 又是线性的，而系数之和为 $1$ 的凸组合不改变标记，所以只看清单里的 $2931$ 种组合。程序用有理数算出全部数值，表中的最小值是向下取的近似〔精确〕。$\square$

**表只近似成立时。** 六个表值各偏离目标至多 $\varepsilon$ 时，$\langle\Lambda^\circ_p\rangle$、$\langle M^\circ_p\rangle$ 的期望不超过 $1728\,\varepsilon$，$\langle e\rangle$ 的期望不超过 $1728\,(\frac{17}{200}+\frac{73}{300})\,\varepsilon$。八步的余量容许 $\varepsilon\le3.4\times10^{-7}$〔精确〕。

### 3.6 核对与极限

- `python3 radial-cone-same-ray-core-stepwise-bound.py`（只用标准库，约 $10$ 秒）。全部是整数与有理数运算：$20$ 种 $\hat k_v$、凸组合关系、清单的封闭性、八个式子。六次改坏对照都以 `RESULT: FAILED`、退出码 $1$ 结束：`--break=qbar` 把上界改成 $0.04061$；`--break=fkg` 去掉 $j$ 项；`--break=removal` 去掉 $h$ 项；`--break=table` 把目标 $\frac1{100}$ 改成 $\frac1{80}$；`--break=mult` 改一个乘子；`--break=code` 去掉函数 $R$。
- `python3 radial-cone-same-ray-core-stepwise-second-check.py`（numpy，约一分钟）。另行写出，不与上一份共用代码，双精度。取 $1500$ 张随机小图，含 $z=0$ 的边、两个近端点之间的边与多条 $\mathsf K$ 边。A：展开与对射线直接求和一致。B：引理 6 的两条不等式。C：八个式子，用构形的真实的律而不用清单，另加 $2500$ 组随机的链，每组至多七个。最小值与精确程序的八个数一致。D：把第 4 至 7 式对整张图取平均。E：四条 $\mathsf K$ 边的四点环上，不钉端点时正相关不成立。三次改坏对照 `--break=host`、`--break=unpinned`、`--break=mult` 都以 `RESULT: FAILED`、退出码 $1$ 结束。

〔浮点〕这个办法离它的尽头不远。只用引理 6 的两条不等式，把第 6、7 步反复做下去，上界最多降到 $0.040646$。再加上事件只涉及三个端点的全部同类不等式，最多降到约 $0.0406313$。要更低，不等式里必须认出具体的宿点。第 4 节在只有一个端点有许多宿点时做到了这一点。

## 4. 一个端点接任意多条 $y>z$ 的边：$q<0.04045$

**图类 $\mathcal G_1$。** 图中没有叶臂；端点 $a$ 可以接任意多条 $y>z$ 的边；不碰 $a$ 的边里至多两条有 $y>z$，并且可以一条分给 $b$、一条分给 $c$，各自接在分到的端点上；其余的边都是同射线型。$\mathcal H\subset\mathcal G_1\subset\mathcal G_0$。

**定理 7。** 〔推导；二次型的系数由 `radial-cone-one-multi-host-certificate.py` 用整数精确核对；引用标准的 FKG 不等式〕$\mathcal G_1$ 中的图若三张表精确成立，则

$$
q<\frac{809}{20000}=0.04045 .
$$

不要求三张表成立时，$q\le0.04045+0.18\sum_{\{t,s\}}\lvert\Lambda_{ts}-\frac1{25}\rvert+0.17\sum_{\{t,s\}}\lvert M_{ts}-\frac1{100}\rvert$。

### 4.1 展开

换成宿点以后，$a$ 有宿点 $x_1,\dots,x_N$，$b$ 有宿点 $y$，$c$ 有宿点 $z$；缺的宿点补一个孤立点，只多出常数因子。标记点是 $a,b,c,y,z$ 五个。

展开同射线型的边。对开边集 $\omega$ 的一个簇 $X$，记 $n_X$ 为它含的 $a$ 的宿点个数。不含标记点的簇给出常数 $2^{n_X}+8$（$n_X\ge1$）或 $12$（$n_X=0$），含 $a$ 的簇给出 $2^{n_X}$。含标记点而不含 $a$ 的簇给出 $\mathsf K(r_a,r_X)^{n_X}=\mathsf K+(2^{n_X}-2)\mathsf I$。所以 $\omega$ 的权是若干“样式”的非负组合。一个样式是五个标记点的一个划分，每个不含 $a$ 的块再带一个记号：

- 没有记号：块里没有 $a$ 的宿点；
- $+$：取 $\mathsf K$ 那一项，系数 $1$；
- $*$：取 $\mathsf I$ 那一项，系数 $2^{n_X}-2$。

样式共 $1+15\cdot3+25\cdot9+10\cdot27+81=622$ 种。样式 $P$ 的总权记作 $p_P\ge0$。$Z$、$N^\Lambda_{ts}$、$N^M_{ts}$、$N^q$ 都是 $p$ 的线性函数，系数是固定的有理数。$Z$ 中 $p_P$ 的系数记作 $m_P$。

### 4.2 比较测度

取五个标记点的一个划分 $R$，把 $R$ 的每块并成一点。把 $a$ 钉在射线 $o$ 上，$\mathsf K(o,s)=\mathsf L(s)+\mathsf I(s)$ 同 3.1。这次把 $\mathsf I$ 那一项看作一条打开的虚边 $ax_i$，权为 $1$，$\mathsf L$ 那一项看作虚边关着。$by$、$cz$ 两条 $\mathsf K$ 边去掉。得到的测度是

$$
\mu_R(\omega,\eta)\propto\prod_{e\in\omega}w_e\prod_{X\not\ni a}\kappa(X),\qquad
\kappa(X)=\begin{cases}9,&X\text{ 含 }a\text{ 的宿点};\\12,&\text{否则},\end{cases}
$$

$\eta$ 是打开的虚边，$X$ 取遍 $\omega\cup\eta\cup R$ 的不含 $a$ 的簇。核对：一个有 $n\ge1$ 个宿点的簇，虚边全关给 $9$，至少开一条给 $2^n-1$，合计 $2^n+8$，与 4.1 相同。带 $+$ 的块对应虚边全关（$9$）与“开”中的一份，带 $*$ 的块对应“开”中其余的 $2^n-2$ 份。所以 4.3 里的事件在 $\mu_R$ 下的未归一化的权都是 $p$ 的线性函数，系数是非负整数。

$R$ 把 $b$ 并到 $a$ 时，还可以把 $y$ 当作 $a$ 的又一个宿点，多加一条虚边 $ay$；$c$ 并到 $a$ 时对 $z$ 同样。

说一个簇有挂，是指它含 $a$ 或含 $a$ 的宿点。在两个不同的簇之间打开一条边（虚边也算），权除 $w_e$ 以外乘以 $\frac19$（两簇都有挂）或 $\frac1{12}$（否则）；在同一簇里乘以 $1$。先打开别的边，只会使两端并进同一簇或使簇变得有挂，这个因子不会变小。所以 $\mu_R$ 满足 FKG 格条件。

### 4.3 给定不连通时的相关

用到的事件是 $\{u=v\}$（$u,v$ 在 $\omega\cup\eta\cup R$ 中连通）、$\{u=x\}$（$u$ 的簇有挂），以及只看 $\omega\cup R$、不看虚边的同样两种，写作 $\{u\sim v\}$、$\{u\sim x\}$。它们都是增事件。后两种只用在不带条件的正相关里。

**引理 8。** 〔推导〕设 $i,k$ 不在 $R$ 的同一块里。给定 $i\ne k$（在 $\omega\cup\eta\cup R$ 中不连通），记 $S$、$T$ 为 $i$、$k$ 的簇。则 $S$ 的两个增函数正相关，$T$ 的两个增函数正相关，$S$ 的一个增函数与 $T$ 的一个增函数负相关。

$\{i=v\}$ 与 $\{i=x\}$ 都是 $S$ 的增函数。

*证明。* 与四开关说明引理 12 的做法相同，只需检查那里用到的两件事。第一，给定 $S$，其余的边服从去掉 $S$ 以后的同类测度：权分成内外两部分；$a\in S$ 时，外面的宿点仍算有挂，它们的虚边全关。第二，$S$ 变大时，这个测度随机地变小：它是 $\mu_R$ 在“碰到 $S$ 的边（含虚边）全关”这一减事件下的条件律，由格条件即得。

于是 $\mathbb E[g(T)\mid S]$ 对增函数 $g$ 是 $S$ 的减函数。从 $S_0$ 等于 $R$ 中 $i$ 所在的块开始，轮流重抽 $T$ 与 $S$，由

$$
\operatorname{Cov}(g_1(T),g_2(T))=\mathbb E\operatorname{Cov}(\cdot\mid S)+\operatorname{Cov}\bigl(\mathbb E[g_1\mid S],\mathbb E[g_2\mid S]\bigr)
$$

归纳：第一项由 FKG 非负，第二项是 $S$ 的两个减函数的协方差，由归纳假设非负。每一步都以正概率回到起点，所以这条链收敛到给定 $i\ne k$ 时的律，前两个结论成立。第三个：$\operatorname{Cov}(f(S),g(T))=\operatorname{Cov}(f(S),\mathbb E[g(T)\mid S])\le0$。$\square$

每条不等式都写成 $B(p)\ge0$，$B$ 是 $p$ 的二次型：两个事件的“都发生”乘“都不发生”减去“只发生前者”乘“只发生后者”，负相关时反号。

### 4.4 证书

`radial-cone-one-multi-host-certificate.json` 给出线性函数 $\ell,\beta_{ts},\gamma_{ts}$ 与 $47$ 条不等式的乘子 $\lambda_i>0$，其中正相关 $16$ 条，负相关 $26$ 条，同一簇的正相关 $5$ 条，用到 $21$ 个比较测度。$\sigma$ 是对换 $b\leftrightarrow c$、$y\leftrightarrow z$。令 $\bar q=0.04045$，

$$
\Phi(p)=\ell(p)\bigl(\bar qZ-N^q\bigr)+\sum_{\{t,s\}}\Bigl[\beta_{ts}(p)\bigl(N^\Lambda_{ts}-\tfrac1{25}Z\bigr)+\gamma_{ts}(p)\bigl(N^M_{ts}-\tfrac1{100}Z\bigr)\Bigr]-\sum_i\lambda_i\bigl(B_i(p)+B_i^\sigma(p)\bigr).
$$

程序用整数算出 $\Phi$ 的全部 $\frac{622\cdot623}2=193753$ 个系数，它们都为正。按质量 $m_Pm_{P'}$ 归一以后最小的是 $3.1910\times10^{-5}$〔精确〕。$\ell$ 的系数都为正，最小 $0.2181$。

三张表成立时方括号为零，$B_i\ge0$，所以 $\ell(p)(\bar qZ-N^q)\ge\Phi(p)>0$，即 $q<\bar q$。归一化的系数有共同的正下界，所以边权取无穷大（并点）的极限也严格成立。三张表不成立时，同一个恒等式给出定理里带偏差的上界，$0.18$ 与 $0.17$ 是 $\lvert\beta_P\rvert/\ell_P$ 与 $\lvert\gamma_P\rvert/\ell_P$ 的最大值 $0.1700$、$0.1639$ 的上界〔精确〕。$\square$

### 4.5 核对与极限

- `python3 radial-cone-one-multi-host-certificate.py`（numpy 的整数对象数组，约 $3$ 秒）。五次改坏对照都以 `RESULT: FAILED`、退出码 $1$ 结束：`--break=qbar` 把上界改成 $0.0404$；`--break=sign` 把一条不等式换成错的方向；`--break=drop` 去掉一条；`--break=table` 把目标 $\frac1{25}$ 改成 $\frac{39}{1000}$；`--break=rule` 放进一条不合引理 8 的不等式。
- `python3 radial-cone-one-multi-host-second-check.py`（numpy，约半分钟）。另行写出，双精度。取 $400$ 张随机小图，$a$ 有一到三个宿点。A：图的律与样式的和一致。B：$47$ 条不等式与它们的对换像在图上逐条成立，共 $37600$ 个值；图上直接算出的概率与由 $p$ 算出的一致。C：全部系数为正，最小值同为 $3.1910\times10^{-5}$，恒等式在图上成立。三次改坏对照 `--break=kappa`、`--break=ineq`、`--break=cert` 都以 `RESULT: FAILED`、退出码 $1$ 结束。

〔浮点〕这族不等式的极限约为 $0.0403905$：在 $622$ 个样式的权上，存在满足三张表与全部这类不等式的一组权，读数是这个值。再加上引理 6 (2) 那种拿掉一个簇的不等式，极限不变。所以同样的办法证不到 $q_{\mathrm s}$。在 $0.0404$ 处，逐步用线性规划夹紧概率也得到矛盾，但没有做成精确的证书。

## 5. 有一个端点只接同射线型的边：$q\le\frac3{80}$

**定理 9。** 〔推导；$27$ 项由 `radial-cone-same-ray-terminal-bound-check.py` 精确核对〕设隐藏点之间的边都是同射线型，端点 $c$ 的边也都是同射线型，$a$、$b$ 的其余的边任取锥边。则不论三张表取什么值，

$$
q\le\frac1{24}-\frac18\Lambda_{ab}+\frac1{12}M_{ab}.
$$

三张表精确成立时，$q\le\frac1{24}-\frac1{200}+\frac1{1200}=\frac3{80}=0.0375<q_{\mathrm s}$。

*证明。* 换成宿点以后，只有 $a$、$b$ 有 $\mathsf K$ 边。展开同射线型的边，固定开边集。含 $c$ 的簇给出 $r_a,r_c$ 的函数与 $r_b,r_c$ 的函数之积，它们是 $\mathsf K_{ac}$、$\mathsf K_{bc}$ 的幂，簇里还含 $a$ 或 $b$ 时再乘 $\mathsf I_{ac}$ 或 $\mathsf I_{bc}$。其余的簇只依赖 $r_a,r_b$：含 $a$ 或 $b$ 时是 $\mathsf K_{ab}$ 的幂（可能再乘 $\mathsf I_{ab}$），不含端点时是 $\sum_s\mathsf K(r_a,s)^i\mathsf K(r_b,s)^j$。$\mathsf I,\mathsf J,\mathsf K$ 的非负组合在逐点相乘与串联之下封闭，所以端点的律是 $f_{ab}f_{ac}f_{bc}$ 的非负组合，$f$ 各取 $\mathsf I,\mathsf J,\mathsf K$ 之一。在这 $27$ 个积上，$\frac1{24}-\frac18\Lambda_{ab}+\frac1{12}M_{ab}-q$ 都不小于零〔精确〕。$\square$

证明没有用相关不等式。混合 $\frac9{10}U+\frac7{400}V+\frac{33}{400}T$ 精确复现三张表而 $q=\frac3{80}$，$U$ 是三端独立均匀的律，$V$ 是三端同射线的律，$T$ 是三边都取 $(2,1,0)$ 的端点三角形的律。所以只用这 $27$ 个积，界不能再小〔精确〕。

- 同一个不等式适用于任何这样的图：边任取锥边，隐藏点可以用串联与并联逐个去掉，最后只剩三个端点之间的边。
- 所以在 $\mathcal G_0$ 中，三张表成立而 $q>\frac3{80}$ 时，每个端点都至少接一条 $y>z$ 的边。带叶臂的图不在此列：叶臂有 $\mathsf K$ 成分时会出现隐藏点为中心的星。

`python3 radial-cone-same-ray-terminal-bound-check.py`（numpy，约 $2$ 秒）另在 $40$ 张随机图与 $60$ 个随机串并联网络上精确核对不等式。三次改坏对照 `--break=bound`、`--break=class`、`--break=product` 都以 `RESULT: FAILED`、退出码 $1$ 结束。

## 6. 串并联网络：不碰端点的 $y>z$ 的边

**命题 10。** 〔推导〕取 $\mathcal H$ 中的一张图。把每条同射线型的边换成一个两端网络，把至多三条其余的边也各换成一个两端网络。网络由锥边串联、并联而成，顶替同射线型边的网络合起来仍是同射线型。得到的图若三张表精确成立，则 $q<q_{\mathrm s}$。

*证明。* $\mathsf I,\mathsf J,\mathsf K$ 的非负组合对逐点相乘封闭：$\mathsf I\mathsf K=2\mathsf I$，$\mathsf K\mathsf K=\mathsf K+2\mathsf I$。对串联也封闭：$\mathsf J$ 与 $\mathsf J$、$\mathsf K$ 串联得 $12\mathsf J$、$10\mathsf J$，$\mathsf K$ 与 $\mathsf K$ 串联得 $8\mathsf J+4\mathsf I$。所以每个网络对内部求和以后是一条锥边。端点的律与原来那张 $\mathcal H$ 中的图相同，用定理 1。$\square$

例如两条 $(2,1,0)$ 边串联得到 $(12,8,8)$，它是同射线型。把一条权为 $(\frac32,1,1)$ 的边换成这样的路径，律不变，而多出的两条边都有 $y>z$，都可以不碰端点。所以单凭“有许多条不碰端点的 $y>z$ 的边”，读数未必能超过 $q_{\mathrm s}$。这不是新的机制，只说明类 $\mathcal H$ 的结论不靠边的写法。

**推论。** 〔推导〕设三张表精确成立而 $q>q_{\mathrm s}$，并把图里的串并联网络化成单边。化简以后，要么有不碰端点的 $y>z$ 的边，要么有一个端点接至少两条 $y>z$ 的边。

*证明。* 化简不改变端点的律，所以化简以后的图不在 $\mathcal H$ 中。设每条 $y>z$ 的边都碰到端点。它们分不到不同的端点，由 Hall 定理，有 $k$ 条这样的边一共只碰到至多 $k-1$ 个端点，其中必有一个端点碰到两条。$\square$

若隐藏点之间的边本来就都是同射线型，$y>z$ 的边都碰到端点，所以有一个端点接至少两条；由定理 9，另两个端点也各至少接一条。

## 7. 浮点证据，与没有做成的部分

〔浮点〕对 $\mathcal G_0$ 里宿点个数为 $(2,1,1)$、$(2,2,1)$、$(2,2,2)$ 的图，让标记点（端点与宿点）的每个子集都可以有一个并点开关，权任意非负，用逐次线性规划在三张表下求 $q$ 的最大值。开关各有 $120$、$247$、$502$ 个，起点各 $40$、$24$、$18$ 个。停下时三张表误差小于 $10^{-9}$ 的有 $44$ 次，其中 $10$ 次停在 $q_{\mathrm s}$，没有一次更高。这不是证明。

没有做成的：

- $\sup_{\mathcal G}q$ 与 $\sup_{\mathcal G_1}q$。已知它们分别在 $[q_{\mathrm s},0.04065]$ 与 $[q_{\mathrm s},0.04045]$ 中。3.6 与 4.5 说明，现有的相关不等式不够，要有新的不等式才能证到 $q_{\mathrm s}$。
- 不碰端点的 $y>z$ 的边，除了第 6 节能化掉的，没有结果。同射线型以外的隐藏边不满足随机簇展开，第 3、4 节的证明不适用。
- 没有找到读数高于 $q_{\mathrm s}$ 的图。
- 全部有限图的上界仍是 $\frac{91}{2000}$。没有研究开关说明的猜想 C1 与混合值 $\frac{41}{1000}$。
- 没有任何 Lean 检查。引理 4 与 4.2 以后用到的 FKG 定理按标准定理引用。引理 8 这类“给定不连通”的不等式在文献中应有更一般的形式，没有查原文〔未核〕；上面的证明不依赖它们。

## 8. 四开关说明里可以更新的话

| 位置 | 原来 | 现在 |
| --- | --- | --- |
| 结论 5、定理 7 | $q\le\frac{407}{10000}$ | $q<\frac{813}{20000}$（定理 3） |
| 结论 6、定理 11 | $\sup_{\mathcal H}q\in[q_*,0.040329)$ | $\sup_{\mathcal H}q=q_*$，取不到（定理 1） |
| 结论 8 | 没有确定结论 6 中的上确界是否恰为 $q_*$ | 恰为 $q_*$ |
| 10.3 末段 | 表近似成立时的上界以 $0.040329$ 为基准，常数 $360$、$283$ | 以 $q_*$ 为基准，常数 $500$、$350$（定理 2） |
| 10.5 第一条 | 差距可能是证明方法的余量，也可能有更好的图 | 是证明方法的余量：二次证书换成三次就到 $q_*$ |
| 第 13 节第 2 条 | 有没有图的读数高于 $0.040329$ | 有没有图的读数高于 $q_*$。串并联网络化成单边以后，这样的图要么有一个端点接至少两条 $y>z$ 的边，要么有不碰端点的 $y>z$ 的边（第 6 节推论） |
| 第 13 节第 3 条 | 读数高于 $\frac{407}{10000}$ 的图不在 $\mathcal G$ 中 | 读数不低于 $\frac{813}{20000}$ 的图就不在 $\mathcal G$ 中 |
| 第 13 节第 4 条 | $\mathcal G$ 的上界能否降低 | 降到 $\frac{813}{20000}$；只有一个端点有多个宿点、没有叶臂时降到 $\frac{809}{20000}$ |
| 第 13 节第 5 条 | $\sup_{\mathcal H}q$ 是否恰为 $q_*$ | 是 |

## 9. 复算

| 程序 | 依赖 | 核对 | 对照 |
| --- | --- | --- | --- |
| `radial-cone-class-h-exact-certificate.py`（读同名 `.json`） | python-flint | 定理 1、2，精确 | 4 |
| `radial-cone-class-h-exact-second-check.py` | numpy | 定理 1，另写，双精度与模素数 | 3 |
| `radial-cone-same-ray-core-stepwise-bound.py` | 标准库 | 定理 3，精确 | 6 |
| `radial-cone-same-ray-core-stepwise-second-check.py` | numpy | 定理 3，另写，双精度 | 3 |
| `radial-cone-one-multi-host-certificate.py`（读同名 `.json`） | numpy | 定理 7，精确 | 5 |
| `radial-cone-one-multi-host-second-check.py` | numpy | 定理 7，另写，双精度 | 3 |
| `radial-cone-same-ray-terminal-bound-check.py` | numpy | 定理 9，精确 | 3 |

每个程序的末行是 `RESULT: as stated`（退出码 $0$）或 `RESULT: FAILED`（退出码 $1$）。对照用 `--break=…` 打开，都必须失败。在干净的副本里依次重跑全部 $7$ 个程序与 $27$ 次对照，结果都与预期一致。

## 10. 复核

第二位读者以找错为目的复核了这份说明：引理 4、5、6、8 与各节的论证逐步重推；三次型证书、八步、单端多宿点证书与 $27$ 个积各由另写的程序精确重算；引理 6、8 与四开关说明的引理 12 在四至六个顶点的小图上穷举或随机找反例（精确整数），没有找到。六条结论都成立。“上确界恰为 $q_{\mathrm s}$”里“能任意接近”的一半另有一个不引用四开关说明的证明。复核指出的三处写法（第 2.3 节的“等于 $R$ 或比 $R$ 粗”、第 2.4 节末两个常数的旁注、第 2.5 节最小系数的单位）已在本文改正。复核记录见同目录的 `radial-cone-four-switch-supremum-review.md`，程序在 `radial-cone-four-switch-supremum-review/`。没有任何 Lean 检查。
