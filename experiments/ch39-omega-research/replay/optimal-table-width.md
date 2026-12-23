# 一对阶梯表的最小极限带宽：上界、对偶下界与区间证书

结论先说：只要找到一组满足对偶等式的非负乘子，就得到 $W_{\min}(\mathcal L)$ 的严格下界。找乘子可以用浮点；验证只需三件事：乘子非负、等式成立、界的数值。复算程序检查的正是这三件事。上界则直接核对一对具体的表。

## 1. 记号

以下照附录 C.13.4 的“阶梯”一段（长度 36）和“同一论证对别的长度……同样适用”一段（一般长度 $\mathcal L$）。

- 一张长为 $\mathcal L$ 的表是有理数 $\varrho_1,\dots,\varrho_{\mathcal L}$，满足归一化 $\sum_m m\,\varrho_m=\mathcal L$。书中对 $\varrho_m$ 的符号没有限制，所以它们是自由变量。阶梯是 $\mathcal H(z)=\sum_m\varrho_m\lfloor mz\rfloor$。
- 断点 $z_1<\dots<z_n$ 是 $[\frac1{\mathcal L},1)$ 中分母不超过 $\mathcal L$ 的既约分数，$n=\sum_{q=2}^{\mathcal L}\varphi(q)$；另置 $z_{n+1}=1$。长度 36 时 $n=395$。
- 下侧表满足 $\mathcal H(z_i)\le\mathcal L z_i$，上侧表满足 $\mathcal H(z_i)\ge\mathcal L z_{i+1}$，$i=1,\dots,n$。
- 一张表的 $\eta=\sum_m\varrho_m\frac m{\mathcal L}\log_2\frac m{\mathcal L}-\log_2e$。一对表的极限带宽是 $\mathcal W=\eta^++\frac2{\mathcal L}-\eta^-$。
- $W_{\min}(\mathcal L)$ 是所有长为 $\mathcal L$ 的表对上 $\mathcal W$ 的下确界。书中没有给这个量命名，这里按区间断言的用法定义。

## 2. 有限条件与无限条件等价

$\mathcal H$ 只在某个 $mz$ 为整数处跳变，也就是分母不超过 $\mathcal L$ 的分数处。$\lfloor mz\rfloor$ 右连续，所以 $\mathcal H$ 在每个 $[z_i,z_{i+1})$ 上取常值 $\mathcal H(z_i)$。

- 下侧。若 $\mathcal H(z_i)\le\mathcal L z_i$ 对每个 $i$ 成立，则对 $z\in[z_i,z_{i+1})$ 有 $\mathcal H(z)=\mathcal H(z_i)\le\mathcal L z_i\le\mathcal L z$。反过来取 $z=z_i$ 即可。
- 上侧。若 $\mathcal H(z_i)\ge\mathcal L z_{i+1}$，则对 $z\in[z_i,z_{i+1})$ 有 $\mathcal H(z)=\mathcal H(z_i)\ge\mathcal L z_{i+1}>\mathcal L z$。反过来，若对每个 $z\in[\frac1{\mathcal L},1)$ 都有 $\mathcal H(z)\ge\mathcal L z$，则对 $z\in[z_i,z_{i+1})$ 有 $\mathcal H(z_i)=\mathcal H(z)\ge\mathcal L z$；令 $z$ 在台阶内升向 $z_{i+1}$，得 $\mathcal H(z_i)\ge\mathcal L z_{i+1}$。

书中“$\mathcal H$ 在每个 $[z_i,z_{i+1})$ 上不变，所以……”一句给出“有限条件推出对所有实数 $z$ 成立”这一方向。反方向（上侧要取上确界）是本说明补上的。两个方向合起来，用有限条件或用“对所有 $z$”来定义上下侧表，得到的 $W_{\min}$ 相同。

## 3. 两个线性规划

记 $\Lambda(\varrho)=\sum_m\varrho_m\,m\log_2m$。由归一化，$\eta=\Lambda/\mathcal L-\log_2\mathcal L-\log_2e$，所以

$$
\mathcal W=\frac{2+\Lambda(\varrho^+)-\Lambda(\varrho^-)}{\mathcal L}.
$$

上下两张表互不相关，所以 $W_{\min}(\mathcal L)=\bigl(2+\inf\Lambda(\varrho^+)-\sup\Lambda(\varrho^-)\bigr)/\mathcal L$。下确界取遍上侧表，上确界取遍下侧表。

- $P^+$：在 $\sum_m m\varrho_m=\mathcal L$ 与 $\sum_m\lfloor mz_i\rfloor\varrho_m\ge\mathcal L z_{i+1}$（$i=1,\dots,n$）下求 $\Lambda(\varrho)$ 的最小值。
- $P^-$：在 $\sum_m m\varrho_m=\mathcal L$ 与 $\sum_m\lfloor mz_i\rfloor\varrho_m\le\mathcal L z_i$ 下求 $\Lambda(\varrho)$ 的最大值。

## 4. 对偶与弱对偶

对偶变量：归一化等式配一个自由乘子 $u$（下侧为 $v$），第 $i$ 个阶梯条件配乘子 $y_i\ge0$（下侧为 $w_i\ge0$）。

- $D^+$：在约束 $u\,m+\sum_iy_i\lfloor mz_i\rfloor=m\log_2m$（$m=1,\dots,\mathcal L$）、$y\ge0$ 下，求 $\beta^+=\mathcal L u+\sum_iy_i\,\mathcal L z_{i+1}$ 的最大值。
- $D^-$：在同一组等式（乘子记作 $v,w$）、$w\ge0$ 下，求 $\beta^-=\mathcal L v+\sum_iw_i\,\mathcal L z_i$ 的最小值。

弱对偶，逐步写出。设 $\varrho$ 是上侧表，$(u,y)$ 满足 $D^+$ 的约束。

1. 把第 $m$ 个等式乘以 $\varrho_m$，对 $m$ 求和：$\Lambda(\varrho)=\sum_m\varrho_m\bigl(u\,m+\sum_iy_i\lfloor mz_i\rfloor\bigr)$。这是实数恒等式。
2. 交换两个有限和：$\Lambda(\varrho)=u\sum_mm\varrho_m+\sum_iy_i\sum_m\lfloor mz_i\rfloor\varrho_m=\mathcal L u+\sum_iy_i\,\mathcal H(z_i)$。
3. 每个 $y_i\ge0$，且 $\mathcal H(z_i)\ge\mathcal L z_{i+1}$，所以 $\Lambda(\varrho)\ge\mathcal L u+\sum_iy_i\,\mathcal L z_{i+1}=\beta^+$。
4. 下侧同理：每张下侧表有 $\Lambda(\varrho)\le\beta^-$。
5. 因此每一对表有 $\mathcal W\ge(2+\beta^+-\beta^-)/\mathcal L$。取下确界，$W_{\min}(\mathcal L)\ge(2+\beta^+-\beta^-)/\mathcal L$。

这里只用了实数恒等式、有限和换序和一个不等号。不需要强对偶，也不需要知道最优解。$m=1$ 的等式里 $\lfloor z_i\rfloor=0$、$1\cdot\log_21=0$，所以 $u=0$（同样 $v=0$）。

## 5. 证书只存 $a\ge2$ 的行

等式右端 $m\log_2m$ 是无理数，有理乘子不可能精确满足它。所以证书只存行 $z_i=a/b$（$a\ge2$）上的乘子 $y_i=Y_i/2^{80}$，$Y_i$ 是非负整数。行 $1/k$（$k=2,\dots,\mathcal L$）上的乘子 $t_k$ 与 $t_1=u$ 是由等式确定的实数。

- 记 $r_m=m\log_2m-\sum_{a_i\ge2}y_i\lfloor mz_i\rfloor$，$r_0=0$。等式成为 $\sum_{k\le m}\lfloor m/k\rfloor t_k=r_m$。
- $\lfloor m/k\rfloor$ 是 $1,\dots,m$ 中 $k$ 的倍数的个数，所以左边等于 $\sum_{j\le m}\sum_{k\mid j}t_k$。对 $m$ 作差，得 $\sum_{k\mid j}t_k=r_j-r_{j-1}$（$j=1,\dots,\mathcal L$）。
- 莫比乌斯反演给出 $t_k=\sum_{d\mid k}\mu(k/d)\,(r_d-r_{d-1})$。系数矩阵 $[\lfloor m/k\rfloor]$ 是对角线全为 1 的下三角阵，所以解唯一。$t_1=r_1-r_0=0$，与上一节一致。
- 只要每个 $t_k\ge0$（$k\ge2$），$(t,y)$ 就是 $D^+$（或 $D^-$）的可行解，第 4 节给出严格的界。

## 6. 用球算术判定 $t_k\ge0$

- $r_m$ 含 $\log_2m$，用 Arb 球计算；真值一定在球内。$Y_i$ 和 $\sum_iY_i\lfloor ma_i/b_i\rfloor$ 用精确整数。
- 程序判定 $t_k$ 的整个球都 $\ge0$，由此推出真值 $t_k\ge0$。界 $\beta^\pm$ 也以球算出，最后取下界的下端点、上界的上端点。
- 不用逐行回代，是因为回代每一步都把前面的误差球累加进来，半径会按指数增长。闭式里每个 $t_k$ 只是至多 $2\tau(k)$ 个差值 $r_d-r_{d-1}$ 的 $\pm1$ 组合（$\tau(k)$ 是因子个数），半径停在 $10^{-50}$ 左右。
- 判定需要余量。生成证书时，给基外的行 $1/k$ 留了 $2^{-50}\approx8.9\times10^{-16}$ 的乘子；基内的乘子本来就是正的。舍入到 $2^{-80}$ 带来的扰动小于 $10^{-16}$。余量让 $\beta^\pm$ 损失 $2^{-50}$ 乘以这些行在最优表上的松弛之和。长度 360 与 720 时，两侧这些松弛合计约 35 与 56，折到 $\mathcal W$ 上约 $10^{-16}$。

## 7. 上界：直接核对一对表

- 表以整数 $R_m=D\varrho_m$ 给出。程序用整数检查 $\sum_mmR_m=\mathcal L D$ 和全部 $n$ 个阶梯条件。
- $\lfloor mz\rfloor$ 等于分母整除 $m$ 的断点 $z_j\le z$ 的个数（每个 $c/m\le z$ 约分后恰对应一个这样的断点）。所以 $D\,\mathcal H(z_i)=\sum_{j\le i}J(b_j)$，其中 $J(b)=\sum_{b\mid m}R_m$，$b_j$ 是 $z_j$ 的分母。沿断点走一遍即可。
- 断点由法里序列的下一项递推生成。程序检查相邻两项行列式为 1、分母不超过 $\mathcal L$、首项为 $1/\mathcal L$、个数等于 $\sum_{q=2}^{\mathcal L}\varphi(q)$。行列式为 1 说明它们递增且既约，再由个数推出它们恰是全部断点。上侧条件用到的后继 $z_{i+1}$ 也从这次遍历读出。
- $\Lambda$ 用 Arb 球计算，得到 $\mathcal W$ 的上界，也就是 $W_{\min}(\mathcal L)$ 的上界。

## 8. 合起来

$$
\frac{2+\beta^+-\beta^-}{\mathcal L}\ \le\ W_{\min}(\mathcal L)\ \le\ \mathcal W(\text{给定的表对}).
$$

左端由第 4 至 6 节得到，右端由第 7 节得到。断言的区间 $[lo,hi]$ 在 $lo\le$ 左端球、右端球 $\le hi$ 时被接受。

## 9. 结果

| 长度 $\mathcal L$ | 断点个数 | $W_{\min}(\mathcal L)$ 的下界（对偶证书） | $W_{\min}(\mathcal L)$ 的上界（一对表） | 书中给出的区间 |
| ---: | ---: | :--- | :--- | :--- |
| 36 | 395 | 0.475086511025483260 | 0.475086511025483383 | 见下 |
| 360 | 39453 | 0.1896338594538 | 0.1896341485528 | $[0.1896338,0.1896342]$ |
| 720 | 157693 | 0.1454710574142 | 0.1454713459887 | $[0.1454710,0.1454714]$ |
| 1024 | 318963 | 0.1371135690968 | 0.1371138581014 | $[0.1371134,0.1371139]$ |
| 1440 | 630591 | 0.1132276702621 | 0.1132279590325 | $[0.1132275,0.1132280]$ |
| 2003 | 1220541 | 0.1143493112565 | 0.1143496004678 | $[0.1143491,0.1143497]$ |
| 3000 | 2736187 | 0.0879402573701 | 0.0879405460715 | $[0.0879400,0.0879406]$ |

表怎么读：每行的下界已向下取整、上界已向上取整，所以印出的小数本身就是严格的界；第三、四列都落在第五列的区间内。

长度 36 那一行的上界来自一对精确的最优表。附录 C.13.4 用来证明窄带的那一对表不是最优的：它的极限带宽是 $0.475092203859\pm6\times10^{-14}$，比 $W_{\min}(36)$ 至多大 $5.7\times10^{-6}$。

六个较长长度的上界用的是数据文件里的二进有理表，它们各留了 $10^{-7}$ 的阶梯余量，所以上下界相差约 $2.9\times10^{-7}$；这不是方法的极限。

## 10. 运行与对照

```
python experiments/ch39-omega-research/replay/optimal-table-width-certificate.py
python experiments/ch39-omega-research/replay/optimal-table-width-certificate.py --controls
```

需要 Python 3 与 python-flint 0.9.0，单核十几秒。末行 `RESULT: as stated` 表示全部断言通过。

`--controls` 在长度 360 上逐一改动输入。六处不合法的改动都被拒绝：改一个表项（归一化不成立）；保持归一化地挪动质量（阶梯条件在 $z=81/161$ 处失败）；把上侧最大的乘子乘以 $1+10^{-6}$（行 $1/94$ 的乘子变负）；把一个乘子改成负数；把一行写成未约分的分数；把书中区间的下端抬高到 $0.18963386$。把同一个乘子乘以 $1-10^{-6}$ 后证书仍然合法，程序接受它，下界只小了约 $10^{-10}$：弱对偶对任何一组可行乘子都成立，不要求它们最优。

## 11. 没有覆盖的

- 其余长度上的 $W_{\min}$ 只有双精度线性规划的数值，没有证书。
- 证书证明的是有限的线性规划的值。$W_{\min}(\mathcal L)\sqrt{\mathcal L}$ 随 $\mathcal L$ 怎样变化，不在这里回答。
