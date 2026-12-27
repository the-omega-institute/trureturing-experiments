# 两枚新增标签与 Haar 六次矩：由对合联系的标签对

## 结论

保留八枚标签 $(1\pm\mathbf i\pm\mathbf j\pm\mathbf k)/2$，两侧再加入同样的两枚标签 $g,h$，并要求地址律对称。六次矩方程里有一部分只涉及十三个未知数：$g$、$h$ 各自对八枚标签的加权旋转和（各六个数），以及权 $p(g,h)$。这部分共有 $27$ 个齐次线性方程，系数矩阵记作 $D(g,h)$，定义与来历见第 1 节。$\operatorname{rank}D(g,h)=13$ 时，这十三个数都必须为零。

**定理。** 设 $g=a+b\mathbf i+c\mathbf j+d\mathbf k\ne0$ 是实四元数，$v\ne w$ 取自 $\lbrace \mathbf i,\mathbf j,\mathbf k\rbrace $。令 $h=vg\bar v$（第 I 型，三个映射）或 $h=vg\bar vw$（第 II 型，六个映射）。则 $\operatorname{rank}D(g,h)<13$ 当且仅当下列条件之一成立：

1. 某个 $a\pm b\pm c\pm d$ 等于零；
2. $a,b,c,d$ 中至少两个为零；
3. $a,b,c,d$ 中恰有一个为零，另外三个绝对值相等。

在射影空间里，条件 1 是八张平面，条件 2 是六条坐标线，条件 3 是 $16$ 个点。

矩阵 $D(g,h)$ 可以拆成两块：$N_+$ 是 $17\times7$ 矩阵，$N_-$ 是 $10\times6$ 矩阵，$\operatorname{rank}D=\operatorname{rank}N_++\operatorname{rank}N_-$。八张平面之外，$N_+$ 降秩当且仅当条件 2 或条件 3 成立，那里它的前六列已经降秩。八张平面上 $N_-$ 处处降秩。

| 点 | $\operatorname{rank}N_+$ | $\operatorname{rank}N_-$ | $\operatorname{rank}D$ |
|---|---|---|---|
| 三个条件都不成立 | $7$ | $6$ | $13$ |
| 八张平面上的一般点 | $7$ | $5$ | $12$ |
| 至少两个坐标为零 | 不超过 $6$ | 不超过 $5$ | 不超过 $11$ |
| 条件 3 的 $16$ 个点 | $5$ | $4$ | $9$ |

**证据。** 定理的证明写在第 1 至 9 节，命题 3 的证明写在第 10 节。每一步标注证据等级：

- 〔推导〕：步骤在本文写全，可以手工核对；
- 〔精确〕：由程序 `haar-six-moment-strata-identities.py` 用整系数多项式、整数行列式或整数秩核对。程序输出里的节号与式号和本文相同。

证明没有用到浮点数或数值搜索，也没有用结式或 Gröbner 基。另一个程序从定义出发，枚举小素域上 $|g|^2\ne0$ 的全部射线，结果与定理一致，见“复算”一节。枚举只是一致性检验，不是证明的一部分。

**没有回答的问题。** 定理与第 10 节的命题 3 只处理 $h=v_1gv_2$（$v_1,v_2\in\lbrace 1,\mathbf i,\mathbf j,\mathbf k\rbrace$）的标签对，其余标签对本文没有处理；其中另外十二个对合映射已在 `haar-six-moment-twelve-maps.md` 里判定。单看定理，秩等于 $13$ 只说明这十三个数都为零；这些标签对不能实现六次矩，由命题 3 得到，秩小于 $13$ 的点也包括在内。清单见文末。

证明的走向如下。$\Delta$、$\lambda$、$J_1$、$J_2$ 在第 4 节定义。

```
rank D(g,h) < 13
  |
  +-- N_- 降秩
  |     +-- Delta != 0 ------------------> 条件 1 或 2        （第 7 节）
  |     +-- Delta  = 0 ------------------> 条件 1、2 或 3     （第 8 节）
  |
  +-- N_+ 降秩，核向量 (Z, lambda)
        +-- Delta != 0，lambda != 0
        |     +-- J_1 = 0 或 J_2 = 0 ----> 条件 1 或 2        （第 4 节）
        |     +-- J_1、J_2 都不为零
        |           +-- 第 I 型 ---------> 条件 1、2 或矛盾   （第 5 节）
        |           +-- 第 II 型 --------> 条件 1、2 或矛盾   （第 6 节）
        +-- Delta != 0，lambda = 0 ------> 条件 1 或 2        （第 4 节）
        +-- Delta  = 0 ------------------> 条件 1、2 或 3     （第 8 节）

反方向：条件 1 使 N_- 降秩（第 7 节）；条件 2、3 使 D 降秩（第 9 节）
```

## 1. 矩阵 $D(g,h)$ 及其来历

**记号。** 下标 $0,1,2$ 按模 $3$ 计算，$i'=i+1$，$i''=i+2$，其他字母同样。对非零四元数 $q$，$R_q$ 是旋转矩阵，它的三列依次是 $q\mathbf i\bar q$、$q\mathbf j\bar q$、$q\mathbf k\bar q$ 除以 $|q|^2$。记 $R=R_g$，$s_{ip}=R_{ip}^2$。$\mathbf 1$ 是单位矩阵，$\mathbf 1_{pl}$ 是只有第 $p$ 行第 $l$ 列为 $1$、其余为 $0$ 的矩阵。

**五个 $3\times3$ 矩阵。** 对旋转矩阵 $R$，记 $u=R_{ip}$，令

$$
\begin{aligned}
\Lambda_2[i,p]&=4R_{i'p''}R_{i''p'},\\
\Lambda_3[i,p]&=u(s_{i'p'}-s_{i''p'}-s_{i'p''}+s_{i''p''})+2R_{ip'}(R_{i'p}R_{i'p'}-R_{i''p}R_{i''p'})\\
&\quad-2R_{ip''}(R_{i'p}R_{i'p''}-R_{i''p}R_{i''p''})-2u,\\
\Lambda_4[i,p]&=5(u^3-u),\\
B[i,p]&=2u(s_{i'p}-s_{i''p}),\qquad C[i,p]=2u(s_{ip'}-s_{ip''}).
\end{aligned}
$$

**定义。** 对四元数 $q$ 与 $3\times3$ 矩阵 $Z$，用 $R_q$ 的上述五个矩阵作 $27$ 个数

$$
L_q(Z)=\bigl(\Lambda_\alpha Z+(\Lambda_\alpha Z)^{\mathsf T}\ (\alpha=2,3,4),\quad BZ+(CZ)^{\mathsf T}\bigr).
$$

前三个矩阵对称，各取上三角（含对角线）的 $6$ 个元，最后一个取全部 $9$ 个元。$D(g,h)$ 的 $13$ 列依次是 $L_g(\mathbf 1_{pl})$（$p\ne l$，$6$ 列）、$L_h(\mathbf 1_{pl})$（$p\ne l$，$6$ 列）与 $\psi=L_{g\bar h}(\mathbf 1)$。$D(g,h)$ 只依赖 $g,h$ 的射线。

**来历。** 正四面体旋转群 $T$ 有 $12$ 个元。八枚标签对应 $T$ 中的八个三阶旋转。次数为 $1,2,3$ 的调和多项式里，$T$ 的三维标准表示出现四次，基底可取

$$
x_i,\qquad x_{i'}x_{i''},\qquad f_i=x_i(x_{i'}^2-x_{i''}^2),\qquad \tilde f_i=2x_i^3-3x_i(x_{i'}^2+x_{i''}^2).
$$

旋转按 $F(x)\mapsto F(R^{\mathsf T}x)$ 作用。记 $\rho_{\alpha\beta}(q)$ 为 $R_q$ 从第 $\beta$ 份到第 $\alpha$ 份的 $3\times3$ 系数矩阵，$\alpha,\beta=1,2,3,4$，于是 $\rho_{11}(q)=R_q$。直接展开得到

$$
\Lambda_\alpha=2(\rho_{\alpha\alpha}-\rho_{11})\ (\alpha=2,3,4),\qquad B=\tfrac4{15}\rho_{34},\qquad C=4\rho_{43}. \tag{1.1}
$$

〔精确，第 1 节〕因为 $|\tilde f_i|^2=15|f_i|^2$，换成标准正交基后，$B$ 与 $C$ 都是相应块的 $4/\sqrt{15}$ 倍。以下的 $\rho_{\alpha\beta}$ 都用标准正交基，于是 $\rho_{\alpha\beta}(\bar q)=\rho_{\beta\alpha}(q)^{\mathsf T}$。

设 $p$ 是十枚标签上的对称律，总权为 $1$，权可以带符号。标签对 $(x,y)$ 的地址是 $x\bar y$。$p$ 实现六次矩，当且仅当 $\sum_{x,y}p(x,y)\rho(x\bar y)=0$ 在次数 $1,2,3$ 的调和多项式上成立。八枚标签中的每个 $c$ 都满足 $\rho_{\alpha\beta}(c)=\delta_{\alpha\beta}R_c$，而 $R_c$ 是带符号的三阶轮换矩阵，对角线为零。对 $x=g,h$ 令 $Z_x=\sum_cp(x,c)R_c^{\mathsf T}$，它的对角线也为零。矩方程的 $(\alpha,\beta)$ 块是

$$
\sum_{x=g,h}\bigl[\rho_{\alpha\beta}(x)Z_x+(\rho_{\beta\alpha}(x)Z_x)^{\mathsf T}\bigr]+p(g,h)\bigl[\rho_{\alpha\beta}(g\bar h)+\rho_{\beta\alpha}(g\bar h)^{\mathsf T}\bigr]+\delta_{\alpha\beta}K=0.
$$

$K$ 收集两端都在八枚标签中的地址以及 $(g,g)$、$(h,h)$，与 $\alpha$ 无关。取 $(\alpha,\alpha)$ 块减去 $(1,1)$ 块（$\alpha=2,3,4$），再取 $(3,4)$ 块，$K$ 消去，得到

$$
L_g(Z_g)+L_h(Z_h)+p(g,h)\,\psi=0. \tag{1.2}
$$

〔推导〕所以 $\operatorname{rank}D(g,h)=13$ 时，每个实现六次矩的对称律都满足 $Z_g=Z_h=0$ 与 $p(g,h)=0$。其余矩方程在第 10 节用到。

## 2. 拆成两块

由第 9 节的共轭，只需证明 $v=\mathbf i$、$w=\mathbf j$ 的情形。令 $\varepsilon=(1,-1,-1)$，$E=\operatorname{diag}(\varepsilon)=R_{\mathbf i}$。令 $\tau=0$（第 I 型）或 $\tau=2$（第 II 型），$E_\tau$ 是第 $\tau$ 个对角元为 $1$、其余为 $-1$ 的对角矩阵。则 $R_h=E\,R\,E_\tau$。

$R$ 换成 $ERE_\tau$ 时，$\Lambda_2,\Lambda_3,\Lambda_4,B,C$ 的 $(i,p)$ 元与 $R_{ip}$ 乘上同一个符号。所以 $L_h(\mathbf 1_{pl})$ 与 $L_g(\mathbf 1_{pl})$ 在第 $(i,j)$ 行上相差符号 $\varepsilon_i\varepsilon_j$，再乘一个只依赖列的符号。〔精确，第 2 节〕

记 $n$ 为 $R$ 的第 $\tau$ 列，它是单位向量。则

$$
R_{g\bar h}=R\,R_h^{\mathsf T}=(2nn^{\mathsf T}-\mathbf 1)E. \tag{2.1}
$$

记 $q=g\bar h$。由 (2.1) 得 $R_q^{\mathsf T}=E\,R_q\,E$，即 $\bar q$ 与 $\mathbf iq\bar{\mathbf i}$ 给出同一个旋转。$\mathbf i\in T$ 在四份标准表示上都按 $E$ 作用，所以 $\rho_{\beta\alpha}(q)^{\mathsf T}=\rho_{\alpha\beta}(\bar q)=E\,\rho_{\alpha\beta}(q)\,E$。于是 $\psi$ 在 $\varepsilon_i\varepsilon_j=-1$ 的行上为零。〔推导〕〔精确，第 2 节〕

把 $\varepsilon_i\varepsilon_j=1$ 的 $17$ 行叫正行，其余 $10$ 行叫负行。负行在前三组里是 $(0,1),(0,2)$，在末九行里是 $(0,1),(0,2),(1,0),(2,0)$。对前 $12$ 列作和与差，得到

$$
\operatorname{rank}D(g,h)=\operatorname{rank}N_++\operatorname{rank}N_-,
$$

其中 $N_+$ 由六列 $L_g(\mathbf 1_{pl})$ 与 $\psi$ 的正行组成，$N_-$ 由六列 $L_g(\mathbf 1_{pl})$ 的负行组成。〔推导〕

## 3. 六个乘积与八张平面

令 $e_k=\prod_iR_{i,i+k}$，$o_k=\prod_iR_{i,k-i}$，$k=0,1,2$。旋转矩阵等于自己的代数余子式矩阵：$R_{ip}=R_{i'p'}R_{i''p''}-R_{i'p''}R_{i''p'}$。两边乘 $R_{ip}$，得

$$
s_{ip}=e_{p-i}-o_{i+p}. \tag{3.1}
$$

记 $u=R_{ip}$、$l=i+p$、$S=2\Lambda_2+\Lambda_3-\frac95\Lambda_4$，则

$$
B+C=4u(o_{l+2}-o_{l+1}),\qquad S=-6u(o_0+o_1+o_2-3o_l),\qquad \Lambda_4=-5u(1-u^2). \tag{3.2}
$$

前两式组合成

$$
\tfrac18(B+C)-\tfrac1{12}S=u(o_{l+2}-o_l),\qquad -\tfrac18(B+C)-\tfrac1{12}S=u(o_{l+1}-o_l). \tag{3.3}
$$

由 (3.1) 还得到 $e_0-e_1=s_{00}-s_{12}=s_{11}-s_{20}=s_{22}-s_{01}$ 与 $e_0-e_2=s_{00}-s_{21}=s_{11}-s_{02}=s_{22}-s_{10}$，并且

$$
\begin{aligned}
|g|^4(e_0-e_1)&=(a+b+c+d)(a+b-c-d)(a-b+c-d)(a-b-c+d),\\
|g|^4(e_0-e_2)&=(a+b+c-d)(a+b-c+d)(a-b+c+d)(a-b-c-d).
\end{aligned}\tag{3.4}
$$

〔精确，第 3 节〕所以条件 1 成立当且仅当 $e_0=e_1$ 或 $e_0=e_2$。以下说“在平面上”就是指这件事。

**引理 1。** 设 $s_{ip}=1$。若 $i=p$，则 $g$ 至少有两个坐标为零。若 $i\ne p$，则 $g$ 在平面上。

证明。$s_{ip}=1$ 时，第 $i$ 行与第 $p$ 列的其他元都为零。若 $i=p$，$R$ 把一条坐标轴映到自身，$g$ 至少有两个坐标为零；例如 $R_{00}=1$ 给出 $c=d=0$，$R_{00}=-1$ 给出 $a=b=0$。若 $i\ne p$，令 $k=p-i\in\lbrace 1,2\rbrace $，$k^*$ 是 $\lbrace 1,2\rbrace $ 中的另一个。$e_0$ 与 $e_{k^*}$ 各含第 $i$ 行的一个零元，所以 $e_0=e_{k^*}=0$。〔推导〕

**引理 2。** 设 $i\ne j$ 且 $R_{ij}=R_{ji}=0$。则 $g$ 至少有两个坐标为零。

证明。设 $k$ 是第三个下标。第 $i,j$ 两行正交给出 $R_{ik}R_{jk}=0$，所以 $s_{ii}=1$ 或 $s_{jj}=1$。用引理 1。〔推导〕

## 4. 正块：核向量的方程

$N_+$ 降秩，当且仅当有不全为零的 $(Z,\lambda)$，$Z$ 的对角线为零，使 $L_g(Z)=\lambda\psi$ 在全部正行上成立。

**对角行。** 令 $M_r=n_r^2$，于是 $M_0+M_1+M_2=1$。对 $r=0,1,2$ 令

$$
X_r=R_{rr'}Z_{r'r},\qquad Y_r=R_{rr''}Z_{r''r}.
$$

第 $(r,r)$ 行只含 $Z_{r'r}$ 与 $Z_{r''r}$。把 (3.3) 用在 $R$ 上，也用在 (2.1) 的旋转上，并用 $o_{2r}=e_0-s_{rr}$，得

$$
(s_{r''r''}-s_{rr})X_r+(s_{r'r'}-s_{r''r''})Y_r=4\lambda\varepsilon_r(2M_r-1)M_{r''}(M_{r'}-M_r), \tag{4.1}
$$

$$
(s_{r''r''}-s_{r'r'})X_r+(s_{r'r'}-s_{rr})Y_r=4\lambda\varepsilon_r(2M_r-1)M_{r'}(M_{r''}-M_r). \tag{4.2}
$$

$\Lambda_4$ 的行给出

$$
(1-s_{rr'})X_r+(1-s_{rr''})Y_r=4\lambda\varepsilon_r(2M_r-1)M_r(1-M_r). \tag{4.3}
$$

**第 $(1,2)$、$(2,1)$ 行。** 令 $P_1=R_{10}Z_{02}+R_{22}Z_{21}$，$P_2=R_{11}Z_{12}+R_{20}Z_{01}$，则

$$
\begin{aligned}
(s_{22}-s_{00})P_1+(s_{11}-s_{22})P_2&=-16\lambda n_1n_2M_2(M_1-M_0),\\
(s_{22}-s_{11})P_1+(s_{11}-s_{00})P_2&=-16\lambda n_1n_2M_1(M_2-M_0).
\end{aligned}\tag{4.4}
$$

〔精确，第 4 节〕

**解线性行。** (4.1)、(4.2) 的行列式对每个 $r$ 都是

$$
\Delta=\tfrac12\bigl[(s_{00}-s_{11})^2+(s_{11}-s_{22})^2+(s_{22}-s_{00})^2\bigr],
$$

(4.4) 的行列式也是它。令

$$
\begin{aligned}
J_1&=M_0M_1(s_{11}-s_{22})+M_1M_2(s_{22}-s_{00})+M_2M_0(s_{00}-s_{11}),\\
J_2&=M_0M_1(s_{00}-s_{22})+M_1M_2(s_{11}-s_{00})+M_2M_0(s_{22}-s_{11}).
\end{aligned}
$$

$\Delta\ne0$ 时

$$
X_r=4\lambda\varepsilon_r(2M_r-1)\frac{J_1}\Delta,\qquad Y_r=4\lambda\varepsilon_r(2M_r-1)\frac{J_2}\Delta\qquad(r=0,1,2), \tag{4.5}
$$

$$
P_1=-16\lambda n_1n_2\frac{J_1}\Delta,\qquad P_2=-16\lambda n_1n_2\frac{J_2}\Delta. \tag{4.6}
$$

〔精确，第 4 节〕代入 (4.3)，得 $\lambda(2M_r-1)f_r=0$，其中 $f_r=(1-s_{rr'})J_1+(1-s_{rr''})J_2-\Delta M_r(1-M_r)$。作为恒等式有 $f_0=f_1=f_2$。〔精确，第 4 节〕$M_0+M_1+M_2=1$，所以某个 $M_r\ne\frac12$。于是 $\lambda\ne0$ 时，对每个 $r$

$$
(1-s_{rr'})J_1+(1-s_{rr''})J_2=\Delta M_r(1-M_r). \tag{4.7}
$$

**命题 1。** 设 $\Delta\ne0$，$g$ 不在平面上，且 $N_+$ 降秩。则 $g$ 至少有两个坐标为零。

证明分五种情形。前四种 $\lambda\ne0$。

*情形一：$J_1=J_2=0$。* 由 (4.7)，每个 $M_r$ 是 $0$ 或 $1$，所以某个 $M_r=s_{r\tau}=1$。用引理 1。〔推导〕

*情形二：$J_1=0\ne J_2$。* 取 $r=\tau+1$，则 $r''=\tau$，$s_{rr''}=M_r$。(4.7) 给出 $M_{\tau+1}=1$ 或 $J_2=\Delta M_{\tau+1}$。前者用引理 1。后者 $M_{\tau+1}\ne0$，对 $r=\tau$ 与 $r=\tau+2$，(4.7) 成为 $(1-s_{rr''})M_{\tau+1}=M_r(1-M_r)$。$1-M_r$ 等于另外两个 $M$ 之和，第 $r$ 行的平方和为 $1$，整理得

$$
M_{\tau+1}\,s_{\tau,\tau+1}=M_\tau M_{\tau+2}=M_{\tau+1}\,s_{\tau+2,\tau+2}.
$$

所以 $s_{\tau,\tau+1}=s_{\tau+2,\tau+2}$。由 (3.1) 这就是 $e_1=e_0$，$g$ 在平面上，与假设矛盾。〔推导〕

*情形三：$J_2=0\ne J_1$。* 取 $r=\tau+2$，则 $r'=\tau$。同样的计算给出 $M_{\tau+2}=1$（用引理 1），或 $s_{\tau,\tau+2}=s_{\tau+1,\tau+1}$，即 $e_2=e_0$，矛盾。〔推导〕

*情形四：$J_1J_2\ne0$。* $P_1$ 乘 $R_{12}R_{20}$ 后只含 $X_1=R_{12}Z_{21}$ 与 $X_2=R_{20}Z_{02}$；$P_2$ 乘 $R_{10}R_{21}$ 后只含 $Y_1=R_{10}Z_{01}$ 与 $Y_2=R_{21}Z_{12}$。代入 (4.5)、(4.6)，约去 $\lambda J_1/\Delta$ 与 $\lambda J_2/\Delta$，得

$$
(2M_2-1)R_{10}R_{12}+(2M_1-1)R_{20}R_{22}=4n_1n_2R_{12}R_{20}, \tag{4.8}
$$

$$
(2M_2-1)R_{10}R_{11}+(2M_1-1)R_{20}R_{21}=4n_1n_2R_{10}R_{21}. \tag{4.9}
$$

〔推导〕第 5 节处理第 I 型，第 6 节处理第 II 型。

*情形五：$\lambda=0$。* 由 (4.5) 全部 $X_r=Y_r=0$，而 $Z\ne0$。所以有 $r$ 使 $Z_{r'r}$、$Z_{r''r}$ 不全为零。$\Lambda_2$ 的第 $(r,r)$ 行给出

$$
R_{r'r}R_{r''r''}Z_{r'r}+R_{r'r'}R_{r''r}Z_{r''r}=0.
$$

- 两个都不为零：$R_{rr'}=R_{rr''}=0$，$s_{rr}=1$，用引理 1。
- 只有 $Z_{r'r}\ne0$：$R_{rr'}=0$ 且 $R_{r'r}R_{r''r''}=0$。若 $R_{r'r}=0$，用引理 2。若 $R_{r''r''}=0$，则 $e_0=e_1=0$，在平面上。
- 只有 $Z_{r''r}\ne0$：$R_{rr''}=0$ 且 $R_{r'r'}R_{r''r}=0$。若 $R_{r''r}=0$，用引理 2。若 $R_{r'r'}=0$，则 $e_0=e_2=0$，在平面上。〔推导〕

## 5. 情形四，第 I 型

这里 $n$ 是第 $0$ 列。记 $x=M_1=s_{10}$，$y=M_2=s_{20}$。(4.8)、(4.9) 成为

$$
(2x-1)R_{20}R_{22}=(2y+1)R_{10}R_{12},\qquad (2y-1)R_{10}R_{11}=(2x+1)R_{20}R_{21}. \tag{5.1}
$$

若 $x=0$，则 $R_{20}R_{22}=R_{20}R_{21}=0$，所以 $R_{20}=0$（于是 $s_{00}=1$）或 $s_{20}=1$。若 $y=0$，则 $R_{10}R_{12}=R_{10}R_{11}=0$，所以 $R_{10}=0$（于是 $s_{00}=1$）或 $s_{10}=1$。两种情形都由引理 1 结束。〔推导〕

设 $x,y>0$。(5.1) 给出实数 $\mu,\nu$ 使

$$
(R_{11},R_{21})=\mu\bigl((2x+1)R_{20},(2y-1)R_{10}\bigr),\qquad (R_{12},R_{22})=\nu\bigl((2x-1)R_{20},(2y+1)R_{10}\bigr).
$$

第 $1,2$ 行的长度为 $1$，这是 $\mu^2,\nu^2$ 的线性方程组，行列式 $8xy(x+y)(1+4xy)>0$。解出后代入两行正交的条件，得

$$
4xy+x+y=1,\qquad \mu^2=\nu^2=\frac1{2(x+y)}. \tag{5.2}
$$

令 $t=4xy$，则 $t=1-x-y=s_{00}$，$0<t<1$。在曲线 (5.2) 上，$f_r$ 的公共值 $f$ 与 $x-y$ 满足

$$
16f=-t(8t^2-29t+11),\qquad (x-y)^2=t^2-3t+1. \tag{5.3}
$$

〔精确，第 5 节〕由 $t^2-3t+1\ge0$ 与 $t<1$ 得 $t\le(3-\sqrt5)/2<\frac35$。所以

$$
8t^2-29t+11=8(t^2-3t+1)+(3-5t)>0,
$$

$f<0$，与 (4.7) 矛盾。〔推导〕

## 6. 情形四，第 II 型

这里 $n$ 是第 $2$ 列。记 $P=M_1=s_{12}$，$Q=M_2=s_{22}$。(4.8) 成为

$$
(2Q-1)R_{10}R_{12}=(1+2P)R_{20}R_{22}. \tag{6.1}
$$

- $P=Q=0$：$s_{02}=1$。
- $P=0\ne Q$：由 (6.1) $R_{20}=0$，由 (4.9) $(2Q-1)R_{10}R_{11}=0$。若 $R_{10}=0$，则 $s_{00}=1$。若 $R_{11}=0$，则 $s_{10}=1$。若 $Q=\frac12$，则 $s_{21}=\frac12$，第 $1,2$ 行正交给出 $R_{11}R_{21}=0$，仍有 $R_{11}=0$。
- $Q=0\ne P$：由 (6.1) $R_{10}=0$，由 (4.9) $(2P-1)R_{20}R_{21}=0$。若 $R_{20}=0$，则 $s_{00}=1$。若 $R_{21}=0$，则 $s_{20}=1$。若 $P=\frac12$，则 $s_{11}=\frac12$，第 $1,2$ 行正交给出 $R_{21}=0$。

以上都由引理 1 结束。〔推导〕

设 $P,Q>0$。(6.1) 给出实数 $l$ 使 $(R_{10},R_{20})=l\bigl((1+2P)R_{22},(2Q-1)R_{12}\bigr)$。$l=0$ 时 $s_{00}=1$，用引理 1。设 $l\ne0$。第 $1,2$ 行正交给出

$$
R_{11}R_{21}=-R_{12}R_{22}\bigl(1-l^2(1+2P)(1-2Q)\bigr).
$$

两边平方，并用这两行的长度为 $1$，得

$$
l^2(P+Q)(1-P-Q+4PQ)=1-P-Q. \tag{6.2}
$$

(4.9) 乘 $R_{21}$，代入 $R_{11}R_{21}$ 的表达式与 $s_{21}=1-Q-l^2(1-2Q)^2P$，约去 $lR_{12}$，再用 (6.2)，得

$$
Q(P+Q)(1+4PQ)(1+P-Q)=0. \tag{6.3}
$$

〔精确，第 6 节〕$P,Q>0$，所以 $Q=1+P>1$，与 $Q\le1$ 矛盾。〔推导〕

第 4 至 6 节合起来证明了命题 1。

## 7. 负块

**命题 2。** 设 $\Delta\ne0$，$g$ 不在平面上，且 $N_-$ 降秩。则 $g$ 至少有两个坐标为零。

证明。设 $Z\ne0$，对角线为零，$L_g(Z)=0$ 在负行上成立。对 $j=1,2$ 令 $U_k=R_{0k}Z_{kj}+R_{j,k-j}Z_{k-j,0}$。把 (3.3) 用在第 $(0,j)$、$(j,0)$ 行，得

$$
\sum_k(o_{k+2}-o_k)U_k=0,\qquad \sum_k(o_{k+1}-o_k)U_k=0. \tag{7.1}
$$

两个系数向量的叉积是 $\Delta\,(1,1,1)$。〔精确，第 7 节〕所以 $U_0=U_1=U_2$。又 $U_j=R_{0j}Z_{jj}+R_{j0}Z_{00}=0$，因此全部 $U_k=0$，即

$$
R_{00}Z_{01}=-R_{12}Z_{20},\quad R_{02}Z_{21}=-R_{11}Z_{10},\quad R_{00}Z_{02}=-R_{21}Z_{10},\quad R_{01}Z_{12}=-R_{22}Z_{20}. \tag{7.2}
$$

把 (7.2) 代入 $\Lambda_4$ 的第 $(0,1)$、$(0,2)$ 行，用第 3 节的平方差，得

$$
R_{11}\xi=R_{12}\eta,\qquad R_{21}\xi=R_{22}\eta,\qquad \xi=(e_0-e_2)Z_{10},\quad \eta=(e_0-e_1)Z_{20}. \tag{7.3}
$$

系数行列式除符号外是 $R_{11}R_{22}-R_{12}R_{21}=R_{00}$。〔推导〕〔精确，第 7 节〕

- $R_{00}\ne0$：$Z_{10}=Z_{20}=0$，由 (7.2) $Z_{01}=Z_{02}=0$。剩下 $Z_{21}$ 与 $Z_{12}$。若 $Z_{21}\ne0$，则 $R_{02}=0$，$\Lambda_2$ 的第 $(0,1)$ 行给出 $R_{11}R_{20}=0$：$R_{20}=0$ 时用引理 2，$R_{11}=0$ 时 $e_0=e_2=0$，在平面上。若 $Z_{12}\ne0$，则 $R_{01}=0$，$\Lambda_2$ 的第 $(0,2)$ 行给出 $R_{10}R_{22}=0$：$R_{10}=0$ 时用引理 2，$R_{22}=0$ 时 $e_0=e_1=0$，在平面上。
- $R_{00}=0$：$e_0=0$。不在平面上，所以 $e_1,e_2\ne0$，$R$ 的六个非对角元都不为零。由 (7.2) 依次得 $Z_{20}=Z_{10}=0$、$Z_{21}=Z_{12}=0$。$\Lambda_2$ 的第 $(0,1)$、$(0,2)$ 行给出 $R_{12}R_{21}Z_{01}=R_{12}R_{21}Z_{02}=0$，所以 $Z=0$，矛盾。〔推导〕

**平面上。** 下面两个向量在相应的平面上满足全部负行的方程，没有写出的元为零：

$$
\begin{aligned}
e_0=e_1:&\quad Z_{01}=-R_{01}R_{12},\quad Z_{20}=R_{00}R_{01},\quad Z_{12}=-R_{00}R_{22};\\
e_0=e_2:&\quad Z_{10}=R_{00}R_{02},\quad Z_{21}=-R_{00}R_{11},\quad Z_{02}=-R_{02}R_{21}.
\end{aligned}\tag{7.4}
$$

它们在八张平面的每一张上都不恒为零。〔精确，第 7 节〕所以每张平面的一个稠密子集上 $\operatorname{rank}N_-\le5$。秩不超过 $5$ 是闭条件，因此整张平面上 $\operatorname{rank}N_-\le5$，$\operatorname{rank}D\le12$。〔推导〕程序在每张平面上取一个整点，算得 $N_+$、$N_-$、$D$ 的秩是 $7,5,12$。秩不小于某个数是开条件，所以每张平面的一般点上恰好是这些值。〔精确，第 9 节〕

## 8. $\Delta=0$ 的点

$\Delta$ 是平方和，$\Delta=0$ 当且仅当 $s_{00}=s_{11}=s_{22}$。由

$$
|g|^4(s_{00}-s_{11})=4(b^2-c^2)(a^2-d^2),\qquad |g|^4(s_{11}-s_{22})=4(c^2-d^2)(a^2-b^2), \tag{8.1}
$$

这等价于四个坐标中有三个绝对值相等。〔精确，第 8 节〕〔推导〕若这三个坐标都为零，条件 2 成立。否则归一化后 $g$ 的四个坐标是 $x,\pm1,\pm1,\pm1$，$x$ 可以在任一位置，共 $16$ 条线。线上 $|g|^2=x^2+3$，没有实零点。

**正块，$\lambda\ne0$。** (4.1)、(4.2) 的左边为零。取 $M_r$ 最小的 $r$，则 $M_r\le\frac13$，$2M_r-1\ne0$，所以 $M_{r''}(M_{r'}-M_r)=M_{r'}(M_{r''}-M_r)=0$。若 $M_r=0$，则 $M_{r'}M_{r''}=0$，剩下的一个 $M$ 等于 $1$，用引理 1。若 $M_r>0$，则三个 $M$ 都等于 $\frac13$。在这 $16$ 条线上 $s_{ip}$ 只依赖 $p-i$〔精确，第 8 节〕，所以全部 $s_{ip}=\frac13$。这时第 $0,1$ 行的内积是三个 $\pm\frac13$ 之和，不等于零，矛盾。〔推导〕

**正块，$\lambda=0$。** 对每个 $r$，$\Lambda_2$ 与 $\Lambda_4$ 的第 $(r,r)$ 行是 $Z_{r'r},Z_{r''r}$ 的两个方程，行列式是非零常数乘

$$
x(x^2-1)^3(x^2+3)\big/|g|^{12}. \tag{8.2}
$$

**负块。** $\Lambda_2$、$\Lambda_4$ 的第 $(0,1)$、$(0,2)$ 行，加上末九行中 $(0,j)$ 与 $(j,0)$ 两行之差（$j=1,2$），是六个未知数的六个方程，行列式是非零常数乘

$$
x^2(x^2-9)(x^2-1)^8(x^2+3)^3\big/|g|^{36}. \tag{8.3}
$$

〔精确，第 8 节〕所以只有 $x=0,\pm1,\pm3$ 时可能降秩。$x=0$ 是条件 3。$x=\pm1$ 与 $x=\pm3$ 时有 $1+1-1-1=0$ 与 $3-1-1-1=0$，都在平面上。〔推导〕

命题 1、命题 2 与本节合起来：若 $\operatorname{rank}D(g,h)<13$，则条件 1、2、3 之一成立。

## 9. 反方向与九个映射

**反方向。** 条件 1 由第 7 节给出。条件 2 是六条坐标线。取 $g$ 的两个非零坐标为 $1$ 与 $z$，$D$ 的任一子式乘以 $|g|$ 的适当幂后是 $z$ 的多项式，次数不超过 $84$。程序在 $z=0,1,\dots,84$ 上算出 $\operatorname{rank}D\le11$，所以整条线上如此；端点由秩的闭性得到（那里 $g$ 在 $T$ 中，$D=0$）。$N_+$、它的前六列、$N_-$ 的秩用同样的办法得到，依次不超过 $6$、$5$、$5$。条件 3 的 $16$ 个点逐个计算：$N_+$ 的秩是 $5$，它的前六列是 $4$，$N_-$ 是 $4$，$D$ 是 $9$。〔精确，第 9 节〕

**九个映射。** 取 $t=1+\mathbf i$ 或 $t=1+\mathbf i+\mathbf j+\mathbf k$，把 $g,h$ 同时换成 $tg\bar t,th\bar t$。$D$ 只改变行、列的次序与符号。〔精确，第 9 节〕这两个元生成的群以带符号置换作用在 $\lbrace \mathbf i,\mathbf j,\mathbf k\rbrace $ 上。对任意 $v\ne w$，群中有元素把 $\mathbf i$ 送到 $\pm v$，同时把 $\mathbf j$ 送到 $\pm w$；这些符号至多改变 $h$ 的符号，不改变射线。群对 $(b,c,d)$ 的作用也是带符号置换，三个条件不变。所以由 $v=\mathbf i$、$w=\mathbf j$ 的情形得到全部九个映射。〔推导〕定理证完。

**另外六个映射。** $h=gv$ 与 $h=vg$（$v\in\lbrace \mathbf i,\mathbf j,\mathbf k\rbrace $）时 $D(g,h)$ 处处降秩。前者 $R_h$ 与 $R_g$ 只差列的符号，$L_h(\mathbf 1_{pl})=\pm L_g(\mathbf 1_{pl})$，秩不超过 $7$。后者 $g\bar h$ 与 $v$ 同射线，而第 1 节的五个矩阵在 $T$ 上都为零，所以 $\psi=0$，秩不超过 $12$。〔推导〕命题 3 也包括这六个映射。

## 10. 这些标签对都不能实现六次矩

**命题 3。** 设 $g$ 是非零实四元数，$v_1,v_2\in V=\lbrace 1,\mathbf i,\mathbf j,\mathbf k\rbrace$ 不都是 $1$，$h=v_1gv_2$。在八枚标签加上 $g,h$ 的十枚标签上，没有实权律实现 Haar 六次矩。权可以带符号，律可以不对称。

这十五个映射是定理中的九个，加上第 9 节末的 $h=vg$ 与 $h=gv$。命题不要求 $\operatorname{rank}D=13$，也包括条件 1、2、3 成立的点。证明不用第 2 至 7 节，只引用代数余子式恒等式与 (8.1)。标记 L1 至 L6 是程序 `lemma_check.py` 的段号。

想法：六次矩方程对每个六次型成立，所以对“一个坐标的平方乘四次型”也成立。取沿 $v_1$ 的坐标。它在 $g\bar h$ 上为零，或者 $g\bar h$ 就是射线 $v_1$，不是新的点。所以 $p(g,h)$ 不再单独出现，剩下一个四次矩问题。

**化为四次矩。** 以下只看射线，型在射线上取单位代表的值，$dq$ 是 Haar 概率测度。记 $U$ 为八枚标签的射线集合，$V$ 从左或从右乘都保持 $U$。用 $1+\mathbf j$ 或 $1+\mathbf k$ 作共轭，保持 $U$、$V$ 与 $dq$，并把 $\mathbf k$ 或 $\mathbf j$ 换成 $\pm\mathbf i$，所以只需看 $v_1=1$ 与 $v_1=\mathbf i$。设律 $p$ 实现六次矩，$\mu$ 是在射线 $x\bar y$ 上放权 $p(x,y)$ 所得的测度。

- $v_1=1$：$g\bar h=g\bar v_2\bar g$ 的实部为零。令 $\nu=q_0^2\mu$。
- $v_1=\mathbf i$：令 $\nu$ 为 $q_1^2\mu$ 在 $q\mapsto\bar{\mathbf i}q$ 下的像。因为 $q_1(q)=q_0(\bar{\mathbf i}q)$，所以 $q_1(g\bar h)=-q_0(g\bar v_2\bar g)$。$v_2\ne1$ 时它为零；$v_2=1$ 时 $g\bar h$ 是射线 $\mathbf i$，移到 $1$。

其余权不为零的地址（$v_1=\mathbf i$ 时指移动之后）都在 $1$、$U$、$gU$、$\mathbf igU$ 以及后两者的共轭之中。所以 $\nu$ 支在

$$
A_g=\lbrace 1\rbrace\cup U\cup gU\cup U\bar g\cup\mathbf igU\cup U\bar g\bar{\mathbf i}
$$

上，并且对每个四次型 $f$ 有

$$
\int f\,d\nu=\int q_0^2f\,dq. \tag{10.1}
$$

〔推导〕〔精确，L1〕命题 3 由下面的引理得到。

**引理 3。** 对每个非零实四元数 $g$，$A_g$ 上没有实测度 $\nu$ 满足 (10.1)。

**方程。** $A_g$ 与 (10.1) 的右边在 $q\mapsto\bar q$ 和 $q\mapsto\mathbf iq\bar{\mathbf i}$ 下都不变，所以可设 $\nu$ 也不变。于是 $\nu$ 由三种权给出：$1$ 上的权 $\nu_1$；各个 $c\in U$ 上的权 $\nu_c$；对每个 $c\in U$，在 $gc$、$\overline{gc}$、$\mathbf igc\bar{\mathbf i}$、$\mathbf i\overline{gc}\,\bar{\mathbf i}$ 上各放一份的权 $z_c$。记 $R=R_g$，$\lvert R_c\rvert$ 为逐元取绝对值，

$$
Z=\sum_cz_cR_c,\qquad \Pi=\tfrac14\Lambda_2,\ \text{即}\ \Pi_{ip}=R_{i'p''}R_{i''p'}.
$$

$R_c$ 是带符号的三阶轮换矩阵，符号之积为 $1$，所以 $Z$ 的对角线为零。$\sum_cz_c\lvert R_c\rvert$ 在 $(i',i)$ 处的元与 $i$ 无关，记作 $\alpha$；在 $(i'',i)$ 处的记作 $\beta$。

下面四族函数乘 $|q|^4$ 后都是四次型。因为 $4q_0^2=|q|^2(1+\operatorname{tr}R_q)$，(10.1) 的右边由正交关系得到。

| $R_q$ 的函数 | 在 $1$ 上 | 在 $c$ 上 | 在 $z_c$ 的四个点上求和 | 右边乘 $96$ |
|---|---|---|---|---|
| $R_{ip}$ | $\delta_{ip}$ | $(R_c)_{ip}$ | $(1+\varepsilon_i\varepsilon_p)[(RR_c)_{ip}+(RR_c)_{pi}]$ | $8\delta_{ip}$ |
| $Y_{ip}=R_{i'p'}R_{i''p''}+R_{i''p'}R_{i'p''}$ | $\delta_{ip}$ | $(R_c)_{ip}$ | $(1+\varepsilon_i\varepsilon_p)[(YR_c)_{ip}+(YR_c)_{pi}]$ | $0$ |
| $s_{ip}=R_{ip}^2$ | $\delta_{ip}$ | $\lvert R_c\rvert_{ip}$ | $2\sum_k(s_{ik}\lvert R_c\rvert_{kp}+s_{pk}\lvert R_c\rvert_{ki})$ | $8$ |
| $W_{ip}=R_{ip'}R_{ip''}$ | $0$ | $0$ | $(1+\varepsilon_p)[(WR_c)_{ip}+\sum_k\lvert R_c\rvert_{ki}R_{p'k}R_{p''k}]$ | $0$ |

〔推导〕〔精确，L2〕把 $\nu$ 乘上 $96$。由代数余子式恒等式，$Y=R+2\Pi$。取第二行减第一行的 $(i,i)$ 元与 $(1,2)$ 元，再取第一、三行的 $(i,i)$ 元与第四行的 $(i,0)$ 元，得到下列方程，其中 $i=0,1,2$：

$$
\begin{aligned}
&(\Pi Z)_{ii}=-1,\qquad(\Pi Z)_{12}+(\Pi Z)_{21}=0, &&(10.2)\\
&\nu_1+4(RZ)_{ii}=8, &&(10.3)\\
&\nu_1+4(\alpha s_{ii'}+\beta s_{ii''})=8, &&(10.4)\\
&R_{i0}(R_{i2}Z_{10}+R_{i1}Z_{20})+\alpha R_{1i'}R_{2i'}+\beta R_{1i''}R_{2i''}=0. &&(10.5)
\end{aligned}
$$

〔精确，L5〕以下证明它们没有解。

**分两种情形。** *$\alpha=\beta=0$，或者 $s_{00}=s_{11}=s_{22}$。* 记 $t_i=1-s_{ii}=s_{ii'}+s_{ii''}$。(10.4) 说 $\alpha s_{ii'}+\beta s_{ii''}$ 等于常数 $k$。若 $\alpha=\beta\ne0$，则 $t_i=k/\alpha$。若 $\alpha\ne\beta$，解出 $(\alpha-\beta)s_{ii'}=k-\beta t_i$、$(\alpha-\beta)s_{ii''}=\alpha t_i-k$，代入第 $p$ 列的和 $t_p=s_{p''p}+s_{p'p}$，得 $\alpha\omega_p=-\beta\omega_{p''}$，其中 $\omega_p=t_{p'}-t_p$。绕一圈得 $(\alpha^3+\beta^3)\omega_p=0$。所以三个 $\omega_p$ 都为零，或者 $\alpha=-\beta\ne0$；后者使三个 $\omega_p$ 相等，而它们的和为零，仍然都为零。〔推导〕

**情形一：$\alpha=\beta=0$。** 由 (10.4)、(10.3)，$\nu_1=8$，$(RZ)_{ii}=0$。取 (10.2)、(10.3) 的 $i=0$ 一式，以及 (10.5) 的三个式子：

$$
\begin{aligned}
&R_{10}R_{22}Z_{10}+R_{20}R_{11}Z_{20}=-1,\qquad R_{01}Z_{10}+R_{02}Z_{20}=0,\\
&R_{i0}(R_{i2}Z_{10}+R_{i1}Z_{20})=0\quad(i=0,1,2).
\end{aligned}\tag{10.6}
$$

第一式说明 $(Z_{10},Z_{20})\ne0$。

- *$R_{00}=0$。* 由第二式，$(Z_{10},Z_{20})=\lambda(R_{02},-R_{01})$，$\lambda\ne0$。第 $i=1,2$ 行与第 $0$ 行正交，所以 $(R_{i1},R_{i2})=\rho_i(R_{02},-R_{01})$。第一式成为 $\lambda R_{01}R_{02}(R_{10}\rho_2+R_{20}\rho_1)=1$，所以 $R_{01}R_{02}\ne0$；第三式给出 $R_{10}\rho_1=R_{20}\rho_2=0$。又 $R_{i0}^2+\rho_i^2=1$，$R_{10}^2+R_{20}^2=1$，所以 $R_{10}=\rho_2=0$ 或 $R_{20}=\rho_1=0$。前者 $R_{22}=0$，于是 $(\Pi Z)_{11}=R_{22}R_{01}Z_{01}+R_{21}R_{00}Z_{21}=0$；后者 $R_{11}=0$，于是 $(\Pi Z)_{22}=R_{02}R_{11}Z_{02}+R_{00}R_{12}Z_{12}=0$。都与 (10.2) 矛盾。
- *$R_{00}\ne0$。* 第二式与第三式的 $i=0$ 一式给出 $R_{01}^2=R_{02}^2$。若两者为零，则 $R_{10}=R_{20}=0$，与第一式矛盾。所以 $R_{02}=-\sigma R_{01}\ne0$，$\sigma=\pm1$，$Z_{10}=\sigma Z_{20}$。对 $R_{i0}\ne0$ 的每一行，第三式给出 $R_{i2}=-\sigma R_{i1}$。三行都如此时后两列成比例，不可能；$R_{10}=R_{20}=0$ 时 $R_{00}=\pm1$，$R_{01}=0$，也不可能。所以 $R_{10},R_{20}$ 恰有一个为零。用 $1+\mathbf i$ 作共轭，$A_g$ 与 (10.1) 的形状不变，下标 $1,2$ 互换，所以可设 $R_{10}=0$。由正交性，存在 $\theta$ 使

$$
R=\begin{pmatrix}\cos\theta&x&-\sigma x\\0&m&\sigma m\\\sin\theta&y&-\sigma y\end{pmatrix},\qquad 2m^2=1,\quad 2x^2=\sin^2\theta,\quad 2y^2=\cos^2\theta,\quad 2xy=-\sin\theta\cos\theta,
$$

  并且 $\sin\theta,\cos\theta,x,y$ 都不为零。$(RZ)_{11}=0$ 给出 $Z_{21}=0$，$(\Pi Z)_{11}=-1$ 给出 $Z_{01}=\sigma/(xy)$。$(RZ)_{22}=0$ 与 $(\Pi Z)_{22}=-1$，即 $Z_{02}\sin\theta+yZ_{12}=0$ 与 $\sigma m(Z_{12}\cos\theta-xZ_{02})=-1$，给出 $Z_{12}=-2\sigma/(m\cos\theta)$、$Z_{02}=-\sigma/(mx)$。于是

$$
(\Pi Z)_{12}+(\Pi Z)_{21}=-\sigma xyZ_{02}-\sigma xZ_{12}\sin\theta-\sigma xmZ_{01}=\frac ym+\frac{2x\sin\theta}{m\cos\theta}-\frac my=-\frac{3\sin^2\theta}{2my}\ne0,
$$

  与 (10.2) 矛盾。〔推导〕〔精确，L3〕

**情形二：$s_{00}=s_{11}=s_{22}$。** 由 (8.1)，$g$ 有三个坐标绝对值相等。把 $g$ 换成 $v_1gv_2$（$v_1,v_2\in V$），$A_g$ 只作共轭 $x\mapsto v_1x\bar v_1$，(10.1) 的右边不变。这样可以移动坐标、改变符号，所以可设 $g=x+y(\mathbf i+\mathbf j+\mathbf k)$。这时

$$
R_{ip}=r_{p-i},\qquad r_0+r_1+r_2=1,\qquad r_0r_1+r_1r_2+r_2r_0=0,\qquad \Pi_{ip}=r_{p-i+1}r_{p-i-1}.
$$

记 $\xi_i=Z_{i'i}$，$\eta_i=Z_{i''i}$。(10.2)、(10.3) 的 $(i,i)$ 式是

$$
r_0(r_2\xi_i+r_1\eta_i)=-1,\qquad r_1\xi_i+r_2\eta_i=\tfrac14(8-\nu_1). \tag{10.7}
$$

所以 $r_0\ne0$，$r_1,r_2$ 不都为零。$r_1+r_2$ 也不为零，否则 $r_1r_2=-r_0(r_1+r_2)=0$，两者都为零。

- *$r_1\ne r_2$。* 这时 $r_1^2\ne r_2^2$，(10.7) 唯一确定 $\xi_i,\eta_i$，它们与 $i$ 无关，记作 $\xi,\eta$。(10.2) 的第二式是 $r_0(r_1\xi+r_2\eta)+r_1r_2(\xi+\eta)=0$。减去 $(\xi+\eta)(r_0r_1+r_1r_2+r_2r_0)=0$，得 $-r_0(r_2\xi+r_1\eta)=0$，与 (10.7) 矛盾。
- *$r_1=r_2$。* 这时 $r_0=-\frac13$，$r_1=r_2=\frac23$。(10.7) 给出 $\xi_i+\eta_i=\frac92$，$\nu_1=-4$；(10.4) 给出 $\alpha+\beta=\frac{27}4$；(10.5) 的 $i=0$ 一式是 $-\frac29(\xi_0+\eta_0+\alpha+\beta)=0$。矛盾。

〔推导〕〔精确，L3〕引理 3 与命题 3 证完。

**怎样检验引理 3。** 证明只在一处用到实系数：由 $\alpha^3+\beta^3=0$ 推出 $\alpha=-\beta$。其余步骤在特征大于 $5$ 的域上都成立。所以它预言：$p\equiv2\pmod3$、$p>5$ 时，$\mathbb F_p$ 上每条 $|g|^2\ne0$ 的射线都使 (10.1) 无解。`lemma_census.py` 用完整的 $35$ 个四次矩方程穷举了 $p=11,17,23,29,41,47$ 的全部射线，结果如此；$p\equiv1\pmod3$ 的 $7,13,19,31,37$ 上也没有可解的射线。特征 $5$ 必须排除：情形二末尾的 $\frac92+\frac{27}4=\frac{45}4$ 这时为零。$\mathbb F_5$ 上恰有 $16$ 条可解的射线，正是一个坐标为零、另外三个相等或相反的那 $16$ 条。〔精确〕浮点搜索不适合检验它：四次矩的残差在 $g=1+(\sqrt2-1)\mathbf i$ 等处附近趋于零，所需的权趋于无穷〔浮点〕，而在这些点上精确无解〔精确，L6〕。

**第二条证明。** 同一结论也由多项式恒等式得到，与上面的论证无关。对每个映射有六次型 $F_g(q)=\sum_m\Phi_m(a,b,c,d)\,q^m$，$\Phi_m$ 是 $2K$ 次整系数多项式，使得 $F_g$ 在全部 $100$ 个地址上恒为零，并且

$$
\int F_g(q)\,dq=C\,|g|^{2K-6}\bigl(|g|^6-\operatorname{perm}(|g|^2R_g)\bigr),\qquad C>0. \tag{10.8}
$$

〔精确〕系数在子目录 `haar-six-moment-fifteen-maps/` 的三个文件里：`cert_I.json`（$h=vg\bar v$ 与 $h=vg$，$K=6$）、`cert_II.json`（$h=vg\bar vw$，$K=5$）、`cert_gV.json`（$h=gv$，$K=3$）；同型的其余映射由共轭得到。又有恒等式

$$
1-(\operatorname{perm}R)^2=15\sum_i(R_{i0}R_{i1}R_{i2})^2+\sum_iA_i^2, \tag{10.9}
$$

$A_i$ 是乘积 $\Theta=\prod_k\bigl(\sum_lR_{lk}x_l\bigr)$ 中 $x_ix_{i'}^2$ 与 $x_ix_{i''}^2$ 的系数之差。〔精确〕所以 $\operatorname{perm}R\le1$。等号成立时，$\Theta$ 的 $x_i^3$ 系数 $R_{i0}R_{i1}R_{i2}$ 与 $A_i$ 都为零。三个线性式两两正交，$\Theta$ 是调和的，于是 $x_ix_{i'}^2$ 与 $x_ix_{i''}^2$ 的系数也都为零，$\Theta=x_0x_1x_2$。由唯一分解，$R$ 是带符号的置换矩阵，符号之积为 $1$；$\det R=1$ 说明置换是偶的，所以 $g$ 是十二条 Hurwitz 射线之一。其余的 $g$ 使 (10.8) 大于零，而律给出 $\int F_g=\sum p(x,y)F_g(x\bar y)/|x\bar y|^6=0$，矛盾。$g$ 是 Hurwitz 射线时，全部地址也是 Hurwitz 射线，六次型 $|q|^6-\operatorname{perm}(|q|^2R_q)$ 在它们上面为零，平均却是 $1$，同样矛盾。〔推导〕三张证书另由一份独立编写的程序 `independent-check.py` 在随机整数点上用整数运算核对：四个代表映射 $h=\mathbf ig\bar{\mathbf i}$、$h=\mathbf ig$、$h=\mathbf ig\mathbf k$、$h=g\mathbf i$ 上，$F_g$ 在全部地址上为零，(10.8) 的常数 $C$ 依次是 $\tfrac{6720163928079697}{32}$、同一个数、$\tfrac{561}2$ 与 $\tfrac1{384}$；(10.9)、十二条 Hurwitz 射线上 $\operatorname{perm}(|q|^2R_q)=|q|^6$ 以及 $\operatorname{perm}(|q|^2R_q)$ 的 Haar 平均为零也在其中。〔精确〕其余映射由保持八枚标签的八面体共轭得到：这些共轭把 $(v_1,v_2)$ 的十五种取法分成四个轨道，代表正是上面四个。〔推导〕

**附注。** 取 $\nu=q_0^2\mu$ 的论证对十二枚标签 $U\cup\lbrace g,g\mathbf i,g\mathbf j,g\mathbf k\rbrace$ 同样成立，所以它们也没有实权律。左边的陪集不同：$g=2+\mathbf i+\mathbf j+\mathbf k$ 时，八枚标签加上 $g,\mathbf ig,\mathbf jg,\mathbf kg$ 有实权律。〔精确，L4〕复数域上的情形没有讨论。

**九个映射的另一条论证。** 定理中的九个映射还有一条较长的论证：$\operatorname{rank}N_+=7$ 时 $R_g$ 有一个元是 $\pm1$；秩小于 $7$ 时 $g$ 落在 $18$ 条线、条件 3 的 $16$ 个点或八张平面上的圆锥曲线上，逐一精确判定都无解。两位读者核对过，这里没有收录；命题 3 不依赖它。

## 复算

三个程序与本文放在同一目录：

- `haar-six-moment-strata-recheck.py`：总核对，依次运行下面两个程序和十五个对照。
- `haar-six-moment-strata-identities.py`：本文标为〔精确〕的全部恒等式、行列式与秩，共 $39$ 项，约一秒。
- `haar-six-moment-strata-direct.py`：直接从旋转在调和多项式上的作用造 $D(g,h)$，不用第 1 节的公式。它在 $p=19,31,37,43$ 上枚举 $\mathbb P^3(\mathbb F_p)$ 中 $|g|^2\ne0$ 的全部射线，把 $\operatorname{rank}D<13$ 的集合与定理的三个条件比较，并检查两块的秩；再在整数点上算有理数域上的精确秩。约一分钟。

在实验仓根目录运行：

```sh
python3 experiments/ch39-omega-research/replay/haar-six-moment-strata-recheck.py
```

需要 `python-flint` 与 `numpy`。可以从任何目录启动。加 `--quick` 时枚举只用 $p=19$。全部通过时退出码为 $0$，最后一行是 `RESULT: as stated`；否则最后一行是 `RESULT: FAILED`，退出码为 $1$。

本机记录：Python 3.13.18、python-flint 0.9.0、numpy 2.5.3，4 核，负载约 11。总核对墙钟 104.9 秒，加 `--quick` 时 32.9 秒，退出码都是 $0$。

第 10 节的程序在子目录 `haar-six-moment-fifteen-maps/` 里：

- `recheck.py`：总核对。先核手算证明的全部等式（`lemma_check.py`）和引理在有限域上的穷举（`lemma_census.py`），再重新求出三张证书并与归档的文件逐字节比较（`make_cert.py`、`make_cert_gV.py`），然后用两种办法核对证书（`check_cert.py`、`check_cert_grid.py`、`check_cert_gV.py`），最后是九个改错一处的对照。共十七项，约两分钟。
- `independent-check.py`：独立编写，只用 Python 整数，在随机整数点上核对三张证书、(10.9) 与 Hurwitz 射线上的结论，并带两个必须失败的对照。约一秒。

```sh
python3 experiments/ch39-omega-research/replay/haar-six-moment-fifteen-maps/recheck.py
python3 experiments/ch39-omega-research/replay/haar-six-moment-fifteen-maps/independent-check.py
```

两个程序都以退出码 $0$ 和末行 `RESULT: as stated` 表示通过。下面几段说的是第 1 至 9 节的三个程序。

十五个对照各改错一处，例如矩阵一块的符号、一个系数、一条平面方程，或在预言里漏掉一类点。改错后的程序必须正常结束并报告失败，对照才算通过。

在 $\mathbb F_{37}$ 上，枚举在三个条件之外还找到 $32$ 条降秩射线，都满足 $\Delta=0$ 而 $s_{00},s_{11},s_{22}$ 不全相等。实数域上 $\Delta$ 是平方和，不会出现这种点。

**实系数用在哪里。** 引理 1 用到实数的平方和，第 5、6 节用到 $x,y,P,Q>0$，第 8 节用到 $\Delta$ 是平方和。在复数域上定理不成立。例如取 $a=1$，$b^4-2(\sqrt3-1)b^2+1=0$，再取 $c,d$ 满足 $cd=\mathrm ib$、$c^2+d^2=1+b^2$、$c^2-d^2=-\mathrm i(2+\sqrt3)(1-b^2)$。这时 $|g|^2$、四个坐标与八个线性式都不为零，$\Delta=0$ 而 $s_{00}\ne s_{11}$，$\operatorname{rank}D(g,h)=12$。$\mathbb F_{37}$ 上多出的 $32$ 条射线就是这组复点的约化。这个反例由第二位读者找到，并在 $\mathbb Q$ 上的 $32$ 维代数里精确算秩；程序在 `haar-six-moment-involution-strata-check/`：`z3_complex_exact.py` 算秩，约一分钟；`z4_match.py` 核对 $\mathbb F_{37}$ 与 $\mathbb F_{61}$ 上多出的射线正是这组点的约化，约十秒。它们不在总核对之内。〔精确〕

## 没有核到的部分

- 〔推导〕步骤是书面推导，没有形式化。第 1 至 9 节由两位读者各自重推过全部步骤。第 10 节的手算证明后来由另外两位读者各自从头重推（`haar-six-moment-twelve-maps-review.md` 第 5 节、`haar-six-moment-remaining-maps-review.md` 第 1.2 节），它的全部等式由程序精确核对；证书那条证明的三张证书由两份独立编写的程序核对，收尾的等号情形是书面推导，有两位读者。程序只核对恒等式、行列式、秩与证书。
- $h=v_1gv_2$（$v_1,v_2\in\lbrace 1,\mathbf i,\mathbf j,\mathbf k\rbrace$）以外的标签对，(1.2) 之外的矩方程没有讨论，本文没有说它们能不能实现六次矩。

## 仍然开放

- 本文没有处理另外十二个映射：$h=eg\bar e$ 与 $h=eg\bar e\,u$，其中 $e$ 取 $\mathbf i\pm\mathbf j$、$\mathbf i\pm\mathbf k$、$\mathbf j\pm\mathbf k$，$u$ 是与 $e$ 正交的那个虚单位。它们已在 `haar-six-moment-twelve-maps.md` 里判定：有实权律，当且仅当 $g$ 在八条射线 $ec$ 上，$c$ 取八枚标签。
- 一般位置的标签对 $(g,h)$ 没有处理。这时有六个参数，第 2 节的拆分不适用。
- 恰加两枚有理单位标签能否实现完整的 Haar 六次矩，仍然没有答案。
