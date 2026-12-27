# 另外十二个对合映射：秩的分类，以及有没有律

证据标记：

- 〔推导〕：步骤在本文写全，可以手工核对。
- 〔精确〕：整系数多项式恒等式、整数行列式或整数秩，由 `recheck.py` 核对，括号里是阶段名。
- 〔引〕：引用别处的结果，写明出处。

第 1、2、9.3 节印出的公式另由 `note` 阶段重新录入，与证书所用的矩阵逐项比较。本文没有用到浮点数，也没有用结式消元。有限域与小整数的枚举只是一致性检验，不是证明的一部分。

“前一份说明”指 `haar-six-moment-involution-strata.md`。本文由一位作者写成。第二位读者逐步重推了全部步骤，并另写程序核对，复核在 `haar-six-moment-twelve-maps-review.md`。复核指出的表述问题已在本文改正。

## 0 结论

八枚标签是 $1\pm\mathbf i\pm\mathbf j\pm\mathbf k$（只看射线），记作 $U$。再加两枚标签 $g=(a,b,c,d)\ne0$ 与 $h$，系数都是实数。前一份说明没有处理的十二个对合映射是

$$h=eg\bar e\,u,\qquad e\in\lbrace\mathbf i\pm\mathbf j,\ \mathbf i\pm\mathbf k,\ \mathbf j\pm\mathbf k\rbrace,\quad u=1\ \text{或与}\ e\ \text{正交的那个虚单位},$$

这里的虚单位指 $\mathbf i,\mathbf j,\mathbf k$ 之一。一共十二个映射，程序里称为第 5 类。代表是 $e=\mathbf i+\mathbf j$、$u=1$，即 $h=\sigma(g)=(a,c,b,-d)$。$D(g,h)$ 是前一份说明第 1 节的 $27\times13$ 矩阵，$\operatorname{rank}D=\operatorname{rank}N_p+\operatorname{rank}N_m$。

**定理 A（秩）。** 设 $h=\sigma(g)$。$\operatorname{rank}D(g,h)<13$ 当且仅当下列之一成立：

1. $g$ 在八张平面 $a=\pm b$、$a=\pm c$、$b=\pm d$、$c=\pm d$ 之一上；
2. $g$ 在八条直线之一上：$\lbrace b=c=0\rbrace$、$\lbrace a=d=0\rbrace$、$\lbrace b=c,d=0\rbrace$、$\lbrace a=0,b=-c\rbrace$、$\lbrace c=0,d=a\rbrace$、$\lbrace b=0,d=-a\rbrace$、$\lbrace c=0,d=-a\rbrace$、$\lbrace b=0,d=a\rbrace$；
3. $g$ 是四个点 $(0,1,1,\pm2)$、$(2,\pm1,\mp1,0)$ 之一。

平面之外，$\operatorname{rank}N_p<7$ 当且仅当条件 2 或 3 成立；$\operatorname{rank}N_m<6$ 当且仅当 $g$ 在前六条直线上，或是八个点 $(0,1,1,\pm2)$、$(2,\pm1,\mp1,0)$、$(1,\pm2,0,-1)$、$(1,0,\pm2,1)$ 之一。

**推论。** 平面之外 $\operatorname{rank}N_p<7$ 的点都在第 8 节列出的十四条直线上。

**定理 B（有没有律）。** 设 $h=eg\bar e\,u$ 是十二个映射之一，$g$ 是非零实四元数。在十枚标签 $U\cup\lbrace g,h\rbrace$ 上（标签按名字计，允许同射线），存在实权律实现 Haar 六次矩，当且仅当 $g$ 是八条射线 $ec$（$c\in U$）之一。权可以带符号，律可以不对称。对代表映射，这八条射线是 $1\pm\mathbf i$、$1\pm\mathbf j$、$\mathbf i\pm\mathbf k$、$\mathbf j\pm\mathbf k$，那里有正的对称律。

八条射线的 $|g|^2$ 都是 $2$ 乘一个平方数，所以没有有理单位代表。于是十二个映射上，两枚有理单位标签都不能实现六次矩。

定理 A 与定理 B 回答的是两个问题。定理 A 问一组 $27$ 个方程何时有非零解，定理 B 问律是否存在。秩小于 $13$ 不等于有律。

```
g 实，h = σ(g)
  │
  ├─ rank N_p < 7，核向量 (Z, λ)，g 不在平面上
  │    ├─ λ ≠ 0 ──证书 lambda──▶ Φ = 0 ──实性 r² ≤ 1/2──▶ 4 条直线        第 3 节
  │    └─ λ = 0 ┐
  ├─ rank N_m < 6 ┴─证书 p1–p3、m1–m3─▶ Θ = 0 ─▶ b = c ─▶ 6 条直线、8 个点   第 4、5 节
  │
  └─ 有律？
       ├─ 平面外，rank N_p = 7 ──手算──▶ R_g 有一个元是 ±1 ──▶ 矛盾          第 9.2 节
       ├─ 平面外，rank N_p < 7 ──四次矩，手算──▶ 矛盾                       第 9.4 节
       └─ 平面上 ──四次矩，证书 P1、P2、P4──▶ 只剩 8 条射线，那里确实有律    第 9.5、9.6 节
```

## 1 记号

下标 $0,1,2$ 按模 $3$ 计算，$i'=i+1$，$i''=i+2$。$N=|g|^2$，$R=R_g$ 是 $x\mapsto gx\bar g/N$ 的矩阵，$s_{ij}=R_{ij}^2$。令

$$P=\begin{pmatrix}0&1&0\\1&0&0\\0&0&-1\end{pmatrix}=R_e,\qquad R_{\sigma(g)}=PRP,$$

$$n=\tfrac1{\sqrt2}R(1,1,0)^{\mathsf T},\quad M_i=n_i^2,\quad p=s_{00}-s_{22},\quad q=s_{11}-s_{22},\quad\Omega=4(M_0M_1+M_1M_2+M_2M_0)-1 .$$

三个多项式贯穿全文：

$$\Pi=(a^2-b^2)(a^2-c^2)(b^2-d^2)(c^2-d^2),\qquad\Theta=(b^2-c^2)(a^2-d^2),\qquad\Phi=ab-ac+bd+cd .$$

$\Pi\ne0$ 就是“$g$ 不在八张平面上”。并且

$$N^4pq=16\,\Pi,\qquad N^2(p-q)=4\,\Theta,\qquad R_{20}+R_{21}=2\Phi/N .$$

〔精确，`rows`〕

**矩阵。** $L_q(Z)$ 是前一份说明第 1 节的 $27$ 个数，$\psi=L_{g\bar h}(\mathbf 1)$，$Z$ 是对角线为零的 $3\times3$ 矩阵，列序是 $Z_{01},Z_{02},Z_{10},Z_{12},Z_{20},Z_{21}$。有一个常数整数矩阵 $A$，$A^2=\mathbf 1$，使

$$L_{\sigma(g)}(PZP)=A\,L_g(Z),\qquad A\psi=\psi .\tag{1.1}$$

〔精确，`rows`〕所以 $L_g(Z)+L_h(PZ'P)+\lambda\psi=\tfrac12(1+A)L_g(Z+Z')+\lambda\psi+\tfrac12(1-A)L_g(Z-Z')$，前两项在 $A=1$ 的部分，后一项在 $A=-1$ 的部分。取两部分的基，得到 $16\times7$ 的 $N_p$（六列 $Z$ 加一列 $\psi$）与 $11\times6$ 的 $N_m$，$\operatorname{rank}D=\operatorname{rank}N_p+\operatorname{rank}N_m$。〔推导〕$N_p$ 的前六列记作 $N_Z$，核向量记作 $(Z,\lambda)$。

**对称。** 除 $\sigma$ 外还用三个映射：

$$\tau(g)=(a,-b,-c,d),\qquad\rho(g)=g\mathbf i=(-b,a,d,-c),\qquad\kappa(g)=g\mathbf k=(-d,c,-b,a).$$

第 2 节的每一行 $\mathrm{ROW}_k$ 在 $\sigma,\tau,\kappa$ 下满足 $\mathrm{ROW}_k(\gamma g)\,Q_\gamma=\pm\mathrm{ROW}_k(g)$，$Q_\gamma$ 是列的带号置换；$\rho$ 只对 $Z$ 的六列成立。$N,\Pi,\Theta$ 在四个映射下最多变号，$\Phi$ 在 $\sigma,\tau,\kappa$ 下最多变号。〔精确，`rows`〕所以 $\operatorname{rank}N_Z$ 与 $\operatorname{rank}N_m$ 在四个映射下不变，$\operatorname{rank}N_p$ 在 $\sigma,\tau,\kappa$ 下不变。

## 2 行

**$N_p$ 的 16 行**（左边等于零）。前 11 行的形式取自同目录的 `nice.py`。

$K$ 行，不含 $Z_{02},Z_{12}$：

$$
\begin{aligned}
\text{(i)}\ &p(R_{01}Z_{10}-R_{12}Z_{21})-q(R_{02}Z_{20}-R_{10}Z_{01}),\\
\text{(ii)}\ &-qR_{01}Z_{10}+(q-p)R_{02}Z_{20}+(p-q)R_{12}Z_{21}-pR_{10}Z_{01}+4n_0n_1\Omega\lambda,\\
\text{(iii)}\ &(1-s_{01})R_{01}Z_{10}+(1-s_{02})R_{02}Z_{20}+(1-s_{12})R_{12}Z_{21}+(1-s_{10})R_{10}Z_{01}+4n_0n_1(1-4M_0M_1)\lambda,\\
\text{(iv)}\ &R_{10}R_{22}Z_{10}+R_{11}R_{20}Z_{20}+R_{21}R_{00}Z_{21}+R_{22}R_{01}Z_{01}-8n_0n_1M_2\lambda,\\
\text{(v)}\ &(2p-q)(R_{00}Z_{01}+R_{12}Z_{20})+(2q-p)(R_{02}Z_{21}+R_{11}Z_{10})+4M_2\Omega\lambda,\\
\text{(vi)}\ &(1-s_{00})R_{00}Z_{01}+(1-s_{02})R_{02}Z_{21}+(1-s_{11})R_{11}Z_{10}+(1-s_{12})R_{12}Z_{20}+4\textstyle\sum_{i=0,1}(2M_i-1)M_i(1-M_i)\lambda,\\
\text{(vii)}\ &R_{12}R_{21}Z_{01}+R_{11}R_{20}Z_{21}+R_{20}R_{02}Z_{10}+R_{21}R_{00}Z_{20}-2M_2(1-2M_2)\lambda,\\
\text{(vi+viii)}\ &(s_{02}+s_{10})(R_{00}Z_{01}+R_{12}Z_{20})+(s_{01}+s_{12})(R_{02}Z_{21}+R_{11}Z_{10})-16M_0M_1M_2\lambda .
\end{aligned}
$$

$A$ 行，只含 $Z_{02},Z_{12},\lambda$：

$$
\begin{aligned}
\text{(A-S)}\ &(2q-p)R_{20}Z_{02}+(2p-q)R_{21}Z_{12}-2(1-2M_2)\Omega\lambda,\\
\text{(A-4)}\ &(1-s_{20})R_{20}Z_{02}+(1-s_{21})R_{21}Z_{12}+4(1-2M_2)M_2(1-M_2)\lambda,\\
\text{(A-2)}\ &R_{02}R_{11}Z_{02}+R_{00}R_{12}Z_{12}+(2M_0-1)(2M_1-1)\lambda .
\end{aligned}
$$

$R$ 行。令 $c_{ij}=(1-s_{ij})R_{ij}$，$\Pi_{ij}=R_{i'j''}R_{i''j'}$，$\beta_{ij}=R_{ij}(s_{i'j}-s_{i''j}-s_{ij'}+s_{ij''})$，$\Pi^*_{ij},\beta^*_{ij}$ 是同样的式子用 $R_{g\bar h}=(2nn^{\mathsf T}-\mathbf 1)P$ 的元写成：

$$
\begin{aligned}
\text{(R1)}\ &[(p-q)R_{00}+qR_{10}]Z_{02}+[(p-q)R_{11}-pR_{01}]Z_{12}+(p-q)(R_{21}Z_{10}+R_{20}Z_{01})-pR_{22}Z_{20}+qR_{22}Z_{21}+4\Omega n_2(n_1-n_0)\lambda,\\
\text{(R2)}\ &p\,[(R_{00}+R_{10})Z_{02}+R_{21}Z_{10}+R_{22}Z_{21}]-q\,[(R_{01}+R_{11})Z_{12}+R_{22}Z_{20}+R_{20}Z_{01}],\\
\text{(R3)}\ &(c_{00}-c_{10})Z_{02}+(c_{01}-c_{11})Z_{12}+c_{21}Z_{10}+c_{22}Z_{20}-c_{20}Z_{01}-c_{22}Z_{21}+4n_2[n_1(1-4M_1M_2)-n_0(1-4M_0M_2)]\lambda,\\
\text{(R4)}\ &(\Pi_{00}-\Pi_{10})Z_{02}+(\Pi_{01}-\Pi_{11})Z_{12}+\Pi_{21}Z_{10}+\Pi_{22}Z_{20}-\Pi_{20}Z_{01}-\Pi_{22}Z_{21}+(\Pi^*_{02}+\Pi^*_{20}-\Pi^*_{12}-\Pi^*_{21})\lambda,\\
\text{(R5)}\ &(\beta_{00}+\beta_{10})Z_{02}+(\beta_{01}+\beta_{11})Z_{12}-\beta_{21}Z_{10}-\beta_{22}Z_{20}-\beta_{20}Z_{01}-\beta_{22}Z_{21}+(\beta^*_{02}-\beta^*_{20}+\beta^*_{12}-\beta^*_{21})\lambda .
\end{aligned}
$$

证书里的 $\mathrm{ROW}_k$ 是整系数多项式行：把上面第 $k$ 行的 $Z$ 系数乘 $N^3$、$\lambda$ 系数乘 $N^6$；(iv)、(vii)、(A-2)、(R4) 四行再除以 $N$。它们由 $N_p$ 乘常数可逆矩阵、再把列乘正数得到，所以秩与核是否为零都不变。〔精确，`rows`〕

**$N_m$ 的 11 行。** 记 $S^\alpha=\Lambda_\alpha Z+(\Lambda_\alpha Z)^{\mathsf T}$，$\mathcal M=BZ+(CZ)^{\mathsf T}$（前一份说明第 1 节的五个矩阵）。11 个 $A$-反不变泛函是

$$d_\alpha=S^\alpha_{00}-S^\alpha_{11},\quad r_\alpha=S^\alpha_{02}+S^\alpha_{12}\ (\alpha=2,3,4),\quad dm=\mathcal M_{00}+\mathcal M_{11},\quad m22=\mathcal M_{22},\quad km=\mathcal M_{01}+\mathcal M_{10},\quad rm1=\mathcal M_{02}-\mathcal M_{12},\quad rm2=\mathcal M_{20}-\mathcal M_{21}.$$

$\mathrm{ROW}_k$ 是它们在 $N^3L_g(Z)$ 上的值，再除以公因子：$d_2$ 除 $16N$，$r_2$ 除 $8N$，$d_3,r_3,d_4,r_4$ 除 $4,2,20,10$，$dm,m22,km,rm1,rm2$ 除 $32,32,16,4,4$。$d_\alpha,dm,km$ 五行不含 $Z_{02},Z_{12}$。〔精确，`rows`〕

**证书。** 一张证书是整系数多项式组 $y_k(a,b,c,d)$，满足恒等式 $\sum_ky_k\mathrm{ROW}_k=m\cdot F\cdot\mathbf e_c$：除第 $c$ 列外全为零，第 $c$ 列是正整数 $m$ 乘多项式 $F$。所以核向量的第 $c$ 个坐标在 $F(g)\ne0$ 处为零。$y_k$ 的系数在 `cert5.txt`，由格约化找到。它们怎样找到与正确性无关，`recheck.py` 把每张证书完整乘开比较。

| 证书 | 用到的列 | $c$ | $m\cdot F$ | 用到的行 |
|---|---|---|---|---|
| `lambda` | 全部 7 列 | $\lambda$ | $2944\,N^6\Pi\Phi^3$ | $N_p$ 的 16 行 |
| `p1` | 6 列 $Z$ | $Z_{10}$ | $96\,N^2\Pi\Theta$ | $N_p$ 的 16 行 |
| `p2` | $Z_{20},Z_{21}$ | $Z_{20}$ | $4\,N^4\Theta$ | $K$ 行 |
| `p3` | $Z_{02},Z_{12}$ | $Z_{02}$ | $16\,N^2\Theta^2$ | $A$、$R$ 行 |
| `m1` | 6 列 $Z$ | $Z_{10}$ | $144\,N^4\Pi\Theta$ | $N_m$ 的 11 行 |
| `m2` | $Z_{20},Z_{21}$ | $Z_{20}$ | $12\,N^3\Pi\Theta$ | $d_\alpha,dm,km$ |
| `m3` | $Z_{02},Z_{12}$ | $Z_{02}$ | $16\,N^3\Pi\Theta$ | $r_\alpha,m22,rm1,rm2$ |

〔精确，`cert`；同一阶段还用另一条路核对：行直接由 $D(g,h)$ 的整数列算出，在 9 位数坐标的随机整数点上比较〕

## 3 $\lambda\ne0$ 的核向量

设 $g$ 不在平面上，$(Z,\lambda)\in\ker N_p$，$\lambda\ne0$。

**第一步。** 证书 `lambda` 给出 $N^6\Pi\Phi^3\lambda=0$，所以 $\Phi=0$。〔精确〕

**第二步。** 设 $\Phi=0$，记 $r=R_{20}$。这时 $R_{21}=-r$，第 $2$ 行是单位向量，所以 $2r^2+R_{22}^2=1$，

$$r^2\le\tfrac12.\tag{3.1}$$

又有 $n_2=0$。记 $\omega=n_0^2-n_1^2$，则

$$R_{02}R_{11}+R_{00}R_{12}=r\omega,\qquad p-q=r^2\omega,\qquad\Omega=(2M_0-1)(2M_1-1)=-\omega^2 .$$

〔精确，`n20`〕把 $\lambda$ 换成 $-\lambda$，三个 $A$ 行成为

$$
\begin{aligned}
(1-r^2)\,r\,(Z_{02}-Z_{12})&=0,\\
r\,[(2q-p)Z_{02}-(2p-q)Z_{12}]&=2\lambda\omega^2,\\
R_{02}R_{11}Z_{02}+R_{00}R_{12}Z_{12}&=-\lambda\omega^2 .
\end{aligned}
$$

假设 $\omega\ne0$。第二式说明 $r\ne0$，由 (3.1) 又有 $1-r^2\ne0$，于是第一式给出 $Z_{02}=Z_{12}=z$。代入后两式：

$$-3r^3\omega z=2\lambda\omega^2,\qquad r\omega z=-\lambda\omega^2 .$$

后一式乘 $3r^2$ 与前一式相加，得 $2\lambda\omega^2=3r^2\lambda\omega^2$，即 $r^2=\tfrac23$，与 (3.1) 矛盾。所以 $\omega=0$。〔推导〕〔精确，`n20`：三行合成一个恒等式，$\lambda\omega^2(2-3r^2)(1-r^2)=0$〕

**第三步。** $\Phi=\langle(a,d),(b-c,b+c)\rangle$。$\Phi=0$ 的实点都可以写成

$$a=2u_1v_1,\quad d=2u_1v_2,\quad b=u_2(v_2-v_1),\quad c=-u_2(v_1+v_2),\qquad(v_1,v_2)\ne0,$$

这时 $2N^2\omega=-32\,v_1v_2(v_1^2-v_2^2)(2u_1^2+u_2^2)^2$。$g\ne0$ 时最后的括号大于零，所以 $\omega=0$ 只有四种情形：$v_1=0$、$v_2=0$、$v_1=\pm v_2$。它们是四条直线

$$\lbrace a=0,b=-c\rbrace,\quad\lbrace b=c,d=0\rbrace,\quad\lbrace b=0,d=a\rbrace,\quad\lbrace c=0,d=-a\rbrace.\tag{3.2}$$

〔推导〕〔精确，`n20`〕在这四条直线上 $h$ 与 $g$ 或 $\mathbf kg$ 是同一条射线，$\psi$ 恒为零，所以那里 $\operatorname{rank}N_p\le6$。〔精确，`lines`〕

**实性用在哪里。** 只有两处：$N>0$ 与平方和非零，以及 (3.1)。复数域没有讨论。

## 4 $\lambda=0$ 的核向量与 $N_m$：$\Theta\ne0$

设 $\Pi\Theta\ne0$。对 $N_Z$ 的核向量 $Z$：

- `p1` 给出 $Z_{10}=0$。把恒等式中的 $g$ 换成 $\sigma(g)$，由等变性得 $Z_{01}=0$。
- $K$ 行不含 $Z_{02},Z_{12}$，所以 `p2` 给出 $Z_{20}=0$，再用 $\sigma$ 得 $Z_{21}=0$。
- 只剩 $Z_{02},Z_{12}$。`p3` 给出 $Z_{02}=0$，再用 $\sigma$ 得 $Z_{12}=0$。

$N_m$ 同样依次用 `m1`、`m2`、`m3`。所以平面外 $\operatorname{rank}N_Z<6$ 或 $\operatorname{rank}N_m<6$ 时必有 $\Theta=0$。〔推导〕〔精确，`cert`〕

## 5 $\Theta=0$

$\Theta=0$ 是四张平面 $b=\pm c$、$a=\pm d$。$\tau,\rho,\kappa$ 的复合把每一张都变到 $b=c$〔精确，`planes`〕，所以只看 $b=c$，这时 $\Pi=\mathrm{PL}^2$，$\mathrm{PL}=(a^2-b^2)(b^2-d^2)$。

- **$abd\ne0$。** 六张证书给出：$N_Z$ 的核向量满足 $128\,\mathrm{PL}\,a^2b^2d^2\,Z_c=0$，$N_m$ 的核向量满足 $192\,N\,\mathrm{PL}\,a^2b^2d^2\,Z_c=0$，$c=10,20,02$。另外三个坐标由 $\sigma$ 得到，$\sigma$ 把 $b=c$ 映到自身。所以平面外两块都满秩。〔精确，`planes`〕
- **$b=0$。** 直线 $\lbrace b=c=0\rbrace$。
- **$d=0$。** 直线 $\lbrace b=c,d=0\rbrace$。
- **$a=0$，$b\ne0$。** 直线 $(0,1,1,x)$。$6\times6$ 子式的最大公因子是

  $$N_Z:\ x^5(x^2-1)(x^2-4),\qquad N_m:\ x^5(x^2-1)^3(x^2-4).$$

  $x=0$ 在直线 $\lbrace a=d=0\rbrace$ 上，$x=\pm1$ 在平面上，$x=\pm2$ 是两个点 $(0,1,1,\pm2)$，那里两块的秩都是 $5$。〔精确，`planes`〕`planes` 阶段取 $400$ 个随机子式，只说明真正的最大公因子整除所印的多项式，论证也只需要这一半。复核程序 `review/a3_sections.py` 对全部子式（$8008$ 个与 $462$ 个）算过，所印的就是最大公因子。

直线 $\lbrace b=c=0\rbrace$ 与 $\lbrace b=c,d=0\rbrace$ 在 $\sigma,\tau,\rho,\kappa$ 下的轨道恰是定理 A 的前六条直线，$(0,1,1,2)$ 的轨道恰是定理 A 末尾的八个点。〔精确，`planes`〕

## 6 反方向与秩

- **平面。** $N_m$ 在每张平面上有一个常数核向量，例如 $a=b$ 上是 $(1,0,0,1,1,0)$，所以 $\operatorname{rank}N_m\le5$。
- **前六条直线。** $Z_{20}=Z_{21}=1$、其余为零是 $N_p$ 的核向量（$\lambda=0$）；$Z_{20}=-Z_{21}=1$ 是 $N_m$ 的核向量。
- **直线 (3.2)。** $\psi=0$，所以 $\operatorname{rank}N_p\le6$。

〔精确，`lines`，都是多项式恒等式〕与第 3 至 5 节合起来就是定理 A。〔推导〕

| 位置 | $\operatorname{rank}N_p$ | $\operatorname{rank}N_m$ | $\operatorname{rank}D$ |
|---|---|---|---|
| 一般射线 | 7 | 6 | 13 |
| 平面上的一般点 | 7 | 5 | 12 |
| $\lbrace b=c=0\rbrace$、$\lbrace a=d=0\rbrace$ 的一般点 | 6 | 5 | 11 |
| $\lbrace b=c,d=0\rbrace$、$\lbrace a=0,b=-c\rbrace$ 的一般点 | 3 | 3 | 6 |
| $\lbrace c=0,d=a\rbrace$、$\lbrace b=0,d=-a\rbrace$ 的一般点 | 4 | 3 | 7 |
| $\lbrace c=0,d=-a\rbrace$、$\lbrace b=0,d=a\rbrace$ 的一般点 | 6 | 6 | 12 |
| $(0,1,1,\pm2)$、$(2,\pm1,\mp1,0)$ | 6 | 5 | 11 |
| $(1,\pm2,0,-1)$、$(1,0,\pm2,1)$ | 5 | 5 | 10 |

〔精确，`lines`〕“一般点”指 $\mathbb Q(x)$ 上的秩：平面与一般射线由常数核向量给出上界，由一个整数点给出下界；八条直线取 $85$ 个整数参数，超过 $13$ 阶以内任一子式的次数 $84$。

## 7 第二型与十二个映射

**$h=\sigma(g)\mathbf k=(d,b,-c,a)$。** 右乘 $\mathbf i$ 保持 $U$，不改变任何地址 $x\bar y$，并且 $h\mathbf i=\pm\sigma(g\mathbf i)$。$L_{g\mathbf i}(\mathbf 1_{pl})=\pm L_g(\mathbf 1_{pl})$。所以 $\operatorname{rank}D(g,\sigma(g)\mathbf k)=\operatorname{rank}D(g\mathbf i,\sigma(g\mathbf i))$，定理 A 对 $g\mathbf i$ 使用。写出来：秩小于 $13$ 当且仅当 $g$ 在同样的八张平面上，或在定理 A 的前六条直线与 $\lbrace d=0,b=-c\rbrace$、$\lbrace a=0,b=c\rbrace$ 上，或是四个点 $(1,\pm2,0,-1)$、$(1,0,\pm2,1)$ 之一。〔推导〕〔精确，`maps`〕

**其余映射。** 令 $M:g\mapsto og\bar o\,v$，$o$ 取 24 条八面体射线，$v\in\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$。这样的 $M$ 有 $96$ 个，$M\sigma M^{-1}$ 恰好给出十二个映射。〔精确，`maps`〕作为射线，$(Mx)\overline{(My)}=o(x\bar y)\bar o$，$oU\bar o=U$，$Uv=U$，所以 $M$ 把标签集 $U\cup\lbrace g,h\rbrace$ 变成 $U\cup\lbrace Mg,Mh\rbrace$，“有没有律”不变。〔推导〕

$\operatorname{rank}D$ 在 $M$ 下也不变。右乘 $v$ 与右乘 $\mathbf i$ 相同，只改变列的符号。共轭时 $R_o$ 是带号置换矩阵，$L_{og\bar o}(R_oZR_o^{\mathsf T})$ 由 $L_g(Z)$ 经 $27$ 行的一个带号置换得到，这个置换与 $g$ 无关，$\psi$ 也受同一个置换。对 $o=1+\mathbf i$ 与 $o=1+\mathbf i+\mathbf j+\mathbf k$ 核对成恒等式，它们生成全部 $24$ 条八面体射线。〔推导〕〔精确，`maps`〕所以定理 A 经 $M$ 搬到十二个映射。另对十二个映射各取 $36$ 条整数射线重算，秩全部一致。〔精确，`maps`，抽查〕

这 $96$ 个映射里恰有 $27$ 个射影对合：前一份说明命题 3 的十五个 $v_1gv_2$，以及这十二个。〔精确，`maps`〕

## 8 平面外的降秩点都在十四条直线上

十四条直线是 $\lbrace b=c=0\rbrace$、$\lbrace a=d=0\rbrace$，再加十二条：从 $a=0$、$d=0$、$d=a$、$d=-a$ 中取一个条件，从 $b=0$、$c=0$、$c=b$、$c=-b$ 中取一个条件，这样的十六条直线里有四条在八张平面内（$\lbrace a=b=0\rbrace$、$\lbrace a=c=0\rbrace$、$\lbrace b=d=0\rbrace$、$\lbrace c=d=0\rbrace$），其余十二条不在。

定理 A 的八条直线都在这十四条之中。〔精确，`p4`〕四个点也在：$(0,1,1,\pm2)$ 在 $\lbrace a=0,c=b\rbrace$ 上，$(2,\pm1,\mp1,0)$ 在 $\lbrace d=0,c=-b\rbrace$ 上。所以在八张平面与十四条直线之外，$\operatorname{rank}N_p=7$。〔推导〕

此前有一份没有归档的部分分析，在图册 $a=t$、$b=1$、$c=n$、$d=tm$ 里把平面与十四条直线之外、满足若干行列式条件并且 $\operatorname{rank}N_p<7$ 的实点集合记作 P4，没有判定它是否为空。由上一段，P4 是空集，那些行列式条件用不到。`p4` 阶段另外核对了那份分析里一个 $4\times4$ 子式的因式分解，以及 $(2,\pm1,\mp1,0)$ 处核向量的 $\lambda=0$；本节的论证不需要这两项。

## 9 有没有律（另一个问题）

**想法。** 把六次矩方程用在 $\langle q,e\rangle^2$ 乘四次型上，权 $p(g,h)$ 消失。本节用它处理平面、直线与点，平面外的一般情形另有手算证明。

### 9.1 从矩方程到核向量

律 $p$ 是十枚标签的有序对上的实函数（标签按名字计，$g$ 或 $h$ 可以与旧标签同射线，$g$ 与 $h$ 也可以同射线），对每个六次单项式满足 $\sum_{x,y}p(x,y)(x\bar y)^m/|x\bar y|^6=\int q^m\,dq$。先看 $h=\sigma(g)$。

**平均。** Haar 测度在 $q\mapsto\bar q$ 与 $q\mapsto\sigma(q)$ 下不变；$\sigma$ 保持 $U$，交换 $g,h$。所以 $p(y,x)$、$p(\sigma x,\sigma y)$ 也是律。矩方程对 $p$ 是仿射的，所以平均仍是律，可设 $p(x,y)=p(y,x)=p(\sigma x,\sigma y)$。〔推导〕

**线性关系。** $\psi_r(q)=[L_q(\mathbf 1)]_r$ 乘 $|q|^6$ 后是 $27$ 个六次型。它们在十二条 Hurwitz 射线（$U$ 与 $1,\mathbf i,\mathbf j,\mathbf k$）上为零，在球面上平均为零，$\psi(\bar q)=\psi(q)$，并且 $\psi(g\bar c)=L_g(R_c^{\mathsf T})$（$c\in U$）。〔精确，`lawlin`，关于 $g$ 的恒等式〕两端都在 $U$ 中的地址以及 $(g,g)$、$(h,h)$ 都是 Hurwitz 射线。令 $Z_x=\sum_{c\in U}p(x,c)R_c^{\mathsf T}$，得

$$L_g(Z_g)+L_h(Z_h)+p(g,h)\,\psi=0,\qquad Z_h=PZ_gP .$$

由 (1.1)，$(1+A)L_g(Z_g)+p(g,h)\psi=0$，即 $(Z_g,p(g,h))$ 按正数缩放后在 $\ker N_p$ 中。〔推导〕同一关系也从 $84$ 个方程、$100$ 个自由权直接验证过。〔精确，`lawlin`，$19$ 条整数射线〕

### 9.2 平面之外，$\operatorname{rank}N_p=7$：没有律

这时 $Z_g=0$，$p(g,h)=0$。

**权。** $R_c$ 是带符号的三阶轮换矩阵。$U$ 分成两类各四枚，右乘 $\bar c$ 把 $R_g$ 的第 $p$ 列换成 $\pm$ 第 $p+1$ 列（类 $\mathcal A$）或 $\pm$ 第 $p-1$ 列（类 $\mathcal B$）。$Z_g=0$ 等价于 $p(g,c)$ 在 $\mathcal A$ 上等于常数 $x$，在 $\mathcal B$ 上等于常数 $y$。〔推导〕〔精确，`lawoff`〕

设 $f$ 是 $R_q$ 的元的多项式，乘 $|q|^6$ 后是六次型，在 Hurwitz 射线上为零。则

$$\int f\,dq=x\sum_{c\in\mathcal A}f^\Gamma(g\bar c)+y\sum_{c\in\mathcal B}f^\Gamma(g\bar c),\qquad f^\Gamma(q)=f(q)+f(\bar q)+f(\sigma q)+f(\sigma\bar q).\tag{9.1}$$

以下各式都是 (9.1) 的特例。〔精确，`lawoff`，关于 $g$ 的恒等式〕

1. $f=1-\operatorname{perm}R_q$，平均为 $1$。记 $\kappa=\operatorname{perm}R_g$，得 $16(x+y)(1-\kappa)=1$。所以 $x+y\ne0$。
2. 记 $F_q(w)=\prod_k(R_q^{\mathsf T}w)_k$，$f$ 取它的 $w_i^3$ 与 $w_iw_j^2$（$i\ne j$）的系数。它们的平均为零，得到 $4(x+y)$ 乘 $F_g(w)+F_h(w)$ 的相应系数为零。又 $F_h(w)=-F_g(Pw)$，所以

   $$F_g(w)-F_g(Pw)=2\kappa\,w_0w_1w_2 .$$

   取 $w=(s,-s,t)$，$Pw=-w$，得

   $$\prod_{k=0}^2\bigl((R_{0k}-R_{1k})s+R_{2k}t\bigr)=-\kappa\,s^2t.\tag{9.2}$$
3. $f=R_{02}R_{12}$ 与 $f=R_{22}(R_{12}-R_{02})$，平均都为零：

   $$xR_{00}R_{10}+yR_{01}R_{11}=0,\qquad xR_{20}(R_{10}-R_{00})+yR_{21}(R_{11}-R_{01})=0.\tag{9.3}$$

**$R_g$ 的第 $2$ 行有一个元是 $\pm1$。** 前一份说明第 10 节末对另外九个映射也提到这样一步，但没有收录论证。这里的论证是自足的。

- *$\kappa\ne0$。* 由唯一分解，(9.2) 左边恰有两个因子是 $s$ 的倍数，那两列的 $R_{2k}=0$，第三列的 $R_{2k}=\pm1$。
- *$\kappa=0$。* 某个因子恒为零，即某一列 $c$ 是 $\pm(1,1,0)^{\mathsf T}/\sqrt2$。
  - $c=2$：$R_{22}=0$。列正交给出 $R_{10}=-R_{00}$、$R_{11}=-R_{01}$，第 $0$、$2$ 行正交给出 $R_{20}R_{00}+R_{21}R_{01}=0$。(9.3) 的第二式成为 $(x-y)R_{20}R_{00}=0$。若 $x=y$，第一式成为 $x(R_{00}^2+R_{01}^2)=\tfrac12x=0$，与 $x+y\ne0$ 矛盾。所以 $R_{20}=0$，于是 $R_{21}=\pm1$；或者 $R_{00}=R_{10}=0$，于是 $R_{20}=\pm1$。
  - $c=0$：$R_{20}=0$，$R_{11}=-R_{01}$。(9.3) 成为 $x=2yR_{01}^2$ 与 $yR_{21}R_{01}=0$。$y=0$ 给出 $x=0$，矛盾。所以 $R_{21}=0$，于是 $R_{22}=\pm1$；或者 $R_{01}=R_{11}=0$，于是 $R_{21}=\pm1$。
  - $c=1$：与 $c=0$ 相同，交换列 $0,1$ 与 $x,y$。

〔推导〕

**收尾。** 有恒等式

$$N\mp NR_{20}=(a\pm c)^2+(b\mp d)^2,\qquad N\mp NR_{21}=(a\mp b)^2+(c\mp d)^2,\qquad N-NR_{22}=2(b^2+c^2),\qquad N+NR_{22}=2(a^2+d^2).$$

〔精确，`lawoff`〕$R_{20}=\pm1$ 或 $R_{21}=\pm1$ 使 $g$ 落在平面上；$R_{22}=\pm1$ 使 $g$ 落在 $\lbrace b=c=0\rbrace$ 或 $\lbrace a=d=0\rbrace$ 上，那里 $\operatorname{rank}N_p\le6$。都与假设矛盾。〔推导〕

### 9.3 四次方程

令 $\mu$ 是在射线 $x\bar y$ 上放权 $p(x,y)$ 的测度，$\hat e=e/\sqrt2$，$\nu=\langle q,\hat e\rangle^2\mu$。$h=\sigma(g)$ 与 $h=\sigma(g)\mathbf k$ 时都有 $\langle g\bar h,e\rangle=0$，所以 $\nu$ 不含 $g\bar h$ 与 $h\bar g$。〔精确，`lawsys`〕对每个四次型 $f$，

$$\int f\,d\nu=\int\langle q,\hat e\rangle^2f\,dq.\tag{9.4}$$

Hurwitz 射线中 $\langle q,e\rangle\ne0$ 的只有 $\mathbf i$、$\mathbf j$ 和 $U$ 中四条，后者在 $q\mapsto\bar q$、$q\mapsto\sigma(q)$ 下是一个轨道。平均后，$\nu$ 在 $gc$、$\overline{gc}$、$\sigma(gc)$、$\overline{\sigma(gc)}$ 上的权相同，记作 $\nu_c$（$c\in U$）。令 $Z=\sum_c\nu_cR_c$，它与前面的 $Z$ 不是同一个量；$\alpha,\beta$ 分别是 $R_c$ 的非零元在 $(1,0),(2,1),(0,2)$ 与在 $(0,1),(1,2),(2,0)$ 的那四枚 $c$ 的 $\nu_c$ 之和。

取十二个函数，它们在 $\mathbf i,\mathbf j$ 上为零，在 $U$ 的那个轨道上的和也为零。所以落在 Hurwitz 射线上的权不进入方程。把 $\nu$ 乘 $96$，(9.4) 成为下表的十二个方程。“函数”一列的 $R$ 是 $R_q$，“左边”一列的 $R$ 是 $R_g$，$\Pi_{ij}=R_{i'j''}R_{i''j'}$。

| 名称 | 函数 | 左边 | 右边 |
|---|---|---|---|
| a1 | $R_{00}+R_{11}$ | $R_{01}Z_{10}+R_{02}Z_{20}+R_{10}Z_{01}+R_{12}Z_{21}$ | $0$ |
| a4 | $R_{02}+R_{20}-R_{12}-R_{21}$ | $(R_{00}-R_{10})Z_{02}+(R_{01}-R_{11})Z_{12}+R_{21}Z_{10}+R_{22}Z_{20}-R_{20}Z_{01}-R_{22}Z_{21}$ | $0$ |
| c1 | $\Pi_{00}+\Pi_{11}$ | $\Pi_{01}Z_{10}+\Pi_{02}Z_{20}+\Pi_{10}Z_{01}+\Pi_{12}Z_{21}$ | $0$ |
| c2 | $\Pi_{22}$ | $\Pi_{20}Z_{02}+\Pi_{21}Z_{12}$ | $1$ |
| c3 | $\Pi_{01}+\Pi_{10}$ | $\Pi_{00}Z_{01}+\Pi_{02}Z_{21}+\Pi_{11}Z_{10}+\Pi_{12}Z_{20}$ | $-2$ |
| c4 | $\Pi_{02}+\Pi_{20}-\Pi_{12}-\Pi_{21}$ | $(\Pi_{00}-\Pi_{10})Z_{02}+(\Pi_{01}-\Pi_{11})Z_{12}+\Pi_{21}Z_{10}+\Pi_{22}Z_{20}-\Pi_{20}Z_{01}-\Pi_{22}Z_{21}$ | $0$ |
| f1 | $s_{22}+R_{22}$ | $R_{20}Z_{02}+R_{21}Z_{12}+\alpha s_{20}+\beta s_{21}$ | $0$ |
| f2 | $s_{00}+s_{11}-2s_{22}$ | $\alpha(s_{01}+s_{12}-2s_{20})+\beta(s_{02}+s_{10}-2s_{21})$ | $0$ |
| f3 | $R_{01}+R_{10}+s_{22}-1$ | $R_{00}Z_{01}+R_{02}Z_{21}+R_{11}Z_{10}+R_{12}Z_{20}+\alpha(s_{20}-1)+\beta(s_{21}-1)$ | $0$ |
| e1 | $R_{20}R_{21}$ | $R_{22}R_{21}Z_{02}+R_{22}R_{20}Z_{12}+\alpha R_{00}R_{10}+\beta R_{01}R_{11}$ | $0$ |
| e2 | $R_{01}R_{02}-R_{12}R_{10}$ | $R_{02}R_{00}Z_{10}+R_{00}R_{01}Z_{20}-R_{11}R_{12}Z_{01}-R_{10}R_{11}Z_{21}+\alpha(R_{11}R_{21}-R_{22}R_{02})+\beta(R_{12}R_{22}-R_{20}R_{00})$ | $0$ |
| e3 | $R_{11}R_{12}-R_{02}R_{00}$ | $R_{12}R_{10}Z_{10}+R_{10}R_{11}Z_{20}-R_{01}R_{02}Z_{01}-R_{00}R_{01}Z_{21}+\alpha(R_{12}R_{22}-R_{21}R_{01})+\beta(R_{10}R_{20}-R_{22}R_{02})$ | $0$ |

〔精确，`lawsys`，关于 $g$ 的恒等式与球面积分〕有律就有解。每一行在 $\sigma,\tau,\rho,\kappa$ 下最多变号（列作带号置换，$\alpha,\beta$ 在 $\sigma$ 下交换），c2、c3 不变号。所以“可解”在这四个映射下不变。〔精确，`lawsys`〕

这十二个方程没有丢掉信息。在 $q\mapsto\bar q$、$q\mapsto\sigma(q)$ 下不变的四次型是 $14$ 维；“在 $\mathbf i,\mathbf j$ 上为零”与“在 $U$ 的那个轨道上的和为零”是两个独立条件；十二个函数的轨道和线性无关，正好张满剩下的 $12$ 维。所以消去落在 Hurwitz 射线上的权之后，它们与平均后的全部 $35$ 个四次方程等价。〔推导〕〔精确，`review/b3_quartic.py`〕另在 $278$ 条整数射线上直接比较：这组方程与不作平均的全部 $35$ 个四次方程同时可解或同时不可解。〔精确，`lawsys`，一致性检验〕

### 9.4 平面之外，$\operatorname{rank}N_p<7$：没有律

由定理 A，$g$ 在八条直线上或是四个点之一。四个映射把它们变到三条直线 $(s,0,0,t)$、$(s,t,t,0)$、$(s,t,0,-s)$ 与点 $(0,1,1,2)$。〔精确，`lawlines`〕下面只用 c2、f1、f2、e1。

- **$(s,0,0,t)$。** $R_{02}=R_{12}=0$，c2 成为 $0=1$。
- **$(s,t,t,0)$。** 令 $X=Z_{02}-Z_{12}$，$Y=\alpha+\beta$，$N=s^2+2t^2$。c2 是 $2s^3tX=N^2$，所以 $st\ne0$，$X\ne0$。f1 是 $NX=2stY$，所以 $Y\ne0$。f2 给出 $s^2=t^2$。e1 是 $(s^2-2t^2)X+stY=0$，与 f1 合起来得 $3s^2=2t^2$。矛盾。
- **$(s,t,0,-s)$。** $N=2s^2+t^2$。c2 是 $2st^3X=N^2$，f1 是 $NX=2stY$，f2 给出 $s^2=t^2$，e1 是 $(2s^2-t^2)X=stY$，与 f1 合起来得 $2s^2=3t^2$。矛盾。
- **$(0,1,1,2)$。** c2 是 $-\tfrac49(Z_{02}+Z_{12})=1$，f1 是 $\tfrac23(Z_{02}+Z_{12})+\tfrac49(\alpha+\beta)=0$，f2 是 $-\tfrac13(\alpha+\beta)=0$。矛盾。

〔推导〕〔精确，`lawlines`；同一阶段还用 $\mathbb Q[x]$ 上的行化简独立得到三条直线无解〕

### 9.5 平面上：只剩八条射线

四个映射在八张平面上传递，所以只看 $a=b$，坐标 $(a,c,d)$。`cert_law.txt` 的三张证书说明：十二个方程有解时

$$N^4\,cd(c^2-d^2)=0,\qquad N^3\,ac^3(a^2-c^2)=0,\qquad N^4\,a^2(c^2-d^2)=0 .$$

〔精确，`lawplanes`：三张证书完整乘开〕证书里 a1、a4 两行不带公因子 $N$，次数是 $2$。另用整数在 $17\times17$ 网格上重核。每个恒等式都是齐次的，总次数不超过 $16$；令 $a=1$ 后对 $c$、$d$ 的次数都不超过 $16$，$17\times17$ 网格足以推出恒等，再由齐次性推出一般情形。所以网格上的核对也是证明。

- $a=0$：第一式给出 $(0,0,1,0)$、$(0,0,0,1)$、$(0,0,1,\pm1)$。
- $a\ne0$：第三式给出 $c^2=d^2$，第二式给出 $c=0$ 或 $c^2=a^2$，即 $(1,1,0,0)$ 与 $(1,1,\pm1,\pm1)$。

其中六条是 Hurwitz 射线，代入后十二个方程无解。剩下 $(1,1,0,0)$ 与 $(0,0,1,\pm1)$，都在八条射线之中；八条射线在四个映射下互相置换。〔精确，`lawplanes`〕

### 9.6 存在性与收尾

对八条射线中的每一条 $g$，取 $h=\sigma(g)$ 或 $\sigma(g)\mathbf k$，十枚标签的 $100$ 个地址恰好落在 $24$ 条八面体射线上，每条都取到。这 $24$ 条射线取相等的权，满足全部 $84$ 个方程。把每条射线的权平分给落在它上面的地址，就得到正的对称律。〔精确，`lawexist`〕《OMEGA 统一》附录 A 的例子 $g=(1+\mathbf i)/\sqrt2$、$h=(1+\mathbf j)/\sqrt2$ 就是其中之一。定理 B 说，在这十二个映射上，除去这类例子就没有别的。

$h=\sigma(g)\mathbf k$ 时，$g\mapsto g\mathbf i$ 不改变地址，把它化为 $h=\sigma(g)$，并且把八条射线映到自身。其余映射由第 7 节的 $M$ 得到，八条射线变成 $eU$。〔推导〕〔精确，`lawexist`、`maps`〕定理 B 证完。

**与命题 3 合起来。** 前一份说明的命题 3 说十五个映射 $h=v_1gv_2$ 上都没有律〔引〕。所以对 $96$ 个映射 $g\mapsto og\bar o\,v$ 中的全部 $27$ 个射影对合 $\gamma$，$h=\gamma g$ 时有实权律，当且仅当 $\gamma$ 是本文十二个映射之一，并且 $g\in eU$。这些射线都没有有理单位代表。

**只加一枚标签。** 九枚标签 $U\cup\lbrace g\rbrace$ 上的律，在含 $h$ 的地址上补零，就是十枚标签 $U\cup\lbrace g,h\rbrace$ 上的律，$h$ 可以任取。取 $h=\mathbf i g$，由前一份说明的命题 3，对任何非零实四元数 $g$，九枚标签上都没有实权律。所以八条射线上的律确实用到两枚新标签，只留 $g$ 一枚就没有律。同样的补零说明，无律的结论对标签的子集都成立。〔推导；这一段是归档时加的，只有一位读者〕`census/one.py` 的普查与此一致。

## 10 复算

```sh
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/recheck.py            # 全部阶段，约 15 秒
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/recheck.py cert n20   # 只跑指定阶段
```

需要 `python-flint` 与 `numpy`。程序只读同目录的 `st.py`、`nice.py`、`nice2.py`、`minus.py`、`lib144/xcore.py`、`cert5.txt`、`cert_law.txt`。退出码 $0$ 且末行是 `RESULT: as stated` 表示通过。`controls` 阶段有八个改错一处的对照，都被拒绝。两份证书由格约化找到，生成它们的程序没有归档；证书对不对，只看乘开后的恒等式。

`recheck.py` 里的一致性检验（不是证明）：

- `modp`：$\mathbb F_p$（$p=11,13,17,19,23,29$）上 $N\ne0$ 的全部射线，直接造 $D(g,h)$，降秩集合与定理 A 相同。
- `lawcensus`：坐标不超过 $3$ 的 $1120$ 条整数射线（两种类型）与 $p=7,11,13$ 的全部射线，用完整的 $84$ 个方程，可解的恰是八条射线。另做过一次较大的（坐标不超过 $6$，$12768$ 条；$p=17,19,23$），结果相同，输出没有归档。

**第二位读者的程序。** 在子目录 `review/`，从定义重写，不用上面的程序。它们逐节核对本文，另有一条不经过定理 A 的证明（证书是 `review/cert190.txt`），还有在二次域与素域上找反例的普查。清单与命令在复核的第 9 节。

**独立普查。** 子目录 `census/` 的程序另行编写，只用定义：有律，当且仅当 Haar 矩向量落在地址射线的矩向量张成的空间里。判定用有理数矩阵的秩，是精确的。

- `census.py`：坐标不超过 $3$ 的 $1120$ 条整数射线，对全部 $27$ 个射影对合判定。十二个映射上有律的恰是八条射线 $ec$，十五个映射上没有律。约一分钟。
- `pairs.py`：不假设 $g$ 与 $h$ 有任何关系，取遍小整数射线的全部无序对，十二条 Hurwitz 射线除外。坐标不超过 $2$ 时 $260$ 条射线、$33670$ 对，约一分半钟；坐标不超过 $3$ 时 $1108$ 条射线、$613278$ 对，约半小时。两次都恰有 $48$ 对有律，都在十二条模方为 $2$ 的射线（$(\pm1,\pm1,0,0)$ 及其坐标置换）之间。这十二条射线之间另外 $18$ 对没有律。
- `twelve_pairs.py`：对这十二条射线之间的全部 $66$ 对重新判定，有律的 $48$ 对正好是十二个映射给出的那些对 $\lbrace g,\sigma(g)\rbrace$（每个映射四对，$g$ 取八条射线 $ec$）。所以普查里没有出现本文定理 B 之外的律。
- `one.py`：只加一枚标签。坐标不超过 $5$ 的 $6928$ 条整数射线上都没有律。按第 9.6 节末的一段，这对一切非零实 $g$ 成立，普查只是对照。
- `sextic_spot.py`：复核第 3 节那条证明的六次型，在 $12$ 个随机整数点上用整数重新核对：它在全部地址上为零，Haar 平均等于所说的公式。只有证书系数的展开取自 `review/t1_lib.py`。
- `sextic_zeros.py`：同一条证明的第二步，四个多项式 $p_1,\dots,p_4$ 的公共零点。用符号展开核对复核里那张 $16$ 条直线的表，并在坐标不超过 $6$ 的 $12768$ 条整数射线上核对公共零点恰是所说的集合。需要 `sympy`。
- `sextic_lines.py`：同一条证明的第三、四步。在直线 $g=(s,x,x,0)$ 上核对那里给出的六次型在两种类型的全部地址上为零（$168$ 个整数点，$48$ 个不同的比值 $s:x$，按齐次性已足够），平均是 $\tfrac13N$；核对三个搬运映射置换四条直线、保持八枚标签、把两种类型变到两种类型；核对八枚标签自身的地址上 $\mathrm{c2}$ 一行给出 $0=\tfrac13$。

```sh
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/census.py
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/pairs.py 2
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/one.py 5
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/sextic_spot.py
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/twelve_pairs.py
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/sextic_zeros.py
python3 experiments/ch39-omega-research/replay/haar-six-moment-twelve-maps/census/sextic_lines.py
```

`pairs.py` 与 `one.py` 的结果是有限范围内的精确计算，不是一般结论。

## 11 没有核到的部分

- 〔推导〕步骤有两位读者，没有形式化。程序核对的是恒等式、行列式、秩与证书。复核第 3 节的另一条证明只有第二位读者一人读过；它的证书另由 `census/sextic_spot.py` 在随机整数点上核对，后三步另由 `census/sextic_zeros.py` 与 `census/sextic_lines.py` 核对。
- 复数域：定理 A 与前一份说明的引理 3 没有证明。第 3 节在 $r^2=\tfrac23$ 处用了实性，那里的复点是否降秩没有证明。复核程序 `review/a5_fp_rank.py` 在 $24$ 个素数（$7$ 至 $103$）的全部射线上直接算 $\operatorname{rank}D$，没有看到定理 A 之外的降秩点，其中 $11$ 个素数上 $\tfrac23$ 是平方数；这只是迹象。定理 B 在复系数下的结论见复核第 3 节，只有一位读者。
- $96$ 个映射中不是对合的有 $69$ 个。其中恒等映射就是只加一枚标签，按第 9.6 节末的一段没有律；另外 $68$ 个（三阶 $32$ 个、四阶 $36$ 个），以及一般位置的标签对 $(g,h)$，没有处理。任意两枚有理单位标签能否实现六次矩，本文没有回答；`pairs.py` 只给出有限范围内的计算结果。
