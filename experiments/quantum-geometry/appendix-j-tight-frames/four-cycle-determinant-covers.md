# Determinant covers on the four remaining four-cycle branches

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`: the three paragraphs on the explicit genus-five curves for missing edges $13,24$, the twist lists on the other branches, and local solubility. On the branches $(j,r)=(2,1),(3,1),(4,1),(3,773/507)$ every rational table gives a rational point on a curve $z^2=g/d$ with $d$ in lists of $128,2,4,40$ classes; the curves have genus five; exactly $96,2,4,36$ of them have points over $\mathbf R$ and every $\mathbf Q_p$.

## Setting

Notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md) and [four-cycle-branch-classification.md](four-cycle-branch-classification.md). The missing edges are $1j$ and $kl$ with $k<l$, the sign is $+$, and the cross entries are
$$\alpha=G_{1k},\quad\beta=G_{1l},\quad\gamma=G_{jk},\quad\varepsilon=G_{jl}.$$
The rational anchors $w_1,\dots,w_4$ have norms $1,1,1/r,1/r$ and Gram matrix
$$M=\begin{pmatrix}1&x&\alpha&\beta\\x&1&\gamma&\varepsilon\\\alpha&\gamma&1/r&y/r\\\beta&\varepsilon&y/r&1/r\end{pmatrix}.$$
Put $N=r(\alpha^2+\beta^2+\gamma^2+\varepsilon^2)$, $A=r(\alpha\gamma+\beta\varepsilon)$, $B=r(\alpha\beta+\gamma\varepsilon)$, $C=r(\alpha\varepsilon+\beta\gamma)$. Rank three of $M$ is the curve
$$E:\ F=(1-x^2)(1-y^2)-N+2(Ax+By-Cxy)+r^2(\alpha\varepsilon-\beta\gamma)^2=0,$$
and the residual operator $T$ has $g=\det T=\frac{25}{27}-\frac n3-2t$ with $n=x^2+y^2+N$, $t=Ax+By$. Write $D(u,v;X)=1-X^2-r(u^2+v^2)+2ruvX$ and
$$D_1=D(\alpha,\gamma;x),\quad D_2=D(\beta,\varepsilon;x),\quad D_3=D(\alpha,\beta;y),\quad D_4=D(\gamma,\varepsilon;y).$$
For a rational table, $d$ denotes the positive squarefree representative of the class of $g$. Then $(x,y,\sqrt{g/d})$ is a rational point of $C_d:z^2=g/d$, so every rational anchor comes from $C_d(\mathbf Q)$ for some $d$.

## 1. The anchor classes

The principal minors of order three of $M$ are $D_1/r$, $D_2/r$, $D_3/r^2$, $D_4/r^2$. They are Gram determinants of three anchors, so they are positive. In particular $M$ has rank exactly three, so $\operatorname{adj}M=c\,ww^{\mathsf T}$ for a rational $c$ and a rational vector $w$, and the principal minors of order three are $cw_i^2$. Hence
$$[D_1]=[D_2]=b,\qquad [D_3]=[D_4]=[rb],$$
and $D_1/r=\det q\cdot\det(w_1,w_2,w_3)^2$ gives $[\det q]=[b/r]$. By [four-cycle-branch-classification.md](four-cycle-branch-classification.md) and Section 2 of [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md), $b=219$ on $(2,1)$ and $(4,1)$, $b\in\{219,80439\}$ on $(3,1)$, and $b\in\{39,10049\}$ on $(3,773/507)$.

## 2. The class of $d$ at $7$

The three completing lines have rational representatives $\ell_5,\ell_6,\ell_7$ with norms $n_5,n_6,n_7$, and $T=\sum_i\ell_i\ell_i^{\mathsf T}q/n_i$. So
$$g=\det q\cdot\det(\ell_5,\ell_6,\ell_7)^2/(n_5n_6n_7).$$
On all four branches $b/r$ is a $7$-adic square: $219\equiv80439\equiv2$, $39\equiv10049\equiv4$, and $773/507\equiv1\pmod 7$. Over $\mathbf Q_7$ the metric is then similar to $\langle1,7,7\rangle$, which is anisotropic. Lemma 1 of [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md) gives $3e\equiv7k\equiv0\pmod7$ for the number $e$ of lines with norm of odd valuation. The anchor norms $1,1/r$ have even valuation, so $e\le3$ and $e=0$. For a scaling of $\langle1,7,7\rangle$ in which the first anchor has norm $1$, a primitive vector of even norm valuation has a unit first coordinate, so its norm is a nonzero square modulo $7$ and a $7$-adic square. Hence each $n_i$ is a $7$-adic square, and $[d]=[\det q]=[b/r]=1$ in $\mathbf Q_7^\times/\mathbf Q_7^{\times2}$.

## 3. Primes that can divide $d$

Let $p\nmid 2\cdot3\cdot7\cdot73\cdot773\cdot13$ (the last two only for $r=773/507$). Section 1 of [reversed-square-class-cover.md](reversed-square-class-cover.md) applies verbatim with the scaled matrices $M$ and $U=\frac73M-M\operatorname{diag}(1,1,r,r)M$: if $v_p(g)$ is odd, then $x,y$ are integral, $g\equiv0$, and $n\equiv n_0\in\{\frac{19}9,\frac{11}3,\frac{17}{12}\}$, with all principal minors of order three of $M$ vanishing for $n_0=\frac{19}9$ and all principal $2\times2$ minors of $U$ vanishing for $n_0=\frac{11}3$; the case $\frac{17}{12}$ uses Lemma 4 of [rational-four-cycle-tables.md](rational-four-cycle-tables.md). The program takes the greatest common divisor of the resulting resultants in both orders of the coordinates. For each prime factor outside the base set it keeps $p$ only if some common zero over $\mathbf F_p$ with $n\equiv n_0$, $g\equiv0$, $F\equiv0$ makes $bD_1,bD_2,rbD_3,rbD_4$ squares or zero, as they must be. All primes printed are proved prime by `isprime`. The supports are
$$\begin{aligned}
(2,1),\ b=219:&\ 2,3,7,13,17,31,73,990923,304672296151241,67948812117168899730865225963,\\
(3,1),\ b=219:&\ 2,3,7,73,175146367001,\\
(3,1),\ b=80439:&\ 2,3,7,73,\ \text{a prime of }63\text{ digits},\\
(4,1),\ b=219:&\ 2,3,7,73,1232848081,\ \text{a prime of }59\text{ digits},\\
(3,\tfrac{773}{507}),\ b=39:&\ 2,3,7,13,19,73,773,20717,242634547,P,\\
(3,\tfrac{773}{507}),\ b=10049:&\ 2,3,7,13,19,73,773,P,
\end{aligned}$$
with $P=2521815125611439647729487007001865193472417655590365645091295513$.

## 4. Local lifting and the lists

For each positive squarefree divisor $d$ of the support with $[d]_7=1$, the Python program lifts on the four charts of $\mathbf P^1\times\mathbf P^1$ modulo $p^h$ for the pairs $(p,h)$ listed in it, keeping a cell only when $F\equiv0$ and $dg$, $bD_1$, $bD_2$, $rbD_3$, $rbD_4$ are squares to the known precision (a residue $0$ is kept). The forms are made primitive by even powers of $p$, so square classes are unchanged, and the charts at infinity use the bihomogeneous forms of bidegree $(2,2)$, which change each value by a square. A class with an empty level has no $\mathbf Q_p$-point and is removed.

For $b=80439=3\cdot26813$ one more prime enters. At $p=26813$ every $D_i$ has odd valuation. A non-integral $x$ gives $v_p(D_1)=2v_p(x)$, so $x$ and $y$ are integral and reduce to common zeros of $D_1,D_2$ and of $D_3,D_4$. At these points the program requires $F\equiv0$ and $dg$ a square or $0$ (with $g\equiv0$ when $p\mid d$). No class survives, so $b=80439$ gives no rational table.

The lists have $128$ classes on $(2,1)$; the two classes $219$ and $219\cdot175146367001=38357054373219$ on $(3,1)$; $4$ classes on $(4,1)$; and on $(3,773/507)$, $16$ classes for $b=39$ and $28$ for $b=10049$, four of them shared, $40$ in all. The program checks that these are exactly the lists used by the witness program of Section 6.

## 5. Genus five

The program checks that $H=\operatorname{disc}_y(F)/4$ has degree four and nonzero discriminant, so $E$ is a smooth curve of genus one, and that $\operatorname{Res}_y(F,g)$ has degree eight and nonzero discriminant. The coefficient of $x^2y^2$ in $F$ is $1$ and that of $x^2$ (and of $y^2$) in $g$ is $-\frac13$. So the corner $(\infty,\infty)$ is not on $E$, and $g$ has no zero on $E$ at infinity. The intersection number of $E$ with $g=0$ in $\mathbf P^1\times\mathbf P^1$ is $8$, so $g$ has eight simple zeros on $E$. Its poles lie on the two lines at infinity and have even order. The double cover $C_d\to E$ is therefore branched at exactly eight points, and Riemann–Hurwitz gives $2g(C_d)-2=8$, genus five.

## 6. Local solubility

*Real points.* Every $d$ is positive, and $g>0$ on the feasible real arc of each branch, where the residual is positive definite ([four-cycle-real-components.md](four-cycle-real-components.md)).

*Large primes.* Let $S$ be the primes up to $139$ and the prime divisors of $6$, $r$, $\alpha,\beta,\gamma,\varepsilon$, $\operatorname{disc}H$, the leading coefficients of $H$ and of $\operatorname{Res}_y(F,g)$, and the content of $f-Q^2$. Here $f$ is $\operatorname{Res}_y(F,g)$ made monic, and $Q$ is the monic quartic that agrees with $f$ in the top five coefficients. Let $p\notin S$ and $p\nmid d$. Then $E$ has good reduction. $f$ is not a square over $\overline{\mathbf F}_p$, and $f$ is the norm of $g$ up to the square $(x^2-1)^2$ and constants, so $g/d$ is not a square in $\overline{\mathbf F}_p(E)$. The reduction of $C_d$ is geometrically integral, and its normalization has genus at most five, since it is branched at most at the eight zeros. Its number of points is at least $p+1-10\sqrt p>24$ for $p\ge149$. So some point avoids the at most $24$ points over the zeros of $g$ and the four points of $E$ at infinity. It lies over a smooth affine point of $E$ with $g/d$ a nonzero square, and it lifts to $C_d(\mathbf Q_p)$ by Hensel's lemma.

*Remaining primes.* For each prime in $S$, every class of the list at that prime is checked. For each prime outside $S$ that divides some $d$, the classes divisible by it are checked. Each check uses one of two witnesses:
- a rational $x$ at which the discriminant of $F(x,y)$ is a nonzero $p$-adic square and $g/d$ is a nonzero $p$-adic square at one root, which gives a smooth point;
- a common zero of $F$ and $g$ modulo $p$ with unit Jacobian $F_xg_y-F_yg_x$, which lifts to a simple zero of $g$ on $E$, a ramification point of $C_d$ with $z=0$.

There are $330$ witnesses. Two classes have none, and both have no local point:
- On $(2,1)$, $32$ classes $d$ lie in the $17$-adic class of $17$. Lifting $F=0$ with $dg$ a square leaves $19$, $17$ and $0$ cells modulo $17$, $17^2$ and $17^3$.
- On $(3,773/507)$, $4$ classes $d$ lie in the $2$-adic class of $6$. The same lifting is empty modulo $2^{11}$.

Hence exactly $96,2,4,36$ curves, $138$ in all, are everywhere locally soluble.

## Program

PARI/GP 2.15.4 and Python 3, standard library only:

```sh
gp -q four-cycle-determinant-covers.gp
python3 four-cycle-determinant-covers.py
```

- The GP program prints the six supports, the bad primes of each branch and the $330$ witnesses. It then prints `["checks", 26]`, after asserting the supports, primality, smoothness, the eight simple branch points, and that only the two classes above lack a witness. It runs in about two minutes.
- The Python program prints the lists, then the lifting levels at $17$ and $2$, the counts `[96, 2, 4, 36] 138` and `PASS 8`. It also runs in about two minutes. It reads the lists of the GP file from the same directory.
- Both programs reconstruct all coefficients from the integer matrix $V$.
