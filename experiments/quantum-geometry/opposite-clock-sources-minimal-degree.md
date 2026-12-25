# Opposite clock sources with the same seven moments: the minimal degree

Appendix M of *Geometric Intuition of Quantum Computing*, on the page "Polynomial heat envelopes and critical-degree deformation", constructs two actual degree-twenty-nine sources $P_{c,q}(z)=z\prod_{j=1}^{14}(1-cq_jz^2)$ on the balanced doubly critical slice. They have the same canonical moments of orders one through seven, the same degree, zero drift and zero canonical Gaussian coefficient, and opposite signs of $D=175p_8-3r^4$, so at sufficiently small budgets they select opposite endpoints of the same clock interval. The page states that this is not a minimal-degree theorem. This note determines the minimal degree in two families and bounds it in two more; a [supplement](opposite-clock-sources-odd-moment-families.md) settles those two: $21$ with zero drift and $23$ with vanishing odd moments through order seven.

- **Symmetric sources.** For sources $z\prod_{j=1}^m(1-cq_jz^2)$, the minimal degree of a pair with opposite signs of $D$ is $23$, that is $m=11$. For $m\le10$ every symmetric source on the slice has $D>0$, also when weights repeat or vanish, and for $m\le6$ there is none (Theorems 2 and 3; derivation and exact computation).
- **All real-rooted sources.** Every real source on the slice with at most $17$ nonzero roots has $D>0$, whatever its drift, its odd moments and the multiplicities of its roots (Theorem 1; derivation and exact computation). So a pair has degree at least $19$. Two explicit sources of degree $19$ with the same moments $p_1,\dots,p_7$ and the common drift $p_1=117/100$ have opposite signs of $D$ (Theorem 4; exact computation). A short positivity argument already gives $D>0$ for at most $14$ nonzero roots (Proposition 1; derivation).
- **Zero drift.** If both sources must have $p_1=0$, as the pair of the page has, the minimal degree is at least $19$ and at most $21$: two explicit zero-drift sources of degree $21$ with the same $p_1,\dots,p_7$ have opposite signs of $D$ (Theorem 5; exact computation). They are not symmetric, and their $p_5$ and $p_7$ are not zero. Local minimisation found no zero-drift source with $D<0$ and at most $19$ nonzero roots, which suggests that $21$ is the minimum (floating point only).
- **All odd moments through order seven zero.** If $p_1=p_5=p_7=0$ is also required, as for the pair of the page, the minimal degree is between $19$ and $23$. Local minimisation found only the minima of the symmetric family, which suggests $23$ (floating point only).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exact computation* means a finite computation done by the replay in rational arithmetic, or in ball arithmetic in which every sign is decided by a ball that excludes zero. *Floating point* means local numerical optimisation from random starts; it proves nothing and is recorded as a lead. No literature result is used. The symmetric minima of Table 1 and the two degree-twenty-three sources were obtained by two separately written programs, one with lexicographic Groebner bases and rational interval arithmetic and one with the resultants and ball arithmetic of the replay; all printed digits agree. The option `--full` of the replay repeats every three-value type by a third, independent elimination.

## Replay

From the repository root, run the [replay](replay/opposite-clock-sources-minimal-degree-certificate.py) with Python 3.10 or later and python-flint (Python 3.13 and python-flint 0.9.0 were used).

~~~sh
python3 -B experiments/quantum-geometry/replay/opposite-clock-sources-minimal-degree-certificate.py
~~~

It takes about three seconds, prints 32 checks and ends with `RESULT: as stated` and exit status 0. The first two checks recompute the degree-twenty-nine pair of the page from the formulas of Section 1.1. With `--full` it also recomputes with sympy all 398 three-value types that are not of the form $(k,k,k)$, by an elimination written independently of the main one (resultant, exact real-root isolation and the degree-one subresultant), and compares the feasible solutions and the values of $\sum w^4$. This needs sympy and mpmath (sympy 1.14 and mpmath 1.3 were used); it ran to completion in about 30 seconds and printed 33 checks. The options `--threshold-sym` and `--threshold-gen` replace $3/350$ and $3/175$ for mutation tests. With $2999/350000$ in place of $3/350$ the check for $m=11$ fails, with $858/100000$ the check for $m=10$ fails, and with $1716/100000$ in place of $3/175$ the check for $17$ nonzero roots fails; each time the replay ends with `RESULT: FAILED` and exit status 1.

## 1. Setting

### 1.1 Sources, moments and the slice

The page works with a finite real sequence $v=(v_1,\dots,v_n)$, the normalised moments $p_k=\sum_jv_j^k$, the norm $r=p_2\le1$ and the drift $s=p_1$. The source is

$$
P_{c,v}(z)=z\prod_{j=1}^n(1-\sqrt c\,v_jz),
$$

a polynomial of exact degree $n+1$ for $c>0$ when all $v_j$ are nonzero, with a simple origin and real roots $1/(\sqrt c\,v_j)$; repeated entries of $v$ are repeated roots and zero entries give no root. It has no Gaussian factor. The *balanced doubly critical slice* is

$$
p_3=0,\qquad 5p_4=r^2,\qquad 7p_6=\tfrac25r^3,\qquad D=175p_8-3r^4 .
$$

The page proves that a fixed source on the slice with $D>0$ selects the final clock and one with $D<0$ the zero clock, at sufficiently small budgets. This holds without pairwise symmetry, so $p_5$ and $p_7$ are arbitrary, and for any drift with $|s|\le\kappa$; the peak value is exactly independent of the drift. The conditions are homogeneous: $v\mapsto\lambda v$ multiplies $p_k$ by $\lambda^k$ and $D$ by $\lambda^8$. Two sources with the same $p_2$ have the same $r$, so the normalisation $r=1$ loses nothing (derivation). With $r=1$ the slice reads $p_2=1$, $p_3=0$, $p_4=1/5$, $p_6=2/35$ and $D=175p_8-3$.

In the *symmetric family* $v=(\sqrt{q_1},-\sqrt{q_1},\dots,\sqrt{q_m},-\sqrt{q_m})$ with $q_j>0$, so $P_{c,v}(z)=z\prod_{j=1}^m(1-cq_jz^2)$ has degree $2m+1$. All odd moments vanish and $p_{2k}=2\sum_jq_j^k$. The slice becomes

$$
\sum_jq_j=\tfrac12,\qquad\sum_jq_j^2=\tfrac1{10},\qquad\sum_jq_j^3=\tfrac1{35},\qquad D=350\sum_jq_j^4-3
$$

(derivation). These are the formulas of the page; the replay recovers its two printed values of $D$ from them.

### 1.2 The question

A *pair* is two real sources of the same degree, each with a simple origin and distinct nonzero real roots, both on the slice with $r=1$, with equal moments $p_1,\dots,p_7$ and with $D$ of opposite signs. On the slice $p_2,p_3,p_4,p_6$ are fixed, so the condition is that $p_1$, $p_5$ and $p_7$ agree. Four families are considered.

- **S.** Both sources symmetric. All odd moments vanish, so the condition holds automatically.
- **A.** Arbitrary real roots. A common nonzero drift is allowed.
- **B.** As A, with zero drift $p_1=0$, as for the pair of the page.
- **C.** As A, with $p_1=p_5=p_7=0$, the moments of the pair of the page.

The lower bounds below need only one source with $D<0$, so they hold with or without the requirement of equal degree. They also hold for repeated roots; the pairs that attain the upper bounds have simple roots.

## 2. Reduction to weighted power sums

**Lemma 1 (derivation).** Let $v$ be a real source on the slice with $N$ nonzero entries and put $w_j=v_j^2>0$. Then

$$
\sum_jw_j=1,\qquad\sum_jw_j^2=\tfrac15,\qquad\sum_jw_j^3=\tfrac2{35},\qquad p_8=\sum_jw_j^4 .
$$

For a symmetric source each $q_j$ occurs twice among the $w_j$.

Write $\Phi_N$ for the minimum of $\sum w_j^4$ over the compact set $\{w\in\mathbb R_{\ge0}^N:\sum w=1,\ \sum w^2=1/5,\ \sum w^3=2/35\}$, and $\Psi_m$ for the minimum of $\sum q_j^4$ over $\{q\in\mathbb R_{\ge0}^m:\sum q=1/2,\ \sum q^2=1/10,\ \sum q^3=1/35\}$; the minimum over the empty set is $+\infty$. Zero coordinates are allowed, so $\Phi_N$ and $\Psi_m$ do not increase with $N$ and $m$. By Lemma 1 every real source on the slice with at most $N$ nonzero roots has $D\ge175\Phi_N-3$, and every symmetric one with at most $m$ weights has $D\ge350\Psi_m-3$. Lemma 1 forgets $p_1,p_3,p_5,p_7$, so for family A it is a relaxation; Section 5 shows that it is sharp there.

**Proposition 1 (derivation).** A real source on the slice with $K$ nonzero roots has $K\ge6$ and

$$
D\ \ge\ \frac{14-K}{7(K-5)} ,
$$

and $D>0$ when $K\le14$.

*Proof.* The counting measure of the $w_j$ has moments $M_0=K$, $M_1=1$, $M_2=1/5$, $M_3=2/35$, $M_4=p_8$, and its Hankel matrix $(M_{i+j})_{i,j=0}^2$ is positive semidefinite. The Cauchy-Schwarz inequality gives $1/5=\sum w^2\ge1/K$, with equality only for equal $w_j$, which would give $\sum w^3=1/25\ne2/35$; so $K\ge6$ and $M_0M_2-M_1^2=(K-5)/5>0$. The Schur complement gives $M_4\ge(M_2^3-2M_1M_2M_3+KM_3^2)/(M_0M_2-M_1^2)=(20K-91)/(1225(K-5))$, which is the displayed bound. Equality makes the Hankel matrix singular, so some nonzero quadratic vanishes at every $w_j$ and the $w_j$ take at most two values. The only two-point measure with $M_0=14$ and these moments has atoms $(1/3\pm\sqrt{23/315})/2$ and irrational weights, so it is not a counting measure, and $D>0$ for $K=14$ as well. $\square$

## 3. Minimisers take three values

**Lemma 2 (derivation).** Suppose that no point of the compact set defining $\Phi_N$ has only one or two distinct positive coordinates. Then every minimiser and every maximiser of $\sum w_j^4$ on it has exactly three distinct positive values. The same holds for $\Psi_m$.

*Proof.* Let $w$ be a minimiser and $S$ its support. On the face $\{w_j>0\ (j\in S),\ w_j=0\ (j\notin S)\}$, open in $\mathbb R^S$, the point $w$ is a local minimiser of $\sum_{j\in S}w_j^4$ under the three equations. If the positive coordinates take at least three distinct values, the gradients $(1)_j$, $(2w_j)_j$, $(3w_j^2)_j$ on $S$ are linearly independent by a Vandermonde determinant, and the Lagrange condition $4w_j^3=\lambda_1+2\lambda_2w_j+3\lambda_3w_j^2$ holds for $j\in S$. A cubic has at most three roots, so there are at most three values. Fewer than three values are excluded by hypothesis. Maximisers are treated in the same way. $\square$

**Exact computation.** For every total multiplicity at most $24$ the systems $\sum_ik_iy_i^p=M_p$ ($p=1,2,3$, $M=(1,1/5,2/35)$) with one or two values have no complex solution: for two values the quadratic and cubic equations left after eliminating one value are coprime. So the hypothesis of Lemma 2 holds for $N\le24$, and for $m\le12$ since $\sum_ia_iy_i^p=M_p/2$ is the same system with multiplicities $2a_i$. Hence $\Phi_N$ and $\Psi_m$ are minima over finitely many *types*: multisets $\{k_1,k_2,k_3\}$ of positive integers with $k_1+k_2+k_3\le N$, and values $y_1,y_2,y_3>0$ with $\sum_ik_iy_i^p=M_p$. The symmetric family uses the even types $\{2a,2b,2c\}$ with $a+b+c\le m$ and $y=q$.

For a type with $k_2\ne k_3$ the replay eliminates $y_3$ linearly, reduces the cubic equation modulo the quadratic one, whose leading coefficient in $y_2$ is a nonzero constant, to $c_1(y_1)y_2+c_0(y_1)$, and takes the resultant $R(y_1)=Ac_0^2-Bc_0c_1+Cc_1^2$ of the quadratic $Ay_2^2+By_2+C$ and this linear form. It factors $R$ over $\mathbb Q$, checks that $c_1$ has no common root with any factor, encloses every real root of every factor in a ball, and evaluates $y_2=-c_0/c_1$, $y_3$ and $\sum k_iy_i^4$ in ball arithmetic. Types with two equal multiplicities are ordered so that $k_1=k_2\ne k_3$, and of the two orderings $(y_1,y_2)$, $(y_2,y_1)$ of each solution only $y_1<y_2$ is kept. For a type $\{k,k,k\}$ Newton's identities fix the cubic whose roots are the values, and for $k\le8$ that cubic has one real root only. All $406$ types with total multiplicity at most $24$ are zero-dimensional. They have $412$ distinct real solutions, $210$ of them with three positive values. Every sign that is used is decided by a ball that excludes zero: the signs of the values, the signs of $\sum k_iy_i^4-T$ for the thresholds $T=3/175$ and $T=3/350$, and the comparisons that identify the smallest and the largest candidate.

**Table 1 (exact computation).** Minima, with the type of the minimiser; the symmetric types are given as $q$-multiplicities $(a,b,c)$.

| Family | Size | Minimum | Type | $D$ at the minimum |
|---|---|---|---|---|
| symmetric | $m\le6$ | no point | | |
| symmetric | $m=7$ | $\Psi_7=0.0086240616062$ | $(1,1,5)$ | $+1.842\cdot10^{-2}$ |
| symmetric | $m=8$ | $\Psi_8=0.0086049262494$ | $(1,1,6)$ | $+1.172\cdot10^{-2}$ |
| symmetric | $m=9$ | $\Psi_9=0.0085906752082$ | $(1,1,7)$ | $+6.736\cdot10^{-3}$ |
| symmetric | $m=10$ | $\Psi_{10}=0.0085798102579$ | $(1,1,8)$ | $+2.934\cdot10^{-3}$ |
| symmetric | $m=11$ | $\Psi_{11}=0.0085712892898$ | $(1,1,9)$ | $-4.875\cdot10^{-5}$ |
| real roots | $N\le7$ | no point | | |
| real roots | $N=8$ | $\Phi_8=0.019080154846$ | $(1,1,6)$ | $+3.390\cdot10^{-1}$ |
| real roots | $N=12$ | $\Phi_{12}=0.017453759114$ | $(1,1,10)$ | $+5.441\cdot10^{-2}$ |
| real roots | $N=14$ | $\Phi_{14}=0.017239311466$ | $(1,2,11)$ | $+1.688\cdot10^{-2}$ |
| real roots | $N=16$ | $\Phi_{16}=0.017181458839$ | $(1,2,13)$ | $+6.755\cdot10^{-3}$ |
| real roots | $N=17$ | $\Phi_{17}=0.017156682370$ | $(1,2,14)$ | $+2.419\cdot10^{-3}$ |
| real roots | $N=18$ | $\Phi_{18}=0.017134511575$ | $(1,2,15)$ | $-1.460\cdot10^{-3}$ |

The replay prints every $N$ from $8$ to $18$ and every $m$ from $7$ to $12$. The maximum of $\sum q^4$ is $0.0086362339641$ for every $7\le m\le12$, at the type $(1,1,5)$.

## 4. Symmetric sources: degree twenty-three

**Theorem 2 (derivation and exact computation).** No point of the symmetric slice has $m\le6$ coordinates. For $7\le m\le10$ every $q\in\mathbb R_{\ge0}^m$ on the slice has $\sum q^4>3/350$, so every symmetric source on the slice of degree at most $21$, with or without repeated or vanishing weights, has $D>0$. For $m=11$, $\Psi_{11}<3/350$.

*Proof.* If the set were nonempty for some $m\le6$, it would be compact and Lemma 2 would give a candidate with $a+b+c\le6$; there is none. For $7\le m\le10$, Lemma 2 and the exact computation reduce $\Psi_m$ to the finite list of candidates with $a+b+c\le m$, and each has $\sum q^4>3/350$. Because the minimum is taken over the closed set, the strict inequality covers points with repeated or zero weights too. A candidate with $a+b+c=11$ has $\sum q^4<3/350$. $\square$

**Theorem 3 (exact computation).** Put $\delta=10^{-6}$ and

$$
\begin{aligned}
t^-&=\bigl(13129/10^6+(j-9/2)\delta\bigr)_{j=1}^8,\\
t^+&=(j\delta)_{j=1}^4\ \Vert\ (27236/10^6+j\delta)_{j=1}^4 .
\end{aligned}
$$

Use the recipe of the page for each list: $A=1/2-\sum t_j$, $C_2=1/10-\sum t_j^2$, $E=1/35-\sum t_j^3$, $U=(A^2-C_2)/2$, $V=(E-AC_2+UA)/3$ and $f(X)=X^3-AX^2+UX-V$. Then $f$ changes sign on each of the following open intervals, with common denominator $10^9$:

| Root | $t^-$ | $t^+$ |
|---|---|---|
| $10^9q_1$ | $(13129178,13129179)$ | $(27207101,27207102)$ |
| $10^9q_2$ | $(77896810,77896811)$ | $(59223176,59223177)$ |
| $10^9q_3$ | $(303942011,303942012)$ | $(304605721,304605722)$ |

The three intervals of a column are disjoint, positive and contain no $t_j$ of that column, and the eight $t_j$ are distinct and positive. So $q=(q_1,q_2,q_3,t_1,\dots,t_8)$ has eleven distinct positive entries with $\sum q=1/2$, $\sum q^2=1/10$, $\sum q^3=1/35$, and Newton's identities give

$$
\begin{aligned}
\sum q^4&=AE-UC_2+VA+\sum t_j^4,\\
D_-&=-\frac{1949920165310641453}{4\cdot10^{22}},&-\frac{4875}{10^8}&<D_-<-\frac{4874}{10^8},\\
D_+&=\frac{92073450599356421989}{5\cdot10^{21}},&\frac{18414}{10^6}&<D_+<\frac{18415}{10^6}.
\end{aligned}
$$

The replay also encloses the three roots of each cubic in balls and recovers the three power sums and $D_\pm$ from them. The first list sits next to the minimiser of type $(1,1,9)$ for $m=11$; the second sits next to the minimiser of type $(1,1,5)$ for $m=7$, with four tiny weights added.

**Corollary 1.** In the symmetric family the minimal degree of a pair is $23$. With the weights of Theorem 3, each $P_{c,q}(z)=z\prod_{j=1}^{11}(1-cq_jz^2)$ has exact degree $23$, a simple origin and $22$ distinct nonzero real roots, zero drift, all odd moments zero and $p_2=1$, $p_4=1/5$, $p_6=2/35$; the two choose opposite clocks. By Theorem 2 no symmetric source of degree below $23$ on the slice has $D<0$.

## 5. Real roots with the same seven moments: degree nineteen

**Theorem 1 (derivation and exact computation).** Every real source on the slice with at most $17$ nonzero roots, counted with multiplicity, has $D>0$, whatever its drift and its odd moments. In particular no pair in any of the families A, B, C has degree below $19$.

*Proof.* By Lemma 1, $D\ge175\Phi_N-3$, and by Lemma 2 and Table 1, $\Phi_N\ge\Phi_{17}>3/175$ for $N\le17$. A source of degree at most $18$ has at most $17$ nonzero roots. $\square$

**Theorem 4 (exact computation).** Fix the moments

$$
p_1=\tfrac{117}{100},\quad p_2=1,\quad p_3=0,\quad p_4=\tfrac15,\quad p_5=-\tfrac{17}{20000},\quad p_6=\tfrac2{35},\quad p_7=\tfrac{39}{100000}.
$$

For $c^-=11/80$ and $c^+=7/50$ put $t_j=c^\pm+j\cdot10^{-6}$, $j=1,\dots,11$. Newton's identities turn the power sums $p_k-\sum_jt_j^k$, $k=1,\dots,7$, into the coefficients of a monic rational polynomial of degree seven. For each choice it has seven sign changes on a rational grid of $[-1,1]$, refined to intervals of width $10^{-12}$ that are disjoint and contain neither $0$ nor any $t_j$. Its roots are approximately

| | roots of the degree-seven polynomial |
|---|---|
| $c^-$ | $-0.549543,\ -0.310927,\ -0.157922,\ -0.152382,\ 0.109591,\ 0.165706,\ 0.552911$ |
| $c^+$ | $-0.549560,\ -0.310431,\ -0.169589,\ -0.140103,\ 0.096324,\ 0.150376,\ 0.552918$ |

So both vectors $v$, the eleven $t_j$ followed by the seven roots, have $18$ distinct nonzero real entries and the displayed $p_1,\dots,p_7$. Newton's identities give $p_8$ exactly and

$$
\begin{aligned}
D_-&=-\frac{258507134293898924573299070377724135395463}{5\cdot10^{45}}\approx-5.170\cdot10^{-5},\\
D_+&=\frac{1250814375329944731541763903640060173124537}{5\cdot10^{45}}\approx2.502\cdot10^{-4}.
\end{aligned}
$$

The replay also encloses the seven roots in balls, checks that they are real and distinct, and recovers $p_1,\dots,p_7$ and $D_\pm$ from them.

**Corollary 2.** In family A the minimal degree of a pair is $19$. The sources $P_{c,v}(z)=z\prod_{j=1}^{18}(1-\sqrt c\,v_jz)$ of Theorem 4 have exact degree $19$, a simple origin and $18$ distinct nonzero real roots, the same moments of orders one through seven and no Gaussian factor; their common drift is $117/100$, so the clock rule applies with any drift bound $\kappa\ge117/100$. Theorem 1 excludes every smaller degree.

**How the data were found (derivation and floating point; the certificates do not depend on it).** Let $v$ have at least eight distinct nonzero entries. The Jacobian of $(p_1,\dots,p_7)$ has rank seven at $v$, so near $v$ the fibre $\{p_1,\dots,p_7\text{ fixed}\}$ is a manifold. A critical point of $p_8$ on the fibre has all entries among the roots of one polynomial of degree seven, so it has at most seven distinct entries; hence $p_8$ takes values above and below $p_8(v)$ on the fibre near $v$ (derivation). A floating-point point with $D=0$ and distinct entries was found on the slice next to the minimiser of Table 1; its free moments were rounded to the rationals of Theorem 4; local optimisation on the rational fibre gave points of both signs, whose clustered entries were then replaced by the rational $t_j$ (floating point). The fibre through the minimiser of type $(1,2,15)$ itself showed no point with $D>0$ (floating point).

## 6. Zero drift and vanishing odd moments

**Theorem 5 (exact computation).** Fix the moments

$$
p_1=0,\quad p_2=1,\quad p_3=0,\quad p_4=\tfrac15,\quad p_5=\tfrac{3136101}{10^9},\quad p_6=\tfrac2{35},\quad p_7=\tfrac{2077682}{10^9}.
$$

Take the thirteen rational coordinates $t_j=n_j/10^9$ with

| | $n_1,\dots,n_{13}$ |
|---|---|
| minus | $-107677297,\ -107289870,\ -106777131,\ -106075033,\ -105282213,\ -103835970,\ -101911082,$ $154439482,\ 154643518,\ 154983781,\ 155349993,\ 155982177,\ 157275078$ |
| plus | $-108189421,\ -106480371,\ -105213499,\ -104246367,\ -103614819,\ -102977005,\ -102536900,$ $154507147,\ 156067099,\ 156843033,\ 157150828,\ 157375587,\ 157541151$ |

and complete each list as in Theorem 4 by the seven roots of a monic rational polynomial of degree seven. For each list that polynomial has seven sign changes, refined as in Theorem 4 to disjoint intervals of width $10^{-12}$ containing neither $0$ nor any $t_j$, at approximately

| | roots of the degree-seven polynomial |
|---|---|
| minus | $-0.544968,\ -0.313718,\ -0.108006,\ -0.099541,\ 0.154311,\ 0.161086,\ 0.557010$ |
| plus | $-0.544968,\ -0.313716,\ -0.110896,\ -0.102240,\ 0.150920,\ 0.157664,\ 0.557010$ |

So both vectors have $20$ distinct nonzero real entries and the displayed moments, and

$$
\begin{aligned}
D_-&=-\frac{4069929549999400657799254684587526849407784802036991222714577163}{5\cdot10^{69}}\approx-8.140\cdot10^{-7},\\
D_+&=\frac{2068618410312011669462955486978154323227516504884743654189618921}{25\cdot10^{68}}\approx8.274\cdot10^{-7}.
\end{aligned}
$$

The replay recovers the moments and $D_\pm$ also from ball enclosures of the roots, as in Theorem 4.

**Corollary 3.** In family B the minimal degree of a pair is $19$, $20$ or $21$. The sources of Theorem 5 have exact degree $21$, a simple origin and $20$ distinct nonzero real roots, zero drift, no Gaussian factor, the same moments through order seven and opposite signs of $D$; Theorem 1 excludes degree below $19$. Unlike the pair of the page they are not symmetric, and their $p_5$ and $p_7$ are not zero. By the centre formula of the page, $x_*=2hs\epsilon+(-2+18h+24h^3)p_5\epsilon^5+O_\kappa(\epsilon^7)$ with $s=0$, so their centre is not zero at small budgets (derivation from the page).

The fibre of Theorem 5 is narrow. Floating-point local optimisation on it found values of $D$ only between about $-1.6\cdot10^{-6}$ and $+1.6\cdot10^{-6}$, and with $p_5$ and $p_7$ rounded to six decimals instead of nine it found only $D<0$ (floating point).

**Finite formulation of the open cases (derivation).** In family B, degree $N+1$ admits a source with $D<0$ exactly when the minimum of $p_8$ on $\{v\in\mathbb R^N:p_1=0,\ p_2=1,\ p_3=0,\ p_4=1/5,\ p_6=2/35\}$ is below $3/175$; zero entries are allowed, as before. The constraint gradients $(1)$, $(2v_j)$, $(3v_j^2)$, $(4v_j^3)$, $(6v_j^5)$ are dependent exactly when there are at most four distinct entries, or five with zero sum, because a nonzero polynomial $c_0+c_1x+c_2x^2+c_3x^3+c_5x^5$ vanishing at five points is $c_5\prod_{i=1}^5(x-y_i)$ and needs $\sum y_i=0$. At a regular critical point all entries are roots of $8x^7-6\lambda_6x^5-4\lambda_4x^3-3\lambda_3x^2-2\lambda_2x-\lambda_1$, so there are at most seven distinct entries, and if there are seven their first and third elementary symmetric functions vanish. In family C the set is one fibre $\{p_1,\dots,p_7\text{ fixed}\}$; its regular critical points have exactly seven distinct entries, and its irregular points, with at most six distinct entries, include the symmetric minimisers of Table 1, which have six. A complete enumeration of the regular types with up to seven values, and of the irregular points, was not done; for $N=19$ it would have to treat several tens of thousands of multiplicity types.

**Floating point.** Sequential quadratic programming from 100 to 300 random starts per size gave the following smallest values of $D$; they are leads only.

| Nonzero roots | A | B | C |
|---|---|---|---|
| $14$ | $+1.699\cdot10^{-2}$ | | $+1.842\cdot10^{-2}$ |
| $15$ | $+1.159\cdot10^{-2}$ | | $+1.842\cdot10^{-2}$ |
| $16$ | $+6.778\cdot10^{-3}$ | | $+1.172\cdot10^{-2}$ |
| $18$ | $-1.458\cdot10^{-3}$ | $+5.259\cdot10^{-3}$ | $+6.736\cdot10^{-3}$ |
| $19$ | | $+1.707\cdot10^{-3}$ | $+6.736\cdot10^{-3}$ |
| $20$ | | $-4.110\cdot10^{-5}$ | $+2.934\cdot10^{-3}$ |
| $21$ | | $-2.074\cdot10^{-3}$ | $+2.934\cdot10^{-3}$ |
| $22$ | | $-4.067\cdot10^{-3}$ | $-4.875\cdot10^{-5}$ |

In family A the floating-point minima lie at or just above the exact relaxed minima $175\Phi_N-3$ of Table 1, as they must. In family C every minimum found equals the symmetric minimum $350\Psi_m-3$ with $m=\lfloor N/2\rfloor$. The minimisers found in family B take five distinct values; for $N=20$ they are about $-0.544959$, $-0.313798$, $-0.105163$ (nine times), $0.156026$ (eight times) and $0.557015$.

## 7. Scope

- Families S and A are settled: $23$ and $19$.
- In family B this note proves only $19\le d\le21$. The [supplement](opposite-clock-sources-odd-moment-families.md) carries out the enumeration of Section 6 with second-order conditions and proves that the minimum is $21$.
- In family C this note proves only $19\le d\le23$. The supplement proves that the minimum is $23$. That the minimum of $p_8$ on the fibre $p_1=p_3=p_5=p_7=0$ is attained by a symmetric source for every number of roots, as the floating-point search suggests, is not proved.
- The clock rule, its small-budget cutoff and the budget conditions are taken from the page and were not rechecked. The page checks its physical budgets for symmetric sources; that check uses only the symmetric form, $2\sum q_j=1$ and $s=0$, so it covers the pair of Theorem 3 (derivation). For the non-symmetric pairs of Theorems 4 and 5 only the page's remark on bounded drift is available, and no budget check is made here.
- Countable sources are not treated. The page's infinite extension of a finite pair applies to the pair of Theorem 3 in the same way, but no minimal-degree statement is made for countable sources.
- The minimal degree for the interior-clock sources of the page, which need $p_3\ne0$, is a different question and is not treated.
- A second reader recomputed, with separately written rational arithmetic, the exact values of $D$ and the sign changes of the completing polynomials for the three explicit pairs of Theorems 3, 4 and 5, recomputed $\Psi_{10}$ and $\Psi_{11}$ by Newton iteration, and reran the default mode, `--full` and the three mutation tests. The lower bounds of Theorems 1 and 2 were later rechecked by a separately written program that solves no type: it bisects the box of the three values for each of the $31$ and $147$ multiplicity types and decides every leaf by comparisons of integers; the same program recomputes the three explicit pairs ([second-reader check](replay/opposite-clock-sources-second-reader-check.py)).
