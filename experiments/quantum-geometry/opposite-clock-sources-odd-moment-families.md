# Opposite clocks with zero drift or vanishing odd moments

This note completes [opposite-clock-sources-minimal-degree.md](opposite-clock-sources-minimal-degree.md), called the *main note* below, and uses its notation. The main note settled the symmetric family S (minimal degree $23$) and family A of arbitrary real roots (minimal degree $19$), and left two families open. Both are settled here.

- **Zero drift (family B).** The minimal degree of a pair is $21$. Every real source on the slice with $p_1=0$ and at most $19$ nonzero roots, counted with multiplicity, has $D>0$ (Theorem 1; derivation and exact computation). The pair of degree $21$ is Theorem 5 of the main note.
- **Vanishing odd moments through order seven (family C).** The minimal degree of a pair is $23$, also when symmetry is not assumed. Every real source on the slice with $p_1=p_5=p_7=0$ and at most $21$ nonzero roots has $D>0$ (Theorem 1; derivation and exact computation). The symmetric pair of degree $23$ of Theorem 3 of the main note has all odd moments zero.

The four families of the main note therefore have minimal degrees $23$ (S), $19$ (A), $21$ (B) and $23$ (C).

Evidence is stated with each result, with the conventions of the main note. *Derivation* means that the proof is written out here (Section 2). *Exact computation* means that the replay checks every leaf of a finite subdivision into dyadic boxes by comparisons of integers (Section 3). Floating-point arithmetic only proposes the subdivision and some coefficients; no floating-point result is a premise of a theorem. *Floating point* marks numerical leads that prove nothing. No literature result is used.

## Replay

From the repository root, run the [replay](replay/opposite-clock-sources-odd-moment-families-certificate.py) with Python 3.10 or later and numpy (Python 3.13.18 and numpy 2.5.3 were used).

~~~sh
python3 -B experiments/quantum-geometry/replay/opposite-clock-sources-odd-moment-families-certificate.py
~~~

It checks claim (B) and then claim (C) of Theorem 1, prints one summary line for each and ends with `RESULT: as stated` and exit status 0. On a shared four-core machine, in one process, the run took about seven minutes of processor time and nine minutes of wall time, less than one minute of it for (B). `--part zero-drift` or `--part odd` runs one part. The options `--n-zero-drift`, `--n-odd` and `--threshold` change the number of coordinates and the threshold $3/175$, and `--only` restricts a part to the listed multiplicity types; they serve for mutation tests. Four such runs end with `RESULT: FAILED` and exit status 1, because a type then contains points that no test can discard:

- `--part zero-drift --n-zero-drift 20` fails at the type $(1,1,1,8,9)$ of the floating-point minimiser on $B_{20}$, where $D\approx-4.1\cdot10^{-5}$;
- `--part zero-drift --threshold 1716/100000` fails at the type $(1,1,1,8,8)$ of the floating-point minimiser on $B_{19}$;
- `--part odd --threshold 1716/100000 --only 1,1,8,1,8,1,1` fails at that type, which contains the symmetric minimiser for $m=10$;
- `--part odd --n-odd 22 --only 1,1,1,1,9,9` fails at that type, which contains the symmetric minimiser for $m=11$, where $D<0$ (Theorem 2 of the main note).

The threshold $1716/100000$ lies above the floating-point minima of $p_8$ on $B_{19}$ and $C_{21}$. With the default threshold, `--part odd --only 1,1,8,1,8,1,1` passes. Without `--only`, a run of (C) with the raised threshold did not reach a failing type within ten minutes, so the record uses `--only`.

## 1. The finite problems

For $N\ge1$ put

$$
B_N=\{v\in\mathbb R^N:\ p_1=0,\ p_2=1,\ p_3=0,\ p_4=\tfrac15,\ p_6=\tfrac2{35}\},\qquad C_N=B_N\cap\{p_5=p_7=0\},
$$

with $p_m=\sum_jv_j^m$. Zero entries are allowed. A real source on the slice ($r=1$) in family B with at most $N$ nonzero roots, padded with zeros, is a point of $B_N$ with the same $p_8$, and conversely; the same holds for family C and $C_N$. Both sets are compact, and their minima of $p_8$ do not increase with $N$.

**Theorem 1 (derivation and exact computation).** Every $v\in B_{19}$ and every $v\in C_{21}$ satisfies $p_8>3/175$.

**Corollary 2.** In family B the minimal degree of a pair is $21$; in family C it is $23$.

*Proof.* A source of degree $d$ has $d-1$ nonzero roots. By Theorem 1, every source in family B of degree at most $20$, and every source in family C of degree at most $22$, has $D=175p_8-3>0$, so no pair of those degrees exists; this needs only one source of each pair, so it holds with or without the requirement of equal degree. Theorem 5 of the main note gives a pair in family B of degree $21$, and Theorem 3 of the main note gives a symmetric pair of degree $23$, whose odd moments vanish. $\square$

Theorem 1 also covers $B_N$ for $N\le18$ and $C_N$ for $N\le20$, by padding with zeros.

## 2. Where a minimiser can lie (derivation)

Fix a global minimiser $v$ of $p_8$ on $B_N$ or on $C_N$. Let $y_1<\dots<y_r$ be its distinct entries, one of which may be $0$, and $k_i\ge1$ their multiplicities, so $\sum_ik_i=N$. Let $\mathcal E=\{1,2,3,4,6\}$ for $B_N$ and $\mathcal E=\{1,\dots,7\}$ for $C_N$; the constraints are $p_m=c_m$ for $m\in\mathcal E$.

**Lemma 3 (regularity).** The gradients $\nabla p_m(v)=(mv_j^{m-1})_j$, $m\in\mathcal E$, are linearly dependent exactly when some nonzero polynomial in the span of $\{x^{m-1}:m\in\mathcal E\}$ vanishes at $y_1,\dots,y_r$. For $C_N$ this happens exactly when $r\le6$. For $B_N$ it happens exactly when $r\le4$, or $r=5$ and $y_1+\dots+y_5=0$.

*Proof.* A relation $\sum_ma_m\nabla p_m(v)=0$ says exactly that $\sum_mma_mx^{m-1}$ vanishes at every entry of $v$. For $C_N$ the span is that of $1,x,\dots,x^6$; it contains $\prod_i(x-y_i)$ when $r\le6$, and no nonzero element has seven roots. For $B_N$ the span is that of $1,x,x^2,x^3,x^5$. If $r\le4$, five coefficients and at most four linear conditions leave a nonzero solution. If $r=5$, a nonzero element with five roots has $c_5\ne0$, since otherwise its degree is at most $3$, so it equals $c_5\prod_i(x-y_i)$, whose coefficient of $x^4$ is $-c_5\sum_iy_i$; conversely $\prod_i(x-y_i)$ lies in the span when $\sum_iy_i=0$. No nonzero element has six roots. $\square$

**Lemma 4 (optimality conditions).** If the gradients are independent, there are numbers $\lambda_m$ such that every $y_i$ is a root of

$$
G(x)=8x^7-\sum_{m\in\mathcal E}m\lambda_mx^{m-1},
$$

$G'(y_i)\ge0$ whenever $k_i\ge2$, and

$$
\sum_{i=1}^r\frac{G'(y_i)}{k_i}\,U_i^2\ge0\qquad\text{for every }U\in\mathbb R^r\text{ with }\sum_iU_iy_i^{m-1}=0\ \ (m\in\mathcal E).
$$

*Proof.* The first-order condition is $G(v_j)=0$ for all $j$. The Hessian of the Lagrangian $p_8-\sum_m\lambda_mp_m$ is the diagonal matrix with entries $G'(v_j)$, and the second-order necessary condition at a regular local minimum says that $\sum_jG'(v_j)u_j^2\ge0$ for every $u$ with $\sum_ju_jv_j^{m-1}=0$ ($m\in\mathcal E$). A vector supported on two coordinates equal to $y_i$, with entries $1$ and $-1$, is admissible; this gives $G'(y_i)\ge0$ when $k_i\ge2$. The vector with $u_j=U_i/k_i$ whenever $v_j=y_i$ is admissible for the stated $U$ and gives the stated sum. $\square$

Below, $\omega(x)=\prod_{i=1}^n(x-y_i)$ for $n$ distinct nodes, and we use the divided-difference identities

$$
\sum_{i=1}^n\frac{h(y_i)}{\omega'(y_i)}=0\quad(\deg h\le n-2),\qquad\sum_{i=1}^n\frac{y_i^{\,n-1}}{\omega'(y_i)}=1,\qquad\sum_{i=1}^n\frac{y_i^{\,n}}{\omega'(y_i)}=y_1+\dots+y_n .
$$

**Proposition 5 (zero drift, seven values).** On $B_N$, a regular minimiser with $r=7$ has $N=7$.

*Proof.* Here $G$ has degree $7$ and the seven roots $y_i$, so $G=8\omega$ and $G'(y_i)=8\omega'(y_i)$. Put $U_i=1/\omega'(y_i)$. For $m-1\in\{0,1,2,3,5\}$ the degree $m-1$ is at most $n-2=5$, so $U$ is admissible in Lemma 4, which gives

$$
0\le\sum_i\frac{8\,\omega'(y_i)}{k_i\,\omega'(y_i)^2}=8\sum_i\frac1{k_i\,\omega'(y_i)}=8\sum_i\Bigl(\frac1{k_i}-1\Bigr)\frac1{\omega'(y_i)},
$$

using $\sum_i1/\omega'(y_i)=0$. If $k_i\ge2$ then $8\omega'(y_i)=G'(y_i)\ge0$, and $\omega'(y_i)\ne0$, so its term is negative; the other terms vanish. Hence every $k_i=1$. $\square$

**Proposition 6 (zero drift, six values).** On $B_N$, a regular minimiser with $r=6$ has at most two multiplicities above one, and every $y_i$ with $k_i\ge2$ equals $t$ or $-t$, where $t=-(y_1+\dots+y_6)$.

*Proof.* $G$ has degree $7$ and the six real roots $y_i$, so its seventh root $t$ is real, and $t=-\sum_iy_i$ because $G$ has no term in $x^6$. With $\omega$ over the six $y_i$, $G=8\omega(x)(x-t)$ and $G'(y_i)=8\omega'(y_i)(y_i-t)$. Put $U_i=(y_i+t)/\omega'(y_i)$. For $m-1\le3$ the polynomial $(x+t)x^{m-1}$ has degree at most $4=n-2$; for $m-1=5$, $\sum_i(y_i+t)y_i^5/\omega'(y_i)=\sum_iy_i+t=0$. So $U$ is admissible, and Lemma 4 gives

$$
0\le8\sum_i\frac{(y_i-t)(y_i+t)^2}{k_i\,\omega'(y_i)}=-8\sum_{k_i\ge2}\Bigl(1-\frac1{k_i}\Bigr)(y_i+t)^2\,\frac{y_i-t}{\omega'(y_i)},
$$

using $\sum_i(y_i-t)(y_i+t)^2/\omega'(y_i)=0$ for the cubic $(x-t)(x+t)^2$. For $k_i\ge2$, $G'(y_i)\ge0$ means $(y_i-t)/\omega'(y_i)\ge0$, so every term of the last sum is nonnegative and all must vanish: $(y_i+t)^2(y_i-t)=0$. Distinct values allow at most two such $i$. $\square$

**Proposition 7 (vanishing odd moments).** On $C_N$, a regular minimiser has $r=7$ and $k_2=k_4=k_6=1$.

*Proof.* By Lemma 3, $r\ge7$; all $y_i$ are roots of $G$, of degree $7$, so $r=7$ and the $y_i$ are its simple roots. Then $G'$ alternates in sign along $y_1<\dots<y_7$, with $G'(y_7)>0$, so $G'(y_2),G'(y_4),G'(y_6)<0$, and Lemma 4 forces $k_2=k_4=k_6=1$. $\square$

**Corollary 8 (type lists).** Let $N\ge8$.

1. A global minimiser on $B_N$ has $r\le5$; or $r=6$ with multiplicities $(1,1,1,1,1,N-5)$ and $y_6\in\{t,-t\}$; or $r=6$ with multiplicities $(1,1,1,1,a,N-4-a)$, $2\le a\le N-4-a$, and $\{y_5,y_6\}=\{t,-t\}$. Here the values are listed in the order of the multiplicities, not by size, and $t=-(y_1+\dots+y_6)$.
2. A global minimiser on $C_N$ has $r\le6$, or $r=7$ with $k_2=k_4=k_6=1$ for the values sorted by size.

*Proof.* Irregular points have $r\le5$ on $B_N$ and $r\le6$ on $C_N$ by Lemma 3. A regular point has $r\le7$ because its entries are roots of $G$; Propositions 5, 6 and 7 treat $r=7$ and $r=6$. $\square$

For $N=19$, item 1 gives the $164$ multisets of $19$ with at most five parts and seven multisets with six parts, which with the choices of signs make $14$ cases. For $N=21$, item 2 gives the $331$ multisets of $21$ with at most six parts and $344$ sorted patterns $(k_1,1,k_3,1,k_5,1,k_7)$, $k_1+k_3+k_5+k_7=18$, up to reversal.

**Symmetries.** The map $v\mapsto-v$ preserves $B_N$, $C_N$ and $p_8$, and so do permutations of the coordinates. The replay therefore assumes that values with equal multiplicities increase in the order listed, that the first value whose multiplicity occurs only once is nonnegative, and, for the sorted patterns of item 2, that the pattern is lexicographically at most its reversal, with $y_4\ge0$ when the pattern is a palindrome. The side conditions of item 1 are unchanged by both operations, since $t$ is a symmetric function that changes sign with $v$.

## 3. Exact exclusion of every type (exact computation)

Fix a type, that is, multiplicities $k_1,\dots,k_r$ and, in item 1 of Corollary 8, side conditions. Every candidate value lies in $[-1,1]$ because $\sum_ik_iy_i^2=1$, so all candidates lie in the box $[-1,1]^r$, with $[0,1]$ for a coordinate fixed by symmetry. The replay bisects this box, halving coordinate $d\bmod r$ at depth $d$, and accepts a box as a leaf only if one of the following holds on the whole closed box.

1. For some $m\in\mathcal E$, $c_m$ lies outside $\bigl[\sum_ik_i\min y_i^m,\ \sum_ik_i\max y_i^m\bigr]$. Each $y_i^m$ is monotone on each side of $0$, so these are the exact ranges.
2. A linear side condition $y_a+\sum_iy_i=0$ or $\sum_{i\ne a}y_i=0$ has a range that excludes $0$.
3. An assumed ordering $y_i\le y_j$ fails at every point of the box.
4. $\sum_ik_i\min y_i^8>3/175$, so every point of the box has $p_8>3/175$.
5. For some real coefficients $\alpha_m$, the function $g(y)=\sum_{m\in\mathcal E}\alpha_m\bigl(\sum_ik_iy_i^m-c_m\bigr)$ cannot vanish on the box. With $z_i$ the centre and $\rho_i$ the half-width of coordinate $i$, write $\sum_m\alpha_m(z_i+s)^m=\sum_ld_{i,l}s^l$. Then $g$ lies in the interval with endpoints $\sum_ik_i\bigl(d_{i,0}\mp\sum_{l\ge1}|d_{i,l}|\rho_i^{\,l}\bigr)-\sum_m\alpha_mc_m$, and the test asks that this interval exclude $0$.

The coefficients in test 5 are a row of the inverse of the Jacobian $(k_imz_i^{m-1})$ at the box centre, or of its least-squares inverse when the system is not square, computed in floating point and rounded to $30$ significant bits; the test is valid for any coefficients. All box endpoints, centres, radii and coefficients are dyadic rationals, and the replay decides tests 1 to 5 by comparisons of integers. A floating-point search proposes which boxes to bisect; afterwards every leaf is rechecked in integer arithmetic, and the run fails if one does not pass.

**Proof of Theorem 1.** By Corollary 8 and the symmetries, a global minimiser of $p_8$ on $B_{19}$, or on $C_{21}$, gives a candidate point of one of the listed types. For each type the replay produces a subdivision whose leaves all pass a test. A candidate lies in some leaf; tests 1, 2, 3 and 5 exclude candidates, so its leaf passed test 4 and $p_8>3/175$ at the candidate. Hence the minimum of $p_8$ exceeds $3/175$. $\square$

| Claim | Cases | Boxes | Leaves by test 5 |
|---|---|---|---|
| (B) $B_{19}$ | $178$ | $1\,248\,954$ | $80\,320$ |
| (C) $C_{21}$ | $675$ | $30\,923\,149$ | $828\,889$ |

The counts are those of the recorded run; another floating-point library may choose slightly different subdivisions, which the integer check then judges in the same way.

## 4. Floating-point remarks

These are leads, not premises.

- The smallest value of $D$ found on $B_{19}$ is about $+1.707\cdot10^{-3}$, at a point with five distinct values, about $-0.559079$, $-0.152874$ (eight times), $0.115553$ (eight times), $0.315102$ and $0.542547$. It lies on one of the six-value curves of type $(1,1,1,1,7,8)$ without side conditions, where two values merge; covering those curves completely, as a check that does not use Proposition 6, succeeded for six of the seven six-value multisets and stopped at a box limit for $(1,1,1,1,7,8)$.
- The smallest value found on $C_{21}$ is about $+2.934\cdot10^{-3}$, at the symmetric minimiser of Table 1 of the main note for $m=10$ with one zero entry. That the minimum on $C_N$ is attained by a symmetric point for every $N$ is not claimed.
- For $B_{20}$ and $C_{22}$ the search must fail, since both sets contain points with $D<0$ (Theorem 5 and Theorem 2 of the main note). It does, at the types named in the Replay section.

## 5. Scope

- Theorem 1 rests on Lemma 4, the classical second-order necessary condition at a regular local minimum, applied to a global minimiser of $p_8$ on a compact set; on the type lists of Corollary 8; and on the integer checks of the replay. The subdivision itself is not part of the argument and is rebuilt by every run.
- Vanishing odd moments through order seven do not make a source odd. The page's statement that the centre is exactly zero uses oddness, and nothing here concerns the centre of non-symmetric sources in family C.
- The clock rule, its small-budget cutoff and the budget conditions are taken from the page, as in the main note, and were not rechecked.

## 6. Review

A second reader went through Sections 2 and 3 and the replay.

- Re-derived by hand: Lemma 3, Lemma 4 (including the diagonal Hessian $G'(v_j)$ and the two families of admissible directions), Propositions 5, 6 and 7 with their divided-difference identities, the symmetry reductions, and the counts $164+14=178$ and $344+331=675$ of Corollary 8 (recounted by a separate enumeration).
- Read the integer part of the replay (`exact_cheap`, `exact_pc`, `exact_verify` and the two case generators) against Section 3: the five tests are sound as coded, every box of a level is either split or must pass a test, and a run passes only if no box is left.
- Reran the default mode: (B) $178$ cases, $1\,248\,954$ boxes, and (C) $675$ cases, $30\,923\,149$ boxes, `RESULT: as stated`, exit status 0, 437 s of wall time.
- Floating-point lead with separate code (sequential quadratic programming from 400 random starts per size): the smallest $D$ found is $+1.707\cdot10^{-3}$ on $B_{19}$, $-4.110\cdot10^{-5}$ on $B_{20}$, $+2.934\cdot10^{-3}$ on $C_{21}$ and $-4.875\cdot10^{-5}$ on $C_{22}$, as stated in Section 4 and in the main note.
- The results of the main note that the corollary uses were rechecked by a separately written program, the [second-reader check](replay/opposite-clock-sources-second-reader-check.py): the explicit pairs of its Theorems 3 and 5, with exact values of $D$ equal to the stated fractions.

Not rechecked by a second program: the integer exclusion of the 853 cases itself, and the four mutation runs.

