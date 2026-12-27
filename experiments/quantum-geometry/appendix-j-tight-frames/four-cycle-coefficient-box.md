# A coefficient-box exclusion for the three original four-cycles

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`. Fix the four anchors of squared length $7884$ and the three branches with the original signs and spectral scale one. Label a branch by its missing edge $1j$, where $j=2,3,4$. Write the signed missing entries as $x,y$ and their positive reduced denominators as $v_x,v_y$. The statement applies to a rational seven-slot probability table extending one of these four-cycles.

| Missing edge | Lower bound on $v_x$ | Lower bound on $v_y$ |
| --- | ---: | ---: |
| $12$ | $10^{891}$ | $10^{890}$ |
| $13$ | $10^{1000}$ | $10^{999}$ |
| $14$ | $10^{714}$ | $10^{713}$ |

Both bounds are strict. Existence beyond the bounds is open.

## The finite exclusion

Use the model $F(x,y)=0$ and the functions $D_1,D_2,g$ from [Rational tables that extend a four-cycle](rational-four-cycle-tables.md). The Jacobian of the anchor curve has the rational point of order two $T$ and four independent points $P_i$ of infinite order. Their coordinates and the rank-four and torsion computations are in [the Mordell–Weil and Kummer calculation](genus-nine-anchor-covers.md#6-the-mordellweil-group-the-kummer-image-and-the-selmer-groups). The prior local tests force the principal-minor class $219$. For the residual determinant class $d$, the replay uses the $24,2,2$ lists after the [two-isogeny sieve](first-branch-two-isogeny-sieve.md). A rational table therefore needs $D_1/219$ and $g/d$ to be rational squares.

Test the $6\cdot49^4=34\,588\,806$ combinations
$$\epsilon T+\sum_{i=1}^4 k_i P_i,\qquad \epsilon\in\{0,1\},\quad -24\le k_i\le24.$$
At the good primes from $11$ through $850$ whose reduced elliptic group is cyclic, the replay tests the two square conditions for every possible $d$. At a point where the affine chart degenerates it keeps all classes for the rational check. If $p$ divides the squarefree $d$ and $g$ is integral, $g/d$ being a square forces $p\mid g$. This uses the parity of $v_p(g)=v_p(d)+2v_p(z)$ from $g=dz^2$.

The three branches use $60,65,63$ primes. Each leaves eight coefficient tuples after the congruence tests. On each branch two are at infinity, four have $x=\pm1$ and one has $|x|>1$. The remaining anchors are the original ones:

| $j$ | $(\epsilon,k_1,k_2,k_3,k_4)$ | $(x,y)$ |
| --- | --- | --- |
| 2 | $(0,1,-1,-1,-1)$ | $(-41/657,44/219)$ |
| 3 | $(0,0,0,-1,0)$ | $(2633/3942,92/657)$ |
| 4 | $(1,1,0,1,0)$ | $(130/1971,919/1314)$ |

All three have principal-minor and determinant square classes $219$. The [direction-curve obstruction](direction-quartic-reciprocity.md) at the original anchors excludes a rational completion. So a rational table must use an anchor outside the tested coefficient box once the four $P_i$ are known to span the full free part.

## Saturation and height

Let $L=\sum_i\mathbb Z P_i$ in $M=E(\mathbb Q)/E(\mathbb Q)_{\mathrm{tors}}$. The rank calculation above guarantees finite index. Restrict first to the subgroup with nonsingular reduction at all finite places and in the identity component at the real place, and use $M_0$ for its image in $M$ and $L_0=L\cap M_0$. The index of $M_0$ divides $m=2\prod_p c_p$, where $c_p$ is the size of the component group.

In PARI's height convention $\hat h(P)=\lim_n 4^{-n}h(s(2^nP))$. On the subgroup just described, every non-torsion point has $\hat h(P)>20$. In the Tate local height formula the finite-place terms contribute at least $\tfrac16\log|\Delta|$ for a minimal integral model. The real identity component has $|u|=1$. Its product terms give the lower bound
$$\frac16\log|\Delta|-\frac16\log q_\infty-2\log2-\frac{4q_\infty}{1-q_\infty}.$$
Here $q_\infty=\exp(-2\pi\omega_{\rm im}/\omega_{\rm re})$. The three minimal discriminants exceed $4\cdot10^{57}$, and the exact root brackets of the three real cubics give complementary elliptic modulus $k'>1/36$. The arithmetic-geometric mean formula then gives $\omega_{\rm im}/\omega_{\rm re}\ge\sqrt{37/432}$, hence $q_\infty<1/6$ and the claimed lower bound. See [Silverman, *Computing Heights on Elliptic Curves*](https://cr.yp.to/bib/1997/silverman.pdf) for the local formulas.

By the rank-four Hermite bound $\gamma_4=\sqrt2$, the covolume of $M_0$ in the height pairing is at least $(20/\gamma_4)^2$. Therefore
$$[M_0:L_0]\le m\sqrt{\det S}\,\gamma_4^2/20^2,$$
where $S$ is the height-pairing matrix on the four $P_i$. Away from divisors of $m$, every prime dividing $[M:L]$ divides $[M_0:L_0]$. The replay verifies that all prime factors of $m$ are in the checked ranges and that the right side is less than $21510,8300,6500$ on the respective branches. PARI `ellsaturation` returns the same generators up to each cutoff, so $[M:L]=1$ in all three cases. This calculation uses PARI's height and saturation routines.

Now any feasible table has $|k_i|\ge25$ for some $i$. By Cauchy–Schwarz, $k_i^2\le(S^{-1})_{ii}\hat h(P)$. The lower bounds used below for $\hat h(P)$ are $4199,4689,3377$.

## Passing from the height to denominators

On the model in the replay, the elliptic abscissa is $s=2(w+q(x))$, where $w=(1-x^2)y-(B-Cx)$ and $q(x)=x^2+a_a x+b_b$. Positivity of the anchor Gram matrix gives $|w|\le1$ and $|x|<1$, hence $|s|\le U=2(2+|a_a|+|b_b|)$.

After clearing denominators in the duplication formula, take $C_{\rm dup}$ as the larger sum of absolute coefficients of the two degree-four homogeneous polynomials. Iteration of $h(s(2P))\le 4h(s(P))+\log C_{\rm dup}$ gives
$$\hat h(P)\le h(s)+\tfrac13\log C_{\rm dup}.$$
For $z=x$ use $s^2-4q(x)s-4(\ell x+m')=0$, with $\ell,m'$ from the elliptic coordinate change. For $z=y$ eliminate $x$ from $F=0$ and the expression for $s$. The replay recovers an equation $A(z)s^2+B_0(z)s+C_0(z)=0$ after discarding the factor $(y-1)^2$, which cannot vanish on a feasible anchor. The coefficients have degree at most two and no common root. For $z=x$ the same property follows by the same check.

Clear denominators of the coefficients. Since the rational-root denominator of $s$ divides the leading nonzero coefficient after specializing at $z$, it is bounded by $M_z v_z^2$, where $M_z=\max(\|A\|_1,\|B_0\|_1)$ and $|z|<1$. If $A(z)=0$ use $B_0(z)$. If both vanish, there is no finite solution. Thus
$$2\log v_z\ge \hat h(P)-\tfrac13\log C_{\rm dup}-\log(UM_z).$$
For the final integer exponents the replay checks the margin with rational inequalities, using truncated exponential sums as lower bounds. The displayed decimal logarithms are diagnostics.

## Replay

From the repository root, with Python 3, a C++17 compiler available as `c++`, and PARI/GP:

```sh
python3 -B experiments/quantum-geometry/appendix-j-tight-frames/four-cycle-coefficient-box.py
```

Pass a path to `gp` as the first argument to use a specific installation. The replay invokes [the denominator calculation](four-cycle-denominator-bounds.gp) using the same inputs as the box and saturation checks. It prints the three surviving anchors, the saturation cutoffs and the six certified integer exponents, then a PASS line. The original certificate was posted with [the coefficient-box calculation](https://github.com/the-omega-institute/trureturing-books/issues/7798#issuecomment-7436909925) using PARI/GP 2.15.2. This archive was replayed with PARI/GP 2.17.3.
