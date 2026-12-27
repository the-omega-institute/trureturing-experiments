# Index one, a coefficient box and denominator bounds on the original four-cycle branches

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`: the paragraph on the generator lattice, the coefficient box and the denominators of the missing edges, and the last sentence of the statement. On each of the three branches $(j,r)=(2,1),(3,1),(4,1)$ with the original signs it proves the following.

1. $E(\mathbf Q)_{\rm tors}=\{O,T\}$, and $T,P_1,\dots,P_4$ are independent modulo $2E(\mathbf Q)$. If the rank of $E(\mathbf Q)$ is at most four, then $P_1,\dots,P_4$ generate $E(\mathbf Q)/E(\mathbf Q)_{\rm tors}$, so every rational point is $\varepsilon T+\sum k_iP_i$ with $\varepsilon\in\{0,1\}$ and unique integers $k_i$.
2. Among these points with $|k_i|\le24$, only the original anchor gives a feasible anchor in the anchor and determinant classes of a complete rational table. Its direction curve has no rational point ([direction-quartic-reciprocity.md](direction-quartic-reciprocity.md)).
3. Hence the anchor $P$ of a complete rational table has $\hat h(P)>4199,\,4689,\,3377$ for $j=2,3,4$.
4. The reduced denominators $v_x,v_y$ of the missing entries $x=G_{1j}$ and $y=G_{kl}$ satisfy

| branch | $\hat h(P)>$ | $v_x>$ | $v_y>$ |
|---|---:|---:|---:|
| $(2,1)$ | $4199$ | $10^{891}$ | $10^{890}$ |
| $(3,1)$ | $4689$ | $10^{1000}$ | $10^{999}$ |
| $(4,1)$ | $3377$ | $10^{714}$ | $10^{713}$ |

The upper bound four for the rank is a machine two-descent (Section 2). Items 1 to 4 all use it. Nothing here decides whether an anchor beyond these bounds has a rational completion.

## 1. Setting

Notation is that of Section 1 of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md) and Section 1 of [four-cycle-local-completions.md](four-cycle-local-completions.md), for each of the three branches. The missing entries are $x=G_{1j}$ and $y=G_{kl}$ with $\{k,l\}=\{1,2,3,4\}\setminus\{1,j\}$, $F(x,y)=0$ is the rank condition, $g$ the residual determinant and $D_1,D_2$ the principal minors along the missing edge $1j$. With $w=(1-x^2)y-B+Cx$ and $D_1D_2=q^2+Lx+M$, $q=x^2+ax+b'$,
$$t=2(w+q),\qquad u=2tx+at+L$$
maps $F=0$ birationally onto $E:u^2=f(t)=t^3+(a^2-4b')t^2+(2aL-4M)t+L^2$. The inverse is
$$x=\frac{u-at-L}{2t},\qquad y=\frac{t/2-q(x)+B-Cx}{1-x^2}.$$
The program checks $w^2-D_1D_2=-(1-x^2)F$ and that $(t,u)$ lies on $E$. $T=(t_0,0)$ is the rational point of order two. The program lists $T,P_1,\dots,P_4$ on each branch; on $(2,1)$ they are the points of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md).

**Classes.** A complete rational table gives a rational point of $E$ whose anchor has $D_1\in219\,\mathbf Q^{\times2}$ and $g\in d\,\mathbf Q^{\times2}$, where $(219,d)$ is one of the pairs for which the genus-nine cover is locally soluble everywhere (Setting and Section 5 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md)). These are the $48$ classes with $73\mid d$ on $(2,1)$, and $d=219$ and one more class on each of $(3,1)$ and $(4,1)$. All are positive and squarefree. The anchor of a table is *feasible*: its Gram matrix is that of four real unit vectors, so $|x|,|y|\le1$ and $0\le D_1,D_2\le1$ by Hadamard's inequality.

## 2. The minimal model, torsion and rank

Let $E_{\min}$ be the minimal model computed by `ellminimalmodel`. The program checks that it is integral with positive discriminant $\Delta$, and that it is minimal at each $p\mid\Delta$ because $v_p(\Delta)<12$ or $v_p(c_4)<4$.

**Torsion.** For a prime $p\ge3$ of good reduction, $E(\mathbf Q)_{\rm tors}$ injects into $E(\mathbf F_p)$ (Silverman, *The Arithmetic of Elliptic Curves*, VII.3). The gcd of $\#E(\mathbf F_p)$ over the good primes $3\le p\le200$ is $2$, so $E(\mathbf Q)_{\rm tors}=\{O,T\}$.

**Rank.** PARI/GP `ellrank` returns $r_2=4$ on all three branches (the full outputs are $[2,4,2]$, $[4,4,2]$, $[0,4,2]$). As explained in Section 4 of [four-cycle-real-components.md](four-cycle-real-components.md), $r_2$ is an upper bound for the rank computed from the $2$-Selmer group and the rank of the Cassels–Tate pairing; this bound is the machine computation on which everything below depends. Section 4 shows that $T,P_1,\dots,P_4$ are independent modulo $2E(\mathbf Q)$, so the rank is exactly four.

**Component groups.** For $p\mid\Delta$ with $p\nmid c_4$ the reduction is multiplicative of type $I_n$ with $n=v_p(\Delta)$, and the Tamagawa number is $n$ or at most $2$. For additive reduction it is at most $4$ (Silverman, *Advanced Topics in the Arithmetic of Elliptic Curves*, IV.9, Table 4.1). Put
$$m=2\prod_{p\mid\Delta,\ p\nmid c_4}v_p(\Delta)\prod_{p\mid\Delta,\ p\mid c_4}4 .$$
It is $86016$, $13824$, $61440$ for $j=2,3,4$. Let $E_0(\mathbf Q)$ be the subgroup of points with nonsingular reduction at every prime that lie on the identity component of $E(\mathbf R)$; $E(\mathbf R)$ has two components since $\Delta>0$. Then $E(\mathbf Q)/E_0(\mathbf Q)$ embeds in $E(\mathbf R)/E^0(\mathbf R)\times\prod_pE(\mathbf Q_p)/E_{\rm ns}(\mathbf Q_p)$, so its order is at most $m$. Each prime factor of that order is $2$ or divides a Tamagawa number, so it is at most $14$.

## 3. A lower bound for the canonical height on $E_0(\mathbf Q)$

Heights use the normalization of PARI/GP `ellheight`, $\hat h(P)=\lim4^{-n}h(x(2^nP))$ with $h(r)=\log\max(|\text{numerator}|,|\text{denominator}|)$, which is twice that of Silverman. Here $x$ is the abscissa of any Weierstrass model, since a change of model changes $h(x)$ by a bounded amount.

**Lemma 1.** For every $P\ne O$ in $E_0(\mathbf Q)$,
$$\hat h(P)\ \ge\ \tfrac16\log\Delta-\tfrac16\log|q|-2\log2-\frac{4|q|}{1-|q|},$$
where $q=e^{2\pi i\tau}$ for the period ratio $\tau$ with $\operatorname{Im}\tau>0$.

*Proof.* Decompose $\tfrac12\hat h$ into Néron local heights $\lambda_v$ (Silverman, *Advanced Topics*, Chapter VI). At a prime $p$ where $P$ has nonsingular reduction on the minimal model, $\lambda_p(P)=\tfrac12\max(0,\log|x(P)|_p)+\tfrac1{12}v_p(\Delta)\log p\ge\tfrac1{12}v_p(\Delta)\log p$. Summing gives at least $\tfrac1{12}\log\Delta$. At the real place Tate's series gives, for $u=e^{2\pi iz}$ with $z$ the elliptic logarithm in the lattice $\mathbf Z\tau+\mathbf Z$,
$$\lambda_\infty(P)=-\tfrac12B_2\!\left(\frac{\log|u|}{\log|q|}\right)\log|q|-\log|1-u|-\sum_{n\ge1}\log\bigl|(1-q^nu)(1-q^nu^{-1})\bigr|,\qquad B_2(s)=s^2-s+\tfrac16 .$$
On the identity component $|u|=1$, so the first term is $-\tfrac1{12}\log|q|$. Also $|1-u|\le2$ and $|1-q^nu^{\pm1}|\le1+|q|^n$, and $\log(1+r)\le r$, so $\lambda_\infty(P)\ge-\tfrac1{12}\log|q|-\log2-\frac{2|q|}{1-|q|}$. Doubling gives the claim. $\square$

**Bounding $q$.** Let $e_1>e_2>e_3$ be the roots of $4X^3+b_2X^2+2b_4X+b_6$, with the invariants $b_i$ of $E_{\min}$, and $k'=\sqrt{(e_1-e_2)/(e_1-e_3)}$, $k=\sqrt{1-k'^2}$. The periods are $\pi/\operatorname{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})$ and $\pi i/\operatorname{AGM}(\sqrt{e_1-e_3},\sqrt{e_2-e_3})$ (Cohen, *A Course in Computational Algebraic Number Theory*, Algorithm 7.4.7), so
$$\operatorname{Im}\tau=\frac{\operatorname{AGM}(1,k')}{\operatorname{AGM}(1,k)}\ \ge\ \operatorname{AGM}\!\Bigl(\frac{1+k'}2,\sqrt{k'}\Bigr)\ \ge\ \sqrt{\frac{(1+k')\sqrt{k'}}2},$$
using $\operatorname{AGM}(1,k)\le1$ and $\operatorname{AGM}(a,b)\ge\sqrt{ab}$. The program brackets the three roots in disjoint rational intervals of length $2^{-40}$ by exact sign changes (the root at $T$ is an exact integer), which gives a rational lower bound for $k'^2$. The resulting bounds are

| branch | $k'>$ | $\lvert q\rvert<$ | bound of Lemma 1 |
|---|---:|---:|---:|
| $(2,1)$ | $0.0283$ | $0.1576$ | $21.258$ |
| $(3,1)$ | $0.1526$ | $0.0508$ | $21.206$ |
| $(4,1)$ | $0.1263$ | $0.0602$ | $21.037$ |

The last column evaluates $\log$, $\exp$ and $\pi$ in floating point at $60$ digits; the program requires it to exceed $20.5$. So every $P\ne O$ in $E_0(\mathbf Q)$ has $\hat h(P)>20$. In particular $T\notin E_0(\mathbf Q)$ and $E_0(\mathbf Q)$ is torsion-free.

## 4. Index one

Let $M=E(\mathbf Q)/E(\mathbf Q)_{\rm tors}$, a lattice of rank four for the height form, $L$ the sublattice spanned by $P_1,\dots,P_4$, $M_0\cong E_0(\mathbf Q)$ the image of $E_0(\mathbf Q)$ and $L_0=L\cap M_0$. The height pairing matrix $S=(\langle P_i,P_j\rangle)$ is computed by `ellheightmatrix` at $60$ digits; its determinant $\operatorname{Reg}(L)$ is $8256.0017$, $12467.055$, $5794.861$, and the program uses its ceiling $R$.

**Lemma 2.** Every prime dividing $[M:L]$ is at most $m\sqrt R\,\gamma_4^2/20^2$, where $\gamma_4^4=4$ is the Hermite constant of rank four.

*Proof.* $[L:L_0]$ and $[M:M_0]$ divide the order of $E(\mathbf Q)/E_0(\mathbf Q)$, which is at most $m$. By Section 3 the minimum of $\hat h$ on $M_0\setminus0$ exceeds $20$, so $\operatorname{Reg}(M_0)\ge20^4/\gamma_4^4$ by Hermite's inequality. Hence
$$[M_0:L_0]^2=\frac{\operatorname{Reg}(L_0)}{\operatorname{Reg}(M_0)}=\frac{[L:L_0]^2\operatorname{Reg}(L)}{\operatorname{Reg}(M_0)}\le\frac{m^2R\,\gamma_4^4}{20^4}.$$
Since $[M:L][L:L_0]=[M:M_0][M_0:L_0]$, a prime $\ell$ dividing $[M:L]$ either divides the order of $E(\mathbf Q)/E_0(\mathbf Q)$, so $\ell\le14$, or divides $[M_0:L_0]$. $\square$

The bound is $39080$, $7717$, $23385$. It remains to show that $L$ is $\ell$-saturated in $M$ for every prime $\ell$ up to it. If $\ell\mid[M:L]$, some $Q\in E(\mathbf Q)$ and integers $a_i$, not all divisible by $\ell$, give $\ell Q=\sum a_iP_i+\varepsilon T$. For odd $\ell$, $\varepsilon T=\ell\cdot\varepsilon T$, so $\sum a_iP_i\in\ell E(\mathbf Q)$. For $\ell=2$, $\sum a_iP_i+\varepsilon T\in2E(\mathbf Q)$. Any homomorphism $\varphi:E(\mathbf Q)\to\mathbf Z/\ell$ that kills $\ell E(\mathbf Q)$ then kills that sum. The program finds, for each $\ell$, such homomorphisms whose values on $P_1,\dots,P_4$ (and $T$ for $\ell=2$) have full rank $4$ (resp. $5$) over $\mathbf F_\ell$, which excludes every such relation.

- *$\ell=2$.* At an odd good prime $p$, let $f_i$ run over the monic irreducible factors modulo $p$ of $f_{\min}=X^3+\tfrac{b_2}4X^2+\tfrac{b_4}2X+\tfrac{b_6}4$ (invariants of $E_{\min}$). The map $X\mapsto\bigl(\chi_p(f_i(x(X)))\bigr)_i$, with $\chi_p$ the quadratic character and the usual correction at points of order two (the coordinate at the vanishing factor is the product of the others), is the Kummer map $E(\mathbf F_p)/2E(\mathbf F_p)\to(\mathbf F_p[X]/f_{\min})^\times/{\rm squares}$ written through norms. Its coordinates kill $2E(\mathbf F_p)$, hence $2E(\mathbf Q)$ after reduction. Small primes give rank five. This also shows that $T,P_1,\dots,P_4$ are independent modulo $2E(\mathbf Q)$.
- *Odd $\ell$.* At a good prime $p$ with $\ell\,\|\,n=\#E(\mathbf F_p)$, the map $X\mapsto(n/\ell)\bar X$ lands in the cyclic group $E(\mathbf F_p)[\ell]$. Taking discrete logarithms to a nonzero image gives $\varphi$, and the program checks each logarithm by multiplication. $\#E(\mathbf F_p)$ is computed by `ellcard`.

The program used $16452$, $3913$, $10420$ such reductions, at primes up to $8016991$, $970877$, $4072039$. So $[M:L]=1$.

## 5. The coefficient box

Consider the $2\cdot49^4$ points $\varepsilon T+\sum k_iP_i$ with $\varepsilon\in\{0,1\}$ and $|k_i|\le24$.

**Local test.** Let $p$ be a prime with $11\le p\le850$, coprime to the denominators of $E,F,g,D_1$ and the cross entries, with $E$ of good reduction and $E(\mathbf F_p)$ cyclic. Let $P$ be a rational point whose anchor lies in the classes $(219,d)$, and suppose $\bar P$ has $t\ne0$ and $x(\bar P)^2\ne1$. Then $x,y$ are $p$-integral and reduce to $x(\bar P),y(\bar P)$. Since $D_1=219s^2$ with $s$ $p$-integral, $219D_1(x(\bar P))$ is a square in $\mathbf F_p$, possibly zero. Since $g=dz^2$ with $d$ squarefree, either $p\nmid d$ and $d\,g(\bar P)$ is a square, possibly zero, or $p\mid d$ and $g(\bar P)=0$. At every point of $E(\mathbf F_p)$ the program records the set of $d$ allowed by these conditions. It records all $d$ at $O$, where $t=0$ and where $x^2=1$. With $E(\mathbf F_p)$ cyclic, a coefficient vector reduces to a known multiple of a generator, and it survives only if one $d$ is allowed at every prime.

The test uses $60$, $65$, $63$ primes. On each branch exactly eight vectors survive:

| branch | survivors $(\varepsilon,k_1,k_2,k_3,k_4)$ |
|---|---|
| $(2,1)$ | $(0,1,-1,-1,-1)$; $(0,0,0,0,0)$, $(0,0,0,-1,-1)$; $(0,0,-1,-1,-1)$, $(0,0,0,-1,0)$, $(0,0,0,0,-1)$, $(0,0,1,0,0)$; $(0,0,0,1,1)$ |
| $(3,1)$ | $(0,0,0,-1,0)$; $(0,0,0,0,0)$, $(0,-1,0,-1,0)$; $(0,-1,-1,-1,0)$, $(0,-1,0,0,-1)$, $(0,0,0,-1,1)$, $(0,0,1,0,0)$; $(0,1,0,1,0)$ |
| $(4,1)$ | $(1,1,0,1,0)$; $(0,0,0,0,0)$, $(0,1,0,1,-1)$; $(1,0,-1,0,0)$, $(1,0,0,1,0)$, $(1,1,0,0,-1)$, $(1,1,1,1,-1)$; $(0,-1,0,-1,1)$ |

In each row the first vector is the original anchor $(x,y)=(G_{1j},G_{kl})$, with $D_1$ and $g$ both in the class $219$. The next two are $O$ and $(0,-L)$, where $x=\infty$. The next four have $x=\pm1$. The last is $(0,L)$, where the map has the removable value $x=-M/L$; there $|x|>1$ and $D_1(x)$ is in the class $-1$. Only the original anchor is feasible. Its direction curve has no rational point, so a complete rational table has $\max|k_i|\ge25$.

## 6. A height bound

For $P=\varepsilon T+\sum k_iP_i$, $\hat h(P)=k^{\mathsf T}Sk$, and by the Cauchy–Schwarz inequality for $S$, $k_i^2\le(S^{-1})_{ii}\,k^{\mathsf T}Sk$. With some $|k_i|\ge25$,
$$\hat h(P)\ \ge\ \frac{625}{\max_i(S^{-1})_{ii}}=4199.46,\ 4689.84,\ 3377.69 .$$
These are computed from $S$ at $60$ digits; the program requires them to exceed $4199.1$, $4689.1$, $3377.1$.

## 7. Denominators of the missing entries

**Duplication.** On $E$, $t(2P)=\Phi(t)/\Psi(t)$ with $\Phi=t^4-b_4t^2-2b_6t-b_8$ and $\Psi=4t^3+b_2t^2+2b_4t+b_6$, now with the invariants $b_i$ of $E$ (Silverman, *The Arithmetic of Elliptic Curves*, III.2.3); the program checks this on the generators. Let $d_0$ clear the denominators of $\Phi,\Psi$ and $c=d_0\max(\|\Phi\|_1,\|\Psi\|_1)$, where $\|\cdot\|_1$ is the sum of the absolute values of the coefficients. For $t=n/m$ in lowest terms, $d_0m^4\Phi(t)$ and $d_0m^4\Psi(t)$ are integers of absolute value at most $c\max(|n|,m)^4$, so $h(t(2P))\le4h(t(P))+\log c$. Iterating,
$$\hat h(P)\ \le\ h(t(P))+\tfrac13\log c .$$

**Size of $t$.** At a feasible anchor $w^2=D_1D_2\le1$ and $|x|\le1$, so $|t|=2|w+q(x)|\le U=2(2+|a|+|b'|)$.

**Relations.** On $F=0$,
$$t^2-4q(x)\,t-4(Lx+M)=0,$$
because the left side is $4(w^2-D_1D_2)=-4(1-x^2)F$ after $t=2(w+q)$; the program checks this. For $y$, the resultant $\operatorname{Res}_x\bigl(F,\ t-2((1-x^2)y-B+Cx+q(x))\bigr)$ factors as $(y-1)^2$ times a polynomial of bidegree $(2,2)$ in $(y,t)$. At a feasible anchor $y\ne1$, since $y=1$ would make the unit vectors $k,l$ equal while $G_{1k}\ne G_{1l}$. So the second factor vanishes at the anchor.

**Lemma 3.** Let $A(z)t^2+B_0(z)t+C_0(z)=0$ with $A,B_0,C_0\in\mathbf Z[z]$ of degree at most two and no common root, and let $z=a/v$ in lowest terms with $|z|\le1$. Then the denominator of $t$ is at most $\max(\|A\|_1,\|B_0\|_1)\,v^2$.

*Proof.* Put $\tilde A=v^2A(a/v)$, and similarly $\tilde B,\tilde C$; these are integers. With $t=n/m$ in lowest terms, $\tilde An^2+\tilde Bnm+\tilde Cm^2=0$. If $\tilde A\ne0$, then $m\mid\tilde A$ and $|\tilde A|\le\|A\|_1v^2$ because $|a|\le v$. If $\tilde A=0$, then $\tilde B\ne0$, since otherwise $\tilde C=0$ and $a/v$ would be a common root; then $m\mid\tilde B$. $\square$

The program scales each relation to integer coefficients, checks that the three coefficients have no common factor in $z$, and computes $M_z=\max(\|A\|_1,\|B_0\|_1)$. With $|t|\le U$, $h(t)\le\log(Um)\le\log(UM_zv_z^2)$, so
$$2\log v_z\ \ge\ \hat h(P)-\tfrac13\log c-\log(UM_z).$$
With $\hat h(P)>4199,4689,3377$ this gives

| branch | $\tfrac13\log c$ | $\log U$ | $\log_{10}v_x\ge$ | $\log_{10}v_y\ge$ |
|---|---:|---:|---:|---:|
| $(2,1)$ | $37.82$ | $1.83$ | $891.45$ | $890.37$ |
| $(3,1)$ | $32.97$ | $1.71$ | $1000.41$ | $999.34$ |
| $(4,1)$ | $34.83$ | $1.75$ | $714.48$ | $713.43$ |

## 8. What the argument rests on

- The upper bound four for the rank is the machine two-descent of PARI/GP `ellrank` (Section 2). Index one, the coefficient box and every bound after it use it.
- The height pairings are computed numerically by `ellheightmatrix` at $60$ digits. They enter through the ceiling of the regulator (margin above $0.1$) and the bounds of Section 6 (margin above $0.4$).
- Section 3 uses the published local-height formulas and the AGM period formula, with exact root brackets and a floating-point evaluation whose margin over $20$ exceeds $1$.
- Point counts are computed by `ellcard`; discrete logarithms are checked by multiplication.

Neither `ellsaturation` nor `elltors` is used.

## Program

PARI/GP 2.15.4, run from this directory, since the program reads the class lists from [four-cycle-determinant-covers.gp](four-cycle-determinant-covers.gp):

```sh
gp -q original-branch-height-bounds.gp
```

It prints two lines per branch with the quantities above and ends with `PASS 32187 checks`. It exits with a nonzero status on a failed check. It runs in about two minutes on one core.
