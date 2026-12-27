# The fifteen leaf circles: residues of the first cone and local fibres

Supports Appendix J.3.2 of the quantum-geometry book:

- the proof of `prop-seven-slot-leaf-norm`: the residues of the first cone, the Galois group $S_4$ of $c$, the unique twist $d_*$ and its local obstruction at $43,23,23,5$ and $181,19,241$ (Sections 1 and 2);
- the proof of `prop-seven-slot-leaf-local-primes`: the residues at $f$ and $c$, the fibres at the roots of $z$ and elsewhere, which give $\Delta_1=1$ and $\Delta_3=3/2$ (Section 3), and the criterion at almost every prime (Section 4).

## Setting

The fifteen leaf circles and their coordinates are defined in [leaf_circles.py](leaf_circles.py). On each circle the leaf is $v(t)=du+((1-kt^2)e+2th)/z$ with $z=1+kt^2$, $k>0$, the residual is $D=D_0-vv^{\mathsf T}$, and $Q$ is the metric. Put
$$H=D^{-1},\quad K=Q-H,\quad G=\det(DQ),\quad U=\det(DQ-I),\quad T=DQ-I .$$
Then $z^2G$ and $z^2U$ are polynomials of degree four, with primitive integer parts $f$ and $c$. Let $A$ be the frame operator of the three fixed anchors, so $D_0Q=\tfrac73I-A$, and
$$d_*=-\det Q\,\det(\tfrac43I-A),\qquad e_*=\det Q\,\det(\tfrac73I-A).$$
The *first cone* is the conic $\ell^{\mathsf T}K\ell=0$ over $\mathbb Q(t)$; the *direction curve* is
$$W:\quad \ell^{\mathsf T}K\ell=0,\qquad h^2=-\ell^{\mathsf T}H\operatorname{adj}(K)H\ell\qquad([\ell:h]\in\mathbb P^3).$$
Its rational points over a field $F\supseteq\mathbb Q(t)$, away from the finitely many points with $\ell^{\mathsf T}H\ell=0$, are the ordered triples of completing lines over $F$ (see [fixed-anchor-table-count.md](fixed-anchor-table-count.md), Lemma 2). Since $\operatorname{tr}(DQ)=\tfrac73\cdot3-4=3$, $T$ has trace zero.

## 1. The Brauer class of the first cone

The book proves, by two Schur complements of one quaternary form, that
$$[C(K)]=B_0+\bigl(G/d_*,\ U/e_*\bigr),\qquad B_0=[C(Q-D_0^{-1})]\in\operatorname{Br}(\mathbb Q)[2]. \tag{1}$$

**Lemma 1.** On each of the fifteen circles the class (1) has nonzero residue at exactly two closed points of $\mathbf P^1_{\mathbb Q}$: at $c$, with residue the class of $G/d_*$ in $\mathbb Q[t]/(c)$, and at $f$, with residue the class of $U/e_*$ in $\mathbb Q[t]/(f)$. These residues are non-squares.

*Proof.* $B_0$ is constant. $G$ has divisor $(f)-2(z)$ on $\mathbb A^1$ and $U$ has divisor $(c)-2(z)$; both have degree four over $z^2$, so neither has a zero or pole at $t=\infty$. The program checks that $f,c$ are irreducible and that $f,c,z$ are pairwise coprime. The tame symbol of $(a,b)$ at a closed point with valuations $v,w$ is $(-1)^{vw}a^w/b^v$. At $c$ it is $G/d_*$, at $f$ it is $1/(U/e_*)$, the same class, and at the roots of $z$ both valuations are $-2$, so the residue is a square. The program finds for each circle a prime $p$ and a simple root $r$ of $c$ modulo $p$ at which $G/d_*$ is a quadratic non-residue, and the same for $U/e_*$ at a root of $f$; so neither residue is a square in the residue field. $\square$

As an independent check of (1) the program also computes the class of the first cone directly as $(-m,-k_1\det K/m)$, with $k_1=K_{11}$ and $m$ the leading $2\times2$ minor of $K$, and compares its tame residues at $c$ and $f$ with those of the symbol at every simple root modulo every good prime below $300$.

## 2. The twist $d_*$ (`prop-seven-slot-leaf-norm`)

**Lemma 2.** The polynomial $c$ has Galois group $S_4$ on all fifteen circles. Hence the field $k=\mathbb Q[t]/(c)$ has no quadratic subfield.

*Proof.* The program checks that the resolvent cubic of $c$ is irreducible and that the discriminant of $c$ is not a square. A quadratic subfield of $k$ would correspond to a subgroup of $S_4$ strictly between a point stabilizer $S_3$ and $S_4$, and $S_3$ is maximal in $S_4$. $\square$

**Proposition 3.** Let $d\in\mathbb Q^\times$ and let $E_d$ be the smooth projective curve $w^2=G/d$. The pullback of (1) to $\mathbb Q(E_d)$ has no residue at any closed point of $E_d$ exactly when $d/d_*$ is a rational square.

*Proof.* $E_d\to\mathbf P^1$ is branched exactly at the roots of $f$, where $G/d$ has odd valuation. Above a root of $f$ the valuation of $G/d_*$ doubles, so the residue is a square; above the roots of $z$ and above $\infty$ nothing changes. Above $c$ the map is unramified, and the residue field of a point above $c$ is $k$ or $k(\sqrt{G/d})$. The class of $G/d_*$, a non-square in $k$ by Lemma 1, becomes a square there exactly when $G/d_*\in k^{\times2}\cup(G/d)k^{\times2}$, i.e. when $d/d_*\in k^{\times2}$. As $k$ has no quadratic subfield (Lemma 2), $d/d_*\in k^{\times2}\cap\mathbb Q^\times=\mathbb Q^{\times2}$. $\square$

**Proposition 4.** $E_{d_*}(\mathbb Q_p)=\varnothing$ for the original circles with leaf $1,2,3,4$ and $p=43,23,23,5$, and for the reversed circles $(1,2),(3,4),(4,3)$ and $p=181,19,241$.

*Proof.* Write $G/d_*$ as $s_0f$ times a square, with $s_0$ a squarefree integer. A point of $E_{d_*}$ over $\mathbb Q_p$ lies above $t=a/b$ with $(a,b)$ primitive; either $b$ is a unit ($t\in\mathbb Z_p$) or $a$ is a unit and $b/a\in p\mathbb Z_p$, and the point exists exactly when the binary quartic $s_0f(a,b)$ is a square in $\mathbb Q_p$ (zero included). The program runs over residue classes in both charts: it divides out the $p$-content of the polynomial, accepts a class whose value is a unit when the accumulated valuation is odd or the unit is a non-residue, refines a class whose value vanishes modulo $p$, and stops with an error if it meets a square. The search terminates in all fifteen cases at precision at most $p^6$, so there is no point. $\square$

| circles | squarefree class of $d_*$ | $p$ |
| --- | ---: | ---: |
| original, leaf 1 | $865285$ | $43$ |
| original, leaf 2 | $54556989$ | $23$ |
| original, leaf 3 | $-6148033$ | $23$ |
| original, leaf 4 | $185230355$ | $5$ |
| reversed $(1,2)$ | $6275206166368181$ | $181$ |
| reversed $(3,4)$ | $-1171228839425673$ | $19$ |
| reversed $(4,3)$ | $1801729668176907$ | $241$ |

## 3. Local contributions (`prop-seven-slot-leaf-local-primes`)

For a fibration over $\mathbf P^1_{\mathbb Q}$ with smooth projective total space and geometrically integral generic fibre, Loughran and Sofos (Theorem 1.2, [doi:10.1007/s00029-021-00645-2](https://doi.org/10.1007/s00029-021-00645-2)) attach to each closed point $P$ the proportion $\delta_P$ of elements of a finite Galois group acting on the geometric components of the fibre over $P$ that fix at least one component of multiplicity one, and prove the normal law with $\Delta=\sum_P(1-\delta_P)$. We apply it to smooth projective models of the first cone and of $W$. Two facts about such models are used repeatedly.

- (M1) If a fibre of some flat proper model is reduced at the generic point of a component, the total space is regular there (its local ring is a discrete valuation ring with uniformizer $\pi$), so the component keeps multiplicity one in every resolution.
- (M2) A component of multiplicity $e$ of a fibre of a smooth model contains a point where the total space is regular and the fibre has local equation $\pi=\text{unit}\cdot x^e$; by Hensel's lemma the generic fibre then has a point over a totally ramified extension of degree $e$ of the strict henselization at $P$.

**Lemma 5 (odd valuation).** Let $O$ be a discrete valuation ring with residue characteristic not $2$ and fraction field $F$. Let $Q$ be an integral unimodular symmetric matrix and $D$ an integral symmetric matrix, invertible over $F$, whose reduction has rank two, and assume that the reduction of $DQ$ has three distinct eigenvalues in an algebraic closure. If $v(\det D)$ is odd, there are no three projective lines over $F$ that are pairwise $H$-orthogonal and $K$-null, $H=D^{-1}$, $K=Q-H$.

*Proof.* An integral congruence ($D\mapsto P^{-1}DP^{-\mathsf T}$, $Q\mapsto P^{\mathsf T}QP$, which preserves the similarity class of $DQ$) gives $D=\operatorname{diag}(D_2,d)$ with $D_2$ unimodular and $v(d)=2m+1>0$. Take primitive integral representatives $\ell=(u,z)$, $u\in O^2$. Then $Q(\ell)=H(\ell)=u^{\mathsf T}D_2^{-1}u+z^2/d$ is integral, so $v(z)\ge m+1$; hence $\bar z=0$, $\bar u\ne0$, and $z_iz_j/d\equiv0$. With $H_2=D_2^{-1}$ and $Q_2$ the upper left block of $Q$, the three vectors $\bar u_i$ satisfy $\bar Q_2(\bar u_i)=\bar H_2(\bar u_i)$ and are pairwise $\bar H_2$-orthogonal. Modulo the maximal ideal $DQ$ is block upper triangular with diagonal blocks $\bar D_2\bar Q_2$ and $0$, so $\bar D_2\bar Q_2$ has two distinct nonzero eigenvalues; it is self-adjoint for $\bar H_2$, so its eigenlines are $\bar H_2$-orthogonal and, as $\bar H_2$ is nondegenerate, anisotropic. If $\bar H_2(\bar u_i)=0$, then also $\bar Q_2(\bar u_i)=0$; the covectors $\bar H_2\bar u_i$ and $\bar Q_2\bar u_i$ both vanish on $\bar u_i$, so they are proportional and $\bar u_i$ is an isotropic eigenvector, which is impossible. So three pairwise orthogonal anisotropic vectors would lie in a nondegenerate plane, a contradiction. $\square$

The program checks the hypotheses at the roots of $f$: $D$ is regular there (as $z\nmid f$), has rank two (some $2\times2$ minor of $z^2D$ is prime to $f$), and the discriminant of the characteristic polynomial of $DQ$ is prime to $f$. At $P=(f)$, $v_P(\det D)=1$, and the same holds for every totally ramified extension of odd degree of the strict henselization. With (M2) this gives:

**At $f$.** Every component of the fibre of $W$ over a root of $f$ has even multiplicity: $\delta_f(W)=0$, contribution $1$.

**The first cone.** By Lemma 1 the class (1) has nonzero residue at $f$ and $c$ only. Over a point with trivial residue a standard conic bundle model has a smooth conic or a pair of lines defined over the residue field, so $\delta=1$; over $f$ and $c$ the fibre is a pair of lines exchanged by the quadratic extension given by the residue, so $\delta=1/2$. Hence $\Delta_1=1/2+1/2=1$.

**At $c$.** Here $H$ is regular and invertible, $K$ has rank two and its kernel line is not $H$-isotropic (both checked). Taking the kernel as last basis vector and its $H$-orthogonal complement, $K\equiv K_2\oplus0$ and $H\equiv H_2\oplus u_0$ with $u_0\ne0$, so $H\operatorname{adj}(K)H\equiv\operatorname{diag}(0,0,u_0^2\det K_2)$ and the fibre of $W$ is
$$K_2(\ell_1,\ell_2)=0,\qquad h^2=\alpha^2\ell_3^2,\qquad \alpha^2=-u_0^2\det K_2 .$$
Over $k'=k(\sqrt{-\det K_2})$, where $k=\mathbb Q[t]/(c)$, write $K_2=L_1L_2$. The fibre is the union of the four lines $\{L_i=0,\ h=\pm\alpha\ell_3\}$, each reduced, forming a cycle: $(L_1,+)$ meets $(L_2,+)$ at $(e_3,\alpha)$, $(L_2,+)$ meets $(L_2,-)$ at $(w_2,0)$, $(L_2,-)$ meets $(L_1,-)$ at $(e_3,-\alpha)$ and $(L_1,-)$ meets $(L_1,+)$ at $(w_1,0)$, where $w_i$ spans $\{L_i=0,\ \ell_3=0\}$. The quadratic extension $k'/k$ is the one that splits the first cone at $c$ (Lemma 1), and its nontrivial element $\sigma$ sends $L_1\leftrightarrow L_2$ and $\alpha\mapsto-\alpha$, so it maps $(L_1,+)\leftrightarrow(L_2,-)$ and $(L_2,+)\leftrightarrow(L_1,-)$ and swaps the two nodes in each pair. In a smooth model every component over $c$ is the strict transform of one of the four lines (multiplicity one by (M1)) or lies over one of the four nodes, the only points where the total space can be singular. So $\sigma$ fixes no component and the identity fixes all: $\delta_c(W)=1/2$. Near the two nodes $(e_3,\pm\alpha)$ over the vertex of the cone, $h\ne0$, so $W$ is étale over the first cone, whose total space there is $xy=\pi\cdot\text{unit}$ because $\det K=\det Q\,U/G$ has a simple zero at $c$. So the total space is regular at these two nodes, and a component obtained by blowing up one of them has multiplicity two, the multiplicity of the fibre at that point.

**At $z$.** $H=\det Q\,\operatorname{adj}(z^2D)/(z^2\cdot z^2G)$ is regular at the roots of $z$, because $\operatorname{adj}(z^2D)$ is divisible by $z^2$ (the program divides it). The program checks in $\mathbb Q(\sqrt{-k})$ that $H_0$ has rank two, $K_0$ is invertible and $-H_0\operatorname{adj}(K_0)H_0$ has rank one with a nonzero diagonal entry that is a square, so it is $L(\ell)^2$ for a linear form $L$ over the residue field. The fibre is $\ell^{\mathsf T}K_0\ell=0$, $h=\pm L(\ell)$: two smooth conics of multiplicity one, each defined over the residue field. So $\delta_z(W)=1$.

**Elsewhere.** With $z^2D=M$, the matrices $K_1=z^2G\,Q-\det Q\operatorname{adj}(M)/z^2$ and $R_1=(\det Q)^2A_1\operatorname{adj}(K_1)A_1$, $A_1=\operatorname{adj}(M)/z^2$, are polynomial, and, as $K=K_1/(z^2G)$ and $H\operatorname{adj}(K)H=R_1/(z^2G)^4$, the pair $(\ell^{\mathsf T}K_1\ell,\ h^2+\ell^{\mathsf T}R_1\ell)$ is a model of $W$ over $\mathbb Q[t]$. The program finds that the discriminant of the binary quartic $\mu\det(\lambda K_1+\mu R_1)$ of its pencil is a constant times $J\,c^6z^6f^{24}$, with $J=m_2^3-27m_3^2z^2$ ($m_2=z^2\operatorname{tr}(T^2)/2$, $m_3=z^2\det T/2$, a constant multiple of $c$) irreducible of degree $12$ and prime to $fcz$. As $\operatorname{tr}T=0$, $z^6$ times the discriminant of the characteristic polynomial of $T$ is $4J$; the same model in the chart $s=1/t$ has nonzero discriminant at $s=0$. Away from $f,c,z,J$ the fibre is a smooth genus one curve. At a root of $J$ the discriminant has a simple zero, so the binary quartic has one double root and two simple roots; the program checks at a root of $J$ modulo a prime that $T$ has a double eigenvalue $r$ with a one-dimensional eigenspace (then $r+T$ is invertible, as the third eigenvalue is $-2r$). Since $K=HT$, the $\ell$-part of the member $\lambda\,\ell^{\mathsf T}K\ell+(h^2+\ell^{\mathsf T}H\operatorname{adj}(K)H\ell)$ is $\lambda K+\det K\,HT^{-1}=HT^{-1}(\lambda T^2+\det K\,I)$; at the double root $\lambda=-\det K/r^2$ it is $\det K\,HT^{-1}(I-T^2/r^2)$, of corank one because $T^2$ has a Jordan block of size two at $r^2\ne4r^2$. The pencil has Segre symbol $[211]$ and the fibre is an irreducible curve with one node. In both cases the fibre of this model is integral, so its strict transform is a component of multiplicity one (M1) fixed by the whole Galois group: $\delta=1$.

Hence $\Delta_3=1$ (from $f$) $+\,1/2$ (from $c$) $=3/2$. Both marginal laws follow from Loughran–Sofos; each gives a limit in probability after division by $\log\log B$, so the difference of the two counts divided by $\log\log B$ tends to $1/2$ in probability.

## 4. The criterion at almost every prime

Let $S_0$ consist of $2$, the primes dividing the denominators of $Q,D_0,u,e,h,k$, $\det Q$ and the leading coefficients of $f,c,z,J$, the primes dividing the resultants of any two of $f,c,z,J$ and of $f$ with the discriminant of the characteristic polynomial of $DQ$ and with a $2\times2$ minor of $z^2D$ prime to $f$, and the finitely many primes at which the rank conditions of Section 3 at the roots of $c$, $z$ and $J$ (rank two of $K$ with non-isotropic kernel; rank two of $H_0$ and invertibility of $K_0$; a one-dimensional eigenspace of $T$) fail to reduce. Let $p\notin S_0$ and $t=(a:b)\in\mathbf P^1(\mathbb Q_p)$, not equal to a root of $fcz$, with $(a,b)$ primitive; use the chart $s=1/t$ if $b\in p\mathbb Z_p$. The model is proper over $\mathbb Z_p$, so a $\mathbb Q_p$-point of $W_t$ reduces to an $\mathbb F_p$-point of the special fibre; conversely a smooth $\mathbb F_p$-point lifts by Hensel's lemma, and a smooth curve over $\mathbb Q_p$ with one point has points outside any finite set, so the lift can be taken to be a genuine ordered triple.

- *$t$ reduces to a root of $f$, $v_p(F(a,b))$ odd.* Then $v_p(\det D)$ is odd and Lemma 5 applies: no triple.
- *$t$ reduces to a root of $f$, $v_p(F(a,b))=2m>0$.* Write $D=\operatorname{diag}(D_2,p^{2m}u)$ by an integral congruence and replace the third coordinate $\ell_3$ by $p^m\ell_3$. The new forms are $H'=D_2^{-1}\oplus u^{-1}$, unimodular, and $Q'$ integral; $K'=Q'-H'$, and the second equation changes by a square factor. $R=H'^{-1}K'$ is similar to $T$, so its reduction has the eigenvalues $-1,\mu_1-1,\mu_2-1$, where $0,\mu_1,\mu_2$ are the distinct residual eigenvalues of $DQ$; they are distinct, nonzero ($c$ is a unit) and of sum zero, so their squares are distinct. In an $\bar H'$-orthogonal eigenbasis over $\overline{\mathbb F}_p$, $\bar H'=\operatorname{diag}(u_i)$, $\bar K'=\operatorname{diag}(u_ir_i)$ and $\bar H'\operatorname{adj}(\bar K')\bar H'=\operatorname{diag}(\det\bar K'\,u_i/r_i)$. The pencil determinant is $\mu\prod_iu_i(\lambda r_i+\mu\det\bar K'/r_i)$ with four distinct roots, so the special fibre is a smooth genus one curve; it has an $\mathbb F_p$-point by the Hasse bound, and a triple exists.
- *$t$ reduces to a root of $c$.* The special fibre is $\bar K_2(\ell_1,\ell_2)=0$, $h^2=-\det(\bar K_2)\bar u_0^2\ell_3^2$. If $-\det\bar K_2$ is a non-square, the first equation forces $\ell_1=\ell_2=0$ and the second then has no solution: no triple, for the whole residue disc. If it is a square $\alpha^2/\bar u_0^2$, a point with $(\ell_1,\ell_2)\ne0$ on one line of $\bar K_2$, $\ell_3=1$, $h=\alpha$ is a smooth point of the special fibre (the differentials of the two equations involve disjoint variables), so a triple exists.
- *$t$ reduces to a root of $z$.* The special fibre consists of the two smooth conics $\ell^{\mathsf T}\bar K_0\ell=0$, $h=\pm\bar L(\ell)$, defined over $\mathbb F_p$; a conic over a finite field has points, and a point of one conic off the other is smooth: a triple exists.
- *$t$ reduces to a root of $J$.* The special fibre is an irreducible curve with one node; it has smooth $\mathbb F_p$-points, so a triple exists.
- *Otherwise* $D$ is unimodular, the residual eigenvalues of $T$ are distinct and nonzero, and the special fibre is a smooth genus one curve as in the second case: a triple exists.

Here $F$ is the quartic binary form of $f$; $v_p(F(a,b))$ is odd only if $t$ reduces to a root of $f$, and in the disc of a root $r$ of $c$ the two lines of the first cone split exactly when $-\det\bar K_2$ is a square. This is the criterion of the book: three ordered directions exist over $\mathbb Q_p$ exactly when $v_p(F(a,b))$ is even and, if $t$ reduces to a root of $c$, the two lines of the first cone split over the residue field.

## Program

[leaf-circle-residues.py](leaf-circle-residues.py) uses python-flint 0.9.0 and the shared module [leaf_circles.py](leaf_circles.py). Run from the repository root:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/leaf-circle-residues.py
```

For each circle it checks the irreducibility and coprimality of $f,c,z$, the Galois group of $c$, the two non-residue certificates, the direct residues of the first cone, the fibres at $z$, the pencil discriminant (also at $t=\infty$), the double eigenvalue at a root of $J$, the hypotheses of Lemma 5 at $f$ and of Section 3 at $c$, and the local search of Proposition 4. It ends with `PASS 210 checks` in under a second.

First posted as discussion comments on the book repository.
