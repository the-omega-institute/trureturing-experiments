# Local anchors with three completing lines on the four-cycle covers

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`: the paragraphs on the genus-seventeen coset curves, on completing three lines at one anchor, on the joint test for the twenty-four remaining classes and on the representatives modulo six. It proves the following sentences of the statement.

1. Of the $55$ everywhere locally soluble genus-nine covers, exactly $54$ have, at every completion, an anchor that carries three completing lines. They include all $28$ original-scale covers that remain after the two-isogeny sieve. The exception is $(b,d)=(10049,78)$, which fails over $\mathbf Q_2$.
2. Each of the $28$ has a rational point $Q_d$ on the elliptic base for which the genus-seventeen curve $z^2=g(Q_d+2R)/d$ has points over $\mathbf R$ and every $\mathbf Q_p$.
3. Each of the $20,2,2$ classes that satisfy the condition at $17$ and $31$ has a rational $Q_d$ such that at every completion some anchor $P=Q_d+2R$ carries three completing lines. The four classes with $17\cdot31\mid d$ fail that condition (Section 5 of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md)), so exactly $20,2,2$ classes pass the joint test.
4. Each of the $15,2,2$ classes left by [first-branch-mod-six-sieve.md](first-branch-mod-six-sieve.md) has a rational $Q_d$ such that at every completion some anchor $P=Q_d+6R$ lies in both anchor classes and carries three completing lines.

The anchors and $R$ may change from place to place. Nothing here decides whether one rational anchor has a rational completion. The rank bound of the elliptic base is not used.

## 1. Setting

Notation is that of Section 1 of [rational-four-cycle-tables.md](rational-four-cycle-tables.md), of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md) and of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md). The four branches are $(j,r)=(2,1),(3,1),(4,1),(3,773/507)$, all with the original signs. On each, $F(x,y)=0$ is the rank condition on the missing entries, $g$ is the residual determinant, $D_1,D_2$ are the principal minors along the missing edge $1j$, and $h(z)$ is the characteristic cubic of Section 1 of the first note. The anchor class is $b=219$ on the original scale and $b\in\{39,10049\}$ on $(3,773/507)$; $d$ runs over the determinant classes. The genus-nine cover is
$$B_{b,d}:\quad F(x,y)=0,\qquad u^2=D_1(x)/b,\qquad z^2=g(x,y)/d .$$

**The elliptic base.** As in Section 1 of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md), put $w=(1-x^2)y-B+Cx$, write $D_1D_2=q^2+Lx+M$ with $q$ monic, and let $t=2(w+q)$, $u=2tx+at+L$. This maps $F=0$ birationally onto a Weierstrass curve $E:u^2=f(t)$ with the rational point $T=(t_0,0)$ of order two, and on $E$
$$t-t_0=\frac{(w-D_1)^2}{-D_1}.$$
The program checks these identities on all four branches. Let $\kappa$ be the two-isogeny Kummer map, $\kappa(P)=[t(P)-t_0]$ for $P\ne O,T$ and $\kappa(T)=[f'(t_0)]$. It is a homomorphism $E(K)\to K^\times/K^{\times2}$ for every field $K$ of characteristic other than two, and it kills $2E(K)$.

**Lemma 0.** If $P\in E(K)$ has finite $x$ and $D_1(x(P))\ne0$, then $\kappa(P)=[-D_1(x(P))]$.

*Proof.* For $P\ne T$ the identity gives $t(P)-t_0=(w-D_1)^2/(-D_1)$, and $t(P)=t_0$ only at $T$. At $T$ the program checks that $-f'(t_0)D_1(x(T))$ is a nonzero rational square, so the claim holds over every $K$ in which both factors are nonzero. $\square$

Consequently, if a rational point $Q_d$ has $\kappa(Q_d)=[-219]$, then every $P\in Q_d+2E(K)$ with $D_1(x(P))\ne0$ has $D_1(x(P))\in219\,K^{\times2}$. The program checks $\kappa(Q_d)=[-219]$ for every representative used below.

**The classes.** The $55$ covers are those of Section 5 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md):

- on $(2,1)$, the $48$ classes with $73\mid d$;
- on $(3,1)$ and $(4,1)$, $d=219$ and one more class each;
- on $(3,773/507)$, two classes with $b=39$ and $d=78$ with $b=10049$.

The $24$ of the $48$ with $990923\nmid d$ (Section 4 of the two-isogeny note) and the four classes on $(3,1),(4,1)$ are the $28$. The $20$ are the classes among the $24$ with $17\cdot31\nmid d$. The $15$ are the $20$ without the three classes divisible by $13pq$ and the classes $d=73pq$ and $d=13\cdot31\cdot73q$, where $p=304672296151241$ and $q=67948812117168899730865225963$. The program builds these lists from the lists of [four-cycle-determinant-covers.gp](four-cycle-determinant-covers.gp) and checks their sizes.

**Completing lines.** Fix an anchor, that is $x,y\in K$ with $F(x,y)=0$. Let $Q$ be the Gram matrix of the scaled anchors $b_1,b_2,b_3$, so $\det Q=D_1/r$, and let $c=Q^{-1}(\beta,\varepsilon,y/r)^{\mathsf T}$ be the coordinates of $b_4$, where $\beta,\varepsilon$ are the cross entries of $b_4$ with anchors $1$ and $j$. In these coordinates the residual operator is
$$T=\tfrac73I-\bigl(\operatorname{diag}(1,1,r)+r\,cc^{\mathsf T}\bigr)Q ,$$
and the program checks in the function field of $F=0$ that $\operatorname{tr}T=3$, $\det T=g$ and $\det(T-I)=h(\tfrac43)$. Three *completing lines* over $K$ are lines $Kv_1,Kv_2,Kv_3$ with $Q(v_i,v_i)\ne0$ and
$$\sum_{i=1}^3\frac{v_iv_i^{\mathsf T}}{Q(v_i,v_i)}=TQ^{-1}.$$
Over $\mathbf R$ these are the lines of unit vectors $u_i$ with $\sum u_iu_i^{\mathsf T}=T$, as in Section 1 of the first note; over $\mathbf Q$ they are the three rational lines of a rational table. Put
$$H=gQT^{-1}=Q\operatorname{adj}T,\qquad C=gQ-H,\qquad D=-H\operatorname{adj}(C)H .$$
The program writes $C$ as an explicit polynomial matrix in $x,y$. It checks $C=gQ-Q\operatorname{adj}T$ and $\det C=(D_1/r)\,g^2\,h(\tfrac43)$ in the function field.

## 2. The three-line criterion

**Lemma 1.** Assume $D_1g\ne0$ at the anchor. Three lines are completing lines if and only if they are pairwise $H$-orthogonal, $C(v_i,v_i)=0$ and $H(v_i,v_i)\ne0$.

*Proof.* Put $S=TQ^{-1}$, which is symmetric and invertible, $V=(v_1\,v_2\,v_3)$ and $\Lambda=\operatorname{diag}Q(v_i,v_i)$; then $H=gS^{-1}$. If $V\Lambda^{-1}V^{\mathsf T}=S$, then $V$ is invertible and $V^{\mathsf T}S^{-1}V=\Lambda$. So $H(v_i,v_k)=0$ for $i\ne k$ and $H(v_i,v_i)=gQ(v_i,v_i)\ne0$, which is $C(v_i,v_i)=0$. Conversely, pairwise $H$-orthogonal vectors with nonzero $H$-norms are independent, and $C(v_i,v_i)=0$ gives $V^{\mathsf T}S^{-1}V=g^{-1}\operatorname{diag}H(v_i,v_i)=\Lambda$, which is invertible, so $S=V\Lambda^{-1}V^{\mathsf T}$. $\square$

**Lemma 2.** Assume $D_1g\ne0$ at the anchor.

1. If $v\in K^3$ has $C(v,v)=0$, $H(v,v)\ne0$ and $D(v,v)\in K^{\times2}$, then $v$ belongs to three completing lines.
2. If three completing lines exist, then $D(v_1,v_1)$ is a square in $K$, possibly zero, and it is zero only if $h(\tfrac43)=0$.

*Proof.* Three facts are used.

- For $a,b\in K^3$, $C(a,a)C(b,b)-C(a,b)^2=(a\times b)^{\mathsf T}\operatorname{adj}(C)(a\times b)$.
- If $a,b$ span the plane $P=\{w:v^{\mathsf T}Hw=0\}$, then $a\times b=\lambda Hv$ with $\lambda\ne0$. So the binary form $C|_P$ has discriminant $4(C(a,b)^2-C(a,a)C(b,b))=4\lambda^2D(v,v)$.
- $H^{-1}C=g^{-1}TQ^{-1}(gQ-H)=T-I$, so $\operatorname{tr}(H^{-1}C)=0$.

$H$ is nondegenerate, since $\det H=g^2D_1/r$.

For (1): $C|_P$ has nonzero square discriminant, so it has two distinct null lines $Kw_1,Kw_2$ and $C(w_1,w_2)\ne0$. Since $H(v,v)\ne0$, $K^3=Kv\oplus P$ is an $H$-orthogonal sum and $H|_P$ is nondegenerate. In the basis $v,w_1,w_2$,
$$0=\operatorname{tr}(H^{-1}C)=\frac{C(v,v)}{H(v,v)}+\operatorname{tr}\bigl(H|_P^{-1}C|_P\bigr)=-\frac{2H(w_1,w_2)\,C(w_1,w_2)}{\det H|_P},$$
so $H(w_1,w_2)=0$. Then $\det H|_P=H(w_1,w_1)H(w_2,w_2)\ne0$, and Lemma 1 applies to $v,w_1,w_2$.

For (2): take $v=v_1$. Then $v_2,v_3$ span $P$ and are null for $C$. If $C(v_2,v_3)\ne0$, the discriminant in this basis is $4C(v_2,v_3)^2$, so $D(v_1,v_1)$ is a nonzero square. If $C(v_2,v_3)=0$, then $C|_P=0$ and $D(v_1,v_1)=0$. A nondegenerate ternary form has no isotropic plane, so then $\det C=0$, that is $h(\tfrac43)=0$. $\square$

So a *direction witness* at an anchor with $D_1g\ne0$ is a vector $v$ with $C(v,v)=0$, $H(v,v)\ne0$ and $D(v,v)$ a nonzero square.

## 3. Regular anchors over finite fields

Call an anchor over a field of characteristic $p\nmid6r$ *regular* if $x,y$ are finite and $D_1$, $g$, $h(\tfrac43)$ and $\operatorname{disc}h$ are nonzero.

**Lemma 3.** At a regular anchor over $\mathbf F_p$ with $p\ge23$ the conic $C(v,v)=0$ is smooth and has a point $\bar v$ with $H(\bar v,\bar v)\ne0$ and $D(\bar v,\bar v)$ a nonzero square. If an anchor over $\mathbf Q_p$ with $p$-integral entries reduces to it, $\bar v$ lifts to a direction witness there.

*Proof.* $\det C=(D_1/r)g^2h(\frac43)\ne0$. The eigenvalues $\lambda_i$ of $H^{-1}C=T-I$ are $\frac43-z_i$, where $z_i$ are the roots of $h$. They are distinct because $\operatorname{disc}h\ne0$, nonzero because $h(\frac43)\ne0$, and their sum is zero. Over $\bar{\mathbf F}_p$, $H$ and $C$ diagonalize simultaneously: $H=\operatorname{diag}(\eta_i)$, $C=\operatorname{diag}(\eta_i\lambda_i)$ and $D=-\det C\cdot\operatorname{diag}(\eta_i/\lambda_i)$. The conics $\sum\eta_i\lambda_iv_i^2=0$ and $\sum(\eta_i/\lambda_i)v_i^2=0$ meet in four distinct points, because every minor $\eta_i\eta_k(\lambda_i^2-\lambda_k^2)/(\lambda_i\lambda_k)$ is nonzero: $\lambda_i\ne\pm\lambda_k$, since $\lambda_i+\lambda_k=-\lambda_l\ne0$.

Parametrize the smooth conic by $\mathbf P^1$ over $\mathbf F_p$. Then $s^2=D(v(\tau),v(\tau))$ is a binary quartic with four distinct roots, so it defines a smooth curve of genus one with at least $p+1-2\sqrt p$ points. Remove the four points over the roots and the at most eight points over the at most four zeros of $H$ on the conic (the conics $C$ and $H$ differ, because $T-I$ is not scalar). Since $p+1-2\sqrt p>12$ for $p\ge23$, a point remains. Over $\mathbf Q_p$, $C$ reduces to the nonsingular $\bar C$, so Hensel's lemma lifts $\bar v$ to an exact zero of $C$. There $H(v,v)$ and $D(v,v)$ are units, and $D(v,v)$ has square residue. $\square$

## 4. The real place

All $b$ and $d$ are positive.

On each branch the feasible arc is nonempty (Section 3 of [four-cycle-real-components.md](four-cycle-real-components.md)). On it $Q$ is positive definite, so $D_1>0$, and the residual is positive definite, so $T$ is positive definite and $g=\det T>0$ (Section 3 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md)). A positive definite $T$, self-adjoint for $Q$, with trace $3$ has a $Q$-orthonormal basis $e_1,e_2,e_3$ with $Q(e_i,Te_i)=1$ for each $i$, by the Schur–Horn theorem. Then $u_i=T^{1/2}e_i$ are unit vectors with $\sum u_iu_i^{\mathsf T}=T$. So every feasible anchor carries three real completing lines.

For the cosets, $E(\mathbf R)$ has two components (Section 4 of [four-cycle-real-components.md](four-cycle-real-components.md)), so $E(\mathbf R)/2E(\mathbf R)$ has order two and $2E(\mathbf R)$ is the identity component. By Lemma 0, $\kappa$ takes the value $-1$ on the feasible arc. It is therefore a nontrivial homomorphism $E(\mathbf R)\to\{\pm1\}$, and its kernel is $2E(\mathbf R)$. Every representative has $\kappa(Q_d)=[-219]$, so $Q_d+2E(\mathbf R)=\kappa^{-1}(-1)$ contains the feasible arc. Multiplication by $3$ is onto $E(\mathbf R)$, so $6E(\mathbf R)=2E(\mathbf R)$. Hence each feasible anchor is $Q_d+6R$ with $R\in E(\mathbf R)$, and all four claims hold at the real place.

## 5. Large primes

For a bound $N$ let $S_N$ be the set of primes up to $N$ together with the prime divisors of the following:

- the denominators of the coefficients of $F,g,D_1,D_2,C,Q$ and $E$, and the discriminant of $E$;
- the discriminant of $D_1D_2$;
- the leading coefficient and the content of $\operatorname{Res}_y(F,g)$, and the content of $f-Q_4^2$, where $f$ is that resultant made monic and $Q_4$ the monic quartic with the same top five coefficients;
- the content and leading coefficient of $\operatorname{Res}_y(F,h(\frac43)\operatorname{disc}h)$;
- $r$, the cross entries, $A,B,C,N$, and $2\cdot3\cdot7\cdot73$.

The program asserts that these quantities are nonzero. Let $p\notin S_N$ with $p\nmid bd$. As in Sections 1 and 2 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md), the curve $F=0$ and $E$ have smooth reductions identified by the reduced birational maps. The function $g$ has eight zeros counted with multiplicity and a double pole at each of the four points at infinity. It has a zero of odd order: otherwise every point of $\mathbf P^1$ would have even order in the norm of $g$, and the norm would be a square in $\bar{\mathbf F}_p(x)$, which Section 2 of that note excludes.

**Bad points.** Intersection numbers of bidegrees on $F=0$ bound the following sets of points on the reduction of $E$:

| set | points |
|---|---:|
| poles of $x$ | $2$ |
| poles of $y$ | $2$ |
| zeros of $D_1$ | $4$ |
| zeros of $g$ | $8$ |
| zeros of $h(\frac43)$ | $8$ |
| zeros of $\operatorname{disc}h$, bidegree $(6,6)$ | $24$ |
| zeros of $\partial F/\partial y$ | $6$ |
| total | $54$ |

Removing the last set is not needed, but the counts below include it. Outside these $54$ points the anchor is regular.

**(A) Free anchors, $N=1024$.** The reduction of $B_{b,d}$ is geometrically integral of genus at most nine (Section 2 of the cited note). At most $4\cdot54=216$ of its points lie over bad points, and $p+1-18\sqrt p>216$ for $p>1024$. A remaining point lies over a regular anchor with $D_1/b$ and $g/d$ nonzero squares. Hensel's lemma lifts it to $B_{b,d}(\mathbf Q_p)$, and Lemma 3 gives the direction.

**Cosets.** Let $m\in\{2,6\}$, $p\nmid m$ and $\varphi(R)=Q_d+mR$, an étale map of degree $m^2$. Then $g\circ\varphi$ has a zero of odd order, so $X_m:z^2=g(\varphi(R))/d$ is geometrically integral. It is branched only over the at most $8m^2$ zeros of $g\circ\varphi$ of odd order, so its genus is at most $1+4m^2$.

Take a point of $X_m(\mathbf F_p)$ over $\bar R$ whose image $\bar P=\varphi(\bar R)$ avoids the chosen bad set. Lift $\bar R$ to $R\in E(\mathbf Q_p)$ and put $P=Q_d+mR$. Then $x,y$ are regular at $\bar P$, so the anchor of $P$ is $p$-integral and reduces to that of $\bar P$. Also $g(P)/d$ is a unit with square residue, and by Lemma 0 $D_1(P)\in219\,\mathbf Q_p^{\times2}$.

| claim | $m$ | bad set on $E$ | removed points | genus at most | $N$ | check |
|---|---:|---|---:|---:|---:|---|
| (B) genus seventeen | $2$ | poles of $x,y$ and zeros of $g$ ($12$) | $2\cdot4\cdot12=96$ | $17$ | $1600$ | $p+1-34\sqrt p>96$ |
| (C) three lines | $2$ | all $54$ | $2\cdot4\cdot54=432$ | $17$ | $4096$ | $p+1-34\sqrt p>432$ |
| (D) three lines | $6$ | all $54$ | $2\cdot36\cdot54=3888$ | $145$ | $100000$ | $p+1-290\sqrt p>3888$ |

Each inequality holds for every $p>N$. For (C) and (D) the anchor $\bar P$ is regular, and Lemma 3 gives the direction.

## 6. The remaining places

For each cover or coset and each prime $p\in S_N$ or $p\mid bd$, the program finds a witness for the local square classes of $b$ and $d$. A $p$-adic square class counts as determined only when the computed value has relative precision at least one, and for $p=2$ with even valuation at least three. The soundness of every $p$-adic step rests on the precision tracking of PARI/GP $p$-adic arithmetic, as in Section 4 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md).

**Direction witnesses over $\mathbf Q_p$.** Every direction is given exactly. The program takes a permutation of the coordinates, a rational $s$ and a sign, and puts $v=(1,s,\tau)$ in those coordinates, with $\tau$ the root of that sign of the quadratic $C(v,v)=0$. The witness counts when $H(v,v)$ is determined nonzero and $D(v,v)$ is a determined nonzero square. The search tries small $s$ and otherwise parametrizes the conic from one point and looks for a square value of the resulting quartic. A conic point found approximately is only a search aid; it is rounded to a rational $s$ and rechecked in exact form.

**Coset membership at good primes.** Let $p\nmid m$ be a prime of good reduction for $E$. Reduction $E(\mathbf Q_p)\to E(\mathbf F_p)$ is onto, and its kernel is the formal group, on which multiplication by $m$ is bijective. So $P\in Q_d+mE(\mathbf Q_p)$ if and only if $\bar P-\bar Q_d\in mE(\mathbf F_p)$. The program certifies membership in $mE(\mathbf F_p)$ by exhibiting a point $\bar S$ with $m\bar S$ equal to the difference $Z$. Candidates for halving are the roots of $f'(t)^2-4f(t)(a_2+2t+t(Z))$, and candidates for thirding are the roots of $A-t(Z)B$, where $t(3S)=A(t(S))/B(t(S))$.

**Anchor witnesses.**

1. *Good prime, $p\nmid d$* (with $p>3$, coefficients $p$-integral, $E$ of good reduction, $p\nmid b$). The witness is a point $\bar R\in E(\mathbf F_p)$, with $\bar P=\bar R$ for free anchors and $\bar P=\bar Q_d+m\bar R$ on a coset, plus a vector $\bar v$. The point must have $t\ne0$ and $x^2\ne1$, $bD_1$ and $dg$ nonzero squares, $\det C\ne0$, $C(\bar v,\bar v)=0$, $H(\bar v,\bar v)\ne0$ and $D(\bar v,\bar v)$ a nonzero square. Lift $\bar R$; then the anchor is $p$-integral with unit square classes, and $\bar v$ lifts by Hensel's lemma.
2. *Good prime, $v_p(d)$ odd.* The witness starts from a common zero of $F$ and $g$ modulo $p$ at which $bD_1$ is a nonzero square and $F_x$ or $F_y$ is nonzero. One coordinate is fixed at a rational value in its residue class, the other is the root of $F=0$ in its residue class, and both classes and a direction are checked $p$-adically. On a coset the program also checks that the residue point $\bar P_0$ satisfies $\bar P_0-\bar Q_d\in mE(\mathbf F_p)$, and that the anchor reduces to $\bar P_0$.
3. *$p$-adic witnesses.*
   - For a free anchor, $x$ is rational (from a probe set or the centre of a residue ball as in Section 4 of the cited note) and $y$ is a root of $F(x,y)=0$.
   - On a coset, $R\in E(\mathbf Q_p)$ is the point with a rational abscissa on the minimal model and a $p$-adic ordinate, and $P=Q_d+mR$ is computed $p$-adically.
   - At a good prime prime to $m$, the anchor may instead come from a residue ball, with $\bar P-\bar Q_d\in mE(\mathbf F_p)$ certified as above.

The finite sets are $S_N\cup\{p\mid bd\}$ with the bounds of Section 5. Representatives:

- (D): $d=219$ on each original branch uses the original anchor $(x,y)=(G_{1j},G_{kl})$, which lies on $F=0$. The other sixteen classes use $Q_d=k_0T+\sum k_iP_i$ with the coefficient vectors listed in `ROWS`.
- (C) and (B): the representatives are sums of generators selected by bit masks (`MASK2`, `MASKB`).

On $(2,1)$ the points $T,P_1,\dots,P_4$ are those of Section 2 of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md). On $(3,1)$ and $(4,1)$ the program lists five points of $E(\mathbf Q)$, the first being $T$. Only their membership in $E(\mathbf Q)$ and the Kummer values of the representatives matter here.

## 7. No two-adic completion for $(b,d)=(10049,78)$

On $(3,773/507)$ the discriminants of $D_1$ and $D_2$ are nonsquares in $\mathbf Q_2$, so neither minor vanishes at a $2$-adic anchor. The program then exhausts the $2$-adic anchors of $B_{10049,78}$.

**The $x$-chart.** It covers $\mathbf P^1(\mathbf Q_2)$ by the balls $x\in t+2^n\mathbf Z_2$ and $1/x\in2^n\mathbf Z_2$. On each ball it evaluates $bD_1$, $bD_2$ and the discriminant $\Delta$ of $F$ in $y$, and writes the two roots in $y$ projectively as in Section 4 of [anchor-cover-local-solubility.md](anchor-cover-local-solubility.md). A ball is discarded if $bD_1$, $bD_2$ or $\Delta$ is a determined nonsquare. Otherwise, when $bD_1$ and $\Delta$ are determined and the ball avoids $x=\infty$, each root branch is settled by one of three tests:

- it is handed to the $y$-chart, when $v_2(y)\le-6$ on the whole ball;
- it is discarded, when $dg$ is a determined nonsquare;
- it is discarded, when $dg$ is a determined nonzero square and the direction test below succeeds.

A ball whose branches are not all settled is subdivided.

**The $y$-chart.** It treats $s=1/y\in2^6\mathbf Z_2$ in the same way, with $x$ the roots of $s^2F$ and $g,C$ scaled by $s^2$, which changes no square class.

**The direction test.** At the anchor of a ball it covers $\mathbf P^2(\mathbf Q_2)$ by the balls $(1,a,b)$, $(a,1,b)$ with $a\in2\mathbf Z_2$, and $(a,b,1)$ with $a,b\in2\mathbf Z_2$. A direction ball is discarded when $C(v,v)$ is determined nonzero or $D(v,v)$ is a determined nonsquare. The test succeeds when every direction ball is discarded.

The $x$-chart ends at level $11$ and the $y$-chart at its first level, $6$. Every direction test ends by level $7$.

**Why this rules out completions.** Take a point of $B_{10049,78}(\mathbf Q_2)$. Its anchor has $D_1\ne0$, so $bD_1$ is a nonzero square and $bD_2=bw^2/D_1$ is a square or zero. The discriminant in either chart is a square, because the quadratic has a root in $\mathbf Q_2$. So no ball containing the point is discarded by the minor or discriminant tests, in either chart. If $g=0$ there, its branch can never be settled, contradicting termination; hence $g\ne0$. Its branch was therefore discarded by the direction test, which means every $C$-null $v$ at that anchor has $D(v,v)$ a nonzero nonsquare. By Lemma 1 and Lemma 2(2) the anchor carries no three completing lines.

## 8. Counts

| test | covers or classes | exceptional primes or local tests | witnesses: mod $p$, odd valuation, $p$-adic |
|---|---|---|---|
| (A) on $(2,1)$, $b=219$ | $48$ | $176$ primes | $319,9,38$ |
| (A) on $(3,1)$, $b=219$ | $2$ | $177$ primes | $234,1,19$ |
| (A) on $(4,1)$, $b=219$ | $2$ | $177$ primes | $250,1,23$ |
| (A) on $(3,773/507)$, $b=39$ | $2$ | $180$ primes | $246,4,19$ |
| (D) | $19$ | $182282$ local tests | $181950,22,310$ |
| (C) | $5$ | $2839$ local tests | $2743,12,84$ |
| (B) | $4$ | $1024$ local tests | $948,10,66$ |

The (A) witnesses are counted once per prime and pair of local classes.

- (A): with Section 7, exactly $54$ of the $55$ covers pass.
- (C) is run for the five classes among the $20$ outside the $15$.
- (B) is run for the four classes among the $24$ with $17\cdot31\mid d$.

Since $Q_d+6R=Q_d+2(3R)$, the representatives of (D) also serve for (C), and (C) implies (B). So (C) holds for $15+5=20$ classes on $(2,1)$ and for the two classes on each of $(3,1),(4,1)$, and (B) holds for all $28$.

## Program

PARI/GP 2.15.4, run from this directory, since the program reads the class lists from [four-cycle-determinant-covers.gp](four-cycle-determinant-covers.gp):

```sh
gp -q four-cycle-local-completions.gp
```

It prints one line per test with the counts above and ends with `PASS 373459 checks`. Every local test is a check. It exits with a nonzero status on a failed check or a missing witness. It runs in about twenty seconds on one core.
