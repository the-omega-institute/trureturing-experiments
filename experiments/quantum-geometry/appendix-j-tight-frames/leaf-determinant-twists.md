# Determinant twists and the logarithmic count on the leaf circles

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the statements: on each leaf circle at most $O((1+\log B)^M)$ rational parameters of height at most $B$ admit completing lines over every completion, with $M$ depending only on the circle; on the original circle with leaf $3$ and centre $4$ one can take $M=1$; and on that circle at most eight determinant twists remain at any height.

## Setting

On a leaf circle (coordinates of [leaf_circles.py](leaf_circles.py)) write $G=\det(DQ)$, $U=\det(DQ-I)$, $z=1+kt^2$, let $f$ be the primitive integral quartic of $z^2G$, $F$ its binary form, $t=a/b$ in lowest terms with $b>0$ and $H(t)=\max(|a|,b)$, $H(\infty)=1$.

## 1. Finitely many classes and the count

**Odd valuations.** Lemma 5 of [leaf-circle-residues.md](leaf-circle-residues.md) excludes three completing lines over $\mathbb Q_p$ when $Q$ is unimodular, $D$ is integral with reduction of rank two, the reduction of $DQ$ has distinct eigenvalues and $v_p(\det D)$ is odd. Its proof only uses that the reduction of $DQ$ restricted to the plane where $\bar D$ is nondegenerate, the operator $\bar D_2\bar Q_2$, has two distinct eigenvalues; one of them may be $0$. Indeed the two eigenlines are then $\bar H_2$-orthogonal, hence anisotropic, and a vector $\bar u$ with $\bar H_2(\bar u)=\bar Q_2(\bar u)=0$ satisfies $\bar Q_2\bar u=\lambda\bar H_2\bar u$ for some $\lambda$, possibly $0$, so it would be an isotropic eigenvector.

Section 4 of the same note and [leaf-height-sieve.py](leaf-height-sieve.py) give, for each circle, an integer $N$ such that for $p\nmid N$ these hypotheses hold at every parameter with $p\mid F(a,b)$: $Q$ is unimodular, $D_0$ and $zv$ are integral, $z(t)$ is a unit because $p\nmid\operatorname{Res}(f,z)$, so $D=D_0-vv^{\mathsf T}$ is integral; the reduction of $DQ$ has three distinct eigenvalues because $p$ does not divide the resultant of $f$ with the discriminant of its characteristic polynomial, so $0$ is a simple eigenvalue and $\bar D$ has rank two; and $v_p(\det D)=v_p(F(a,b))$; for $p\mid b$, $F(a,b)$ is a unit because $p$ does not divide the leading coefficient. So for an everywhere locally completable $t$, $v_p(F(a,b))$ is even for $p\nmid N$, and the squarefree part of $F(a,b)$, hence of $f(t)$, is one of finitely many classes $d$ supported on $-1$ and the primes of $N$. The parameter $t$ is then the image of a rational point of the twist
$$C_d:\ dy^2=f(t),$$
a smooth curve of genus one.

**Lemma (count).** If $C_d(\mathbb Q)\neq\emptyset$ and its Jacobian has rank $r$, at most $O((1+\log B)^{r/2})$ rational $t$ with $H(t)\le B$ lie in $t(C_d(\mathbb Q))$.

*Proof.* Choose a rational point as origin, so $C_d=E_d$ is an elliptic curve and $t$ is a function of degree two. For the Weil height $h(t)=\log H(t)$ one has $h(t(P))=\hat h_D(P)+O(1)$ with $D$ the divisor of poles of $t$; the height attached to $D$ is $\hat q(P)+\ell(P)$ with $\hat q$ a positive multiple of the Néron–Tate height and $\ell$ linear, and $|\ell(P)|=O(\sqrt{\hat q(P)}+1)$ by Cauchy–Schwarz. So $H(t(P))\le B$ forces $\hat q(P)\le c\log B+c'$. The points of $E_d(\mathbb Q)$ with $\hat q\le X$ are at most $|E_d(\mathbb Q)_{\rm tors}|$ times the number of lattice points of $\mathbf Z^r$ in an ellipsoid of radius $O(\sqrt X)$, that is $O((1+X)^{r/2})$, and each $t$ has at most two preimages. $\square$

Summing over the finitely many $d$ gives the bound $O((1+\log B)^M)$ with $M=\max r_d/2$ over the twists with points.

## 2. The circle with leaf 3 and centre 4: sixteen classes

Here $Q=q$, $\det(DQ)$ lies in the square class of $219f(t)$, $f(0)=3211^2$, and
$$f=611229877633t^4-3167197244t^3+2550948590t^2-14593900t+10310521 .$$
A real completion needs $D$ positive definite, so $G(t)>0$; let $d$ be the positive squarefree representative of the class of $G(t)$.

**Support.** Let $p\nmid 2\cdot3\cdot7\cdot73\cdot\det(D_0Q)$ and the contents of $z^2G$ and $z^2(1+4U)$. Then $Q$ and $D_0$ are unimodular, $zv$ is integral, and if $v_p(F(a,b))$ is odd and $z(t)$ is a unit, $\bar D=\bar D_0-\bar v\bar v^{\mathsf T}$ has rank two, being a rank-one change of a unimodular matrix. Since $\operatorname{tr}(DQ)=3$, the characteristic polynomial of $DQ$ is $X^3-3X^2+(2+G-U)X-G\equiv X(X^2-3X+2-U)$ modulo $p$, and its quadratic factor has two distinct roots unless $1+4U\equiv0$. By the extended Lemma 5 an odd valuation therefore needs a common root of $F$ and the binary form of $zJ$ modulo $p$, where $J$ is the primitive quartic of $z^2(1+4U)$, or $p$ dividing the leading coefficient of $F$. The program checks that the product of the constants above, of the leading coefficient of $F$ and of the resultants $\operatorname{Res}(F,z)$, $\operatorname{Res}(F,J)$ has prime support in
$$S=\{2,3,5,7,11,17,23,37,73,263,331,863,644057,7837657,4388776190277717540583,6058445909350056282479\}$$
together with one more prime $26575212071$. That prime divides only the leading coefficient $23\cdot26575212071$ of $F$; modulo it $F$ and $zJ$ have no common root in the finite chart, and at $t=\infty$ both $z$ and $J$ are units, so it supports no odd valuation. Hence $d$ divides $\prod S$.

**Seven local filters.** For $t$ to be completable over $\mathbb Q_p$, the twist $w^2=219f(t)/d$ must have a $\mathbb Q_p$-point and the first cone must split. By formula (1) of [leaf-circle-residues.md](leaf-circle-residues.md) the class of the first cone is $B_0+(G/d_*,U/e_*)$ with $B_0$ the class of the constant conic $Q-D_0^{-1}$, $d_*$ in the class of $-6148033$ and $e_*$ in the class of $83743$. The program checks that $B_0$ is ramified exactly at $\infty,2,23,331$.

- At $p=2,3,7,11,23,73,331$ the twist must be locally soluble (`hyperell_locally_soluble` for each class of $\mathbb Q_p^\times/\mathbb Q_p^{\times2}$).
- At $p=2,23,331$, $d$ must not lie in the local class of $d_*$: otherwise $G/d_*$ is a local square and the class of the cone is $B_0\ne0$.
- At $23$, $d$ must not lie in the class of $23$ times a unit square. If $v_{23}(d)$ is odd, $t$ reduces to a root of the binary form $F$ modulo $23$, which are $18\equiv-5$ and $\infty$. There $z$ and $U$ are $23$-integral with unit values, so $U(t)$ lies in the class of $U(-5)$ or of the leading coefficient of $U$, and the program checks $(23/d_*,U(-5)/e_*)_{23}=(23/d_*,\operatorname{lc}(U)/e_*)_{23}=1$. The class of the cone is again $B_0\neq0$ at $23$.

Of the $2^{16}$ divisors of $\prod S$ exactly sixteen pass:
$219$, $1716446883$, $5922522130534995$, $46418697034042517306715$, $46764363312813753979217424435$, $1097442431933426677902610618635$, $534223083195660184932887022863307$, $12536877187774609985058111521096547$, $366523039469217908571491301144948795$, $8601377358740045136050141433418938195$, $4187057287570048418060536504953758151699$, $98259743248901986371660603170102999270379$, $98991454433663501843957543119538206442347391811$, $775861065782183780871806745533650460490309131859226827$, $2677073422909674154378411694405946706924878264402063563068155$, $20981983252581968003783039065542629049156720603138684299526066512835$.

## 3. Ranks, two empty twists and their Tate–Shafarevich groups

Write $m_d=219d/\gcd(219,d)^2$ and $C_d:y^2=m_df(t)$, with Jacobian $J_d$. For all sixteen, $J_d(\mathbb Q)$ has trivial torsion, and PARI/GP `ellrank` gives the rank upper bounds $1$ (twelve twists), $2$ (two twists: $d=1097442431933426677902610618635$ and $d=2677073422909674154378411694405946706924878264402063563068155$) and $0$ (two twists: $d=8601377358740045136050141433418938195$ and $d=20981983252581968003783039065542629049156720603138684299526066512835$). By the count lemma every class contributes $O(1+\log B)$, so $M=1$ on this circle. This does not use Section 5.

*The two rank-zero twists have no rational point.* If $C_d(\mathbb Q)\neq\emptyset$ then $C_d\cong J_d$ has exactly one rational point. But $y\mapsto-y$ maps a rational point to a different one, since $f$ is irreducible and so no rational point has $y=0$ (and the points at infinity, if rational, are exchanged).

*Local solubility.* All sixteen $C_d$ have a real point ($f(0)>0$) and a point over every $\mathbb Q_p$: the program tests the primes of $S$ and of $2\cdot219\cdot d\cdot\operatorname{disc}(f)$, directly up to $1600$ and above that by a nonzero quadratic residue value or a simple root of the reduction; at the other primes the reduction is a smooth curve of genus one, which has $\mathbb F_p$-points by the Hasse bound, and they lift by Hensel's lemma.

So for the two rank-zero twists $C_d$ is a nontrivial element of $\operatorname{Sha}(J_d)[2]$. For these `ellrank` gives the rank upper bound $0$ and $s=2$, where $s$ is the rank of $\operatorname{Sha}[2]/(\operatorname{Sha}[2]\cap2\operatorname{Sha}[4])$. With trivial $2$-torsion this means $\dim\operatorname{Sel}_2(J_d)=2$. As $J_d(\mathbb Q)=0$, $\operatorname{Sel}_2(J_d)\cong\operatorname{Sha}(J_d)[2]$, so $\operatorname{Sha}[2]\cap2\operatorname{Sha}[4]=0$: there is no element of order four, and
$$\operatorname{Sha}(J_d)[2^\infty]\simeq(\mathbf Z/2)^2 .$$

## 4. What the computer-algebra results are

The rank bounds, $s$ and, in Section 5, the kernel of the Cassels–Tate pairing come from `ellrank` of PARI/GP 2.15.4. Its documentation states that the $2$-Selmer rank, the $2$-torsion rank and $s$ are computed exactly (see [four-cycle-real-components.md](four-cycle-real-components.md), Section 4); we did not verify the descent or the pairing by an independent method. The $2$-descent runs in the cubic field of the $2$-torsion of $J_d$, the same field for all sixteen twists; its class group has not been certified with `bnfcertify` here. The rank lower bounds printed by `ellrank` are not used.

## 5. Six further twists: the Cassels–Tate pairing

For the six classes
$$5922522130534995,\ 46418697034042517306715,\ 46764363312813753979217424435,$$
$$12536877187774609985058111521096547,\ 366523039469217908571491301144948795,\ 4187057287570048418060536504953758151699$$
`ellrank` gives the rank upper bound $1$ and $s=2$ or $4$, so $\operatorname{Sel}_2(J_d)$ has dimension $1+s$ and the kernel of the Cassels–Tate pairing on it has dimension one.

**The class of $C_d$.** Write $m_df=ax^4+bx^3+cx^2+dx+e$ (here $d$ denotes the coefficient), $I,J$ for its invariants, $E:Y^2=X^3-27IX-27J$ and
$$g_4=(3b^2-8ac)x^4+4(bc-6ad)x^3+2(2c^2-24ae-3bd)x^2+4(cd-6be)x+(3d^2-8ce).$$
The program checks that $g_4^3-48I(m_df)^2g_4-64J(m_df)^3=27g_6^2$ for a polynomial $g_6$, so that $\pi(x,y)=\bigl(3g_4/(4m_df),\,27g_6/(8y^3)\bigr)$ maps $C_d$ to $E$ over $\mathbb Q$, and that $E$ is isomorphic to $J_d$. The cubic $X^3-27IX-27J$ is irreducible; let $\varphi$ be a root and $K=\mathbb Q(\varphi)$. The program checks
$$3g_4-4\varphi\,m_df=\xi_d\,q^2,\qquad \xi_d=9b^2-24ac-4a\varphi,$$
with $q$ a monic quadratic over $K$. So for a rational point $P=(x_0,y_0)$ of $C_d$, where $y_0\neq0$ because $f$ is irreducible,
$$X(\pi(P))-\varphi=\xi_d\Bigl(\frac{q(x_0)}{2y_0}\Bigr)^2 ,$$
and $q(x_0)\ne0$ because $X(\pi(P))$ is rational and $\varphi$ is not; at a rational point at infinity the homogeneous identity gives the same with $q(1,0)=1$. Hence the $2$-descent map $\delta(R)=X(R)-\varphi$ sends $\pi(P)\in E(\mathbb Q)$ to the class of $\xi_d$ in $K^\times/K^{\times2}$.

**The pairing.** The image of $E(\mathbb Q)/2E(\mathbb Q)$ under $\delta$ lies in the kernel of the Cassels–Tate pairing on $\operatorname{Sel}_2(E)$: a class coming from a rational point is zero in the Tate–Shafarevich group. PARI/GP `ellrank` computes $\operatorname{Sel}_2$ and this pairing on the minimal model of $E$, and the patch [fourth-branch-cassels-tate.patch](fourth-branch-cassels-tate.patch) (Section 2 of [fourth-branch-cassels-tate.md](fourth-branch-cassels-tate.md)) returns bases of $\operatorname{Sel}_2$ and of the kernel as elements of $\mathbb Q[\theta]/\mathrm{pol}(\theta)$, with $\mathrm{pol}$ the cubic of the minimal model. The program checks that $\theta=(\varphi-r)/u^2$, for the change of model $X=u^2X'+r$, is a root of $\mathrm{pol}$, rewrites $\xi_d$ in terms of $\theta$, and finds a prime $p\nmid\operatorname{disc}(\mathrm{pol})$ with a root $\rho$ of $\mathrm{pol}$ modulo $p$ such that the Legendre symbol of the residue at the degree-one prime $(p,\theta-\rho)$ is $+1$ on the kernel generator and $-1$ on $\xi_d$:

| $d$ | $s$ | $(p,\rho)$ |
| --- | ---: | --- |
| $5922522130534995$ | $2$ | $(1000003,140487)$ |
| $46418697034042517306715$ | $4$ | $(1000003,332453)$ |
| $46764363312813753979217424435$ | $2$ | $(1000081,145677)$ |
| $12536877187774609985058111521096547$ | $2$ | $(1000003,468599)$ |
| $366523039469217908571491301144948795$ | $4$ | $(1000003,423469)$ |
| $4187057287570048418060536504953758151699$ | $2$ | $(1000003,509645)$ |

This residue character is a homomorphism on the elements prime to $(p,\theta-\rho)$ and is trivial on squares, so $\xi_d$ is not in the kernel modulo squares. As a check on conventions, at sixty such characters $\xi_d$ agrees with an element of the Selmer group returned by `ellrank`.

Hence $C_d(\mathbb Q)=\emptyset$ for the six classes, and at most $16-2-6=8$ determinant twists remain at any height. The remaining eight classes are not excluded by these arguments. **This step is a machine computation**: it relies on the Selmer group and the pairing computed by `ellrank`, which we did not verify by an independent method. Without it the proof gives at most fourteen twists. The bound $M=1$ of Section 3 does not depend on it. The discussion reported the same six exclusions from a Magma 2.30-1 computation of the pairing; that computation has not been rerun here and is not used.

## Programs

[leaf-determinant-twists.gp](leaf-determinant-twists.gp) (PARI/GP 2.15.4) checks Sections 2 and 3 and the local solubility of the sixteen $C_d$. It ends with `PASS 399 checks` in about a minute:
```sh
gp -q leaf-determinant-twists.gp
```

[leaf-determinant-twists-cassels.sh](leaf-determinant-twists-cassels.sh) checks the SHA-256 digest of the PARI 2.15.4 source tarball, applies [fourth-branch-cassels-tate.patch](fourth-branch-cassels-tate.patch) to `ellrank.c`, compiles a shared object against the installed headers and runs [leaf-determinant-twists-cassels.gp](leaf-determinant-twists-cassels.gp), which checks Section 5 and ends with `PASS 60 checks` in about twenty seconds:
```sh
sh leaf-determinant-twists-cassels.sh /path/to/pari_2.15.4.orig.tar.gz
```

First posted as discussion comments on the book repository.
