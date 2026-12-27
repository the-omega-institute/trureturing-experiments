# The genus-thirteen curve of oriented completions for the original anchors

Supports Appendix J.3.2, proof of `prop-seven-slot-oriented-quartic-cover`, the part on the four original anchors of squared length $7884$: the second fourfold quotient $Y\to W$ and its twelve branch points (Section 1), $J(Y)\sim_{\mathbb Q}E_B\times E_N^3\times A^3$ (Section 2), the splitting of $A$ over the cubic field (Section 3), the reductions at $181$ and $457$ (Section 4), the endomorphism algebras (Section 5) and the automorphism groups with their field of definition (Section 6). The first part of the book's proof (genus thirteen, the unramified fourfold cover of the correlation curve, the deck group $V_4\times S_4$ of the degree-$96$ map to the $L$-line) is used as stated there.

## Setting

In the basis of the first three anchors let $Q$ be their Gram matrix, $v$ the coordinates of the fourth anchor, $D=\tfrac73Q^{-1}-I-vv^{\mathsf T}$ the residual, $H=D^{-1}$ and $K=Q-H$. The program finds $\det D=(169/11)^2$. The characteristic cubic of $DQ$ is a constant times
$$1701560358\,s^3-5104681074\,s^2+4531531137\,s-1010431058,$$
irreducible with discriminant in the square class of $110407250626798019$, so its splitting field $S$ has Galois group $S_3$. Since $DQ$ is self-adjoint for $Q$, its eigenvectors $w_1,w_2,w_3$ (defined over $S$) are $Q$-orthogonal, and from $Qw_i=\lambda_iHw_i$ they are also $H$-orthogonal.

$Y$ is the curve of matrices $Z=(z_1,z_2,z_3)$ with $ZZ^{\mathsf T}=D$, $z_i^{\mathsf T}Qz_i=1$ and $\det Z=169/11$; $W$ is the direction curve, the curve of ordered triples $(l_1,l_2,l_3)$ of pairwise $H$-orthogonal $K$-null lines ([fixed-anchor-table-count.md](fixed-anchor-table-count.md), Lemma 2). The point $l_0=(-91313/131877,\,-109047/131877,\,1)$ lies on the conic $l^{\mathsf T}Kl=0$; projecting from it, $l(x)=(s^{\mathsf T}Ks)\,l_0-2(l_0^{\mathsf T}Ks)\,s$ with $s=(1,x,0)$ parametrizes the conic of first lines. Put
$$N(x)=l^{\mathsf T}Ql,\qquad B(x)=-l^{\mathsf T}H\operatorname{adj}(K)Hl .$$
Then $W$ is the smooth model of $h^2=B(x)$ over the $x$-line. The program checks that $N$ and $B$ are quartics with simple and disjoint zeros. Let $E_B,E_N$ be the Jacobians of $w^2=B$ and $w^2=N$, $X$ the genus three curve $w^2=NB$ and $A=J(X)$.

## 1. The quotient $Y\to W$

Forgetting the signs of the columns maps $Y$ to $W$. Its fibres are the orbits of the group $V_4^{\rm r}$ of sign changes $Z\mapsto Z\operatorname{diag}(\varepsilon)$ with $\varepsilon_1\varepsilon_2\varepsilon_3=1$. Write $n_i=l_i^{\mathsf T}Ql_i$ for representatives $l_i$, defined up to squares, so $z_i=\pm l_i/\sqrt{n_i}$. As the $l_i$ are $H$-orthogonal and $K$-null, $L^{\mathsf T}HL=\operatorname{diag}(n_i)$ for $L=(l_1,l_2,l_3)$, hence $n_1n_2n_3=\det(L)^2/\det D$ is a square, and $\det Z=\det L/\sqrt{n_1n_2n_3}$ fixes its square root. So $\mathbb Q(Y)=\mathbb Q(W)(\sqrt{n_1},\sqrt{n_2})$.

*Branch points.* On the conic $n_1=N(x)$ has four simple zeros, where $B\ne0$, so $n_1$ has eight simple zeros on $W$. At such a point $l_1$ is $H$-isotropic ($l_1^{\mathsf T}Hl_1=l_1^{\mathsf T}Ql_1$ on the conic). The $H$-orthogonal plane of $l_1$ contains $l_1$, which is $K$-null, and exactly two $K$-null lines, distinct because $B\ne0$ (Lemma 2 of the note cited above); so one of $l_2,l_3$ equals $l_1$. The restriction of $H$ to that plane has rank one with radical $l_1$, so the remaining line is not isotropic. Hence at each of these points exactly two of $n_1,n_2,n_3$ vanish, both to odd order since their product with the third is a square. The rational column permutations described in Section 6 permute the three columns transitively, so each of the three pairs of columns occurs at $8\cdot3/2/3=4$ points. At a point where $n_i,n_j$ have odd order the inertia group is the sign change of columns $i,j$. The two classes $n_1,n_2$ have different odd supports, so they are independent modulo squares and $Y$ is geometrically connected. Riemann–Hurwitz gives $2g(Y)-2=4\cdot0+12\cdot2=24$, $g(Y)=13$, the curve of the book.

## 2. The isogeny decomposition over $\mathbb Q$

For a Klein four-group $G=\{1,\sigma_1,\sigma_2,\sigma_3\}$ acting on a curve $C$, Kani and Rosen (Idempotent relations and factors of Jacobians, Math. Ann. 284 (1989), [doi:10.1007/BF01442878](https://doi.org/10.1007/BF01442878)) give
$$J(C)\times J(C/G)^2\sim J(C/\langle\sigma_1\rangle)\times J(C/\langle\sigma_2\rangle)\times J(C/\langle\sigma_3\rangle),$$
over the field of definition of the action.

Let $Y_i=Y/\langle\sigma_{jk}\rangle$, where $\sigma_{jk}$ changes the signs of columns $j,k$; then $\mathbb Q(Y_i)=\mathbb Q(W)(\sqrt{n_i})$. For $i=1$, $\mathbb Q(W)=\mathbb Q(x)(\sqrt B)$ and $n_1=N(x)$, so $\mathbb Q(Y_1)=\mathbb Q(x)(\sqrt B,\sqrt N)$ is biquadratic over $\mathbb Q(x)$ with quadratic subfields $\mathbb Q(x)(\sqrt B)$, $\mathbb Q(x)(\sqrt N)$, $\mathbb Q(x)(\sqrt{NB})$. Kani–Rosen over the $x$-line gives $J(Y_1)\sim_{\mathbb Q}E_B\times E_N\times A$. A rational oriented signed permutation of the columns conjugates $\sigma_{23}$ to $\sigma_{jk}$, so $Y_i\cong Y_1$ over $\mathbb Q$. Kani–Rosen for $V_4^{\rm r}$ on $Y$, with $Y/V_4^{\rm r}=W$, gives $J(Y)\times E_B^2\sim(E_B\times E_N\times A)^3$, hence
$$J(Y)\sim_{\mathbb Q}E_B\times E_N^3\times A^3,\qquad 13=1+3+9 .$$

## 3. The splitting of $A$ over $S$

Let $V_4^{\rm l}$ be the group of matrices acting by $\pm1$ on $w_1,w_2,w_3$ with determinant one. Its elements preserve $Q$, $H$ and $K$ and commute with $DQ$, so they act on $Y$ by $Z\mapsto gZ$, on the conic of first lines and on $W$, over $S$. A nontrivial $g$ fixes on the conic only its points on the fixed eigenline or the fixed plane, so the action on the $x$-line is faithful. For $g\in V_4^{\rm l}$, $g\,l(x)=\lambda_g(x)\,l(gx)$ with a quadratic factor $\lambda_g$, and $N(gl)=N(l)$, $B(gl)=B(l)$; hence $u=N/B$ satisfies $u\circ g=u$. As $u$ has degree four, it is the quotient map of the $x$-line by $V_4^{\rm l}$. On $X$, $w^2=NB$ is $(w/B)^2=u$, so $V_4^{\rm l}$ acts on $X$ fixing $w/B$, with quotient the rational curve $w'^2=u$.

For a nontrivial character $\chi$ let $g_\chi$ generate its kernel and $\tau$ a coordinate on the quotient of the $x$-line by $g_\chi$. Then $u=R(\tau)$ with $R$ of degree two. The quotient map is unramified at the zeros and poles of $u$ (they are simple), and the fixed points of $g_\chi$ are not among them, so $R$ has two simple zeros and two simple poles. Thus $X_\chi=X/\langle g_\chi\rangle$ is the genus one curve $w'^2=R(\tau)$. Kani–Rosen for $V_4^{\rm l}$ on $X$ gives
$$A_S\sim E_1\times E_2\times E_3,\qquad E_i=J(X_{\chi_i}).$$
The nontrivial elements of $V_4^{\rm l}$ correspond to the eigenline they fix, so $\operatorname{Gal}(S/\mathbb Q)=S_3$ permutes them, the characters and the $E_i$ transitively.

## 4. Reductions at $181$ and $457$

At $p=181$ and $p=457$ the product $NB$ stays separable of degree eight and the cubic has three distinct roots modulo $p$; so $p$ splits completely in $S$, and for a prime $\mathfrak p$ of $S$ above $p$ all five curves have good reduction over $\mathbb F_p$. The program takes a fibre of $\bar u=\bar N/\bar B$ with four points in $\mathbb F_p$ and the three Möbius involutions that swap its points in pairs; it checks that they preserve $\bar u$ and form a Klein four-group. A map of degree four has at most four deck transformations, so these are the reductions of $V_4^{\rm l}$. For each involution the program finds $R$ by interpolation, checks that $w^2=\operatorname{num}(R)\operatorname{den}(R)$ is squarefree of degree three or four, and counts points. With $E_B,E_N$ counted directly, the traces $t$ and the square classes of $t^2-4p$ are:

| $p$ | $E_B$, $E_N$ | $E_1,E_2,E_3$ | square classes of $t^2-4p$ |
| --- | --- | --- | --- |
| $181$ | $-10,\ -18$ | $22,\ 6,\ -2$ | $-39,\ -1,\ -15,\ -43,\ -5$ |
| $457$ | $-22,\ -14$ | $-10,\ -34,\ -38$ | $-21,\ -102,\ -3,\ -42,\ -6$ |

The labels of $E_1,E_2,E_3$ at the two primes need not match. As an independent check the sum of the three traces equals the trace of $w^2=NB$ over $\mathbb F_p$, and the sum of their squares equals $p^2+1+6p-\#X(\mathbb F_{p^2})$. No trace is divisible by $p$, so all ten reductions are ordinary.

## 5. Endomorphisms

For an ordinary elliptic curve over $\mathbb F_p$ with trace $t$, all endomorphisms over $\overline{\mathbb F}_p$ form an order in $\mathbb Q(\sqrt{t^2-4p})$.

- *No complex multiplication.* If one of the five curves had complex multiplication by an imaginary quadratic field $F$, every good ordinary reduction would have endomorphism field $F$, at $181$ and at $457$. The two rows of square classes are disjoint.
- *Five geometric types.* An isogeny over $\overline{\mathbb Q}$ is defined over a number field and reduces to an isogeny over a finite extension of $\mathbb F_p$, which would give equal endomorphism fields. The five classes in each row are distinct.

So $E_B,E_N,E_1,E_2,E_3$ are pairwise non-isogenous over $\overline{\mathbb Q}$ and have endomorphism ring $\mathbb Z$, all endomorphisms of $J(Y)_{\overline{\mathbb Q}}$ are defined over $S$, and
$$\operatorname{End}^0_{\overline{\mathbb Q}}J(Y)=\mathbb Q\times M_3(\mathbb Q)\times M_3(\mathbb Q)^3=\mathbb Q\times M_3(\mathbb Q)^4 .$$
The three copies of $E_N$ and of $A$ in Section 2 are related by rational isomorphisms, so $\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)$ acts on this algebra only through the permutation of $E_1,E_2,E_3$, that is, through $\operatorname{Gal}(S/\mathbb Q)=S_3$ acting transitively on the last three factors. Hence $\operatorname{End}^0_{\mathbb Q}A=\mathbb Q$ and
$$\operatorname{End}^0_{\mathbb Q}J(Y)=\mathbb Q\times M_3(\mathbb Q)^2,$$
and the kernel of the Galois action is $\operatorname{Gal}(\overline{\mathbb Q}/S)$: $S$ is the smallest field over which all geometric endomorphisms are defined.

## 6. Automorphisms

The right group $S_4^{\rm r}$ of oriented signed permutation matrices acts by $Z\mapsto ZP$ over $\mathbb Q$ and contains $V_4^{\rm r}$; with $V_4^{\rm l}$ it generates the deck group $V_4^{\rm l}\times S_4^{\rm r}$ of order $96$ of the first part of the proof, which acts faithfully.

*Upper bound.* Let $\varphi:Y\to W$ be the quotient of Section 1 and $\alpha$ a geometric automorphism of $Y$. By Section 5, $E_B=J(W)$ occurs in $J(Y)$ once and is not isogenous to the other factors, so $\operatorname{Hom}(J(Y),J(W))$ is a free group of rank one. For a map $\psi:Y\to W$ of degree four, $\psi_*\psi^*=[4]$ on $J(W)$; this fixes $\psi_*$ in the rank-one group up to sign, so $(\varphi\alpha)_*=\pm\varphi_*$. Two maps from $Y$ to a genus one curve with the same map on Jacobians differ by a translation, so $\varphi\circ\alpha=\beta\circ\varphi$ with $\beta=\pm1$ followed by a translation, and $\alpha\mapsto\beta$ is a homomorphism. The branch locus $\Sigma$ of $\varphi$ (twelve points) is also that of $\varphi\circ\alpha$, so $\beta(\Sigma)=\Sigma$. Since $E_B$ has no complex multiplication, the automorphisms of $W$ are $\pm1$ followed by translations. The translations preserving $\Sigma$ act freely on it, so there are at most twelve, and at most twenty-four maps $\beta$. The kernel of $\alpha\mapsto\beta$ is the deck group $V_4^{\rm r}$ of $\varphi$. Hence $|\operatorname{Aut}Y|\le4\cdot24=96$, and $\operatorname{Aut}_{\overline{\mathbb Q}}Y=V_4^{\rm l}\times S_4^{\rm r}$.

*Rational automorphisms and field of definition.* The matrices of $S_4^{\rm r}$ are rational. $\operatorname{Gal}(S/\mathbb Q)$ permutes the three nontrivial elements of $V_4^{\rm l}$ transitively (Section 3), so only the identity of $V_4^{\rm l}$ is fixed: $\operatorname{Aut}_{\mathbb Q}Y=S_4^{\rm r}$, and the kernel of the Galois action on $\operatorname{Aut}_{\overline{\mathbb Q}}Y$ is $\operatorname{Gal}(\overline{\mathbb Q}/S)$. So $S$ is also the smallest field of definition of all geometric automorphisms.

## Program

[oriented-quartic-cover.py](oriented-quartic-cover.py) uses python-flint 0.9.0 and the anchors of [seven_slot.py](seven_slot.py). Run from the repository root:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/oriented-quartic-cover.py
```

It checks $\det D$, the cubic and its discriminant, the parametrized conic, the quartics $N,B$, and at $181$ and $457$ the Klein group, the genus of each quotient, the five traces and square classes with the consistency checks of Section 4, and the disjointness of the two rows. It ends with `PASS 29 checks` in about a second.

First posted as a discussion comment on the book repository.
