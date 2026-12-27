# Odd primes that a rational four-cycle table cannot use

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`: the first paragraph (the congruence $3e\equiv7k\pmod p$ and the primes $5,7,11$) and the third paragraph (the odd-valuation norm line at $p=4553453$ and $p=179$).

## Setting

Four anchor columns $a_1,\dots,a_4$ are fixed in $\mathbb Q^3$ with the metric $\operatorname{diag}(1,7,7)$:
$$a_1=(4,32,10),\quad a_2=(24,-12,30),\quad a_3=(25,14,29),\quad a_4=(88,2,-4).$$
Each has squared length $7884$. Write $g_{ij}$ for the normalized inner product $a_i\cdot a_j/7884$. For $j\in\{2,3,4\}$ the four-cycle with missing edges $1j$ and $kl$ ($\{k,l\}=\{2,3,4\}\setminus\{j\}$) keeps the four cross edges $1k,1l,jk,jl$. In a full table the two pairs $\{1,j\}$ and $\{k,l\}$ are scaled by the spectral ratio $r\in\{1,772/675,4/3,773/507\}$: after dividing the second pair by $\sqrt r$, all seven lines have rational projective representatives in one rational positive definite ternary metric $q$, the anchors have norms $1,1,1/r,1/r$, and each of the four cycle readings is $r\,g_e^2$. That a table with rational squared readings has this form is part of `prop-seven-slot-four-cycle-rational-table` in the same appendix; it is a premise here.

A *full rational table* means seven lines $w_1,\dots,w_7$ in $(\mathbb Q^3,q)$ with
$$\sum_{i=1}^7 \frac{w_iw_i^{\mathsf T}q}{q(w_i)}=\frac73\,I \tag{F}$$
(the tight-frame identity of the seven occupied slots), four of them the anchors.

## 1. The trace congruence

**Lemma 1.** Let $p$ be an odd prime at which $q$ is anisotropic. Then $p\ne3$, and $3e\equiv7k\pmod p$, where $k\in\{1,2\}$ and $e$ is the number of lines $w_i$ whose norm $q(w_i)$ has odd valuation.

*Proof.* Over $\mathbb Q_p$, $p$ odd, a ternary form can be diagonalized, and multiplying basis vectors by powers of $p$ makes every diagonal coefficient have valuation $0$ or $1$. In the resulting basis the form is $U\perp pV$ with $U$ and $V$ unimodular, and it is anisotropic exactly when both blocks are nonzero and anisotropic modulo $p$. The form itself is not rescaled, so the valuations of the norms $q(w_i)$ are unchanged. Put $k=\dim V\in\{1,2\}$. Take each $w_i$ primitive in $\mathbb Z_p^3$ and write $w_i=(x_i,z_i)$ with $x_i$ in the $U$-coordinates and $z_i$ in the $V$-coordinates. Then $q(w_i)=U(x_i)+pV(z_i)$. If $x_i\not\equiv0$, then $U(x_i)$ is a unit because $U$ is anisotropic mod $p$, so $v_p(q(w_i))=0$. If $x_i\equiv0$, primitivity makes $z_i\not\equiv0$, so $V(z_i)$ is a unit and $U(x_i)\in p^2\mathbb Z_p$, hence $v_p(q(w_i))=1$. So the valuation is $0$ or $1$, and it is $1$ exactly when $x_i\equiv0$.

Multiply (F) on the right by $q^{-1}$: $\sum_i w_iw_i^{\mathsf T}/q(w_i)=\frac73q^{-1}=\frac73(U^{-1}\perp p^{-1}V^{-1})$.

*First block.* For an even line $x_ix_i^{\mathsf T}/q(w_i)$ is integral. For an odd line $x_i\in p\mathbb Z_p$ and $q(w_i)\in p\mathbb Z_p^\times$, so $x_ix_i^{\mathsf T}/q(w_i)\in p\mathbb Z_p$. Hence the left side is integral, and so is $\frac73U^{-1}$. Since $U^{-1}$ is a nonzero unimodular matrix, $p\ne3$.

*Second block, multiplied by $p$.* $\sum_i p\,z_iz_i^{\mathsf T}/q(w_i)=\frac73V^{-1}$. Even lines contribute $0\bmod p$. For an odd line, $p/q(w_i)=1/(V(z_i)+p^{-1}U(x_i))\equiv1/V(z_i)\pmod p$. Multiply by $V$ and take the trace. Each odd line gives $\operatorname{tr}(z_iz_i^{\mathsf T}V)/V(z_i)=1$, so $e\equiv\frac73k\pmod p$. $\square$

**Corollary 2.** For the four-cycle tables the only odd primes at which $q$ can be anisotropic are $5,7,11$, and at $5$ and $11$ the block $U$ has dimension one.

*Proof.* The squarefree parts of the four ratios $r$ involve only the primes $3,193,773$. If $p$ does not divide that squarefree part, the anchor norms $1,1,1/r,1/r$ have even valuation, so $e\le3$ (only the three completing lines can be odd). Then $3e-7k\in\{-7,-4,-1,2,-14,-11,-8,-5\}$, which is divisible by an odd prime $p>3$ only for $p=5$ ($e=3,k=2$), $p=7$ ($e=0$) and $p=11$ ($e=1,k=2$). For $p=193,773$ we still have $0\le e\le7$ and $0<|3e-7k|\le14<p$. So $k=2$ at $5$ and $11$, and $\dim U=1$. $\square$

**Lemma 3.** At $p=5$ and $p=11$ no four-cycle has a full rational table with $q$ anisotropic.

*Proof.* By Corollary 2, $U=\langle u\rangle$ is one-dimensional. The four anchors have even norm valuation, so after scaling each by a power of $p$ it is a primitive vector $w=(x,z)$ with $q(w)$ a unit, and then $x$ is a unit. For two such anchors $w,w'$,
$$\frac{\langle w,w'\rangle^2}{q(w)q(w')}\equiv\frac{(uxx')^2}{ux^2\cdot ux'^2}=1\pmod p .$$
The left side is a normalized squared inner product, so each of the four cycle readings $rg_e^2$ is a $p$-adic unit congruent to $1$. Then the ratio of any two of them, $g_e^2/g_f^2$, is a unit congruent to $1$. The program lists, for each cycle and each of $p=5,11$, two cycle edges for which this fails: one of $g_e^2,g_f^2$ is divisible by $p$ and the other is a unit, or both are units with different residues. $\square$

Together with the product formula for the even Clifford algebra $C_0(q)$ (ramified at an even number of places; ramified at $\infty$ since $q$ is definite; ramified at an odd prime exactly when $q$ is anisotropic there), the set of finite ramified primes has odd size and lies in $\{2,7\}$. So exactly one of $2$ and $7$ is ramified.

## 2. An odd-valuation norm line

Fix a branch $(j,r,s)$, where $s$ is the sign of the cross entry $g_{jl}$. With $x$ the inner product on the missing edge $1j$ and $y$ on $kl$, and $a,b,c,d$ the cross entries $g_{1k},g_{1l},g_{jk},s\,g_{jl}$, the four principal minors of order three of the scaled anchor Gram matrix are
$$D_1/r,\ D_2/r,\ E_1/r^2,\ E_2/r^2,\qquad D_1=1-x^2-r(a^2+c^2)+2racx,\ \dots$$
(the program checks the identities, and it computes the residues of $x,y$ by inverting the linear coefficients modulo $p$, so it stops if one of them is not a unit; $D_2,E_1,E_2$ are obtained by the substitutions $(a,c)\to(b,d)$, $(x;a,c)\to(y;a,b)$, $(x;a,c)\to(y;c,d)$). The earlier classification of the branches (a separate certificate, not repeated here) gives a finite list for the common square class $b$ of $D_1$ and $D_2$. All four minors displayed above are Gram determinants of three anchors, so each lies in the class of $\det q$, which is $b/r$.

**Proposition 4.** Let $p$ be a prime, $p\notin\{2,3,7\}$, at which $r$ is a unit, $a,b_0,c,d$ are integral (here $b_0$ is the entry $g_{1l}$) and $v_p(b)$ is odd. Suppose that $D_1-D_2$ and $E_1-E_2$, which are linear in $x$ and in $y$, have unit linear coefficients modulo $p$, and that at the residue point they determine the first-pair minor $1-x^2$, the residual determinant $\det T$ and the first-pair minor $L$ of $R=\frac73M-MWM$ are units, and $(-L/p)=-1$. Then no anchor in the class $b$ has three completing lines over $\mathbb Q_p$.

Here $M$ is the scaled anchor Gram matrix, $W=\operatorname{diag}(1,1,r,r)$, and $T=\frac73I-\sum_i a_ia_i^{\mathsf T}q/n_i$ with $n_i=q(a_i)$ is the residual operator, so that the three completing unit columns $c_1,c_2,c_3$ satisfy $\sum c_mc_m^{\mathsf T}q=T$.

*Proof.* The four minors have odd valuation because $v_p(b)$ is odd and $p\nmid r$. Each is a quadratic in $x$ or $y$ with leading coefficient $-1$; since the other coefficients are integral, a non-integral argument would give it even valuation. So $x,y\in\mathbb Z_p$ and all four minors vanish mod $p$. Since $D_1-D_2$ and $E_1-E_2$ are linear, with unit linear coefficients, this fixes the residues of $x$ and $y$.

The first two anchors have Gram determinant $1-x^2$, a unit, so they span a unimodular plane $Q_2$. Its orthogonal complement is a line; scale its generator $e_3$ so that $q=Q_2\perp\langle pu\rangle$ with $u$ a unit (possible because $v_p(\det q)$ is odd, $\det q$ being in the class $b/r$). The other two anchors have integral inner products with the first two, hence integral horizontal coordinates, and unit norm $1/r$; a non-integral vertical coordinate $z$ would give the norm a negative odd valuation. So all anchors are integral, and $T$ is integral on $\mathbb Z_p^2\oplus\mathbb Z_pe_3$. Since $\det T$ is a unit, $T$ is invertible there. For each anchor, $a_i^{\mathsf T}qe_3=pu\,z_i\equiv0$, so $Te_3\equiv\frac73e_3\pmod p$.

Put $H=qT^{-1}$, the metric in which the completing lines are orthonormal ($c_m^{\mathsf T}Hc_n=\delta_{mn}$). Then $H(e_3,e_3)=pu\,(T^{-1}e_3)_3\equiv\frac37pu\pmod{p^2}$, and $H(e_h,e_3)\in p\mathbb Z_p$ for horizontal $e_h$, because the horizontal part of $T^{-1}e_3$ vanishes mod $p$. Mod $p$, the horizontal block of $H$ is $Q_2T_2^{-1}$, where $T_2$ is the operator induced on the quotient plane, while the corresponding block of $R$ in the coordinates of the first two anchors is $Q_2T_2$. Their determinants differ by the square $\det(T_2)^2$, so the horizontal block of $H$ is unimodular with determinant in the class of $L$, and it is anisotropic mod $p$ because $(-L/p)=-1$.

Suppose three completing lines exist over $\mathbb Q_p$: vectors $v_1,v_2,v_3$, pairwise $H$-orthogonal, with $H(v_m,v_m)=q(v_m,v_m)\ne0$. They form a basis, and $\det H$ in this basis is $\prod_mH(v_m,v_m)$ times a square. As $v_p(\det H)$ is odd, some $H(v,v)$ has odd valuation. Take $v=(w,z)$ primitive. If $w\not\equiv0$, the anisotropic horizontal block makes $H(v,v)\equiv H_h(w)$ a unit, an even valuation. So $w\equiv0$ and $z$ is a unit. Then
$$H(v,v)=H_h(w)+2zH(w,e_3)+z^2H(e_3,e_3)\equiv\tfrac37puz^2,\qquad q(v,v)=Q_2(w)+puz^2\equiv puz^2\pmod{p^2}.$$
Equality and division by $p$ give $uz^2\equiv\frac37uz^2$, that is $4\equiv0\pmod p$, impossible. $\square$

The program checks the hypotheses in two cases.

| Branch $(j,r,s)$ | $p$ | classes $b$ with $v_p(b)=1$ | $(x,y)\bmod p$ | $1-x^2$ | $\det T$ | $L$ | $(-L/p)$ |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| $(2,772/675,+)$ | $4553453$ | $2382353281643069$, $1379382550071336951$ | $(4513475,2177825)$ | $21520$ | $1118505$ | $939797$ | $-1$ |
| $(3,773/507,+)$ | $179$ | $39201$, $10100791$ | $(104,47)$ | $104$ | $106$ | $45$ | $-1$ |

So these four classes $b$ are excluded for every height of the anchors and every field of the signed Gram entries. The list of candidate classes $b$ itself is taken from the earlier branch classification and is not recomputed here. On $(3,773/507,+)$ that list is $39,10049,39201,10100791$; the program checks that only the last two have odd valuation at $179$, so the classes $39$ and $10049$ remain.

## Program

[odd-prime-metric-obstructions.py](odd-prime-metric-obstructions.py) uses only the Python standard library and exact arithmetic. Run from the repository root:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/odd-prime-metric-obstructions.py
```

It checks the Gram matrix of the anchors, the prime support of the four ratios, the solutions of $3e\equiv7k$ for all odd primes below $2000$ in the ranges of Corollary 2, the residues of the two edges of each cycle at $5$ and $11$, and every entry of the table above, including the identities between the four minors and $D_1,D_2,E_1,E_2$ and the ranks of $M$ and $R$ mod $p$ (both $2$). It ends with `PASS 63 checks`.

First posted as a discussion comment on the book repository.
