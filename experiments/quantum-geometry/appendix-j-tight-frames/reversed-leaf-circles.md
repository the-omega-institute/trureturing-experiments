# The three reversed-sign leaf circles

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the paragraph that begins "The metric of the three anchors distinguishes these three circles": the ramified primes $181,19,2$, the exclusion of the first two circles, and the two possible triples of norm classes $\{1,5,2\}$ and $\{1,5,10\}$ on the third.

## Setting

The four anchors $a_1,\dots,a_4$ of squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$ are listed in [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md); $g_{ij}$ is the normalized inner product. In the leaf family one anchor (the *leaf*) moves on the circle of unit vectors with a prescribed inner product with a second anchor (the *centre*), and the other two anchors stay fixed. For a *reversed* circle the sign of the inner product between the two fixed non-centre anchors is reversed. The three reversed circles that have rational points, taken from a separate computation, are (leaf, centre) $=(1,2),(3,4),(4,3)$.

For such a circle let $Q$ be the Gram matrix of the three fixed anchors, centre first, the other two in increasing order, with the entry between the last two reversed. All three have norm $1$ in $Q$. A *rational table* on the circle consists of the three fixed anchors, a unit leaf with the prescribed inner product with the centre, and three further unit vectors, with frame operator $\frac73I$, such that all squared inner products are rational. The spectral ratio is the original one, because the fixed anchors keep their original inner products. Section 4 proves that in a rational table the leaf and the three completing lines are rational lines of $(\mathbb Q^3,Q)$. So the leaf, whose inner product with the centre is a nonzero rational number, is a rational point of the circle, and Sections 1 to 3 may work with seven rational lines. Put $b=1-Q_{12}^2$ and $c=\det Q/b$. Gram–Schmidt from the first two anchors gives $Q\simeq\langle1,b,c\rangle$, so the even Clifford algebra is the quaternion algebra $(-b,-c)$.

## 1. Ramification

The program computes the squarefree parts and the ramified places of $(-b,-c)$.

| (leaf, centre) | $[b]$ | $[c]$ | finite ramified primes |
| --- | ---: | ---: | --- |
| $(1,2)$ | $882035$ | $30057993185158785$ | $181$ |
| $(3,4)$ | $3867941$ | $175358923465343079$ | $19$ |
| $(4,3)$ | $344267$ | $1910291928376062$ | $2$ |

Ramification can only occur at $2$, at $\infty$ and at primes dividing $bc$; the program factors $[b][c]$ completely and evaluates the Hilbert symbol at each of these places. All three algebras are also ramified at $\infty$, because $Q$ is positive definite.

## 2. The circles $(1,2)$ and $(3,4)$ have no rational table

A ternary form is anisotropic at an odd prime $p$ exactly when $p$ ramifies in its even Clifford algebra. So $Q$ is anisotropic at $p=181$, respectively $p=19$. Lemma 1 of [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md) applies to the seven lines of a rational table: $3e\equiv7k\pmod p$ with $k\in\{1,2\}$, where $e$ counts the lines whose norm has odd valuation. The four anchors (three fixed ones and the leaf) are unit vectors of $Q$, so $e\le3$, and $3e-7k$ lies in $\{-7,-4,-1,2,-14,-11,-8,-5\}$. None of these is divisible by $181$ or $19$. Hence no leaf parameter on these two circles gives a rational table. This uses only the three fixed anchors, so it holds for every value of the leaf parameter and every field of the signed Gram entries.

## 3. The circle $(4,3)$: norm classes modulo $16$

Here $(-b,-c)$ is ramified exactly at $2$ and $\infty$, like $(-1,-1)$. Ternary positive definite forms over $\mathbb Q$ are similar exactly when their even Clifford algebras agree, so $Q$ is similar to $x^2+y^2+z^2$. In these coordinates the three fixed anchors are rational vectors of a common norm $n=5548867386$; the program lists them and checks that their Gram matrix is $nQ$.

The leaf is $v(t)=d\,c_0+\bigl((1-kt^2)e+2th\bigr)/(1+kt^2)$, where $c_0$ is the centre, $d=g_{34}=1584/7884$, $e\perp c_0$ with $|e|^2=n(1-d^2)$, $h\perp c_0,e$ with $|h|^2=k|e|^2$, and $k=101349176/850780179$. The program checks these relations, so $|v(t)|^2=n$ and $v(t)\cdot c_0=dn$ for every $t$, and $t\in\mathbf P^1(\mathbb Q)$ runs over all rational points of the circle.

**Integral projections.** For a primitive $w\in\mathbb Z_2^3$, $s=w\cdot w$ has $v_2(s)\in\{0,1\}$ (three odd coordinates give $s\equiv3\pmod8$, two give $s\equiv2\pmod4$, one gives $s$ odd). So $P(w)=2ww^{\mathsf T}/s$ is $2$-integral. Modulo $16$ it depends only on $w\bmod16$: replacing $w$ by $w+16x$ changes $s$ by a multiple of $32$ and $P(w)$ by a multiple of $2^{1+5-2}$ and of $2^{5-1}$. The square class of $ns$ depends only on $s\bmod32$, hence on $w\bmod16$. Dividing $w$ by its first odd coordinate (a unit) changes neither $P(w)$ nor the class, so the vectors $w\bmod16$ whose first odd coordinate is $1$ and whose earlier coordinates are even represent every primitive line.

**The tight-frame identity modulo 16.** Seven lines $w_i$ form a table exactly when $\sum_iP(w_i)=\frac{14}3I$. Subtract the three fixed anchors. For the leaf, the program evaluates $v(t)$ at $t=a/b$ in the two charts $(a,1)$, $a\bmod128$, and $(1,b)$, $b$ even $\bmod128$, which together cover $\mathbf P^1(\mathbb Q_2)$. Every value is $2$-integral. If $y=X/D$ with $2$-integral numerator and denominator polynomials and $y$ integral, then shifting $t$ by $128$ changes $X$ and $D$ by multiples of $128$ and $y$ by $128(\alpha-\beta y)/D'$, where $v_2(D')=v_2(b^2+ka^2)\le3$; so $y\bmod16$, and with it $P(v(t))=2v v^{\mathsf T}/n\bmod16$ ($n/2$ is odd), depends only on $t\bmod128$ in each chart. This leaves four residue targets for the sum of the three completing projections. Since every $P(w)$ has trace $2$, comparing five of the six entries suffices.

**Result.** Enumerating all residues of three completing lines, grouped by the $2$-adic class of $n\,w\cdot w$, a target is met only for the multisets of classes $\{1,5,2\}$ and $\{1,5,10\}$ in $\mathbb Q_2^\times/\mathbb Q_2^{\times2}$. Relative to the unit anchors these are the norm classes of the three completing lines. Each completing line has a nonzero inner product with some anchor, so the signed readings of a table recover the square roots of these norms. Both multisets contain $5$ and one of $2,10$, so the field of the signed Gram entries contains $\mathbb Q_2(\sqrt2,\sqrt5)$ at the place $2$, and its global degree is at least four.

## 4. Rationality of the seven lines

**Proposition.** Let $u_1,u_2,u_3$ be three of the four anchors, with the sign of one inner product either kept or reversed, and let $Q$ be their Gram matrix. If four unit vectors $w_1,\dots,w_4$ satisfy $\sum_iu_iu_i^{\mathsf T}+\sum_mw_mw_m^{\mathsf T}=\frac73I$ and all squared inner products among the seven vectors are rational, then every line $[w_m]$ is rational in the basis $u_1,u_2,u_3$.

*Proof.* Work in coordinates of the basis $u_1,u_2,u_3$, so that $\sum_mw_mw_m^{\mathsf T}=D_0=\frac73Q^{-1}-I$. For $\{i,j,l\}=\{1,2,3\}$ choose rational vectors
$$N_i\perp u_j,u_l,\qquad M_i\perp N_i,u_i,\qquad T_i\perp N_i,M_i .$$

*Shape of a non-rational line.* Let $w=w_m$ have a non-rational direction. The numbers $\langle w,u_i\rangle$ are square roots of rational numbers, so $w$ has a conjugate $w'\ne\pm w$ with $\langle w',u_i\rangle=\pm\langle w,u_i\rangle$ and $|w'|=1$. The nonzero vectors $w-w'$ and $w+w'$ are orthogonal. Each $u_i$ is orthogonal to at least one of them, and neither is orthogonal to all three. So for some $i$ one of them is orthogonal to $u_j,u_l$ and is a multiple of $N_i$; the other is orthogonal to $u_i$ and to $N_i$ and is a multiple of $M_i$. Hence $w=\xi N_i+\eta M_i$ with $\xi\eta\ne0$. Say that $w$ has type $i$. Here $\xi^2$ and $\eta^2$ are rational, since $\langle w,u_i\rangle=\xi\langle N_i,u_i\rangle$, and $\langle w,u_j\rangle=\eta\langle M_i,u_j\rangle$ and the same with $l$. The product $\xi\eta$ is irrational, otherwise the direction is rational. With $P(n)=nn^{\mathsf T}/(n^{\mathsf T}Qn)$ and $S_i=N_iM_i^{\mathsf T}+M_iN_i^{\mathsf T}$,
$$ww^{\mathsf T}=P(M_i)+\alpha\bigl(P(N_i)-P(M_i)\bigr)+\xi\eta S_i,\qquad\alpha\in\mathbb Q. \tag{1}$$
If $z$ is a rational line and $\langle z,w\rangle^2/|z|^2$ is rational, then $2\xi\eta\langle z,N_i\rangle\langle z,M_i\rangle$ is rational, so $z\perp N_i$ or $z\perp M_i$.

*Cancellation.* The irrational numbers $\xi\eta$ have rational squares and trace zero. Taking the trace of $\sum w_mw_m^{\mathsf T}=D_0$ from a multiquadratic field, the rational parts of (1) add up to $D_0$ and $\sum\xi_m\eta_mS_{i(m)}=0$. Any two of $S_1,S_2,S_3$ are linearly independent (checked). So if at most two types occur, each occurring type occurs at least twice. In particular there cannot be exactly one non-rational line. Let $m_i$ be the number of lines of type $i$.

*Four non-rational lines.* Then $D_0-\sum m_iP(M_i)$ lies in the span of the matrices $P(N_i)-P(M_i)$ with $m_i>0$. The program checks that this fails for all $15$ triples with $m_1+m_2+m_3=4$.

*Three non-rational lines, not all of one type.* The types are then $1,2,3$, once each. The fourth line $z$ is rational and for each $i$ orthogonal to $N_i$ or $M_i$. The program lists the lines $z$ that satisfy one of the $8$ systems and checks that $D_0-P(z)-\sum P(M_i)$ is not in the span of the three matrices $P(N_i)-P(M_i)$.

*Two or three non-rational lines, all of type $i$.* Use the orthogonal axes $N_i,M_i,T_i$. The non-rational lines lie in the plane $\langle N_i,M_i\rangle$. Every rational $w_m$ lies in $\langle M_i,T_i\rangle$ or in $\langle N_i,T_i\rangle$. The anchor $u_i$ lies in $\langle N_i,T_i\rangle$, and $u_j,u_l$ lie in $\langle M_i,T_i\rangle$. The mixed $(N_i,T_i)$ entry of $\sum=\frac73I$ is zero. Its contribution from $u_i$ is nonzero (checked), so a rational $w_m$ in $\langle N_i,T_i\rangle$ must cancel it. Likewise the $(M_i,T_i)$ contribution of $u_j,u_l$ is nonzero (checked) and needs a rational $w_m$ in $\langle M_i,T_i\rangle$. A line in both planes is $[T_i]$ and contributes to neither. So there are exactly two non-rational lines, one rational line $z_1$ in the first plane and one $z_2$ in the second. Writing $u_i=(\cos\alpha,\sin\alpha)$ and $z_1=(\cos\beta,\sin\beta)$ in the first plane, $\sin2\beta=-\sin2\alpha$, so $z_1$ is the reflection of $u_i$ in an axis or is orthogonal to $u_i$. For each of the two choices the $(T_i,T_i)$ entry gives the squared $T_i$-component $\tau$ of $z_2$, and the square of the $(M_i,T_i)$ contribution of $z_2$ must be $\tau(1-\tau)$. The program checks that this equation fails in both cases. $\square$

The checks run over the four choices of three anchors and both signs, so they cover all reversed and all original circles.

## Program

[reversed-leaf-circles.py](reversed-leaf-circles.py) uses only the Python standard library and exact arithmetic (prime factors above $10^{12}$ are certified by a Miller–Rabin test with the first twenty prime bases, which is deterministic below $3.3\cdot10^{24}$). Run from the repository root:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/reversed-leaf-circles.py
```

It checks the table of Section 1, the absence of solutions at $181$ and $19$, the coordinates of Section 3, the mod-$16$ enumeration and the finite checks of Section 4, and ends with `PASS 61 checks` in well under a second.

First posted as a discussion comment on the book repository.
