# The three reversed-sign leaf circles

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the paragraph that begins "The metric of the three anchors distinguishes these three circles": the ramified primes $181,19,2$, the exclusion of the first two circles, and the two possible triples of norm classes $\{1,5,2\}$ and $\{1,5,10\}$ on the third.

## Setting

The four anchors $a_1,\dots,a_4$ of squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$ are listed in [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md); $g_{ij}$ is the normalized inner product. In the leaf family one anchor (the *leaf*) moves on the circle of unit vectors with a prescribed inner product with a second anchor (the *centre*), and the other two anchors stay fixed. For a *reversed* circle the sign of the inner product between the two fixed non-centre anchors is reversed. The three reversed circles that have rational points are (leaf, centre) $=(1,2),(3,4),(4,3)$.

For such a circle let $Q$ be the Gram matrix of the three fixed anchors, centre first, the other two in increasing order, with the entry between the last two reversed. All three have norm $1$ in $Q$, and $Q$ is the rational metric of any rational table on that circle (the leaf and the three completing lines are rational projective lines in $(\mathbb Q^3,Q)$). Put $b=1-Q_{12}^2$ and $c=\det Q/b$. Gram–Schmidt from the first two anchors gives $Q\simeq\langle1,b,c\rangle$, so the even Clifford algebra is the quaternion algebra $(-b,-c)$.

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

## Program

[reversed-leaf-circles.py](reversed-leaf-circles.py) uses only the Python standard library and exact arithmetic (prime factors above $10^{12}$ are certified by a Miller–Rabin test with the first twenty prime bases, which is deterministic below $3.3\cdot10^{24}$). Run from the repository root:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/reversed-leaf-circles.py
```

It checks the table of Section 1, the absence of solutions at $181$ and $19$, the coordinates of Section 3 and the mod-$16$ enumeration, and ends with `PASS 29 checks` in well under a second.

First posted as a discussion comment on the book repository.
