# Two further gaps of the Tribonacci chain, and the fillings they select

Appendix O.2.6 of *Geometric Intuition of Quantum Computing* studies the open chain whose bonds follow the Tribonacci word, with hoppings $(t_A,t_B,t_C)=(\rho^2,\rho,1)$. Two families of fillings are treated there: the one that fills the $C$ dimers, and the one that fills all $B$ and $C$ dimers. This note adds two more. They come from pairs of $B$ dimers that are joined by a single $A$ bond. Write $\#B$ and $\#C$ for the numbers of $B$ and $C$ bonds of a chain, $\#BAB$ for the number of occurrences of the factor $BAB$ in its bond word, and

$$n_1=\#C+\#BAB,\qquad n_2=\#C+\#B-\#BAB .$$

1. **Theorem 1** (derivation). For $0<\rho\le1/12$ the spectrum of every finite open chain near $-\rho$ splits into three clusters with $\#BAB$, $\#B-2\,\#BAB$ and $\#BAB$ levels, and exactly $\#C$ levels lie below them. The two intervals $G_1,G_2$ between the clusters contain no eigenvalue of any chain and no point of the bulk spectrum. Exactly $n_1$ and $n_2$ levels lie below them.
2. **Theorem 2** (derivation, with an exact certificate for one hypothesis). Eliminating the $C$ dimers gives larger intervals and a larger range. For $0<\rho\le1/4$ no chain has an eigenvalue in $[-\rho-\tfrac{\rho^2}2+\rho^4,\,-\rho-\tfrac85\rho^3]$, and exactly $n_1$ lie below it. For $0<\rho\le3/10$ no chain has an eigenvalue in $[-\rho+\tfrac32\rho^4,\,-\rho+\tfrac{\rho^2}2-\tfrac{11}{10}\rho^3]$, and exactly $n_2$ lie below it. The widths are at least $3\rho^2/80$ and $7\rho^2/200$.
3. **Theorem 3** (exact computation: interval certificates in rational arithmetic). Call the *$G_i$ statement* for a set of chains the existence of an interval near $-\rho$ that contains no eigenvalue of these chains and has exactly $n_i$ eigenvalues below it. For every $\rho\le403/1000$ the $G_1$ statement holds for all chains, and for every $\rho\le401/1000$ the $G_2$ statement does. For chains with at least $10$ bonds the $G_2$ statement holds for every $\rho\le1/2$. For chains with at least $10$, $20$ and $40$ bonds the $G_1$ statement holds for every $\rho$ up to $0.4471875$, $0.462656328125$ and $0.474082109375$.
4. **Corollary 1** (derivation from Theorems 1 to 3). The bulk operator has a gap of type $G_1$ for every $0<\rho\le0.474082109375$ and a gap of type $G_2$ for every $0<\rho\le1/2$, together with their mirror images. The integrated density of states in these gaps is $\beta^{-3}+\beta^{-5}\approx0.20822$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}\approx0.40880$, where $\beta^3=\beta^2+\beta+1$.
5. **Corollary 2** (derivation). At the particle numbers $n_1$, $n_2$, $N-n_1$ and $N-n_2$ the entropy of every interval of sites is bounded uniformly in the chain, with explicit constants such as $640/(3\rho^2)$ for $n_1$ at $0<\rho\le1/4$ and $1600/(7\rho^2)$ for $n_2$ at $0<\rho\le3/10$. Each further particle adds at most $\log2$.
6. **End states.** In each of these bulk gaps every chain has at most two levels (derivation). At $\rho=0.3$ and $\rho=1/2$, on the chains with $20$ to $40$ bonds and on windows of $600$ bonds, no two levels in the central part of a gap were seen at the same end (floating point).

Section 11 lists what is not proved in this note. In particular, for $0.474082109375<\rho\le1/2$ this note sees the bulk gap of type $G_1$ only in floating point; a [later note](tribonacci-pair-block-bulk-gaps.md) proves it open.

## How the evidence is labelled

- **derivation**: the argument is written out here.
- **exact computation**: a finite statement checked by the replay in exact integer or rational arithmetic. This includes the interval certificates of Theorem 3, whose rational end points are rounded outward.
- **floating point**: a number computed in floating point, given for orientation only.

## Replay

Run the [replay](replay/tribonacci-pair-block-gaps-certificate.py) from the repository root.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-gaps-certificate.py
~~~

The default run needs sympy and python-flint besides the Python standard library. The stages F5a and F5b of `--full` also need numpy, scipy and mpmath. The replay was run with Python 3.13, sympy 1.14, python-flint 0.9, numpy 2.5, scipy 1.18 and mpmath 1.3. The floating-point stages set `OPENBLAS_NUM_THREADS=1` unless it is already set; on a loaded machine extra BLAS threads made them many times slower. Every check prints one line that starts with `[ok]` or `[FAIL]` and ends with its evidence class. Indented lines print the data behind the checks. If every check passes, the last line is `RESULT: as stated` and the exit status is 0; otherwise the last line is `RESULT: FAILED` and the exit status is 1.

The default run consists of the stages D1 to D8 below. It makes 72 checks and took 107 s of wall-clock time on a machine with four cores that was running other jobs; stage D7 takes more than half of it.

| Stage | Content | Evidence |
| :--- | :--- | :--- |
| D1 | the word: substitution, factors, forbidden words, words between two letters $C$, $C$-free factors | exact |
| D2 | the four-site block of an occurrence of $BAB$ | exact |
| D3 | Theorem 1: pivot counts on sample chains at six values of $\rho$, and a control | exact |
| D4 | Theorem 2: the 19 segment words, the two threshold functions, widths and constants | exact |
| D5 | root counts by Descartes' rule on all 3720 factors of length at most 60 | exact |
| D6 | Theorem 3 for all chains | exact |
| D7 | Theorem 3 for chains with at least 10, 20 and 40 bonds | exact |
| D8 | the certificate fails beyond the closing points | exact |

The option `--full` runs the default stages and then the following ones. The option `--only` runs named stages, for example `--only F1a,F2`.

| Stage | Content | Evidence | Time |
| :--- | :--- | :--- | :--- |
| F1a to F1i | Theorem 1 by Descartes' rule at $\rho=1/12,1/13,1/16,1/20,1/40,1/100,2/25,7/90,1/1000$, one value per stage, 17257 chains each | exact | 196, 211, 183, 229, 232, 265, 154, 243 and 452 s |
| F2 | Theorem 2 by Descartes' rule at eleven pairs $(\rho,\text{gap})$, 11202 chains each | exact | 160 s |
| F3 | Descartes counts in three certified boxes, 11202 chains each | exact | 112 s |
| F5a | floating-point observations on short chains (Sections 3, 8 and 10) | floating point | 7 s |
| F5b | floating-point observations on long windows and end states (Section 9) | floating point | 14 s |

Every stage of this table was run once with `--only` on the same machine, and every check passed. The stages were not run together in one `--full` invocation; their times add up to about 41 minutes.

## 1. Setting

The Tribonacci word $W$ is the fixed point of $\sigma\colon A\mapsto AB,\ B\mapsto AC,\ C\mapsto A$ that starts with $A$. A *factor* is a finite word that occurs in $W$. A *chain* has $N\ge1$ sites $0,\dots,N-1$; the bond between sites $j$ and $j+1$ carries the letter $F_j$ of a factor $F$ of length $N-1$, the *bond word*. Every factor is the bond word of a chain. The Hamiltonian is

$$H=\sum_{j=0}^{N-2}t_{F_j}\bigl(\lvert j\rangle\langle j+1\rvert+\lvert j+1\rangle\langle j\rvert\bigr),\qquad t_A=\rho^2,\quad t_B=\rho,\quad t_C=1 .$$

The *bulk operator* is the same expression on $\ell^2(\mathbb Z)$ for a two-sided word all of whose finite factors are factors of $W$. Conjugation with the diagonal matrix $(-1)^j$ turns $H$ into $-H$, so the spectrum of every chain and of the bulk operator is symmetric about $0$.

## 2. Facts about the word

**Lemma 1 (derivation).** In $W$:

1. no two letters from $\{B,C\}$ are adjacent;
2. $AAA$ is not a factor;
3. $CAC$ is not a factor;
4. $BABAB$ is not a factor;
5. $CAA$ and $AAC$ are not factors, so every factor of the form $xAAy$ with letters $x,y$ is $BAAB$;
6. the words $w$ without $C$ such that $CwC$ is a factor are $ABA$, $ABABA$ and $ABAABA$;
7. every factor without $C$ has length at most $6$. These factors are the 19 *segment words*: the empty word, $A$, $B$, $AA$, $AB$, $BA$, $AAB$, $ABA$, $BAA$, $BAB$, $AABA$, $ABAA$, $ABAB$, $BAAB$, $BABA$, $ABAAB$, $ABABA$, $BAABA$ and $ABAABA$.

*Proof.* $W=\sigma(W)$ is a concatenation of the blocks $AB$, $AC$, $A$, the images of the letters of $W$. Every block starts with $A$, and $B$, $C$ occur only as the last letter of a block. This gives 1.

If $A$ is followed by $A$, the first $A$ is not the start of a block $AB$ or $AC$, so it is the block $\sigma(C)$. In $AAA$ the first two letters are therefore two consecutive blocks $\sigma(C)$, which needs $CC$ in $W$, against 1. This gives 2.

In $CAC$ the second $C$ ends a block $AC=\sigma(B)$ whose $A$ is the middle letter, and the first $C$ ends the block before it, again $\sigma(B)$. So $BB$ occurs in $W$, against 1. This gives 3.

In $BABAB$ the two factors $AB$ are blocks $\sigma(A)$, and the first $B$ ends a block, which is again $\sigma(A)$. So $AAA$ occurs in $W$, against 2. This gives 4.

In $CAA$ the letter $C$ ends a block $\sigma(B)$, and the next $A$ is followed by $A$, so it is the block $\sigma(C)$. So $BC$ occurs in $W$, against 1. In $AAC$ the first $A$ is the block $\sigma(C)$ and the second $A$ starts the block $AC=\sigma(B)$, so $CB$ occurs in $W$, against 1. With 2 this gives 5.

For 6, the word between two consecutive letters $A$ of $W$ is the empty word, $B$ or $C$, by 1. The letters $B$ of $W=\sigma(W)$ are the last letters of the blocks $\sigma(A)$, one for each letter $A$. So two consecutive letters $B$ come from a factor $AzA$ with $z$ the empty word, $B$ or $C$, and the word between them is $\sigma(z)A$, that is $A$, $ACA$ or $AA$. In the same way the letters $C$ are the last letters of the blocks $\sigma(B)$. Two consecutive letters $C$ come from a factor $ByB$ with $y$ one of the three words just found, and the word between them is $\sigma(y)A$, that is $ABA$, $ABAABA$ or $ABABA$. The replay finds all three. Before the first $C$ the word $W$ reads $ABA$. So every factor without $C$ is a factor of one of these four words, which gives the bound in 7. The list of the 19 words is the set of factors of $W$ of length at most $6$ without $C$; the replay computes it (exact computation). $\square$

The replay also checks 1 to 5 on all factors of the relevant lengths. It enumerates the factors of length $n$ as the windows of $\sigma^k(x)\sigma^k(y)$, where $xy$ runs over the five factors $AA$, $AB$, $AC$, $BA$, $CA$ of length 2 and $k$ is the least integer with $\lvert\sigma^k(C)\rvert\ge n-1$. A window of length $n$ of $W=\sigma^k(W)$ meets at most two of the blocks $\sigma^k(a)$, so this list is complete (derivation). It finds $2n+1$ factors of every length $n\le60$ (exact computation).

## 3. The gaps at small rho

Call a site a *$B$ site* if one of its bonds is $B$, a *$C$ site* if one of its bonds is $C$, and *free* otherwise. By Lemma 1.1 no site is both. The $B$ bonds pair the $B$ sites into *$B$ dimers*, the $C$ bonds pair the $C$ sites into *$C$ dimers*. A $B$ site has at most one further bond, and that bond is $A$. Two $B$ dimers joined by an $A$ bond form a *pair block*; it corresponds to an occurrence of $BAB$. By Lemma 1.4 a $B$ dimer lies in at most one pair block. So there are $\#BAB$ pair blocks and $\#B-2\,\#BAB$ single $B$ dimers.

Split the sites into the $B$ sites and the rest, and write

$$H=\begin{pmatrix}H_B&V\\V^{*}&H_O\end{pmatrix},\qquad H_O=D+K .$$

- $H_B$ contains the $B$ bonds and the $A$ bonds inside pair blocks. It is the direct sum of one $4\times4$ path matrix with hoppings $(\rho,\rho^2,\rho)$ for every pair block and one $2\times2$ matrix with hopping $\rho$ for every single $B$ dimer. A path with hoppings $(a,b,a)$ has the reflection symmetry; on the symmetric vectors it acts as $\begin{pmatrix}0&a\\a&b\end{pmatrix}$ and on the antisymmetric ones as $\begin{pmatrix}0&a\\a&-b\end{pmatrix}$. So its eigenvalues are $\pm\tfrac b2\pm\sqrt{a^2+b^2/4}$. With
  $$s=\sqrt{\rho^2+\rho^4/4},\qquad \rho\le s\le\rho+\rho^3/8,$$
  the eigenvalues of $H_B$ are $-s-\rho^2/2$ and $-s+\rho^2/2$, each with multiplicity $\#BAB$, the eigenvalue $-\rho$ with multiplicity $\#B-2\,\#BAB$, and the negatives of these.
- $D$ contains the $C$ bonds: eigenvalues $\pm1$, each $\#C$ times, and $0$ on the free sites.
- $K$ contains the $A$ bonds between two sites that are not $B$ sites. Every site has at most two bonds, so every row of $K$ has absolute sum at most $2\rho^2$ and $\lVert K\rVert\le2\rho^2$.
- $V$ contains the $A$ bonds between a $B$ site and a site that is not a $B$ site. A $B$ site has at most one such bond and any site at most two, so by the Schur test $\lVert V\rVert\le\rho^2\sqrt{1\cdot2}=\sqrt2\,\rho^2$.

Let $0<\rho\le1/12$ and

$$\eta=\frac{2\rho^3}{1-3\rho},\qquad I=[-\rho-\rho^2,\,-\rho+\rho^2].$$

For $\rho\le1/12$ one has $\eta\le\tfrac29\rho^2$ and $s-\rho\le\tfrac1{96}\rho^2$. Define the three intervals

$$J_-=[-s-\tfrac{\rho^2}2-\eta,\,-s-\tfrac{\rho^2}2+\eta],\qquad J_0=[-\rho-\eta,\,-\rho+\eta],\qquad J_+=[-s+\tfrac{\rho^2}2-\eta,\,-s+\tfrac{\rho^2}2+\eta],$$

and the two open intervals between them,

$$G_1=\bigl(-s-\tfrac{\rho^2}2+\eta,\ -\rho-\eta\bigr),\qquad G_2=\bigl(-\rho+\eta,\ -s+\tfrac{\rho^2}2-\eta\bigr).$$

Their lengths are $\lvert G_1\rvert=\tfrac{\rho^2}2+(s-\rho)-2\eta\ge\tfrac1{18}\rho^2$ and $\lvert G_2\rvert=\tfrac{\rho^2}2-(s-\rho)-2\eta\ge\tfrac{13}{288}\rho^2$. The three intervals $J_-,J_0,J_+$ are pairwise disjoint because $\lvert G_1\rvert>0$ and $\lvert G_2\rvert>0$. They lie in the interior of $I$ because $\tfrac{\rho^2}2>(s-\rho)+\eta$ (left end of $J_-$) and $\eta<\tfrac{\rho^2}2+(s-\rho)$ (right end of $J_+$). The rational intervals

$$G_1'=\bigl(-\rho-\tfrac{\rho^2}2+\eta,\ -\rho-\eta\bigr)\subset G_1,\qquad G_2'=\bigl(-\rho+\eta,\ -\rho-\tfrac{\rho^3}8+\tfrac{\rho^2}2-\eta\bigr)\subset G_2$$

are the ones the replay uses in stage D3.

**Theorem 1 (derivation).** Let $0<\rho\le1/12$. For every chain:

1. every eigenvalue of $H$ in $I$ lies in $J_-\cup J_0\cup J_+$; in particular $H$ has no eigenvalue in $G_1\cup G_2$;
2. $H$ has exactly $\#C$ eigenvalues below $I$, exactly $\#BAB$ in $J_-$, exactly $\#B-2\,\#BAB$ in $J_0$ and exactly $\#BAB$ in $J_+$. So exactly $n_1$ eigenvalues lie below $G_1$ and exactly $n_2$ lie below $G_2$;
3. the same intervals mirrored at $0$ contain no eigenvalue either, with $N-n_1$ and $N-n_2$ eigenvalues below $-G_1$ and $-G_2$;
4. the bulk operator has no spectrum in $\pm G_1$, $\pm G_2$.

*Proof.* Let $E\in I$. The spectrum of $H_O=D+K$ lies within $2\rho^2$ of $\{-1,0,1\}$. The distance from $E$ to $[-2\rho^2,2\rho^2]$ is at least $\rho-\rho^2-2\rho^2$, and the distance to $[-1-2\rho^2,-1+2\rho^2]$ is at least $1-\rho-\rho^2-2\rho^2\ge\rho-3\rho^2$ because $\rho\le\tfrac12$. So $H_O-E$ is invertible and $\lVert(H_O-E)^{-1}\rVert\le1/(\rho-3\rho^2)$.

By the Schur complement, $H-E$ is invertible exactly when

$$S(E)=H_B-E-\Sigma(E),\qquad\Sigma(E)=V(H_O-E)^{-1}V^{*},$$

is invertible. $\Sigma(E)$ is Hermitian and $\lVert\Sigma(E)\rVert\le2\rho^4/(\rho-3\rho^2)=\eta$. If the distance from $E$ to the spectrum of $H_B$ exceeds $\eta$, then $\lVert(H_B-E)^{-1}\Sigma(E)\rVert<1$ and $S(E)$ is invertible. The points of the spectrum of $H_B$ within $I$ are $-s-\rho^2/2$, $-\rho$, $-s+\rho^2/2$; its other points are positive. So every $E\in I$ outside $J_-\cup J_0\cup J_+$ is not an eigenvalue. This is 1. The same argument works on $\ell^2(\mathbb Z)$, where the Schur complement criterion holds for bounded operators; this gives 4 for $G_1,G_2$.

For 2, put $H_\tau=\begin{pmatrix}H_B&\tau V\\\tau V^{*}&D+\tau K\end{pmatrix}$ for $0\le\tau\le1$. The norms used above only decrease, so for every $\tau$ no eigenvalue of $H_\tau$ lies in $I\setminus(J_-\cup J_0\cup J_+)$; this set contains both end points of $I$. The eigenvalues of $H_\tau$ are continuous in $\tau$, so the number of eigenvalues below $I$ and the number in each of $J_-,J_0,J_+$ do not depend on $\tau$. At $\tau=0$ the matrix is $H_B\oplus D$, and the counts are $\#C$ (the eigenvalue $-1$), $\#BAB$, $\#B-2\,\#BAB$ and $\#BAB$.

For 3 and the mirrored part of 4, conjugate with the diagonal matrix $(-1)^j$. $\square$

**Exact computation.** Stage D3 takes $\rho\in\{1/12,1/13,1/16,1/20,1/40,1/100\}$ and $2632$ windows of $W$ each: the starting positions $0,\dots,199$ for the thirteen numbers of sites $N=2,\dots,10,13,24,44,81$, and eight starting positions for $N=149,274,504,927$. It counts the eigenvalues below eight rational energies: the two end points of $I$ and three points in each of $G_1'$ and $G_2'$. The count below a rational $E$ is the number of negative pivots of $H-E$, computed with exact rationals. All counts equal $\#C$, $n_1$, $n_2$ and $\#C+\#B$. As a control, on the bond word $ABABABA$, which is not a factor of $W$, the count below a point of $G_1'$ is $1$ while $\#C+\#BAB=2$.

A second method checks part 2 on all factors up to a given length. For $\rho=p/q$ the matrix $q^2H$ has an integer characteristic polynomial. It is real-rooted, so Descartes' rule of signs, applied after an exact shift to a rational point $x$, gives the exact number of roots above $x$ (derivation: after the root at $0$ is divided out, the number of sign changes of $g(y)$ bounds the number of positive roots, that of $g(-y)$ bounds the number of negative roots, and the two numbers of sign changes add up to at most the remaining degree; for a real-rooted polynomial the numbers of positive and negative roots add up to exactly that degree, so both bounds are equalities). Bracketing $s$ by $\rho+\rho^3/8-\rho^5/128\le s\le\rho+\rho^3/8$ gives rational points around $J_-$, $J_0$ and $J_+$, and the counts in the eight pieces they cut are as part 2 states. Stage D5 does this at $\rho=1/12$ for all 3720 factors of length at most $60$. The stages F1a to F1i do it, one value of $\rho$ each, at $\rho\in\{1/12,1/13,1/16,1/20,1/40,1/100,2/25,7/90,1/1000\}$ for all 17257 factors of length at most $120$ and of the lengths $150$, $200$, $256$, $300$ and $400$. There is no exception. The words $ABABABA$ and $BABAB$, which are not factors, give counts different from part 2 (exact computation).

The argument stops near $\rho=1/12$. The lengths $\lvert G_1\rvert$ and $\lvert G_2\rvert$ of the formulas above vanish at $\rho\approx0.0924$ and $\rho\approx0.0894$ (floating point; stage F5a). The next section uses a different reduction.

## 4. Eliminating the C dimers

Call the end points of the $C$ bonds *$C$ sites* and all other sites *$P$ sites*. Order the $P$ sites first and write

$$H=\begin{pmatrix}H_P&V\\V^{*}&H_C\end{pmatrix}.$$

- By Lemmas 1.1 and 1.3 no bond joins two $C$ sites of different $C$ dimers. So $H_C$ is the direct sum of one block $\sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ for every $C$ dimer.
- $V$ consists of the $A$ bonds next to a $C$ bond. By Lemma 1.5 no $P$ site lies on two of them, so every site meets at most one bond of $V$.
- $H_P$ is the direct sum of the *segments*: the maximal runs of consecutive $P$ sites with the bonds between them. The bond word of a segment is a factor without $C$, so it is one of the 19 segment words of Lemma 1.7. Between two $C$ bonds it is $B$, $BAB$ or $BAAB$, the word of Lemma 1.6 without its two outer letters $A$; only chain ends produce the other words. Every $B$ bond and every occurrence of $BAB$ lies inside a segment.

Let $-1<E<1$. Then $H_C-E$ is invertible and has exactly $\#C$ negative eigenvalues. The block factorization

$$H-E=\begin{pmatrix}1&V(H_C-E)^{-1}\\0&1\end{pmatrix}\begin{pmatrix}H_P-E+W(E)&0\\0&H_C-E\end{pmatrix}\begin{pmatrix}1&0\\(H_C-E)^{-1}V^{*}&1\end{pmatrix},\qquad W(E)=-V(H_C-E)^{-1}V^{*},$$

and Sylvester's law of inertia give (derivation)

$$\#\{\text{eigenvalues of }H\text{ below }E\}=\#C+\#\{\text{negative eigenvalues of }H_P-E+W(E)\},$$

and $E$ is an eigenvalue of $H$ exactly when $H_P-E+W(E)$ is singular. Since $(\sigma_x-E)^{-1}=(\sigma_x+E)/(1-E^2)$, the matrix $W(E)$ acts on the two $P$ sites attached to the two ends of one $C$ dimer as $-\rho^4(\sigma_x+E)/(1-E^2)$, with eigenvalues $-\rho^4/(1-E)$ and $\rho^4/(1+E)$. At a chain end only one of the two sites may exist, and the entry is then $-\rho^4E/(1-E^2)$, which lies between these values. Different $C$ dimers act on disjoint sites. So

$$-\frac{\rho^4}{1-E}\le W(E)\le\frac{\rho^4}{1+E}.$$

**Criterion (derivation).** Let $-1<E_{lo}<E_{hi}<1$ and

$$T_{lo}=E_{lo}-\frac{\rho^4}{1+E_{lo}},\qquad T_{hi}=E_{hi}+\frac{\rho^4}{1-E_{hi}} .$$

Suppose no segment word has an eigenvalue in $[T_{lo},T_{hi}]$, and let $m$ be the number of eigenvalues of $H_P$ below $T_{lo}$. The functions $E-\rho^4/(1+E)$ and $E+\rho^4/(1-E)$ increase with $E$, so for $E\in[E_{lo},E_{hi}]$

$$H_P-T_{hi}\le H_P-E+W(E)\le H_P-T_{lo}.$$

$H_P-T_{hi}$ has exactly $m$ eigenvalues that are not positive, and $H_P-T_{lo}$ has exactly $m$ negative ones. By the min-max principle $H_P-E+W(E)$ has exactly $m$ negative eigenvalues and none equal to $0$. So the chain has no eigenvalue in $[E_{lo},E_{hi}]$ and exactly $\#C+m$ eigenvalues below it.

**Theorem 2.** Put

- $G_1^\ast=[E_{lo},E_{hi}]$ with $E_{lo}=-\rho-\tfrac{\rho^2}2+\rho^4$, $E_{hi}=-\rho-\tfrac85\rho^3$, for $0<\rho\le\tfrac14$;
- $G_2^\ast=[E_{lo},E_{hi}]$ with $E_{lo}=-\rho+\tfrac32\rho^4$, $E_{hi}=-\rho+\tfrac{\rho^2}2-\tfrac{11}{10}\rho^3$, for $0<\rho\le\tfrac3{10}$.

Then:

1. every chain with $N\ge1$ sites has no eigenvalue in $G_1^\ast$ and exactly $n_1$ below it, and no eigenvalue in $G_2^\ast$ and exactly $n_2$ below it (derivation from the criterion, whose hypothesis is checked by an exact computation);
2. the mirrored intervals $-G_i^\ast$ contain no eigenvalue, and exactly $N-n_i$ eigenvalues lie below them (derivation);
3. the widths are $\lvert G_1^\ast\rvert=\rho^2(\tfrac12-\tfrac85\rho-\rho^2)\ge\tfrac3{80}\rho^2$ and $\lvert G_2^\ast\rvert=\rho^2(\tfrac12-\tfrac{11}{10}\rho-\tfrac32\rho^2)\ge\tfrac7{200}\rho^2$; for $\rho\le\tfrac1{12}$ they are at least $\tfrac{259}{720}\rho^2$ and $\tfrac{191}{480}\rho^2$ (derivation: both brackets decrease in $\rho$; exact values at the end points);
4. for $\rho\le1/12$ the intervals $G_1^\ast$ and $G_2^\ast$ contain $G_1$ and $G_2$ of Theorem 1 (derivation: $s-\rho\le\rho^3/8$ and $2\rho^3\le\eta$ give $-s-\tfrac{\rho^2}2+\eta>-\rho-\tfrac{\rho^2}2+\rho^4$, $-\rho-\eta<-\rho-\tfrac85\rho^3$, $-\rho+\eta>-\rho+\tfrac32\rho^4$ and $-s+\tfrac{\rho^2}2-\eta<-\rho+\tfrac{\rho^2}2-\tfrac{11}{10}\rho^3$).

For $\rho\le1/12$ the lower bounds $259\rho^2/720$ and $191\rho^2/480$ are $6.5$ and $8.8$ times the lower bounds $\rho^2/18$ and $13\rho^2/288$ of Theorem 1.

*Proof of 1.* Each segment word $w$ gives a path matrix $H_w(\rho)$. For $T\in\{T_{lo}(\rho),T_{hi}(\rho)\}$ the determinant $\det(T-H_w(\rho))$ is a rational function of $\rho$. Stage D4 removes the powers of $\rho$ from its numerator and denominator and finds, by exact real-root counting in sympy, that neither has a zero on $[0,\rho_0]$, with $\rho_0=1/4$ for $G_1^\ast$ and $\rho_0=3/10$ for $G_2^\ast$. So no eigenvalue of $H_w(\rho)$ equals $T_{lo}(\rho)$ or $T_{hi}(\rho)$ for $0<\rho\le\rho_0$. The eigenvalues and the thresholds are continuous in $\rho$, so the number of eigenvalues of $H_w$ below $T_{lo}$ and in $[T_{lo},T_{hi}]$ does not depend on $\rho$. At $\rho=1/10$ the stage counts them exactly: none lies in $[T_{lo},T_{hi}]$, and below $T_{lo}$ there are $\#BAB(w)$ for $G_1^\ast$ and $\#B(w)-\#BAB(w)$ for $G_2^\ast$. Summing over the segments of a chain gives $m=\#BAB$ and $m=\#B-\#BAB$. The stage also checks $E_{lo}<E_{hi}$ and $E_{lo}>-1$ on $(0,\rho_0]$. $\square$

A second method checks the conclusion on all factors up to a given length. With Descartes' rule as in Section 3, stage D5 finds no exception on the 3720 factors of length at most $60$ at $\rho=1/4$ (both intervals) and $\rho=3/10$ ($G_2^\ast$). Stage F2 finds none on the 11202 factors of length at most $100$ and of the lengths $200$ and $300$ at $\rho\in\{1/11,1/10,1/8,1/5,1/4\}$ (both intervals) and $\rho=3/10$ ($G_2^\ast$) (exact computation).

## 5. Pivot certificates

**Pivots and signs (derivation).** For a rational $E$ write $H-E=LDL^{*}$ with $L$ unit lower bidiagonal. The pivots are $d_0=-E$ and $d_{j+1}=-E-t_{F_j}^2/d_j$. The pivot $d_j$ depends only on the prefix $u=F_0\cdots F_{j-1}$, which is itself a factor; write $d(u)$. By Sylvester's law of inertia the number of eigenvalues below $E$ is the number of negative pivots, and $E$ is not an eigenvalue if no pivot vanishes. The prefixes of $F$, from the empty prefix to $F$ itself, correspond to the $N$ sites, and $n_1$, $n_2$ are the numbers of prefixes that satisfy the following *sign rules*:

- $G_1$: $d(u)<0$ if $u$ ends with $C$ or with $BAB$, and $d(u)>0$ otherwise;
- $G_2$: $d(u)<0$ if $u$ ends with $C$, or ends with $B$ but not with $BAB$, and $d(u)>0$ otherwise.

If the rule holds for every factor $u$, every chain has exactly $n_i$ eigenvalues below $E$ and $E$ is not an eigenvalue.

**The certificate (derivation of its soundness; the computation is exact).** Fix a box $\rho_a\le\rho\le\rho_b$ and an integer $k$. On the box the squared hoppings lie in $[\rho_a^4,\rho_b^4]$, $[\rho_a^2,\rho_b^2]$ and $\{1\}$. The map $d\mapsto-E-t^2/d$ is monotone in $d$ and in $t^2$ on each side of $0$, so it maps a rational interval that avoids $0$ to an interval whose end points are computed exactly and then rounded outward to the grid $2^{-80}\mathbb Z$. The replay

1. propagates pivot intervals from $d(\varnothing)=-E$ over all factors of length at most $k$, and requires each interval to lie on the side that the rule prescribes;
2. assigns to every factor $s$ of length $k$ the interval found in step 1 and enlarges these intervals until, for every factor $sx$ of length $k+1$, the image of the interval of $s$ under the letter $x$ lies in the interval of the suffix of length $k$ of $sx$;
3. requires every interval of step 2, also one that is never enlarged, to lie on the side that the rule prescribes for its factor.

The rule depends only on the last three letters, and $k\ge3$. By induction on the length, the pivot of every factor lies in the interval of its suffix of length $k$, so the rule holds for every factor. If two energies $E_1<E_2$ pass in the same box, then for every $\rho$ in the box every chain has no eigenvalue in $[E_1,E_2]$ and exactly $n_i$ below it.

**Long chains.** For chains with at least $L_0$ bonds the replay uses the deviation $D(u)=\#\{\text{prefixes }v\text{ of }u\text{ with }d(v)<0\}-n_i(u)$. It propagates intervals over all factors of length at most $K=\max(k,L_0)$, all of which must avoid $0$. It requires $D(u)=0$ for every factor of length $L_0$ and the sign rule for every longer factor, and closes as in steps 2 and 3 with the factors of length $K$. The rule fixes the sign of every pivot after the first $L_0$ bonds, and $n_i$ grows by one exactly at the prefixes where the rule prescribes a negative pivot. So every chain with at least $L_0$ bonds has exactly $n_i$ eigenvalues below $E$, and $E$ is not an eigenvalue.

The boxes and their energies were found by a floating-point search. Boxes of width $1/100$ are bisected until a pair of energies passes. For all chains the energies lie at $30\%$ and $70\%$ of the floating-point common window, at the two ends of the box, of the factors with at most $40$ bonds; for chains with at least $L_0$ bonds the window is that of the factors with $L_0$ to $40$ bonds, and the search tries the fractions $(30\%,70\%)$, $(20\%,55\%)$, $(45\%,80\%)$, $(10\%,40\%)$ and $(60\%,90\%)$ in turn. The search is not part of the replay. The replay certifies each listed box anew at both energies.

**Theorem 3 (exact computation).** For every $\rho$ in each range below there is a certified box containing $\rho$, with rational energies $E_1<E_2$, such that every chain of the stated kind has no eigenvalue in $[E_1,E_2]$ and exactly $n_i$ eigenvalues below it. The mirrored statement follows as in Theorem 1.3. The last column gives the smallest $E_2-E_1$ over the boxes that meet each part of the range, truncated to two digits.

| Gap | Chains | Range of $\rho$ | $k$ | Boxes | Smallest $E_2-E_1$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $G_1$ | all | $[1/4,\ 403/1000]$ | 12 | 72 | $1.6\times10^{-3}$ on $[0.25,0.30]$, $3.2\times10^{-4}$ on $[0.30,0.35]$, $2.3\times10^{-4}$ on $[0.35,0.39]$, $6.1\times10^{-5}$ on $[0.39,0.40]$, $2.0\times10^{-5}$ on $[0.40,0.403]$ |
| $G_2$ | all | $[3/10,\ 401/1000]$ | 12 | 50 | $3.1\times10^{-3}$ on $[0.30,0.35]$, $9.0\times10^{-4}$ on $[0.35,0.39]$, $1.2\times10^{-4}$ on $[0.39,0.40]$, $3.2\times10^{-5}$ on $[0.40,0.401]$ |
| $G_2$ | at least 10 bonds | $[2/5,\ 1/2]$ | 20 | 54 | $6.8\times10^{-3}$ on $[0.40,0.45]$, $3.4\times10^{-3}$ on $[0.45,0.49]$, $2.0\times10^{-3}$ on $[0.49,0.50]$ |
| $G_1$ | at least 10 bonds | $[2/5,\ 1431/3200]$ | 20 | 146 | $5.1\times10^{-4}$ on $[0.40,0.44]$, $1.2\times10^{-6}$ on $[0.44,0.4471875]$ |
| $G_1$ | at least 20 bonds | $[2/5,\ 5922001/12800000]$ | 20, 30 | 321 | $6.5\times10^{-4}$ on $[0.40,0.45]$, $1.5\times10^{-4}$ on $[0.45,0.46]$, $8.0\times10^{-7}$ on $[0.46,0.46265633]$ |
| $G_1$ | at least 40 bonds | $[5922001/12800000,\ 6068251/12800000]$ | 40 | 343 | $2.6\times10^{-4}$ on $[0.46265632,0.47]$, $3.8\times10^{-5}$ on $[0.47,0.47408211]$ |

Here $1431/3200=0.4471875$, $5922001/12800000=0.462656328125$ and $6068251/12800000=0.474082109375$. Stages D6 and D7 certify all 986 boxes. Together with Theorem 2:

- all chains: the $G_1$ statement holds for every $0<\rho\le403/1000$ and the $G_2$ statement for every $0<\rho\le401/1000$;
- chains with at least $10$ bonds: the $G_2$ statement holds for every $0<\rho\le1/2$;
- chains with at least $10$, $20$ and $40$ bonds: the $G_1$ statement holds for every $0<\rho\le0.4471875$, $0<\rho\le0.462656328125$ and $0<\rho\le0.474082109375$.

**Checks of the certificate (exact computation).** With Descartes' rule, stage D5 finds no exception among the 3720 factors of length at most $60$ at $\rho=2/5$ in the boxes of both gaps that end at $2/5$. In the last box of $G_2$ for chains with at least $10$ bonds, at $\rho=1/2$, it finds no exception among the 3621 factors of length $10$ to $60$, and 6 exceptions among the 99 shorter factors. Stage F3 repeats the first check on the 11202 factors of length at most $100$ and of the lengths $200$ and $300$, for both gaps at $\rho=2/5$ and for $G_1$ at $\rho=1999/5000$. Stage D8 shows that the certificate fails where it should. At $\rho=41/100$ it fails for all chains at four energies, at the short factors $BABAC$, $ABAABA$ ($G_1$), $ABABA$ and $ABAB$ ($G_2$). At $\rho=1/2$ it fails for $G_1$ on chains with at least 40 bonds, at a factor of length 40 with deviation 1.

## 6. The bulk operator

**Corollary 1 (derivation).** Let $[E_1,E_2]$ be an interval that, for some $\rho$ and $L_0$, contains no eigenvalue of any chain with at least $L_0$ bonds. Then the bulk operator at this $\rho$ has no spectrum in $(E_1,E_2)$. Hence the bulk operator has no spectrum in the open intervals of Theorem 2, in the intervals $(E_1,E_2)$ of the boxes of Theorem 3, and in their mirror images. In particular it has a gap of type $G_2$ for every $0<\rho\le1/2$ and a gap of type $G_1$ for every $0<\rho\le0.474082109375$, each of width at least the $E_2-E_1$ of the box.

*Proof.* Let $\lambda\in(E_1,E_2)$ lie in the spectrum of a bulk operator $H_x$ and let $0<\varepsilon<\min(\lambda-E_1,E_2-\lambda)$. There is a unit vector $\varphi$ supported on some finite interval $[p,q]$ with $\lVert(H_x-\lambda)\varphi\rVert<\varepsilon$; enlarging the interval, take $q-p\ge L_0$. Let $H'$ be the open chain on the sites $p-1,\dots,q+1$ with the bonds of $x$ between them. Its bond word is a factor of $W$ with at least $L_0$ bonds. Since $\varphi$ vanishes at $p-1$ and $q+1$, $(H'-\lambda)\varphi=(H_x-\lambda)\varphi$, so $H'$ has an eigenvalue within $\varepsilon$ of $\lambda$, inside $[E_1,E_2]$. This is a contradiction. $\square$

In the labelling of the note [tribonacci-gap-filling-area-law.md](tribonacci-gap-filling-area-law.md), these are the gaps with labels $(-1,2,1)$ and $(1,-1,1)$, and the mirror images are their chiral partners $(2,-1,0)$ and $(0,2,0)$ (derivation from Section 7: $\beta^{-3}+\beta^{-5}=-f_A+2f_B+f_C$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}=f_A-f_B+f_C$ with $(f_A,f_B,f_C)=(\beta^{-1},\beta^{-2},\beta^{-3})$).

## 7. Densities

**Lemma 2 (derivation).** The factor $BAB$ has frequency $\beta^{-5}$ in $W$, where $\beta\approx1.83929$ is the real root of $\beta^3=\beta^2+\beta+1$.

*Proof.* An occurrence of $BAB$ in $\sigma(u)$ consists of the last letter of a block $\sigma(A)$ followed by a block $\sigma(A)$, so occurrences of $BAB$ in $\sigma(u)$ correspond one to one to occurrences of $AA$ in $u$. An occurrence of $AA$ in $\sigma(u)$ consists of a block $\sigma(C)$ followed by the first letter of the next block, so occurrences of $AA$ in $\sigma(u)$ correspond one to one to the letters $C$ of $u$ that are not its last letter. The letter $C$ has frequency $\beta^{-3}$, so the length of $\sigma(u)$ is $2\lvert u\rvert-\#C(u)=\beta\lvert u\rvert+o(\lvert u\rvert)$ for prefixes $u$ of $W$, because $2-\beta^{-3}=1+\beta^{-1}+\beta^{-2}=\beta$. So the frequency of $AA$ is $\beta^{-4}$ and that of $BAB$ is $\beta^{-5}$. $\square$

The letters have frequencies $(\beta^{-1},\beta^{-2},\beta^{-3})$, and these frequencies, like that of $BAB$, are uniform: $\#X(F)/\lvert F\rvert$ tends to the frequency of $X$ as $\lvert F\rvert\to\infty$, uniformly in the position of the factor $F$ (derivation). Indeed, with $A_k=\sigma^k(A)$ one has $\sigma^k(B)=A_{k-1}A_{k-2}$, $\sigma^k(C)=A_{k-1}$ and $A_k=A_{k-1}A_{k-2}A_{k-3}$, so $W=\sigma^k(W)$ is a concatenation of blocks $A_{k-2}$, $A_{k-1}$ and $A_k$. A factor of length $n$ consists of at most $n/\lvert A_{k-2}\rvert$ complete blocks and two end pieces shorter than $\lvert A_k\rvert$, and each block boundary creates at most two extra occurrences of $BAB$. The counts in $A_k$ satisfy $\#C(A_k)=\#C(A_{k-1})+\#C(A_{k-2})+\#C(A_{k-3})$ and $\#BAB(A_k)=\#C(A_{k-2})-[A_{k-2}\text{ ends with }C]$, so their ratios to $\lvert A_k\rvert$ converge, because the other two roots of $x^3=x^2+x+1$ have modulus $\beta^{-1/2}<1$. Let $k\to\infty$ with $\lvert A_k\rvert=o(n)$. So along chains whose length tends to infinity,

$$\frac{n_1}N\to\beta^{-3}+\beta^{-5}=-\beta^{-1}+2\beta^{-2}+\beta^{-3}\approx0.20822,\qquad\frac{n_2}N\to\beta^{-2}+\beta^{-3}-\beta^{-5}=\beta^{-1}-\beta^{-2}+\beta^{-3}\approx0.40880 .$$

For $E$ in one of the intervals of Theorems 1 to 3, every chain of the stated kind has exactly $n_i$ eigenvalues below $E$, so the eigenvalue counting function divided by $N$ converges to the density above. This is the value of the integrated density of states of the bulk operator in these gaps, defined as this limit for open chains. The rewriting uses $\beta^{-5}=2\beta^{-2}-\beta^{-1}$, which follows from $1=\beta^{-1}+\beta^{-2}+\beta^{-3}$. Stage D1 checks the two recursions for $\#BAB$ on $\sigma^k(A)$ (exact computation) and the frequency of $BAB$ in $\sigma^{14}(A)$ to four decimals (floating point).

## 8. Entropy

Occupy the $n$ lowest levels of a chain and write $S(I')$ for the entanglement entropy of an interval $I'$ of sites, that is $\operatorname{Tr}h(QRQ)$ on the interval with $h(x)=-x\log x-(1-x)\log(1-x)$, where $R$ projects onto the occupied levels and $Q$ onto the sites of $I'$.

**Corollary 2 (derivation).** Let $[E_1,E_2]$ contain no eigenvalue of a chain, let exactly $n_\ast$ eigenvalues lie below it, and put $w=E_2-E_1$. For every interval $I'$ of sites and every particle number $n$,

$$S(I')\le\frac8w+\log2\,\lvert n-n_\ast\rvert,$$

and the same holds for the mirrored interval with $n_\ast$ replaced by $N-n_\ast$. For the intervals of Theorem 2 this gives, at $n=n_i$,

| Filling | Range | Bound on $S(I')$ |
| :--- | :--- | :--- |
| $n_1$ or $N-n_1$ | $0<\rho\le1/4$ | $640/(3\rho^2)$ |
| $n_1$ or $N-n_1$ | $0<\rho\le1/12$ | $5760/(259\rho^2)\approx22.2/\rho^2$ |
| $n_2$ or $N-n_2$ | $0<\rho\le3/10$ | $1600/(7\rho^2)$ |
| $n_2$ or $N-n_2$ | $0<\rho\le1/12$ | $3840/(191\rho^2)\approx20.1/\rho^2$ |

For $\rho\le1/12$ these improve the bounds $8/\lvert G_1\rvert\le144/\rho^2$ and $8/\lvert G_2\rvert\le2304/(13\rho^2)\approx177.2/\rho^2$ that Theorem 1 gives. For the boxes of Theorem 3 the bound is $8/(E_2-E_1)$ with the box's energies, for the chains that the box covers.

*Proof.* Take $\mu$ at the midpoint of $[E_1,E_2]$. Its distance to the spectrum of the chain is at least $\gamma=w/2$, and exactly $n_\ast$ levels lie below it. Lemma 3 of [tribonacci-gap-filling-area-law.md](tribonacci-gap-filling-area-law.md) gives, for the projection $R$ onto these levels,

$$S(I')\le2\lVert QR(1-Q)\rVert_1\le\frac{\lVert[H,Q]\rVert_1}{\gamma}\le\frac4\gamma=\frac8w .$$

The same estimate is derived in Appendix O.2.6.1 of the book: $C=QRQ$ satisfies $C-C^2=QR(1-Q)RQ$, one has $h(x)\le2\sqrt{x(1-x)}$, and the vertical-line integral of the resolvent commutator gives $\lVert QR(1-Q)\rVert_1\le\lVert[H,Q]\rVert_1/(2\gamma)$ with $\lVert[H,Q]\rVert_1\le4$. Lemma 4 of the same note shows that adding or removing one particle changes every interval entropy by at most $2\log2$. The interlacing in its proof gives $\log2$: the intervals $[\lambda_j,\lambda_j']$ between the old and the new eigenvalues of $QRQ$ have disjoint interiors, $h$ increases by $\log2$ on $[0,\tfrac12]$ and decreases by $\log2$ on $[\tfrac12,1]$, so the increases add up to at most $\log2$, the decreases add up to at most $\log2$, and the change of the entropy is their difference. The mirrored statement follows from the conjugation with $(-1)^j$, which maps the occupied space of the $n$ lowest levels to the orthogonal complement of the occupied space of the $N-n$ lowest levels and preserves every interval entropy. $\square$

Chains that a long-chain box of Theorem 3 does not cover still obey Theorem A of [tribonacci-gap-filling-area-law.md](tribonacci-gap-filling-area-law.md), because the bulk gaps of Corollary 1 are open. With $\mu$ at the midpoint of a box the distance $\delta$ from $\mu$ to the bulk spectrum is at least $(E_2-E_1)/2$, so every chain satisfies $S(I')\le24/(E_2-E_1)+2\log2\,(\lvert n-n_F(\mu)\rvert+2)$, where $n_F(\mu)$ is its number of levels below $\mu$ (derivation).

These bounds are far from sharp. At $\rho=1/12$ the largest interval entropy at the four fillings $n_1,n_2,N-n_1,N-n_2$, over all factors of length at most $14$ and all proper intervals, is $1.3869$, close to $2\log2$ (floating point; stage F5a). At this $\rho$ the bounds of the table are $5760\cdot144/259\approx3202$ for $n_1$ and $3840\cdot144/191\approx2895$ for $n_2$.

## 9. End states

**Rigorous (derivation).** If the bulk spectrum avoids $(\mu-\delta,\mu+\delta)$, then every chain has at most two eigenvalues in this window. This is the argument of Appendix O.2.6.1 of the book and of Lemma 1 of [tribonacci-gap-filling-area-law.md](tribonacci-gap-filling-area-law.md): if there were three, a nonzero combination of their eigenvectors would vanish at both end sites, and extended by zero into a compatible two-sided word it would give $\lVert(H_x-\mu)v\rVert<\delta\lVert v\rVert$. So in every gap of Corollary 1 every chain, also one with fewer than $L_0$ bonds, has at most two levels in $(E_1,E_2)$. The chains covered by Theorems 2 and 3 have none in $[E_1,E_2]$.

**Floating point (stage F5b).** The bulk gap is estimated from the levels of ten windows of $2000$ bonds whose total weight on the $30$ sites at the two ends is below $1/2$. This gives widths $0.0208$ ($G_1$) and $0.0365$ ($G_2$) at $\rho=0.3$, and $0.0225$ and $0.0654$ at $\rho=1/2$. Take the central $90\%$ of each estimated gap, and the 1381 chains formed by all factors of length $20$ to $40$ and by $100$ windows of $600$ bonds. Assign a level in this window to the left or right end if its weight on the first or last $10$ sites exceeds $1/2$. At both values of $\rho$ and for both gaps, no chain has more than two levels in the window and no chain has two levels assigned to the same end. The levels assigned to neither end number $4$, $4$, $22$ and $16$ for $(\rho,\text{gap})=(0.3,G_1),(0.3,G_2),(1/2,G_1),(1/2,G_2)$. In the full estimated window at $\rho=0.3$ for $G_1$ some of these chains have three levels, so that estimate is slightly wider than the bulk gap. That each end carries at most one level in a gap is not proved.

## 10. Where the common gap of finite chains closes

All numbers in this section are floating point (stage F5a).

- The common gap of all chains closes at $\rho\approx0.404274$ for $G_1$, where the lowest level of $ABAABA$ meets the third level of $CABABAC$, and at $\rho\approx0.401392$ for $G_2$, where the second level of $ABABA$ meets the fifth level of $BACABACAB$. The common window of all factors of length at most $60$ is open $2\times10^{-4}$ below these points and closed $2\times10^{-4}$ above them. The certified ranges $403/1000$ and $401/1000$ of Theorem 3 lie within $1.3\times10^{-3}$ and $4\times10^{-4}$ of them.
- Longer chains keep the counts further. The table gives the width of the common window at the index $n_i$ over all factors with at least $L_0$ bonds and at most $60$, together with $100$ windows of $400$ bonds; a negative value means that no common window exists.

| $\rho$ | $G_1$: $L_0=1,7,10,20,40$ | $G_2$: $L_0=1,7,10,20,40$ |
| :--- | :--- | :--- |
| 0.40 | +0.0008, +0.0067, +0.0080, +0.0101, +0.0107 | +0.0004, +0.0249, +0.0279, +0.0292, +0.0294 |
| 0.42 | -0.0032, +0.0033, +0.0051, +0.0076, +0.0085 | -0.0066, +0.0220, +0.0259, +0.0277, +0.0279 |
| 0.45 | -0.0110, -0.0035, -0.0006, +0.0026, +0.0043 | -0.0201, +0.0155, +0.0210, +0.0238, +0.0242 |
| 0.50 | -0.0296, -0.0206, -0.0143, -0.0096, -0.0048 | -0.0517, -0.0023, +0.0070, +0.0125, +0.0135 |

- The bulk gaps remain open at $\rho=1/2$. The gap table of [tribonacci-gap-filling-area-law.md](tribonacci-gap-filling-area-law.md) lists $[-0.63416,-0.61165]$, width $0.0225$, for the label $(-1,2,1)$ and $[-0.43590,-0.37054]$, width $0.0654$, for $(1,-1,1)$ on a chain of $30000$ sites.

## 11. Scope and what is not done

- **The bulk gap of type $G_1$ for $0.474082109375<\rho\le1/2$** is seen only in floating point in this note. A [later note](tribonacci-pair-block-bulk-gaps.md) proves that the bulk gap is open there, and that both bulk gaps are open for every $0<\rho<1$; the statements about finite chains keep the ranges given here. The rest of this item describes the method of this note. The long-chain search stopped at $\rho\approx0.47408$, on a box of width $10^{-5}$, while the common window of the factors of length $40$ was still about $1.25\times10^{-4}$ wide (floating point); a larger $k$ or better energies may push it a little further. The method cannot reach $\rho=1/2$: there the factors of length $40$ to $60$ and the windows of $400$ bonds have no common window at the index $n_1$ (width $-0.0048$, floating point), so no single interval works for all of these chains. Corollary 1 would also follow from chains whose bond words begin and end with prescribed words, since the chain in its proof may be extended at both ends; this has not been tried.
- **At most one end state per end** is seen only in floating point (Section 9). The proved bound is two per chain.
- The end points in Theorem 2 are not optimized. The energies of Theorem 3 are fixed fractions of the floating-point windows, $30\%$ and $70\%$ for all chains, so the certified widths are well below the floating-point widths; for all chains they are at most about $40\%$ of them.
- The argument of Section 3 is the first step of a renormalisation: at energy $-\rho$ the $B$ dimers act as sites of a new chain. The second step is not carried out here. In it the new sites acquire energy shifts of the same order as the new hoppings, so the new chain is not again of the form studied here.
- Nothing is proved about fillings whose chemical potential lies in the bulk spectrum.
- No result here uses the bounded discrepancy of the Tribonacci word; Section 7 uses only the block recursion.
