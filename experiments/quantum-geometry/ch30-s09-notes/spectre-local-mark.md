# Reading the Mystic mark from tile poses, and the 24 records modulo 7

This note supports the paragraphs "Reading the two-tile mark from tile poses" and the two that follow it in Section 30.9.2 of *Geometric Intuition for Quantum Computing*. It lists the pose tables of the two level-one templates.

## 1. The two templates

Write $\eta=e^{i\pi/6}$ and $(x_0,x_1,x_2,x_3)$ for $x_0+x_1\eta+x_2\eta^2+x_3\eta^3$. These numbers form a ring because $\eta^4=\eta^2-1$. The flat Spectre tile has the vertices $P_0=0$, $P_{i+1}=P_i+\eta^{d_i}$ with

$$
(d_0,\dots,d_{13})=(0,10,1,3,0,2,5,7,4,6,6,8,11,9).
$$

This is the tile of the section's experiment card. It is the tile Tile(1,1) of D. Smith, J. S. Myers, C. S. Kaplan and C. Goodman-Strauss, *A chiral aperiodic monotile* (2023), [arXiv:2305.17743](https://arxiv.org/abs/2305.17743v2).

A pose is an isometry from the reference tile into the patch. All tiles of a template have the form $z\mapsto\eta^k\bar z+t$. The program rebuilds the poses from the seven gluing steps of the card:

| slot | $k$ | $t$ |
| --- | --- | --- |
| 0 | 6 | (0, 0, 0, 0) |
| 1 | 4 | (2, 0, −1, 0) |
| 2 (only in $\Delta$) | 4 | (1, 2, 1, −1) |
| 3 | 2 | (2, 2, −1, −1) |
| 4 | 0 | (1, 2, −2, −1) |
| 5 | 0 | (3, 1, −3, −2) |
| 6 | 10 | (1, 1, −2, −2) |
| 7, first Mystic tile | 2 | (0, −2, −3, 1) |
| 7, second Mystic tile | 1 | (0, −1, 0, −1) |

The $\Gamma$ template has the eight tiles without slot 2. The $\Delta$ template has all nine, and the rules of the other seven types give the same nine poses.

## 2. The three-pose rule

Let $G(z)=P_8+\eta z$. For a pose $F$ let $FG$ be the composition, first $G$ and then $F$. The rule marks $F$ if $FG$ is present and at least one of $FG^{-1}$, $FG^2$ is present.

**Claim 1.** In each template exactly two pairs of tiles have the form $(F,FG)$. They form the chain $F_1$, $F_1G$, $F_1G^2$ of slot 7, second Mystic tile, slot 4. So the marked poses are exactly the two Mystic tiles.

This is a finite check on the table.

**Claim 2.** Let a collection of tiles be divided into blocks. Each block is a copy of one of the two templates. Relative placements are combinations of translations and rotations by multiples of $60^\circ$, and the pose sets of different blocks are disjoint. Then the rule marks exactly the two Mystic tiles of each block.

*Proof.* It suffices that no pair $(F,FG)$ has its two members in different blocks. Suppose $F=f$ lies in one block and $FG=Hg$ in another one, where $f$ and $g$ are poses of the templates and $H$ is the relative placement. Then $H=fGg^{-1}$, so $H$ is one of finitely many isometries. Keeping only rotations by multiples of $60^\circ$ leaves, for the ordered pairs $(\Gamma,\Gamma),(\Gamma,\Delta),(\Delta,\Gamma),(\Delta,\Delta)$, respectively 12, 13, 13 and 14 placements $H$. For each of them the two blocks have a tile pose in common, by the finite check. This contradicts disjointness. So every step $G$ stays inside its block, and Claim 1 applies. $\square$

The ordered pairs cover both directions of a contact. In a substitution hierarchy all placements of one level have the same orientation sign and rotations that differ by multiples of $60^\circ$, so the hypothesis on $H$ holds there.

## 3. The displacement between tile 1 and tile 3

Let the centre of a tile be the mean of its fourteen vertices. In the coordinates of the $\Gamma$ template the displacement from the centre of $F_1$ to the centre of $F_1G^2$ is

$$
v=\frac{36+40\eta-7\eta^2-27\eta^3}{14},\qquad\lvert v\rvert<5 .
$$

The centre lies inside the flat tile. The program counts one crossing of a ray with the boundary, and the distance to each edge is above $1/8$. In a patch with disjoint tile interiors a point query at a centre therefore hits one tile only. The marks at the two centres are 1 and 0. The rule commutes with translations of the whole patch. So $v$ is not a period of the field of marks. For curved edges the same holds as long as the registered centre stays inside its tile.

## 4. The records modulo 7

This section concerns the model instrument of the text. The counts start at $(S,M)=(1,0)$ and follow $S'=7S+6M$, $M'=S+M$. Modulo 7 they return after six steps, and $B_n=S_n+M_n$ runs through $1,1,0,6,6,0$.

For a stride $r\in\lbrace1,2\rbrace$, a starting index $n$ modulo 6 and a mark $b$, the five exponents are $B_{n+rj}+1$ for $j=0,1,2,3$ and $B_n+b$. The readings are $De^{i\phi}\zeta^{e_j}$ with $\zeta=e^{2\pi i/7}$ and one unknown phase $\phi$. Only the differences of the exponents matter. The program finds 12 classes from the first four readings and 24 from all five.

**Claim 3.** In the maximum norm over the five readings, and after the best choice of the two unknown phases, the smallest distance between two different records is $2\lvert D\rvert\sin(\pi/14)$. So every error below $\lvert D\rvert\sin(\pi/14)$ per reading can be corrected.

*Proof.* Let $w$ be the number of steps in the shortest arc of seventh roots that contains all differences of the two exponent lists. The best relative phase puts the centre of this arc at 0. The largest angle is then $\pi w/7$ and the distance is $2\lvert D\rvert\sin(\pi w/14)$. For different records $w\ge1$, and $w=1$ occurs. $\square$

**The prime 7.** Let $D_T$ be the mean of $e^{i\gamma\log7}$ over the ordinates in $(0,T]$, with multiplicity, and $c_T=T\log7/(2\pi\sqrt7\,N(T))$. By the classical Riemann hypothesis (frozen as `D5/S3/Zeros/GRH.riemannHypothesis`), $7^\rho=\sqrt7\,e^{i\gamma\log7}$. Appendix C.1 of *Omega Unification* ([fixed revision](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/omega-unification/en/appendix-c.md#the-landau-sum-with-a-sharp-height-cutoff)) with $x=7$ gives

$$
\lvert D_T+c_T\rvert\le c_T\cdot\frac{2\pi\cdot10^6}{T\log7}\Bigl[7\log^2(21T)+\frac{\log(2T)}{\log7}\Bigr].
$$

At $T=2^{38}$ the factor after $c_T$ is below $3/40$. So $\lvert D_T\rvert\sin(\pi/14)\ge\frac{37}{40}c_T\sin(\pi/14)>c_T/5$. Errors of at most $c_T/5$ in each complex reading are therefore corrected.

In a two-port version with equal amplitudes the two amplitudes have modulus $1/\sqrt2$ for every ordinate. Both ports then always have power $1/2$.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/spectre-local-mark.py` uses integer coordinates in $\mathbb Z[\eta]$, and rational enclosures for lengths, logarithms, $\pi$ and the sine.

First posted as a discussion comment on the book repository.
