# Axial-limit frontier for the waist pointer

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing* (chapter 30, page "Information generability and missing-arc gaps"), the table of least cosine gaps under an axial bound and the sentence that follows it: erasing $A$ lets the reports meet at cosine error $25357/40951250$, and keeping $A$ exact multiplies the threshold by $367775/25357$.

Program: [`waist-axial-frontier.py`](waist-axial-frontier.py).

## Setting

The two waist routes give the pointers $j$ and $P=(0,32039,-6840)/32761$, $32761=181^2$. The second arm may use free quarter turns (signed coordinate permutations of determinant $1$) and at most four conjugations by the letters $1\pm2u$, $u\in\{i,j,k\}$, of squared norm $5$. The observer reads $A=i\cdot Q$ and $C=j\cdot Q$ for the presented pointer $Q$.

## Claims and proofs

1. **Reachable points.** Conjugation by $1+2u$ is $v\mapsto(1+2u)v(1-2u)/5$, so each letter multiplies the least denominator by at most $5$, and quarter turns keep it. A word with at most four letters therefore reaches only points $(X,Y,Z)/625$ with $X^2+Y^2+Z^2=625^2$. The program builds the orbit of the six poles under all such words, checks that each letter is the Hamilton conjugation above, and checks that the orbit is exactly the set of integer solutions of $X^2+Y^2+Z^2=625^2$ ($3750$ points). For primitive points at depth $e$ it checks that exactly one letter lowers the power of $5$ (a unique descent), which is the reason the orbit fills the sphere.
2. **The frontier.** The cosine gap to the target is $|C-32039/32761|=|32761Y-625\cdot32039|/(625\cdot32761)$. Minimising over the $3750$ points with $|X|\le625\tau$ gives three steps: gap numerator $367775$ for $|X|<12$, $72926$ for $12\le|X|<41$, $25357$ from $|X|=41$ on, attained at $(0,600,-175)$, $(\pm12,609,-140)$ and $(\pm41,612,-120)$ (exact enumeration). Reduced, the gaps are $14711/819025$, $72926/20475625$, $25357/20475625$.
3. **Witness words.** The program replays words reaching the three listed triples; for the last row it is the quarter turn $j\to i$ followed by $1-2j,1+2i,1-2j,1+2k$.
4. **Separation thresholds.** If the reports of $A$ and $C$ may each move by at most $\epsilon_A,\epsilon_C$, the two hypotheses can be made to report the same pair exactly when some reachable $Q$ has $|A_Q-0|\le2\epsilon_A$ and $|C_Q-C_P|\le2\epsilon_C$ (shift both reports to the midpoint). So separation is guaranteed exactly when $2\epsilon_C$ is below the gap in the row $\tau=2\epsilon_A$. With $A$ erased ($\tau$ unbounded) the threshold for $\epsilon_C$ is half the last gap, $25357/40951250$; with $A$ exact ($\tau=0$) it is half the first gap, larger by the factor $367775/25357$.
5. **Gram rank.** The $k$ components $-6840$ and $-120$ are nonzero, so $(i,j,P)$ and $(i,j,Q)$ both have Gram determinant $Q_k^2>0$.

All arithmetic is exact (integers and fractions). The program also checks the auxiliary common-roll identities quoted in the next paragraph of the book (the factor $722/32761$).

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/waist-axial-frontier.py
```

Standard library only; under a second. Last line `PASS 45 checks`.

First posted as a discussion comment on the book repository.
