# Eight-slot real fixed-frame census

For retention $0\le c\le1$, the dephasing operation $D_c$ preserves diagonal entries and multiplies off-diagonal entries by $c$. This experiment counts the path components of real positive semidefinite trace-one matrices fixed by $\rho\mapsto (D_c\rho)^2/\operatorname{tr}((D_c\rho)^2)$, keeping all eight coordinate labels. It separately checks the linear stability index of five rational fixed frames.

Run from the repository root with Python 3.9 or newer.

```shell
python3 -B experiments/octarcon-fixed-frame-census/check_census.py
```

## Components across the parameter range

For each reduced fraction $p=k/m$ with $0<k<m\le8$, each distinct root $t>1$ of $p t^2-c t/(1-c)+(1-p)=0$ specifies an available population type. All slots of that type must form one group. A group of size $m$ contributes $2^{m-1}$ discrete components for $\min(k,m-k)=1$ and a single component otherwise. Its dimension is $(k-1)(m-k-1)$. This uses the fixed-frame classification and the connectivity of real equal-diagonal projection spaces. [Census derivation](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7424190366) · [Cahill, Mixon and Strawn, Corollary 1.3](https://arxiv.org/abs/1311.4748)

Writing $z=(c/(1-c))^2$ makes all boundaries rational. The discriminant vanishes at $4p(1-p)$, and a root can cross one only at $z=1$. The program checks all open chambers and each threshold itself. One calculation convolves the labeled exponential generating factors. The second enumerates all 4,140 partitions of the eight labels and assigns distinct admissible roots to their blocks. It counts the roots after substituting $t=1+y$ using Vieta's relations. Both calculations remove the all-empty allocation. The printed histogram records dimension and component count for each case, with the two endpoint rules checked separately.

At $c=1/2$, both calculations give **50,609 components**, including 49,791 isolated fixed frames and 818 positive-dimensional components. Rational arithmetic here counts components of the real locus.

## Inertia of the full derivative

Let $\sigma=D_c\rho$, $\tau=\operatorname{tr}(\sigma^2)$ and $A(Y)=(\sigma Y+Y\sigma)/\tau$. Each example first checks the entire fixed-point identity. The program builds the symmetric form $A-D_c^{-1}$ in all 36 independent real symmetric coordinates, retaining both off-diagonal entries in the Frobenius product. Congruence by $D_c^{1/2}$ gives $D_c^{1/2}AD_c^{1/2}-I$, so its inertia counts multipliers above, at and below one. Exact symmetric elimination uses a two-coordinate pivot when the remaining diagonal vanishes. Removing the radial multiplier of two gives the normalized 35-dimensional index.

An independent count uses the connected blocks and their pairs of eigenvalues. The five examples cover both sides and the equality case of the five-slot fold, a connected signed rank-two projection together with flat and empty slots, and two signed rank-two projections with cross-component unit multipliers. [Stability formula](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7423980420)

## Arithmetic index and Gram witnesses

The index of an algebraic variety over the rationals is the gcd of the residue degrees of all its closed points. For the rank-two equal-diagonal projection variety on $m\ge2$ slots the index is two precisely when $m$ is odd and every prime dividing it is one modulo four. It is one for all other $m$. Run the witness checker with its default cases, or supply additional sizes.

```shell
python3 -B experiments/octarcon-fixed-frame-census/check_index.py
python3 -B experiments/octarcon-fixed-frame-census/check_index.py 11 17 45 65
```

For even $m$ the rows are repeated planar coordinate axes. For odd $m$ take a triangle and pairs of coordinate axes. The checker verifies the squared row norms and the sum of outer products over the exact quadratic ring $\mathbb Z[\sqrt3]$. These identities give a projection with diagonal $2/m$ by scaling its Gram matrix. The program computes whether its Gram entries actually generate the quadratic field. For each prime $p\equiv3\pmod4$ dividing $m$, it also constructs the cyclic rank-two Fourier projection on $p$ slots, duplicated $m/p$ times. For every cyclic offset it expands the matrix product in $\mathbb Q[X]/(1+X+\cdots+X^{p-1})$ and checks idempotence. Symmetry follows from the frequency pair $1,-1$. The constant diagonal gives the rank. The Galois orbit of the neighbor entry supplies the exact residue degree $(p-1)/2$.

For the exceptional odd sizes, the matching lower bound uses global reciprocity. Over a number field carrying the projection, the scaled image plane has a unit vector and can be written as a quadratic norm. The frame vectors give norm-one elements $z_i$ with $\sum_i z_i^2=0$. At each ramified finite place, conjugation is trivial on residues, so reduction gives $m=0$ in the residue field. If every prime dividing $m$ is one modulo four, $-1$ is locally a square at these places. It is a local norm at every remaining finite place. The quaternion algebra of this quadratic extension and $-1$ consequently ramifies exactly at the real places. Hilbert reciprocity gives an even number of real embeddings and hence even total field degree. This is the written input to the lower bound. [Norm-plane argument and arithmetic classification](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7425187888)

At half retention a five-slot rank-two block leaves three labels. They can all be flat or empty independently, or they can form a signed rank-one triple. This gives $\binom85(2^3+2^2)=672$ index-two components. A component contains at most one block of size five or greater. For the remaining nontrivial ranks with $2k<m\le8$, the checker verifies the two rank-three seven-slot Galois degrees and the rational eight-slot cube Gram in addition to the rank-two witnesses. All other factors have rational sign projections. Subtracting the 672 components from the labeled census gives 49,937 of index one. The rational point question for the seven-slot rank-three block remains open. [Seven-slot zero-cycles](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7425138574)

## Seven-slot reflection with one mirror-plane slot

A rational rank-three equal-diagonal projection on seven labels would give seven unit vectors with a rational Gram matrix and frame operator $(7/3)I$. Consider a reflection fixing one vector $e$ in the plane and exchanging the other six up to sign. Choose representatives of the three pairs so that their plane coordinates agree and their normal coordinates have opposite signs. In three orthogonal axes, the first along $e$ and the second also in the mirror plane, let the coordinates of the three representatives be the rows $x,Y,V$. The Gram model gives a rational quadratic space and a rational reflection, since it permutes the spanning vectors up to sign. Both remaining axes are rational lines. Hence $x$ is rational and each of $Y,V$ is a real scalar multiple of a rational row.

Tightness gives $3\sum_i x_i^2=2$, $x\cdot Y=0$ and $\sum_iY_i^2=\sum_i V_i^2=7/6$. Choose rational representatives $y,v$ of the two directions. For $d_i(w)=2w_i^2/(\sum_h w_h^2)$, unit column length becomes
$$
7\,[d_i(y)+d_i(v)]=12(1-x_i^2),\qquad x\cdot y=0.
$$
Over the 2-adic numbers the first row must be integral. Otherwise clearing its minimal power-of-two denominator would give a primitive ternary sum of squares divisible by four, which is impossible by counting odd coordinates. Rescale $y,v$ to primitive integral triples. A primitive ternary sum of squares has valuation zero or one. For modulus $2^k$, a lift of a coordinate by $2^k$ changes its square by a multiple of $2^{k+1}$. Thus even after canceling the factor two from an even squared norm, the normalized diagonals are determined modulo $2^k$ by the three input residues.

```shell
python3 -B experiments/octarcon-fixed-frame-census/check_reflection.py
```

The checker enumerates all ordered signed residues for $x$ and all primitive ordered signed rows for $y,v$. To avoid a triple Cartesian product, it collects the primitive rows by their three normalized diagonal residues. For each $(x,y)$ the diagonal equations determine which bin supplies $v$. Every matching signed $v$ contributes independently, and the dot product uses the original signed $y$. Modulo 16 the checker finds 3,145,728 triples and prints a witness. Modulo 32 it finds zero among 1,536 first rows and 28,672 primitive choices for each of the other two directions. This rules out the specified reflection orbit over the rationals. The full seven-slot rank-three rational point question remains open. [Seven-slot symmetry classification](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7425876448)

The short certificate permutes the two odd coordinates of $x$ into the first two positions. Its last coordinate is twice an odd unit, so the required sum of normalized diagonal profiles is $(0,0,4)$ modulo 32. Of the 88 distinct primitive profiles only $(0,0,2)$ has its complement in that list. Such a row has first two coordinates divisible by four and its third coordinate odd. Hence $x\cdot y=2\pmod4$. The replay checks both the short certificate and the full signed enumeration.
