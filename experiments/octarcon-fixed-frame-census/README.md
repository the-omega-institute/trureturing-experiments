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
