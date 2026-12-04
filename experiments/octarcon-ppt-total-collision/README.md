# Total collision probability with correlated registers

Two registers have eight labels each. Their marginals are real, positive semidefinite density matrices. Each marginal entry $A_{ij}$ depends only on the unordered triple $(i,j,i\mathbin{\mathrm{xor}}j)$. The joint state may be correlated. Among all states with positive partial transpose (PPT), the minimum probability $q$ of measuring the same computational-basis label on the two registers satisfies

$$
0.00957308561833103734717 < q < 0.00957308561833103734718 .
$$

A separable state attains the minimum. The exact value is $z+t$ at the unique zero of the polynomial system in the specified rational box. This is the sum over all eight matching labels. The related probability of seeing two zero labels has its own optimum. [Correlated-input problem](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7413349927) · [Two-zero result](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7413737918)

From the repository root run the verifier with Python 3.10 or newer. The only data file is the ordered list of decimal rational numbers in [center.json](center.json).

~~~sh
python3 experiments/octarcon-ppt-total-collision/check_optimum.py
~~~

## The lower bound

Let $s=\sum_i e_i$ and $S=(|0\rangle\langle s|+|s\rangle\langle0|)/2$. Compatibility gives $A_{0i}=A_{ii}$ and hence $\operatorname{tr}(SA)=1$ for each marginal. Keep this necessary condition. Average a PPT joint state over complex conjugation, exchange of the two registers, simultaneous permutations of their seven nonzero labels, and partial transposes. The average $X$ is positive and preserves total collision, trace, and both local moments. Two matrix entries of $X$ coincide whenever their four indices lie in the same orbit. The function [orbit](system.py) enumerates these 17 classes by fixing zero, renaming the other indices in order of appearance, and taking the minimum over exchanges and partial transposes.

Write $C(X)=\sum_i X_{ii,ii}$ and $M(X)=\sum_{i,j}X_{0i,ji}$. On the averaged state $M(X)$ is the expectation of $S$ on the first register, so $M(X)=1$. The first 17 equations of [system.py](system.py) match the coefficient of each orbit in

$$
C(X)=z\,\operatorname{tr}X+t\,M(X)+
\sum_{g=1}^5\operatorname{tr}\bigl(D_g R_g X R_g^\top\bigr).
$$

The rows of $R_g$ are explicit polynomial vectors built from the four product-ray parameters below. For a family of vectors $f_j$, write $h_j$ for its overlap with the reference product ray and take rows $h_0 f_j-h_j f_0$. A single chosen feature already orthogonal to the ray supplies its own row. The five symmetric $D_g$ have sizes $3,2,1,1,1$. Their 12 independent entries occupy the next coordinates after the four ray parameters in the input file, in upper-triangular row order. The last two coordinates are $z,t$. At the certified root every $D_g$ is positive definite. Thus every feasible PPT state satisfies $C(X)\ge z+t$.

## The attaining preparation

Choose one of the seven nonzero labels $j$. Define unnormalized rays $x,y$ by the ordered amplitudes $(a,b,1)$ and $(c,d,1)$ on label zero, label $j$, and each of the other six labels. Average the projectors of the normalized products over $j$ and both orders of the two factors. This gives a separable state with equal real marginals. In each marginal all entries $A_{0i}$ for $i>0$ agree, all nonzero diagonal entries agree, and all off-diagonal entries on distinct nonzero labels agree. The last polynomial equation imposes

$$
\frac{x_0\sum_i x_i}{\|x\|^2}+\frac{y_0\sum_i y_i}{\|y\|^2}=2.
$$

After averaging, the marginal moment is one. Together with trace one this gives $A_{0i}=A_{ii}$ for every $i>0$, and hence all marginal compatibility conditions. The verifier multiplies each polynomial row of $R_g$ by each of the 14 product vectors and checks that every resulting polynomial has all coefficients zero. All five positive terms in the lower bound therefore vanish.

## Root and interval checks

[interval_root.py](interval_root.py) inverts the exact rational Jacobian at the center. It checks that the map $u\mapsto u-J(\mathrm{center})^{-1}F(u)$ is a contraction mapping the closed box of radius $10^{-24}$ strictly into itself. This isolates a unique real zero of the 18 equations in that box. For each $n$-dimensional dual matrix the checker subtracts $n\,10^{-24}I$ from its value at the center and checks all leading principal minors. This proves positive definiteness throughout the box. Finally it encloses the sum of the last two coordinates and verifies the strict decimal bounds above.
