# Pointwise real signed Gram defects on a four-plane

This calculation uses the real cap
((x^mathsf{T}Py)^2+(x^mathsf{T}(H+K)y)^2leq|x|^2|y|^2),
where (P,H) are symmetric and (K) is skew. It takes an orthonormal
four-frame in (mathbb R^5). Exchanging (x,y) gives the cap for (H-K).
For each sign and each unit (y) in the four-plane, write (D_s(y)) for
the determinant of (I_2) minus the Gram matrix of (Py,(H+sK)y).
The cap makes that defect matrix positive semidefinite. The signed
fourth-moment identity selects one sign with sphere mean (delta/24),
where (delta) is the aggregate signed slack.

A comparison of quartic moments gives an exact bound. In coordinates with
the target direction first, put mass (1/10) on its two antipodes.
Put mass (3/25) on each of three sets of coordinate squares
((1/6,5/6,0,0)), placing (5/6) in each of the last three positions in
turn. Put the final (27/50) on ((1/6,5/18,5/18,5/18)).
Within each set, average over all independent signs. The fourth powers
average (1/8) and the mixed squares average (1/24). Each monomial odd
in an individual coordinate averages zero. These are the fourth moments
of the unit sphere in dimension four.

For the selected sign, nonnegativity bounds the value at the target
by ten times the sphere mean. Thus (0le D_s(y)le 5delta/12) on
unit directions. Homogeneity restores (|y|^4) for arbitrary (y).
The quartic ((z_1^2-|z|^2/6)^2) attains the factor 10 over the
class of nonnegative quartics. Attainment by a Gram defect is open.
A five-dimensional shift witness has slack zero and six strictly positive
samples for the other sign.

## Commuting symmetric slices

Assume (K=0) and (PH=HP). In a common orthonormal eigenbasis of (P,H),
put (u_i=(p_i,h_i)) and (B_i=I_2-u_i u_i^mathsf{T}). The cap gives
(B_isucceq 0) by taking (y) along that eigenvector. On unit (y) the
defect matrix is (sum_i y_i^2 B_i). The determinant expands into a
nonnegative combination of (y_i^2y_j^2). Its coefficient for (i<j)
is (operatorname{tr}((operatorname{adj}B_i)B_j)ge 0), since both
matrices in the product are positive semidefinite. For (i=j) the
coefficient is (det B_ige 0).

Write (y_i=a_icdot z) in the four-frame, with (|z|=1). For two
nonzero rows, put (c=|a_icdot a_j|/(|a_i||a_j|)). The eigenvalues
of the symmetrized rank-two outer product give a bound of
(|a_i|^2|a_j|^2(1+c)^2/4) for (y_i^2y_j^2). The fourth moments
give its mean as (|a_i|^2|a_j|^2(1+2c^2)/24). The ratio is at
most 9 because (9(1+2c^2)-6(1+c)^2=3(2c-1)^2). A zero row
contributes zero to both values. Summing with the nonnegative
coefficients gives (D(y)le 9(delta/24)=3delta/8) on unit directions.
Here the bound holds for every four-plane, including planes that do
not use subsets of the common eigenbasis.

The replay also checks attainment of factor 9 for one product of
squares. Project the first two coordinate axes onto
(y_1+y_2+y_3=0). The product attains (1/4) in direction
((e_1-e_2)/sqrt{2}) and has mean (1/36). Sharpness for commuting
Gram defects remains open.

Run `python3 -IB experiments/quantum-geometry/replay/flat-product-signed-gram-defect.py`
from the repository root. The replay verifies the exact rational identities
used by these arguments.

[Research #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Pointwise Lean formalization #43191](https://github.com/the-omega-institute/trureturing/issues/43191)
