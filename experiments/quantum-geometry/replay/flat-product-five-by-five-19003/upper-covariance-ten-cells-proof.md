# Upper coefficient covariance on ten closed residual cells

Use the common collision frame, rank-two skew representation, contraction completion,
and same leading-five coefficient pair in the [inherited geometry](upper-frobenius-parent127-proof.md)
and [upper covariance proof](upper-covariance-parent129-proof.md). The ambient Gram
is real PSD on the real five-by-five product space and satisfies the real product
cap. Its leading five raw eigenvalues, with multiplicities and zero padding, sum
to at least 19003/1000. The proof assumes the inherited physical collision reduction
and membership in a named closed cell.

Use the same (D=2-p_1^2-p_2^2), (h=3/1000+3s^2), and
(Lambda=4-s^2). The same-factor trace bound gives (x_0=q+w_2-7-hge0).
For contradiction, assume (Gamma_2preceq(Lambda+delta)I) with
(delta=1/1000). Its diagonal deficits are (1-(2t-r)-s^2+delta+D) and
(2t-r-h-s^2+delta-D-x_0). On each closed cell let (A,B) be the outward
upper bounds on these diagonal expressions before the terms involving (D,x_0).
The nonnegative true deficits and their determinant give (0le Dle B) and
[
 |C|^2le(A+D)(B-D).
]
The checker verifies (A>B>0) and (B<min(t_{mathrm{lo}},r_{mathrm{lo}},1/2)).
The product on the right decreases on ([0,B]) because its derivative is
(B-A-2D<0).

The inherited geometry uses (f=m_b/(F-h)) in ([0,1]) and supplies a
directed floor for (|T_E|) and a bound (|T_J|^2le VD).
The coordinate guards certify (F-h>0) throughout each closed cell.
Since (C=T_E+T_J), any point of a closed band
([D_{mathrm{lo}},D_{mathrm{hi}}]	imes[f_{mathrm{lo}},f_{mathrm{hi}}])
satisfies
[
 |T_E|lesqrt{(A+D_{mathrm{lo}})(B-D_{mathrm{lo}})}
           +sqrt{VD_{mathrm{hi}}}.
]
The checker rounds both terms outward with integer square roots and checks that their
sum is strictly below the directed floor in all 2,560 bands. The 16 by 16
closed bands per cell cover ([0,B]	imes[0,1]), including all endpoints.
The smallest directed margin lies in
([7639586992,7639586993]/10^{12}) at tag 147 and zero-based band ((0,15)).
Thus each entire named cell forces (lambda_{max}(Gamma_2)>Lambda+delta),
in contradiction with the physical upper compression.

The stage transfers ten whole cells after tag 557 in native order
147, 185, 529, 530, 543, 544, 545, 552, 553, 811. The native manifest
pins each original raw tagged row and R115/R116 ancestry. The replay checks
ordered subtraction and positive-volume disjointness against prior exclusions,
across selected cells, and against the retained cells. Closed contacts preserve
the adjacent cells and are counted by intersection dimension. The resulting
partition has 177,449 excluded leaves and 34,242 residual leaves. Its first
three retained tags are 558, 559, 560. The inclusive 19003/1000 threshold
remains open outside the certified exclusions.
