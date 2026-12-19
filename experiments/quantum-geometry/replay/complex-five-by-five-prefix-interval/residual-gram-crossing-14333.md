# A strict complex product-cap bound at 14.333

Let \(M_{\mathbb C}\) be the maximum sum of the five largest eigenvalues of a Hermitian positive semidefinite operator on \(\mathbb C^5\otimes\mathbb C^5\) with expectation at most one on every unit complex product. The skew-mode Gram attains \(12\). Under the crossing, latitude and cofactor reductions below, the R261 exact certificate gives
\[
12\le M_{\mathbb C}<14333/1000=14.333.
\]
The product-basis trace bound is \(25\), so the feasible set is compact. Continuity of the top-five sum gives the strict upper bound once every objective value at or above the trial is excluded. [Skew-mode witness](README.md#a-feasible-gram-attaining-12)

## One pencil for the three crossings

Assume a value at least \(14333/1000\), remove the positive spectral tail in PSD order and factor the truncation into five matrix modes, padding with zeros. The cap is preserved and the new trace \(\tau\) equals the original objective. Complex duality gives a contraction pencil in each of the three tensor index orientations. Write \(m=\tau/5=3-a\) and \(h_i=\|H_i-mI\|_F^2\) for the three marginal Grams. Fix a slot \(i\) minimizing \(h_i\), including in a tie, and put \(y^2=4h_i/5\), \(\Delta=h_j+h_k-2h_i\). For unit coefficient directions let \(X=P(w)^*P(w)\) and \(F=2e_2(X)-4\operatorname{tr}X+6\). The Haar fourth-moment identities and the spectral cube give
\[
0\le a\le A=667/5000,\qquad
\mathbb E\operatorname{tr}(X-X^2)\le a,\qquad
|\operatorname{tr}X-(3-a)|\le y\le4a.
\]
The two side marginals have Rayleigh lower bound \(3-a-\sqrt{y^2+4\Delta/5}\). [Haar estimates](complementary-haar.md) · [Three-pencil reduction](residual-gram-crossing-14334.md#gram-orientation-and-crossing-assumptions)

At any of the three levels \(0<u<1/2\), avoiding a crossing would give a constant count \(N\) of squares above \(u\). The bound \(|\lambda-\mathbf1_{\lambda>u}|\le\lambda(1-\lambda)/u\) gives \(3-A-A/u\le N\le3+A(1/u-1)\), forcing \(N=3\). Over \(\mathbb{CP}^4\), the rank-three right and left spectral bundles satisfy \(E_L\simeq L\otimes E_R\), with \(L\) the tautological line. The rank-two complements have Chern classes \(1+bx+cx^2\), \(x=c_1(L)\). The \(x^4\) term of the inverse vanishes, giving \((2c-3b^2)^2=5b^4\). Integral \(b,c\) must both vanish, contradicting \(c_1(E_L)-c_1(E_R)=3x\). The crossing directions may vary within the fixed pencil, and all share \(a,y,\Delta\). [Earlier crossing derivation](parametric-crossing.md)

| Level \(u\) | Lower count margin above \(2\) | Upper count margin below \(4\) | \(1-5A-u\) |
| --- | ---: | ---: | ---: |
| \(3329/10000\) | \(7754557/16645000\) | \(12195443/16645000\) | \(1/10000\) |
| \(53/250\) | \(62899/265000\) | \(133601/265000\) | \(121/1000\) |
| \(5427/20000\) | \(10175191/27135000\) | \(17414809/27135000\) | \(1233/20000\) |

## Reference window and final latitude inequality

Set \(\gamma=25/24\), \(B=50A^2/3=444889/1500000\). The conditional Haar mean of \(F\) is quadratic in the squared latitude, with quadrature at \(1\) and \(1/6\) of weights \(1/25\) and \(24/25\). The reciprocal-minor estimate at \(v_0=9/40\) and the degree-zero fourth-minor term give, at each crossing,
\[
F_4+5\Delta/6+\gamma y^2+c(u)R\le B,\qquad c(u)=1262u/621.
\]
Here \(R\) is the sum of the four unmarked squares minus two and \(F_4=2+R^2-\sum_{\mathrm{unmarked}}\lambda^2\ge0\). The cube inequalities \(F\ge2e_4-4e_5\ge0\) and \(e_3(\text{unmarked})\ge R\) apply, and the trace gives \(R\ge1-A-u-y>0\). Thus \(Q_u(y)=\gamma y^2+c(u)(1-A-u-y)-B\le0\). At \(57/500\), \(Q_{3329/10000}\) is left of its vertex with excess \(4558513/5175000000\). At \(447/1000\), \(Q_{53/250}\) is right of its vertex with excess \(8127137/8280000000\). The cover uses the closed window \(57/500\le y\le447/1000\). [Reciprocal and latitude estimates](adjugate-cutoff.md) · [Exact guards](14333-inputs/expected/central.json)

At \(s=5427/20000\), remove one marked occurrence and order the four remaining squares \(r_1\ge r_2\ge r_3\ge f\). Take \(h=2381/4000\), \(\delta=2-r_1-r_2\) and \(z=R-h+y\). The budget gives \(R\le39061613/76098600<13/25\), \(z\ge0\) and \(0\le\Delta\le327945232321/6612500000000<1/20\). If \(\delta\ge1/20\), the vector \((1,19/20,R+1/20,0)\) majorizes the unmarked squares and forces \(F_4\) above the budget. Hence \(0\le\delta<1/20\). The bottom entry has squared value \(f\) at the marked direction and squared norm \(q\) on its perpendicular coefficient space. The entry cap gives \(f,q\ge0\) and \(f+q\le1\).

For \(v(y)=7/80+(10/21)(B-\gamma y^2)\) and \(\rho(y)=5/[9(3+2v(y))]\), the fourth-minor degree weights are \(\rho/5,\rho,5\rho\) after the phase average. If \(J_1,J_2\) denote the mean squared coefficients of degrees one and two in the fourth minors, the final crossing requires
\[
\mathcal E=\gamma y^2-B+5\Delta/6+F_4+2sR+
\rho(y)(e_4/5+J_1+5J_2)\le0.
\]
The reciprocal estimate also holds at singular spectra by \(e_5=0\). [Latitude and minor weights](residual-gram-crossing-14334.md#global-window-and-latitude-budget)

## Closed cover

Each row covers the indicated closed intervals and all \(q\in[0,1]\) subject to the cap. Floors are rounded down in units of \(10^{-12}\).

| Region | \(y\) | \(f\) | Floor |
| --- | --- | --- | ---: |
| Left wing and extension | \([57/500,61/200]\) | \([0,7/200]\) | 317897 |
| Central | \([1/4,2/5]\) | \([0,7/200]\) | 585 |
| Right low-\(f\) wing | \([2/5,447/1000]\) | \([0,39/1000]\) | 5043780 |
| Low-\(f\) strip | \([57/500,447/1000]\) | \([7/200,39/1000]\) | 5043780 |
| Scalar band | \([57/500,447/1000]\) | \([19/500,27/250]\) | 55003296 |
| High-\(f\) cap | \([57/500,447/1000]\) | \([43/400,1]\) | 16028 |

Closed children retain their common split face. The left estimate clips \(q_u\) at \(1-f_l\), and a box is discarded only for \(f_l+q_l>1\). The central joint cofactor bound uses \(f_u+q_u<1\), with alternative bounds at the cap. In the low-\(f\) region \(r_3\ge h-y-f>0\), so the retained block is invertible also at \(f=0\). At \(q=0\) any unit vector \(e\) can serve as the perpendicular bottom direction.

Minimizing over the marked coordinate gives the shifted contractions \(A_i'=I-G_i-b ee^*\succeq0\) for the bottom row and column, with \(b=q/(1-f)\) and \(G_i\) the retained row or column Gram. Write \(a_i=e^*A_i'e\) and \(S_f=a_U+a_V\in[0,2(1-b)]\). The compression in direction \(e\) is a contraction \(T=\left(\begin{smallmatrix}m&u\\v&\sqrt q\end{smallmatrix}\right)\) after phase choices, with \(u^2=1-b-a_U\) and \(v^2=1-b-a_V\). For \(q<1\), setting \(g=uv\) and \(d_f=b-q\) gives the disk
\[
 |(1-q)m+\sqrt q\,g|^2\le(a_U+d_f)(a_V+d_f).
\]
On a closed slice \(S_f\in[L_0,U_0]\), the kernel term uses \(L_0\) through its trace gain. The bottom-direction term uses \(U_0\) through \(g^2\ge(1-b)(1-b-U_0)_+\) and the disk radius at most \(U_0/2+d_f\). The disk then bounds \(|g-\sqrt q\,m|\) using \((1-q)(g-\sqrt q\,m)=g-\sqrt q((1-q)m+\sqrt q\,g)\). The two terms occupy orthogonal degree-two monomial groups, so they add in \(J_2\). The first-minor endpoint gain enters \(J_1\). The cofactor tangents check positive remaining \(\delta,z,\Delta\) credits. The checker takes the best available bound on each slice and then the minimum across slices. [Cofactor extraction and complement estimates](residual-gram-crossing-14334.md)

The refined exterior estimate uses the corrected coupled third-moment ceiling \((r+1)S-qS^2/[2(1-q)]\) in its trace and cycle contribution. The diagonal regression records the old shortfall \(6/25\) and the corrected headroom \(4/25\) in \(120Z/q\) units. A bound for \(\Delta\ge1/50\) uses the affine spread credit, while the shifted moments are used on \(0\le\Delta\le1/50\). [Corrected third moment](residual-gram-crossing-14335.md)

On the old residual root \([61/200,89/250]\times[0,9/2500]\times[13/25,18/25]\), write \(L=\delta+z/2+4\Delta/5\). The closed grid gives a positive floor for \(L\ge21/2000\). For \(L<21/2000\), nonnegative slacks give \(\Delta<21/1600\), and the 64-slice cover includes the endpoint \(\Delta=21/1600\). The independent right \(q\)-wing meets this root at \(q=18/25\) and uses thresholds \(37/4000\) and \(37/3200\). The central cover already includes the right wing, and the old residual supplies the controlling floor. [Central audit](14333-inputs/expected/central.json) · [Residual fixture](14333-inputs/expected/residual.json) · [Right wing fixture](14333-inputs/expected/right.json)

The scalar floor in \(f\) has branch quadratic coefficient at most \(-2+\rho/2<0\) on the curved branch and downward slope jumps at both kinks. The two verified faces at \(f=19/500\) and \(f=27/250\) therefore bound the intervening closed band. The band overlaps the low-\(f\) strip on \([19/500,39/1000]\) and the cap on \([43/400,27/250]\). The high-\(f\) estimate keeps both \(fr_3\) and \(R-f\). For \(f\le R/2\) it uses the concave quadratic's endpoint values, and for \(f>R/2\) it uses \(f\le(R+\delta)/2\) and checks the remaining slack credits. [Scalar and cap fixture](14333-inputs/expected/right.json)

## Exact replay and scope

From this experiment directory, use Python 3.10 or later with assertions enabled.

```sh
python3 -IBS verify_residual_gram_crossing_14333.py > replayed.json
cmp replayed.json residual-gram-crossing-14333.replay.json
```

The default replay recomputes the seven arithmetic parts and verifies the byte-exact result. `composition` checks the closed geometry and slack handoff from the pinned component outputs. `--help` lists individual arithmetic parts. The standard-library entry point uses files beside this proof and creates temporary paths for the accepted R261 evaluator. The checked-in fixture is the accepted R261 output. Its \(1,683\) Cartesian strata use a single assigned owner at each point of the closed cover. The independent R261 physical-cap audit uses a finer partition of \(4,301\) strata with overlapping root ownership, including \(407\) that meet \(f+q=1\). Both checks give \(\mathcal E\ge585/10^{12}>0\). [Replay entry point](verify_residual_gram_crossing_14333.py) · [Replay fixture](residual-gram-crossing-14333.replay.json) · [Source pins and native review verdicts](14333-inputs/manifest.json)

The executable certificate verifies finite rational enclosure, slack and face joins, and scalar endpoint checks. The upper-bound implication assumes the analytic rank-five and same-pencil Chern reductions, complex Haar and reciprocal latitude estimates, retained-block cofactor and contraction-disk inequalities, and scalar concavity. The exact maximum, machine formalization of those reductions, and the native Chapter 39 interface obligation remain open.
