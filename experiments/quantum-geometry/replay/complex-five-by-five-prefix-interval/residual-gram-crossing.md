# Strict complex raw Gram bound \(143357/10000\)

Let \(M_{\mathbb C}\) be the maximum of the sum of the five largest eigenvalues of a positive semidefinite Hermitian Gram on \(\mathbb C^5\otimes\mathbb C^5\) whose expectation on every unit complex product is at most one. Then \(12\le M_{\mathbb C}<143357/10000=14.3357\). The lower bound is attained by the finite witness in this directory. The upper bound uses the Chern crossing, reciprocal and latitude inequalities of #3423 and the adjugate and surplus estimates of #3431. The refinements below give a narrower spread window, a sharper quadratic cofactor weight and a third Haar moment bound on the residual Gram cancellation. [Witness attaining 12](README.md#a-feasible-gram-attaining-12) · [Chapter 39, issue #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

The degree-two latitude and adjugate formulas come from the fourth-minor estimate. The row and column signal and complement estimates use the joint complex Haar moments. The two-level argument gives the choice of a common pencil and the first-order compatibility term. The residual cofactor proof gives the scalar, high-\(f\), three-plane, disk and surplus estimates used here. [Fourth-minor and latitude estimates](adjugate-cutoff.md) · [Joint Haar moments](complementary-haar.md#joint-haar-moments) · [Two-level proof](parametric-crossing.md) · [PR #3423](https://github.com/the-omega-institute/trureturing-experiments/pull/3423) · [Residual cofactor proof](residual-cofactor-crossing.md) · [PR #3431](https://github.com/the-omega-institute/trureturing-experiments/pull/3431)

## Same-pencil crossings

Suppose the top-five sum is \(\tau\ge143357/10000\). Rank-five truncation preserves the cap and has trace \(\tau\). Factor it into five matrix modes, padding with zeros, and fix the least-spread orientation of #3431 for all three crossings. With \(a=3-\tau/5\), that construction gives \(0\le a\le A\), \(0\le y\le4A\), and a nonnegative side spread \(\Delta\), where
\[
A=6643/50000,\qquad B=50A^2/3=44129449/150000000,\qquad \gamma=25/24.
\]
For each \(\sigma\in\{67/200,53/250,5427/20000\}\), the rational guards \(0<\sigma<1/2\), \(2<3-A-A/\sigma\), \(3+A(1/\sigma-1)<4\) and \(1-5A-\sigma>0\) hold. Avoidance would force a rank-three spectral gap in the fixed pencil. The Chern obstruction applies at each level, giving separate crossing directions with common \(a,y,\Delta\). Remove one occurrence of \(\sigma\) from the squared singular values and write \(r_1\ge r_2\ge r_3\ge f\) for the four remaining squares. With \(R=r_1+r_2+r_3+f-2\) and \(F_4=2+R^2-r_1^2-r_2^2-r_3^2-f^2\ge0\), the constant reciprocal and latitude estimates give
\[
B\ge F_4+\tfrac56\Delta+\gamma y^2+c(\sigma)R,\qquad
c(\sigma)=\sigma\left(2+\frac1{9(3+9/20)}\right),\qquad
R\ge1-A-\sigma-y.
\]
The necessary quadratic inequality \(P_\sigma(y)=\gamma y^2+c(\sigma)(1-A-\sigma-y)-B\le0\) follows from \(F_4,\Delta\ge0\). At \(\sigma=67/200\), its vertex is \(42277/129375>123/1000\), and \(P_\sigma(123/1000)=464969/4600000000>0\). The quadratic decreases to its vertex, excluding \(0\le y\le123/1000\). At \(\sigma=53/250\), its vertex is \(133772/646875<11/25\), and \(P_\sigma(11/25)=984973/6210000000>0\). The quadratic increases after its vertex, excluding \(11/25\le y\le4A\). The replay includes both endpoints in the surviving window.

At final level \(s=5427/20000\), write \(h=1-A-s=59579/100000\). The preliminary bound on \(F_4+5\Delta/6\) is \(306567412891/7935000000000\), and \(R\le3842429933/7609860000<13/25\). The #3431 majorization and budget arguments with these bounds give \(0\le\delta=2-r_1-r_2<1/20,\ 0\le\Delta<6/125,\ z=R-h+y\ge0\). Put \(w=h-y-f\). The final crossing must satisfy
\[
\mathcal E=\gamma y^2-B+\tfrac56\Delta+F_4+2sR
       +\rho(y)(e_4/5+J_1+5J_2)\le0,\qquad
\rho(y)=\frac{5}{9(3+7/40+(B-\gamma y^2)/(21/20))}.
\]
Here \(e_4\) is the fourth elementary symmetric function of the full crossing spectrum and \(J_1,J_2\) are the perpendicular Haar mean squares of the first and second adjugate coefficients.

## Exterior of the residual rectangle

For \(0\le f\le279/10000\), use the #3431 restriction to the kernel of the last diagonal functional \(\ell\), or any three-plane when \(\ell=0\). The \(\mathbb C^4\) to \(\mathbb C^3\) degree-two mean-square factor is \(3/5\). Put \(w_l=h-y_u-f_u\) on a tile. The source checks the trace interval, the derivative guard for monotone substitution in the signal moment, the positive Young credits, and \(9f_u/4<\eta=88237/640000\). The scalar floor is also available without the cofactor gain. The three closed rectangles in the table cover the exterior through \(f=279/10000\). The \(2/(5y_l)\) spread slope uses the positive lower endpoint of each tile, and the uniform side-marginal debit uses \(2/(5y)\le5\).

On \(279/10000\le f\le9/100\), use #3431 pointwise concavity in \(f\) of the original scalar floor. Its quadratic branch coefficients are at most \(-2+\rho(y)/2<0\), with downward derivative jumps at \(w=s\) and \(9f/4=\eta\). For each endpoint, the code splits at \(w=s\) in \(y\) and supports the cleared numerator using its uniform second derivative lower bound \(5\). The positive denominator and its monotonicity give the directed quotient bound. Endpoint positivity therefore covers the whole closed band.

For \(9/100\le f\le1\), use the #3431 high-\(f\) estimate with \(b=9/100\). The term \(2f(R-f)\) is at least \(2b(R-b)\) for \(f\le R/2\). For \(f>R/2\), the order \(f\le r_3\) gives \(f-R/2\le\delta/2\), so it is at least \(2b(R-b)-d\delta/2\), where \(d=1/20\). The lower bound \(W=R-f\ge(R-\delta)/2>0\) gives the eight first-order minor weights used in the cap. The replay checks the remaining \(\delta,\Delta\) credits on each \(y\)-interval. This includes \(f\ge s\), even when a squared singular value equals the removed crossing occurrence.

## Residual rectangle

With \(f\le3/400\), write \(q=\|\ell\|_{\rm coeff}^2\), \(G_U,G_V\) for the perpendicular column and row Grams, and \(A_i=I-G_i-qee^*\), where \(\ell(v)=\sqrt q\,e^*v\) for a unit direction \(e\). When \(q=0\), choose any \(e\). The scalar bottom-entry cap in the crossing direction and perpendicular space gives \(f+q\le1\). The row and column defects have pivot \(1-f>0\), cross term from \(\sqrt f\,\ell\) and lower block \(A_i\). The Schur complement gives
\[
\tfrac{fq}{1-f}ee^*\preceq A_i\preceq I-qee^*,\qquad
0\preceq G_i\preceq I-\tfrac q{1-f}ee^* .
\]
Let \(\xi\) lower-bound both Gram traces. Write \(H=\mathbb E(v^*G_Uv)(v^*G_Vv)\), \(C_*=\mathbb E(v^*A_Uv)(v^*A_Vv)\), \(r=4-\xi-q\), \(a_i=e^*A_ie\), \(T=\operatorname{tr}(G_U+G_V)\) and \(U_0=H+1-\xi/2-q(4-\xi)/10\). The second complex Haar moment expands \(20C_*\) into the product of traces and the trace of the product. Substituting \(A_i=I-G_i-qee^*\) gives
\[
20C_*=20U_0-(5-q)(T-2\xi)-q(a_U+a_V).
\]
The third complex Haar moment sums six permutations. The terms with \(ee^*\) in its own cycle contribute \(20C_*\).
\[
\mathbb E|\ell|^2(v^*A_Uv)(v^*A_Vv)
 =\frac q{120}\left[20C_*+a_U\operatorname{tr}A_V+a_V\operatorname{tr}A_U
    +2\operatorname{Re}\langle A_Ue,A_Ve\rangle\right].
\]
For \(q<1\), the order bound gives \(A_i(I-qee^*)^{-1}A_i\preceq A_i\), by conjugating and squaring the positive contraction. Hence \(\|A_ie\|^2\le a_i-qa_i^2/(1-q)\). With \(T\ge2\xi\) and \(\operatorname{tr} A_i\le r\), the bracket is bounded by \(20U_0\) plus the sum of \((r+1-q)a_i-qa_i^2/(1-q)\). Under the checked guard \(r+1\ge3q\), each quadratic is increasing up to \(a_i=1-q\), giving the upper bound \(q[20U_0+2(1-q)(r+1-2q)]/120\).

For \(2\le\xi\le3\), put \(b=q/(1-f)\), \(H_0=(\xi^2+2(\xi-2)+b^2)/20\) and \(C_0=((4-\xi)^2+b^2)/20\). The cancellation bound is \(Z_0+(q/6)(H-H_0)\), with
\[
Z_0=\frac q{120}[r^2+b^2-q^2+2(1-q)(r+1-2q)].
\]
The Schur signal and complement bounds give \(H\ge H_0\) and \(C\le C_0+H-H_0\). The intercept subtracts the resulting cancellation root, the trace-weighted complement root, and the \(k\sqrt{q/10}\) trace term from \(\sqrt H\), where \(k=\sqrt f\). With \(\Theta\) bounding the coefficient on the complement root, the replay checks
\[
\max\{\sqrt{q/6},(q/6)\sqrt{H_0/Z_0}\}+\Theta\sqrt{H_0/C_0}\le1.
\]
For the first derivative contribution, the ratio \(H/[Z_0+(q/6)(H-H_0)]\) takes its supremum at \(H_0\) or at infinity. The second contribution uses \(C_0\le H_0\). At \(q=0\) the cancellation derivative is zero. In the code the square of \((q/6)\sqrt{H_0/Z_0}\) is \((10/3)qH_0\) divided by the bracket defining \(Z_0\), so the test includes \(q=0\). Before spread loss, the signal decreases in \(q\) by its checked derivative, and it increases in \(f\) with the chosen common trace held fixed. When \(\Delta\) increases, \(H_0\) decreases and both complement brackets increase. The code bounds the spread slope of \(\sqrt{Z_0}\) by \(\sqrt{q/120}(1+(1-q)/r)\) using \(b\ge q\) and \(r+1\ge3q\).

Keep \(L=1-|\ell|^2\) on the normalized cofactor term in the #3431 disk estimate, using \(L\le1\) on the subtracted terms. Rotate to \(\ell=\sqrt q\,v_1\). Holomorphic quadratic monomials are orthogonal by phase even with weight \(L^2\). For degree \(j=0,1,2\) in \(v_1\) the first and second moments of \(|v_1|^2\) under the monomial's squared weight are \((j+1)/6\) and \((j+1)(j+2)/42\). The three squared multipliers are therefore \(1-q(j+1)/3+q^2(j+1)(j+2)/42\). The largest on \([0,1]\) is at \(j=0\), giving \(\mu(q)=1-q/3+q^2/21>0\), decreasing in \(q\).

Write \(D\) for the retained crossing block, \(p=|\det D|^2\), \(M\) for the perpendicular block and \(t=\operatorname{tr}(D^{-1}M)\). Let \(C=\mathbb E(1-v^*G_Uv)(1-v^*G_Vv)\). The fourth-degree moment of the two linear forms gives \(\mathbb E|t\ell|^2\le q\|t\|_{\rm coeff}^2/10\). Apply the retained multiplier entrywise to the quadratic adjugate and take the Haar norm in the disk estimate to obtain
\[
J_2\ge\frac{p}{\mu(q)}
\left[
 \sqrt H-\sqrt{Z_0+(q/6)(H-H_0)}
 -k\left(\|D^{-1}\|+\|t\|_{\rm coeff}/\sqrt 2\right)\sqrt{C_0+H-H_0}
 -k\sqrt{q/10}\,\|t\|_{\rm coeff}
\right]_+^2.
\]
The trace bound used here is the #3431 centered Frobenius estimate including the \(k\sqrt q/s\) term. On a tile the common lower trace is \(3-A-y_u-f_u-q-2\Delta/(5y_l)\). In the derivative guard, decreasing the trace decreases \(H_0\) and increases both bounding denominators. Thus the test at \(\Delta=0\) also covers the actual spread. The \(\delta,z\) terms in the trace bound use the independent upper ceiling \(\big[(4-\xi)^2+1+(3-\xi)^2\big]/20\) for \(C\). From \(p\ge sw_l\) the coefficient on the squared positive part in the excess is at least \(5\rho(y_l)sw_l/\mu(q_l)\).

Apply the #3431 supporting line and first-order surplus to pay the \(\delta,z,\Delta\) debits. The first-order surplus uses Young parameter \(99/100\), with \(N=1/8+2s\), \(N_+=25(99/100)s/8\), \(t_u=N+9f_u/4\) and \(m=\min(s,w_l)\). The guards \(t_u+1/20<N_+\) and \(m>s/20\) make the retained constant \(m(N_+/t_u-1)q_l/2\) valid with the corresponding linear \(\delta\) debit. A failed full-space guard leaves the baseline, and the restricted three-plane surplus can certify the entire tile. The entry-cap discard uses \(f_l+q_l>1\), which keeps the whole physical face \(f+q=1\) in the cover. The \(q=1\) edge is certified by the restricted estimate.

## Exact coverage

The exterior rows use all \(0\le q\le1\) wherever \(q\) is needed. Each residual row uses \(y\in[53/200,77/200]\) and \(f\in[0,3/400]\). The table reports floors scaled by \(10^{12}\) and rounded down.

| \(y\) range | \(f\) range or check | \(q\) range | Closed leaves | Floor times \(10^{12}\) |
|---|---|---|---:|---:|
| \([123/1000,53/200]\) | \([0,279/10000]\) | \([0,1]\) | 60 | 101093597 |
| \([77/200,11/25]\) | \([0,279/10000]\) | \([0,1]\) | 52 | 116129661 |
| \([53/200,77/200]\) | \([3/400,279/10000]\) | \([0,1]\) | 41 | 102376985 |
| \([123/1000,11/25]\) | \(279/10000\), scalar endpoint | all | 5 | 129550629 |
| \([123/1000,11/25]\) | \(9/100\), scalar endpoint | all | 1 | 3986520299 |
| \([123/1000,11/25]\) | \([9/100,1]\), cap | all | 5 | 606496668 |
| Residual | Residual | \([0,9/25]\) | 159 | 102235671 |
| Residual | Residual | \([9/25,9/20]\) | 301 | 104532120 |
| Residual | Residual | \([9/20,1]\) | 8,530 | 100001437 |

The replay has 9,154 closed leaves and endpoint checks. It retains both children at each rational split and verifies exact area, length or volume against each root. The residual Gram estimate certifies 1,395 of 8,990 residual leaves. At the test point \((y,f,q)=(17/50,9/10^6,107/250)\) its floor is at least \(1413272373/10^{12}\) for all allowable auxiliary slacks. All admissible ranges are covered, including \(f=0,\ q=0\) and shared boundaries. All certified floors exceed \(10^{-4}\), contradicting \(\mathcal E\le0\). The trace bound of 25 gives compactness of the capped PSD feasible set and its continuous top-five objective attains its maximum.

## Replay and provenance

Run from this experiment directory with Python 3 and assertions enabled.

    set -o pipefail
    python3 -IBS verify_residual_gram_crossing.py | cmp - residual-gram-crossing.replay.json

The single-file verifier uses the Python standard library and directed rational square roots on the \(10^{-10}\) grid. The fixture records the closed roots, downward-rounded minima, method counts and SHA-256 digests over canonical JSON leaf rows. The scalar and adjugate arithmetic transcribed into the verifier comes from #3431 at commit e83b8fe4ff181b23df228652c4dfa1a477cc3b98. The provenance fields identify that original source, and the method label “R248 residual Gram” identifies the third-moment estimate derived above. The replay verifies the rational inequalities and coverage for this fixed trial. The analytic inequalities are justified in the proof and its cited foundations. [Verifier](verify_residual_gram_crossing.py) · [Exact result](residual-gram-crossing.replay.json) · [Pinned #3431 source](https://github.com/the-omega-institute/trureturing-experiments/blob/e83b8fe4ff181b23df228652c4dfa1a477cc3b98/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/verify_residual_cofactor_crossing.py)
