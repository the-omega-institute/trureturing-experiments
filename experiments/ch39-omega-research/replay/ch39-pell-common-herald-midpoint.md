# Common-herald midpoint on the four-slot Pell code

One setting-independent accepted branch that exactly reproduces a nonconstant target probability throughout the full-rank complex code has state-independent success. Exact reproduction of the four sharp local effects then forces Stinespring intertwinings. The rational midpoint replay attains equality in the approximate bound at error \(1/32\).

## Landed scope

The input space is the normalized, occupied complex four-slot code in quaternion order \(1,i,j,k\). The four settings in Experiments #3751 use the spinor axes \(A_Z=-\mathrm iL_k\), \(A_X=\mathrm iL_j\), \(B_Z=-\mathrm iR_k\), and \(B_X=\mathrm iR_i\). Here \(L_u,R_u\) are quaternion multiplication operators and \(\mathrm i\) denotes the complex scalar. The two wings commute. Each context has the four target product effects \((I+aA_y)(I+bB_x)/4\) for \(a,b\in\{+1,-1\}\), with right-wing setting first in a context label. [Landed #3751 note](https://github.com/the-omega-institute/trureturing-experiments/blob/6c91990e2737f95108fb6b56e56dcccf6f3405a6/experiments/ch39-omega-research/replay/ch39-pell-real-readout-obstruction.md) · [Book Appendix J.5.12](https://github.com/the-omega-institute/trureturing-books/blob/b87e2bec101dacf9fe3484b310f8dedc68ce8dcb/books/quantum-geometry/en/appendix-j-s05-s12-klein64-two-spinors.md#L21-L31)

The landed POVM result is a worst-case total-variation error of \(1/2\) for real four-outcome effects on this complex code. Parity followed by a fair sign attains that bound and gives exact joint laws on real code states. The common-herald experiment keeps the same code and puts a trace-nonincreasing CP branch \(\mathcal E\) after the code input and before the terminal settings. It uses one downstream local marginal for the midpoint test. The preparations and the fair mixture are defined on the code input, before the branch acts.

## Exact success and the full-code premise

Use \(H=\mathcal E^*(I)\), \(A=\mathcal E^*(F)\) for an apparatus effect \(0\leq F\leq I\), and a nontrivial target projection \(P\). For a state \(\nu\), define

\[
p_\nu=\operatorname{tr}(H\nu),\quad a_\nu=\operatorname{tr}(A\nu),\quad
x_\nu=\operatorname{tr}(P\nu),\quad c_\nu=a_\nu/p_\nu.
\]

Since \(\mathcal E\neq 0\), \(0\leq H\leq I\) and \(H\neq0\). On full-rank inputs, \(p_\nu\geq\lambda_{\min}(\nu)\operatorname{tr}(H)>0\). Exact conditional reproduction means \(a_\nu=p_\nu x_\nu\). For full-rank \(\rho,\sigma\), write \(\mu=(\rho+\sigma)/2\), \(e_\nu=c_\nu-x_\nu\), and \(s=p_\rho+p_\sigma\). Affinity of \(a,p,x\) gives

\[
(p_\rho-p_\sigma)(x_\rho-x_\sigma)
=2(s e_\mu-p_\rho e_\rho-p_\sigma e_\sigma).
\]

Under exact reproduction the right side vanishes. The target expectation varies on full-rank states, as seen by perturbing \(I/4\) along \(P-\operatorname{tr}(P)I/4\). Pairs with different target expectations have the same yield. For a pair with identical expectations, choose a third full-rank state of different expectation and compare both states with it. Thus \(p=h\) throughout the full-rank set. Perturbing \(I/4\) in every traceless Hermitian direction gives \(H=hI\) on the whole code. The same trace separation gives \(A=hP\). Since \(0<h\leq 1\), \(T=\mathcal E/h\) is a channel. The argument applies to any single nonconstant target effect.

The variation and trace separation are essential to this implication. On quaternion-real states the single-axis target has constant expectation \(1/2\). Taking \(F=I/2\) reproduces that marginal even for a strictly positive nonscalar \(H\). Full-code equality instead forces \(A=hP\), which has a nonzero imaginary part for the landed single-axis projections. A common branch and readout whose pullback effects are quaternion-real therefore cannot give the exact full-code law.

Testing both eigenspaces of one complex axis still allows state-dependent success. For \(H=P+(I-P)/2\), \(\mathcal E(\nu)=\sqrt H\nu\sqrt H\), and \(F=P\), the normalized eigenspace states \(P/2\) and \((I-P)/2\) return conditional probabilities \(1,0\). Their input midpoint returns \(2/3\) for a target of \(1/2\), exposing a residual of \(1/6\). A separate finite exact certificate can use all four axes and both signs with zero unnormalized wrong-sign probability on each full eigenspace. The four-axis intertwinings from those tests force each Kraus Gram operator to commute with the full matrix algebra and hence force scalar success.

## Sharp effect intertwinings

For a sharp reproduced effect \(T^*(F)=P=P^2=P^*\), let \(T^*(G)=V^*\pi(G)V\), with \(V\) a Stinespring isometry and \(\pi\) a *-representation of the apparatus algebra. Expansion and \(F^2\leq F\) give

\[
(\pi(F)V-VP)^*(\pi(F)V-VP)
=V^*\pi(F^2)V-P\leq V^*\pi(F)V-P=0.
\]

The left side is positive, so \(\pi(F)V=VP\). Self-adjointness gives a reducing subspace \(\operatorname{ran}V\) for every reproduced effect and for their generated algebra. On that subspace, compression is a representation. For the four axes the sixteen monomials obtained from \(\{I,A_Z,A_X,A_ZA_X\}\) and \(\{I,B_Z,B_X,B_ZB_X\}\) span \(M_4(\mathbb C)\). The replay checks their trace Gram matrix exactly.

With commuting left and right apparatus effects, their products are joint effects. The intertwinings pass to complementary effects and to each product, giving \(T^*(F_{L,a}F_{R,b})=P_{L,a}P_{R,b}\). Conversely, a common scalar branch with such an isometry and commuting apparatus effects gives the exact conditional joint laws throughout the code. The replay uses \(V=(3I/5,4I/5)^{\mathsf T}\) and its orthogonal complement \(W=(-4I/5,3I/5)^{\mathsf T}\) in two copies of the code. Each local effect \(F=VPV^*+WW^*/2\) has eigenvalue \(1/2\) on the second subspace and acts sharply on the image of \(V\). The replay checks all eight local effects and sixteen commuting joint effects. Physical regional transport, probe preparation and spacelike separation remain open.

## Sharp approximate midpoint

On three positive-yield inputs, if \(|e_\nu|\leq\epsilon\), the identity gives

\[
|p_\rho-p_\sigma|\,|x_\rho-x_\sigma|\leq 4\epsilon(p_\rho+p_\sigma).
\]

Choose \(P=(I+A_Z)/2\). In Appendix J.5.12 spinor coordinates with states ordered \(|10\rangle,|11\rangle,|00\rangle,|01\rangle\), the target signs and multiplicity labels are \((+,\mathrm{high}),(+,\mathrm{low}),(-,\mathrm{high}),(-,\mathrm{low})\). The replay checks this map from the quaternion slots, including the signs of all four axes. Worker 7's model is

\[
\begin{aligned}
P&=\operatorname{diag}(1,1,0,0), & H&=\operatorname{diag}(3,1,3,1)/4,\\
F&=\operatorname{diag}(47,37,0,0)/48, & \mathcal E(\nu)&=\sqrt H\,\nu\,\sqrt H,\\
\rho&=\operatorname{diag}(9,3,3,1)/16, & \sigma&=\operatorname{diag}(1,3,3,9)/16.
\end{aligned}
\]

This single-Kraus branch is CP and trace nonincreasing because \(0<H\leq I\). The apparatus effect is valid since \(0\leq F\leq I\). All three inputs have strictly positive diagonal entries. For these diagonal probes, \(a_\nu=\operatorname{tr}(HF\nu)\) is rational.

| Input | Unnormalized plus \(a\) | Yield \(p\) | Target \(x\) | Conditional \(c\) | Residual \(c-x\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(\rho\) | 115/256 | 5/8 | 3/4 | 23/32 | −1/32 |
| \(\sigma\) | 21/256 | 3/8 | 1/4 | 7/32 | −1/32 |
| \(\mu\) | 17/64 | 1/2 | 1/2 | 17/32 | +1/32 |

The yield gap is \(1/4\) and the target gap is \(1/2\). Both sides equal \(1/8\) at \(\epsilon=1/32\), so 4 is optimal for the stated three-input bound, including on full-rank probes. With \(H=I/2,F=P\) and the same probes, the replay gives all yields \(1/2\) and all residuals zero. The biased eigenspace control above reproduces the two endpoint conditionals and fails at their midpoint.

## Reproduce

From the experiment repository root, use Python 3.10 or newer.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-real-readout-obstruction.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-common-herald-midpoint.py
~~~

The second command prints the exact probe tables and operator check counts. The replay uses standard-library fractions and the existing matrix and quaternion routines. The proof above establishes the whole-code necessity and the general approximate bound. The executable checks the finite operators and probes.
