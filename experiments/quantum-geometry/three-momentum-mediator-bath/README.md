# Three-cut obstruction for a common local mediator bath

A pair of normalized positive inverse cuts can share a causal local curl bath even when no bath shares all three cuts. The obstruction below gives an exact Wasserstein gap, remains valid for smooth densities, and survives the extremal convex-order tests from the two endpoint marginals. [Two-momentum construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1672) · [Research issue #1714](https://github.com/the-omega-institute/trureturing-experiments/issues/1714)

## The affine constraint and a quantitative bound

Divide each inverse cut by the kinematic factor \(2\pi K^2\Omega^2\) in the positive-frequency convention of the two-momentum construction, and use the squared-frequency measure. A fixed positive species weight pushes forward under \(x(t)=m^2+c^2 t\), where \(t=K^2\). Suppose all target cuts have the same positive total weight and normalize to probability. For \(A<B<C\), let \(\theta=(B-A)/(C-A)\). Every common bath has
\[
X_B=(1-\theta)X_A+\theta X_C
\]
for its jointly sampled frequencies. Conversely, an endpoint coupling with this middle law induces a common bath if \((X_C-X_A)/(C-A)\in(0,1)\), \((CX_A-AX_C)/(C-A)>0\) almost surely, and the resulting squared couplings meet the common cone budget. In probability terminology the affine condition is a constant-sum coupling with three scaled marginals. [Wang and Wang, Joint Mixability](https://doi.org/10.1287/moor.2015.0755)

For target probability measures \(\nu_A,\nu_B,\nu_C\) with finite first moments, let \(S\) be the closure of \((1-\theta)\operatorname{supp}\nu_A+\theta\operatorname{supp}\nu_C\). Set \(D(z)=\operatorname{dist}(z,S)\). For any actual projected laws \(\tilde\nu_A,\tilde\nu_B,\tilde\nu_C\) from a common bath with finite first moments,
\[
W_1(\nu_B,\tilde\nu_B)+(1-\theta)W_1(\nu_A,\tilde\nu_A)
+\theta W_1(\nu_C,\tilde\nu_C)
\ \ge\ \int D(z)\,d\nu_B(z).
\]
Indeed \(D\) is 1-Lipschitz, and distance of the actual affine middle value to \(S\) is at most the corresponding weighted sum of the endpoint distances to their target supports. Integrating bounds each endpoint distance by its transport cost because a target endpoint is supported on its indicated set. Applying the Lipschitz bound at the middle gives the formula.

## All three pairs are feasible

Take \(A=1,B=2,C=3\). The target cuts are equal two-atom probability measures centered at \(5/2,3,7/2\), with half-widths \(1/4,1/8,1/4\). All combinations of endpoints for adjacent momenta give \(c^2\in[1/8,7/8]\); the outer pair gives \(c^2\in[1/4,3/4]\). For the three ordered pairs the minimum possible \(m^2\) is respectively \(11/8,9/8,3/2\) for \((A,B),(B,C),(A,C)\). Each pair therefore has causal massive couplings. With a common total squared coupling \(w\le(1-c_A^2)/8\), where \(c_A\) is the bare æther spin-one speed, every such pair has \(\int d\nu/(1-c^2)\le1-c_A^2\) before probability normalization.

For exact outer cuts the actual middle support is contained in \(\{3-1/4,3,3+1/4\}\). The desired middle atoms \(3\pm1/8\) have distance \(1/8\) to this set. Every coupling of the outer cuts gives a middle law symmetric about 3. Matching the two outer points to their signs and sharing the mass at 3 between the middle atoms attains \(W_1=1/8\) for every such coupling. The displayed inequality also forbids reducing the weighted three-cut error below \(1/8\) by moving the outer cuts.

The extremal convex-order test still passes. After centering, the least possible middle distribution is the point mass at zero, attained by pairing opposite endpoint signs. The greatest is the symmetric law on \(\{\pm1/4\}\), attained by equal signs. The upper bound follows by convexity of a test function evaluated at an average of two draws with the same law. The symmetric target on \(\{\pm1/8\}\) lies between these laws by Jensen's inequality and the mean-preserving spread from half-width \(1/8\) to \(1/4\).

## Smooth cuts

Convolve all three target laws with the same centered even smooth probability density supported on \([-\epsilon,\epsilon]\), for \(0<\epsilon<1/16\). Adjacent squared speeds move by at most \(2\epsilon\) and stay strictly between zero and one. The displacement of the inferred \(m^2\) is bounded by \((1+2A/(B-A))\epsilon\) for pair \((A,B)\), with the corresponding momenta in each other pair. These bounds keep all masses positive. A common weight \(w\le (1-c_A^2)(1/8-2\epsilon)\) then meets the cone budget for every pair.

The true middle support from exact smoothed outer cuts is within \(\epsilon\) of its three original points, while the smoothed target is within \(\epsilon\) of its two original points. The gap is at least \(1/8-2\epsilon>0\). The convex-order bracket continues to hold. The two smoothed centered endpoint laws are identical and symmetric, so equal draws attain the upper bound and opposite draws attain the point-mass lower bound. Adding a shared independent noise to the earlier mean-preserving spread proves the upper comparison for the smoothed target.

## Replay

The exact rational replay evaluates the pairwise slopes and masses, the sharp middle gap through the endpoint transport plans, and the support and cone budgets after thickening by rational \(\epsilon\).

```text
python3 ch39-three-momentum-bath.py
```
