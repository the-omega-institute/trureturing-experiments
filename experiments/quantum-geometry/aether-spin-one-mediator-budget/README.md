# The causal coupling budget for several transverse mediators

A [single propagating vector](https://github.com/the-omega-institute/trureturing-experiments/pull/1663) can supply the low-frequency inertia left by the cutoff bath. Adding several such fields lets us ask whether the same positive, metric-causal derivative coupling can supply a fixed coefficient while all mediator gaps grow. [Research issue #1664](https://github.com/the-omega-institute/trureturing-experiments/issues/1664)

## The coupled wave and its cone

Use one real three-vector \(A\) and finitely many real three-vectors \(X_j\). Give \(A\) the canonical wave density with speed \(0<c_A\le1\). Give each \(X_j\) the canonical wave density with speed \(0<c_j<1\) and mass \(M_j>0\). Add \(\sum_j\kappa_j\dot X_j\cdot\operatorname{curl} A\). The momenta are \(P_A=\dot A\) and \(P_j=\dot X_j+\kappa_j\operatorname{curl}A\). The resulting Hamiltonian is positive, since the added terms only shift the squares of the momenta. Define
\[
d_A=1-c_A^2,\qquad d_j=1-c_j^2,\qquad S=\sum_j\frac{\kappa_j^2}{d_j}.
\]
Then the characteristic speeds lie inside the unit metric cone exactly when \(S\le d_A\).

For sufficiency, the source-free energy flux has the usual wave terms and the additional term \(-\sum_j\kappa_j(\dot X_j\times\dot A)\). For unit normal \(n\), set \(a=|\dot A|\), \(b_j=|\dot X_j|\), \(p=c_A|\partial_n A|\), and \(q_j=c_j|\partial_n X_j|\). Its normal component satisfies
\[
\begin{split}
2(e-|F_n|)&\ge (p-c_Aa)^2+\sum_j(q_j-c_jb_j)^2
 +d_Aa^2+\sum_j(d_jb_j^2-2|\kappa_j|a b_j)\\
&=(p-c_Aa)^2+\sum_j(q_j-c_jb_j)^2
 +(d_A-S)a^2+\sum_j d_j\left(b_j-\frac{|\kappa_j|a}{d_j}\right)^2 .
\end{split}
\]
Thus the shrinking-cone energy estimate gives finite propagation in the metric cone and the retarded curl kernel inherits that support. The flux bound is sharp on the space of field jets. Choose transverse velocities with \(\dot X_j\) orthogonal to \(\dot A\) and with all weighted cross products aligned, set \(b_j=|\kappa_j|a/d_j\), set \(p=c_A a\), \(q_j=c_j b_j\) with normal gradients oriented to align the flux, and set the tangential gradients and mediator values to zero.

For necessity, let \(y>1\) denote a candidate squared principal speed. First eliminate each massive-field amplitude from the principal symbol on either Fourier helicity. The mediator denominators are nonzero there, and the wave inverse vanishes exactly when
\[
f(y)=y-c_A^2-y\sum_j\frac{\kappa_j^2}{y-c_j^2}=0.
\]
The derivative is \(1+\sum_j\kappa_j^2c_j^2/(y-c_j^2)^2>0\), and \(f\) tends to infinity as \(y\to\infty\). At the metric speed \(f(1)=d_A-S\). A strict violation therefore creates exactly one squared characteristic speed above one in each helicity, with nonzero wave component. The longitudinal sectors propagate with the original speeds. Equality yields a unit speed transverse branch.

## Sharp gap bound

At low frequency and momentum the transverse inverse receives the exact correction
\[
-\sum_j\frac{\kappa_j^2 z^2 K^2}{M_j^2+c_j^2K^2-z^2}.
\]
Its leading \(z^2 K^2\) inertia coefficient is \(I=\sum_j\kappa_j^2/M_j^2\), so causality gives, for a nonempty collection,
\[
0\le I\le d_A \max_j\frac{d_j}{M_j^2}.
\]
Indeed \(I\) is a positive sum of the contributions \(\kappa_j^2/d_j\) to \(S\), weighted by the efficiencies \(d_j/M_j^2\). The upper bound is attained by taking only a maximizing mediator to have nonzero coupling and using the full budget. If every mass is at least \(M_*>0\), then \(I\le d_A/M_*^2\). This upper bound is uniform in the number of vectors and precludes sending all gaps to infinity at fixed nonzero \(I\). Keeping the original matter spectral continuum while achieving metric-causal propagation remains a separate spectral problem.

## Replay

The exact rational fixtures check a unit-speed boundary shared between two mediators, violation by increasing just one coupling, and attainment of the sharp infrared bound with the more efficient mediator alone. The flux fixture evaluates the signed energy current on jets realizing the completed-square bound.

```text
python3 ch39-aether-spin-one-mediator-budget.py
```
