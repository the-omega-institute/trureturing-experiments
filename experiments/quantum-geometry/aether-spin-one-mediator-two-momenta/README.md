# Testing two transverse spectra for a common causal mediator

A positive local vector with mass \(m\) and bare speed \(c\) contributes at squared frequency \(m^2+c^2K^2\). Dividing the inverse cut by \(2\pi K^2s\), at squared frequency \(s\), gives the measure of squared couplings at that momentum. We characterize when two given deweighted cuts come from the same positive local mediator bath with a causal cone bound. [Deweighted cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1668) · [Continuum cone criterion](https://github.com/the-omega-institute/trureturing-experiments/pull/1670) · [Research issue #1671](https://github.com/the-omega-institute/trureturing-experiments/issues/1671)

## Criterion and construction

Let \(0<A<B\) be the two squared momenta, \(\Delta=B-A\), and let \(\nu_A,\nu_B\) be finite positive measures on squared frequency \(s>0\). The wave speed \(0<c_A\le1\) gives the available budget \(b=1-c_A^2\). The zero measures are realized by the zero bath. Otherwise the following conditions are necessary and sufficient.

1. The two measures have the same total mass \(q>0\). For the normalized measures take their increasing quantile functions \(X(u)\) and \(Y(u)\), \(0<u<1\).
2. The quantile pair obeys
   \[
   X<Y<X+\Delta,\qquad AY<BX
   \]
   for almost every \(u\).
3. Its budget is finite and satisfies
   \[
   q\int_0^1\frac{\Delta\,du}{\Delta-(Y(u)-X(u))}\le b .
   \]

Under these conditions, push forward \(q\,du\) to the common positive measure in physical parameters by
\[
 c^2=\frac{Y-X}{\Delta},\qquad
 m^2=\frac{BX-AY}{\Delta}.
\]
The strict inequalities give \(m^2>0\) and \(0<c^2<1\). The two squared frequency maps recover \(X,Y\), and the cost is exactly \(\int (1-c^2)^{-1}\,d\mu\). The continuum cone criterion makes this bath metric-causal. Conversely, any such bath induces a coupling of \(\nu_A,\nu_B\) in the displayed open strip, with the same cost as its cone budget. It remains to prove that the increasing quantile coupling preserves strict feasibility and minimizes that cost.

## Strictly ordered marginals

Suppose that real probability laws with CDFs \(F,G\) admit a coupling \(U<V\) almost surely. Then \(G(t)\le F(t-)\) for every \(t\), and stochastic order gives \(Q_F\le Q_G\) for their increasing quantiles. At an atom of either law, equality of the quantiles at that value can occur for at most one rank, since the two rank intervals \([F(t-),F(t)]\) and \([G(t-),G(t)]\) have intersection of length zero. There are countably many atoms.

At an equality of the quantiles at a value where both CDFs are continuous, the common rank is \(F(t)=G(t)\). Write \(C=\{t:F(t)=G(t)\}\). For each \(t\in C\), \(P(U\le t<V)=F(t)-G(t)=0\). Choose a countable dense subset of \(C\) and include its right-isolated points, which are countable because their disjoint right intervals contain distinct rationals. Whenever \(U\in C\) and \(U<V\), either \(U\) itself is among those isolated points or there is an included contact in \((U,V)\). The countable union of the corresponding crossing events has probability zero. Hence \(F\) assigns no mass to \(C\), and \(Q_F<Q_G\) almost everywhere.

Apply this argument to the feasible pairs \((X,Y)\), \((Y,X+\Delta)\) and \((Y,(B/A)X)\), where the letters in each pair now denote a draw from any feasible coupling. Quantiles commute with the strictly increasing affine maps here. Thus the increasing quantile coupling obeys all three strict inequalities on their common full-rank set.

## Minimum budget

For every \(t\ge0\), the quantity \((Y-X-t)_+\) is the length of the interval \(X+t<r<Y\). For any coupling of the normalized marginals, integration in \(r\) gives
\[
\mathbb E[(Y-X-t)_+]
  =\int_{\mathbb R}P(X\le r-t,\ Y>r)\,dr
  \ \ge\ \int_{\mathbb R}
       [F_X(r-t)-F_Y(r)]_+\,dr .
\]
The increasing quantile coupling attains the lower bound, since the two CDF events are nested intervals of ranks. For \(d=Y-X\in(0,\Delta)\), the cost has the representation
\[
\frac{\Delta}{\Delta-d}
  =1+\frac{d}{\Delta}
   +\int_0^\Delta\frac{2\Delta}{(\Delta-t)^3}(d-t)_+\,dt .
\]
The \(t=0\) comparison controls the linear term. The rest follows from the positive integral and Tonelli's theorem, including when a candidate budget is infinite. The proof does not require finite individual first moments of squared frequency. This is the convex rearrangement property for this cost, with the open support strip checked separately. [Convex costs with fixed marginals](https://doi.org/10.1007/BF00532695)

## Replay

The rational replay assigns two finite cuts at \(A=1,B=3\). Their ordered coupling fits exactly at budget one half, while the crossed assignment is admissible as a set of mediator parameters and exceeds that budget. Other fixtures check positive masses, the speed boundaries, unequal atom weights and equal total cut mass.

```text
python3 ch39-aether-spin-one-mediator-two-momenta.py
```
