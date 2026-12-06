# Walsh whitening above threshold across equal-trace observers

Run `python3 ch39-observer-whitening-frontier.py` from this directory. The exact replay verifies attaining effects, the eight successful label outputs, and the threshold limit. The setup uses the supplied single-copy side preparation and physical observer of the threshold result. [Threshold #1099](https://github.com/the-omega-institute/trureturing-experiments/pull/1099) · [Scope #1104](https://github.com/the-omega-institute/trureturing-experiments/issues/1104)

## Calibration and success variables

Let \(0<\eta<1\) be the specimen pinching strength, \(t=1-\eta\), and \(q\) the common relative clock trace excess. Write \(\chi=\sqrt{q/(q+4)}\). Above threshold, \(t<\chi<1\). Set
\[
 \xi=t/\chi,\qquad d=\sqrt{1-\xi^2},\qquad
 \sigma_\pm=(I\pm xX+zZ)/2,\qquad x=\chi\sqrt{1-z^2}.
\]
Here \(0\le z<1\) is the magnitude of the mean longitudinal Bloch component after a common output rotation. The equal-trace physical observers are those Minkowski-orthogonal to the clock half-difference, and \(z\) is the hyperbolic tangent of their rapidity relative to the midpoint observer. The relative distortion \(q\) stays fixed along this family. [Carried-clock encoding #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091) · [Equal-trace observers #1099](https://github.com/the-omega-institute/trureturing-experiments/pull/1099)

By the positivity reduction for exact Walsh whitening, it suffices to retain the measured specimen label and choose accepting effects \(F_0,F_1\) on the side qubit. Averaging over the spin flip \(Z\) accompanied by relabeling the two specimen spins gives \(F_1=ZF_0Z\) and cannot reduce the minimum success over labels. The same averaging preserves compatibility when a fixed side-first POVM is required. [Reduction and side-first compatibility #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083)

Put \(\bar\sigma=(I+zZ)/2\) and write \(\widetilde E=\bar\sigma^{1/2}E\bar\sigma^{1/2}\) for any side effect \(E\). Positivity is equivalent in the two representations, and normalization of a POVM gives \(\sum_m\widetilde E_m=\bar\sigma\). The states in the resulting trace products are \(I\pm\chi X\), since \(\bar\sigma^{-1/2}\sigma_\pm\bar\sigma^{-1/2}=I\pm\chi X\). For \(y=\operatorname{tr}(\widetilde F_0)=\operatorname{tr}(\widetilde F_1)\), the required ratio of opposite to matching acceptance is \((1+t)/(1-t)\). Therefore the \(X\) moments of \(\widetilde F_0,\widetilde F_1\) are \(-\xi y,+\xi y\). Every label then succeeds with probability \((1-t^2)y\).

## Joint optimum

An effect with trace \(y\) and \(X\) moment of magnitude \(\xi y\) can have any \(Z\) moment in \([-dy,dy]\), by taking its \(Y\) moment zero. Its complement in \(\bar\sigma\) has trace \(1-y\) and opposite \(X\) moment. The attainable range of \(z\) for a given \(y\) is therefore
\[
 |z|\le dy+\sqrt{(1-y)^2-\xi^2y^2},\qquad 0\le y\le\frac1{1+\xi}.
\]
Any \(z\) in that range is attained by splitting the \(Z\) moment between the effect and complement within their two allowed intervals. The upper endpoint strictly decreases with \(y\). On the interior its derivative is negative because \((1-d^2y)^2-d^2((1-y)^2-\xi^2y^2)=\xi^2>0\). Taking the largest permitted \(y\) yields
\[
 y_{\rm joint}(z)=
 \begin{cases}
 (1+\xi)^{-1},&0\le z\le z_J,\\
 (1-z^2)/(2(1-dz)),&z_J\le z<1,
 \end{cases}
 \qquad z_J=\frac d{1+\xi}.
\]

## Fixed side-first optimum

Compatibility means that two bits can be read from a single POVM, with \(F_j\) accepting when bit \(j\) is set. In the transformed representation the two exclusive outcomes have a common trace \(m\) after spin-flip symmetrization. The outcome that accepts both and the one that accepts neither are \(Z\)-invariant and have respective traces \(y-m\) and \(1-y-m\). Thus the exclusive outcomes carry all the \(X\) moments \(\pm\xi y\), and \(m\in[\xi y,\min(y,1-y)]\). The attainable combined \(Z\) interval is exactly
\[
 \left[-1+2m-2\sqrt{m^2-\xi^2 y^2},\
       1-2m+2\sqrt{m^2-\xi^2 y^2}\right].
\]
The exclusive outcomes contribute any total \(Z\) moment between \(\pm2\sqrt{m^2-\xi^2y^2}\) by assigning them the same \(Z\) moment. The both and neither outcomes independently contribute moments between their positive and negative traces. This proves both endpoints and attainment between them. The half-width increases with \(m\), so the choice \(m=\min(y,1-y)\) gives the largest interval. [Compatibility of qubit effects, Stano, Reitzner and Heinosaari](https://arxiv.org/abs/0802.4248)

For \(y\ge 1/2\) the positive endpoint is \(2y-1+2\sqrt{(1-y)^2-\xi^2y^2}\). It decreases from \(d\) to \((1-\xi)/(1+\xi)\) as \(y\) rises from \(1/2\) to \(1/(1+\xi)\). For \(y\le1/2\) it is \(1-2(1-d)y\). Inverting the two expressions gives
\[
 y_{\rm side}(z)=
 \begin{cases}
 (1+\xi)^{-1}, &0\le z\le z_F,\\
 \dfrac{\sqrt{(1-z)^2+\xi^2(3-2z-z^2)}-(1-z)}{2\xi^2},&z_F\le z\le d,\\
 (1-z)/(2(1-d)),&d\le z<1,
 \end{cases}
 \qquad z_F=\frac{1-\xi}{1+\xi}.
\]
For either instrument, multiply its displayed \(y\) by \(1-t^2\) to get the optimal worst-label probability.

## Comparing rates and visibility

The crossover locations satisfy \(0<z_F<z_J<d<1\). Both rates are nonincreasing. They coincide for \(z\in[0,z_F]\) and at the additional point \(z=d\). Between \(z_F\) and \(z_J\) the fixed rate is already below the joint plateau. Beyond \(z_J\) the joint optimum saturates positivity of each effect and its complement. The physical effects are rank-one projections and are reflections of one another by \(Z\). Their transverse component is nonzero, so compatibility requires their sum to be \(I\). In the transformed representation their summed \(Z\) moment is \(2dy\), which equals \(z\) only at \(z=d\) in this branch. At \(z=d\) the pair is complementary and its common \(y\) is \(1/2\).

The maximum squared controller visibility before pinching is \(z^2/[\chi^2+(1-\chi^2)z^2]\), which increases strictly with \(z\). At threshold \(\chi=t\), so \(\xi=1\) and \(d=0\). The formulas reduce to \(y_{\rm joint}=(1-z^2)/2\) and \(y_{\rm side}=(1-z)/2\), reproducing #1099. [Controller visibility #1092](https://github.com/the-omega-institute/trureturing-experiments/pull/1092)
