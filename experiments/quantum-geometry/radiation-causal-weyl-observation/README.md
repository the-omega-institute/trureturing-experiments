# Local Weyl observations and finite radiation metric histories

On the spatially flat exact radiation background \(a(t)=At\), compare two homogeneous isotropic centered Gaussian states of the same massless minimally coupled scalar. Impose the spectral positivity and moment hypotheses of the finite-horizon covariance reconstruction. They have a common free conformal Wick profile for \(t\ge\eta_0\) and equal incoming energy, with the same renormalization, homogeneous classical background and incoming metric. Fix \(\eta_0<i<s_*<T\). The homogeneous metric probes have incoming slice \(i\) and may start at \(s_*\). The local scalar algebra here uses the common unperturbed metric. [Finite-horizon reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/90ad154295579a322a1c85962410bbd25c846a83/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

Consider the open portion of the past light cone of the conformal event \((T,0)\) after the allowed onset,
\[
 C=\{(t,x): s_*<t<T,\quad |x|<T-t\}.
\]
The states agree on all Weyl operators smeared in \(C\) exactly when their nearby retarded homogeneous metric histories agree through \(T\) for every sufficiently small signed smooth probe. The equivalence compares state distinguishability under two observation schemes. The metric scheme uses spatially homogeneous sources and a common conformal time and incoming normalization.

## Spatial separation averages the covariance profiles

Use \(F(q)=-\Delta I_E'(q)\) for the even stationary profile and \(G(q)=\Delta J(q)\) for the free conformal Wick profile difference. Thus \(G(q)=0\) when \(q\ge\eta_0\). Define \(R=|x-y|\) and \(q_\pm=(t\pm u)/2\) for events \((t,x),(u,y)\). The difference of the physical two-point functions is smooth and has the common commutator removed by subtraction. For \(R>0\) it is
\[
 \Delta W(t,x;u,y)=\frac{1}{a(t)a(u)R}
 \left[\int_{q_- - R/2}^{q_-+R/2} F(v)\,dv + \int_{q_+ - R/2}^{q_++R/2} G(v)\,dv\right]. \tag{1}
\]
At \(R=0\), take the continuous limiting value. To verify (1), the angular integration of the spatial plane wave gives \(\sin(kR)/(kR)\). The normalized average of \(e^{2ikv}\) over \([q-R/2,q+R/2]\) is \(e^{2ikq}\sin(kR)/(kR)\). This identity also gives the averages of the real and imaginary parts. In the stationary split the two cosine factors each come with a subtracted one. The constants cancel between their two normalized averages. At small \(k\) each subtracted cosine contributes \(O(k^2)\), and the cross sine is \(O(k)\) on a fixed finite time interval. The assumed moments give the required ultraviolet domination and the grouped infrared bounds are those of the covariance reconstruction. This justifies taking the angular and time averages inside the radial integral.

For events in \(C\), \(R<2T-t-u\), so the stationary interval is contained in \((-(T-s_*),T-s_*)\), since \(|q_-|+R/2<T-\min(t,u)\). The pairing interval is contained in \((2s_*-T,T)\), since \(q_+-R/2>t+u-T\). Consequently the two windows that suffice for equality of the metric histories also suffice for equality of the two-point functions on \(C\times C\).

## Equal-time data recover both windows

For each \(s_*<t<T\) and \(0<\delta<T-t\), choose opposite spatial points of radius \(\delta\) at time \(t\). If the two-point functions agree in \(C\), (1) gives
\[
 2\int_0^\delta F(v)\,dv+\int_{t-\delta}^{t+\delta}G(v)\,dv=0. \tag{2}
\]
Differentiating in \(t\) at fixed \(\delta\) gives \(G(t-\delta)=G(t+\delta)=0\), since \(t+\delta>s_*\). The reachable arguments \(t-\delta\) form \((2s_*-T,T)\). For instance, for any such argument \(q\), take \(\max(s_*,q)<t<(T+q)/2\) and \(\delta=t-q\). This recovers the full pairing window including its endpoints by continuity. Equation (2) now gives \(\int_0^\delta F=0\) for every \(0<\delta<T-s_*\). Differentiating in \(\delta\) recovers \(F\), and integration using \(\Delta I_E(0)=0\) gives the lag window. More generally the same two differentiations reconstruct the profiles from the equal-time two-point difference. For a measured left-hand side \(M(t,\delta)\) of (2), \(G(t-\delta)=-\partial_t M(t,\delta)\), and \(F(\delta)=[\partial_\delta M(t,\delta)-G(t-\delta)]/2\).

For real compact spacetime tests supported in \(C\), a centered Gaussian Weyl expectation is the exponential of minus half its diagonal symmetric covariance. Equal expectations give equality of the diagonal covariances and hence of the bilinear covariances by real polarization. The smooth two-point difference then vanishes pointwise on \(C\times C\), because products of localized tests detect a nonzero smooth kernel. Conversely, equality of the kernel gives equality of the Weyl expectations. The Weyl relations reduce products to single Weyl operators and the phase is common, so the two states agree on their generated local algebra. The finite-horizon covariance reconstruction gives exactly the same lag and pairing windows for all the retarded homogeneous metric histories. [Fewster and Rejzner, Quasifree states for the free scalar field](https://arxiv.org/html/1904.04051#S4.SS3)

The delayed covariances in the reconstruction therefore give distinct global Gaussian states whose local Weyl restrictions agree in this cone for any prescribed finite deadline. For equal energy spectra the stationary window vanishes identically. If the remaining pairing profile is visible, an equal-time covariance at a suitable spatial separation can distinguish it on the unforced background, while the homogeneous metric uses a second-order probe. These are exact state comparisons in the specified semiclassical model.

## Replay

~~~sh
python3 -B ch39-radiation-causal-weyl-observation.py
~~~

The replay checks the angular average, the cone bounds, the inverse from equal-time data and a delayed pairing fixture. Supply the pinned reconstruction README path as the sole argument if the neighboring copy differs from the cited version.
