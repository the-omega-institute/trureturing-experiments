# Retarded sources for the centered linearized Einstein stencil

The given linearized spin-two stencil on a spatial torus admits a past-zero response to every past-zero conserved stress. The same stencil with time periodicity can exclude a conserved transverse trace-free stress at null momentum. The retarded problem separates source compatibility from late-time stability. One exact screen pulse on the four-period spatial grid leaves a bounded oscillation at time step \(1/2\) and an alternating linearly growing response at time step \(1\). [Research issue #1281](https://github.com/the-omega-institute/trureturing-experiments/issues/1281) · [Periodic source criterion](../periodic-spin2-source/README.md)

## Past data and conservation

Use integer time \(n\), a spatial torus, time step \(\tau>0\), spatial steps \(a_i>0\), and reference form \(\eta=\operatorname{diag}(-1,1,1,1)\). Write \(D_0=(S_0-S_0^{-1})/(2\tau)\) and \(D_i=(S_i-S_i^{-1})/(2a_i)\) for the commuting centered differences. Define \(\Box=D^\mu D_\mu\), \(C_\nu=D^\mu H_{\mu\nu}\), and use the periodic calculation's sign convention for the trace-reversed perturbation \(H\),
\[
E(H)_{\mu\nu}=-\Box H_{\mu\nu}+D_\mu C_\nu+D_\nu C_\mu-\eta_{\mu\nu}D^\rho C_\rho.
\]
The supplied symmetric stress \(T\) vanishes for \(n<0\) and obeys \(D^\mu T_{\mu\nu}=0\) at every integer time. This includes the first slice before the pulse, where conservation forces \(T_{0\nu}(0)=0\).

The equation \(-\Box H=T\) with \(H_n=0\) for \(n\le 1\) recursively determines slice \(n+2\) from slices \(n,n-2\) and \(T_n\). Commutation gives \(-\Box C=D^\mu T_{\mu\nu}=0\). Since \(C\) vanishes for \(n\le 0\), the homogeneous recursion forces \(C=0\), so this \(H\) solves \(E(H)=T\). Every past-zero solution with \(C=0\) is this \(H\) by the same uniqueness argument. For a general past-zero solution, solve \(\Box \xi=-C\) with sufficiently early zero past data. The change
\[
\delta H_{\mu\nu}=D_\mu\xi_\nu+D_\nu\xi_\mu-\eta_{\mu\nu}D^\rho\xi_\rho
\]
changes \(C\) by \(\Box\xi\) and leaves \(E(H)\) invariant. Thus all past-zero solutions are equivalent by past-zero spatially periodic gauge.

## Tail criterion

For each spatial Fourier mode with lattice angles \(\theta_i\), let \(\lambda=\sum_i \sin^2(\theta_i)/a_i^2\). On either time parity, use \(m\) for its consecutive samples, \(s_m\) for a source component, and \(x_m\) for the corresponding component of the divergence-free response. The recurrence is
\[
x_{m+1}=2p x_m-x_{m-1}+4\tau^2 s_m,
\qquad p=1-2\tau^2\lambda.
\]
If the source has finite time support, write \(S(z)=\sum_m s_m z^m\) and \(Q_\lambda(z)=1-2pz+z^2\). The series for the response is \(4\tau^2 zS(z)/Q_\lambda(z)\). Its future tail switches off exactly when \(Q_\lambda\) divides \(S\). For distinct characteristic roots \(r_+\) and \(r_-\), the late-time sequence is
\[
4\tau^2\,\frac{r_+^m S(r_+^{-1})-r_-^m S(r_-^{-1})}{r_+-r_-}.
\]
At a repeated root \(\varepsilon=\pm1\), the expression is \(4\tau^2\varepsilon^{m-1}[mS(\varepsilon)-\varepsilon S'(\varepsilon)]\).

| Spatial eigenvalue | Bounded response for a finite pulse | Response eventually zero |
| --- | --- | --- |
| \(0<\tau^2\lambda<1\) | Every pulse | \(S\) vanishes at both reciprocal roots |
| \(\tau^2\lambda=0\) or \(1\) | \(S(\varepsilon)=0\) | \(S(\varepsilon)=S'(\varepsilon)=0\) |
| \(\tau^2\lambda>1\) | \(S(r_{\rm grow}^{-1})=0\) for \(|r_{\rm grow}|>1\) | \(S\) vanishes at both reciprocal roots |

The tests apply separately to each parity and every occupied spatial mode. For a common scalar pulse on one parity and a fixed spatial stress profile occupying \(d\) distinct eigenvalues, a compact response requires the product of their \(d\) quadratic factors to divide the pulse polynomial. Distinct quadratics differ by a nonzero multiple of \(z\) and each has constant coefficient one, so they are pairwise coprime. The shortest nonzero pulse with this property spans \(2d+1\) parity samples from the first to the last nonzero sample, attained by using the product as its pulse polynomial. This statement assumes that the supplied profile and time envelope give a conserved stress, as with divergence-free purely spatial stress profiles.

## Exact spatial-torus replay

In the four-period spatial grid with unit steps, take \(T_{22}=-T_{33}=\cos(\pi x^1/2)\) on time slice zero. All other components and times are zero. This is conserved and has \(\lambda=1\). The screen stress has the same polarization as the excluded periodic null source. Under any spatially periodic gauge, its projected screen readout \(H_{22}-H_{33}\) is invariant at each time. The spatial derivative symbol has zero entries in directions 2 and 3, and the gauge's diagonal trace term cancels in the difference.

The replay checks the full component stencil and both divergence equations over the spatial grid. A five-sample pulse on one parity closes a spatial profile occupying eigenvalues zero and one. It includes a compact trial field whose stress has nonzero time components. The rational screen amplitudes verify the bounded oscillation, the linearly growing cutoff response, and cancellation conditions for finite pulses. At step \(5/4\) the two characteristic roots are \(-4,-1/4\). The single screen pulse excites growth, while the parity pulse with coefficients \(1,4\) cancels the growing root and leaves an alternating decaying tail.

~~~sh
python3 experiments/quantum-geometry/retarded-spin2-source/ch39-retarded-spin2-source.py
~~~
