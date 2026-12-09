# Retarded scalar donor and pointer

This benchmark for §39.13 of *The Geometry of Quantum Computation* replaces a prescribed scalar source with a second propagating field. Each branch selects the sign of a quadratic coupling. Compactly supported bilinear couplings between two scalar fields also appear in the local measurement model of Fewster and Verch. [Book repository](https://github.com/the-omega-institute/trureturing-books), [Fewster and Verch, §4](https://doi.org/10.1007/s00220-020-03800-6)

## Causal domain

In flat spacetime write \(\Box=\partial_t^2-\Delta\). During \(0\le t\le1\) choose \(\kappa(t,x)=\lambda t^2\rho(x)\) for \(0\le\lambda\le1\). The smooth compact spatial cutoff \(\rho\) is one on a ball of radius \(R>1\) and lies between zero and one. A smooth time cutoff equal to one on \([0,1]\) can extend this coupling with compact time support. The equations in branch \(\sigma=\pm1\) are

\[
\Box C_\sigma=\sigma\kappa P_\sigma,\qquad
\Box P_\sigma=\sigma\kappa C_\sigma.
\]

At \(t=0\), \(C_\sigma\) is one on the same ball and falls smoothly to zero outside a larger ball. Its velocity and both pointer Cauchy data vanish. These data have finite energy. By finite propagation speed, the solution in \(|x|+t<R\) equals the spatially homogeneous solution. There, \(C_\sigma+P_\sigma\) and \(C_\sigma-P_\sigma\) obey \(w''=\pm\sigma\lambda t^2w\) with \(w(0)=1\) and \(w'(0)=0\). The program computes their sum and difference with exact fractions. For the coefficient \(a_n\) of \(t^{4n}\), \(a_0=1\) and \(a_n=(\pm\sigma\lambda)a_{n-1}/[(4n)(4n-1)]\). At \(t=1\) the ratios between consecutive omitted absolute terms are below \(1/2\). This bounds the tail of both the value and the first derivative.

## Pointer and energy

For \(K=\Box_{\mathrm{ret}}^{-1}\kappa\) on this time slab, the massless retarded solution in three space dimensions integrates a spatial spherical mean with weight \(t-s\). Thus \(\|K\|_\infty\le\lambda/2\). The free donor is one throughout the core. On the past cone of the origin at \(t=1\), the single-pass pointer at the origin is \(P_1=\lambda/12\) in the plus branch. The exact correction starts at \(\lambda^3/(12\cdot56\cdot132)\), and donor feedback starts at order \(\lambda^2\). The script certifies four nonzero coupling values and the zero gate.

The energy density is \(E_\sigma=(\dot C_\sigma^2+|\nabla C_\sigma|^2+\dot P_\sigma^2+|\nabla P_\sigma|^2)/2-\sigma\kappa C_\sigma P_\sigma\). Both branches have the same \(E_\sigma\). At the origin, the flux divergence vanishes throughout the core, so \(\dot E_\sigma=-\sigma(\partial_t\kappa) C_\sigma P_\sigma\). The program bounds this rate strictly below zero at \(t=1\) for each nonzero gate. The switch therefore requires its own energy budget and dynamics in a closed gravity source. The calculation uses classical scalar waves on a prescribed flat metric.

Run from this directory with `python3 -B ch39-retarded-scalar-donor-pointer.py`. All assertions use rational intervals. Decimal output is for display.
