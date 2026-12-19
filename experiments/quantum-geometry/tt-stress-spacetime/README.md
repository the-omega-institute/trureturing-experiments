# Spacetime stability from delayed tensor stress

Fix two finite time intervals \(I\) and \(J\) with \(\sup I<\inf J\). The incoming conformal vacuum and the background are fixed. Use the complete spatial record of the linearized tensor stress on \(J\), rescaled by the known FLRW factor. For smooth transverse trace-free metric histories supported in \(I\) with \(\|h\|_{H^{s+2}(\mathbb R^4)}\le M\), \(s>0\), two histories whose data differ by at most \(\delta\) in \(L^2(J\times\mathbb R^3)\) differ in \(H^2(\mathbb R^4)\) by at most

\[
 C M[\log(2+M/\delta)]^{-s}.
\]

The exponent is optimal even for histories with support in a common compact spacetime set. The same estimate holds for the laboratory electric Weyl block of the conformal metric. [Fixed-mode result](https://github.com/the-omega-institute/trureturing-experiments/blob/c7ed1d658ede76ac442532a462b33c57cec4ae5f/experiments/quantum-geometry/tt-stress-log-stability/README.md)

## A bound uniform across the retained spatial band

For each spatial Fourier variable \(q\), let \(k=|q|\), \(m(q)=\|\widehat h(\cdot,q)\|_{L^2(I)}\) and \(d(q)=\|G_q\|_{L^2(J)}\). Here \(G_q\) is the fixed-mode response with its known normalization removed. Transferring the four temporal derivatives to the kernel gives, with \(w=z-u\),

\[
 A_k(z,u)=(\partial_u^2+k^2)^2\frac{\cos(kw)}w
 =\frac{24\cos(kw)}{w^5}+\frac{24k\sin(kw)}{w^4}
  -\frac{8k^2\cos(kw)}{w^3}.
\]

On the separated real observation window this is bounded by \(C(1+k)^2\). Spatial Plancherel therefore gives a bounded map \(H^2(\mathbb R^4)\to L^2(J\times\mathbb R^3)\). On the fixed complex disks and contour used for analytic continuation in the fixed-mode proof, the kernel and its first observation derivative are bounded by \(C e^{Ck}\). Applying the real-interval estimate and the same disk chain gives \(\sup_\Gamma|G_q|\le C e^{Ck}m(q)^{1-\theta}d(q)^\theta\), where \(\theta>0\) depends only on the time geometry. This also holds when the data exceed the a priori bound, by using that bound directly. Rows with \(m(q)=0\) vanish.

Choose a time cell of length \(L\) with a positive margin around \(I\). For every \(q\), at least one \(\gamma\) from \(\{0,1/3,2/3\}\) has circular distance at least \(1/7\) from both \(kL/(2\pi)\) and \(-kL/(2\pi)\) modulo one. Each root excludes at most one of the three choices. Choose the first permissible shift, which partitions the spatial frequencies measurably. For its lattice \(\lambda_n=2\pi(n+\gamma)/L\), \(|k^2-\lambda_n^2|^2\) is at least \((2\pi/(7L))^4\). The positively oriented contour formula of the fixed-mode proof extracts \((k^2-\lambda_n^2)^2\widehat h(\lambda_n,q)\) from \(G_q\).

On \(k\le N\) and \(|n|\le N\), the contour bound, the number of temporal coefficients and the \(H^2\) weights give a bound \(C e^{CN}m(q)^{1-\theta}d(q)^\theta\) on the retained coefficient norm. Hölder in \(q\) gives \(C e^{CN}M^{1-\theta}\delta^\theta\) after taking the spatial \(L^2\) norm. In the complementary region the \(H^2\) to \(H^{s+2}\) coefficient weight ratio is at most \(CN^{-s}\) for large \(N\). The three time-cell maps, each with a fixed shift, are bounded between supported spacetime Sobolev functions and the corresponding Sobolev spaces on the time cylinder. Multiplying by a fixed cutoff with support inside the cell gives the reverse estimate for these functions. Integer orders follow by differentiation and fractional orders by interpolation. Splitting the spatial Fourier integral into three disjoint measurable sets only restricts its nonnegative weight integral. These facts give an overall complementary bound \(CMN^{-s}\). Choosing \(N\) as a small positive multiple of \(\log(M/\delta)\) proves the estimate for small \(\delta/M\). Differences of histories have prior at most \(2M\).

The electric Weyl block is \(-\frac14(\partial_t^2+\Delta_x)h_{ij}\) for an exact transverse trace-free direction. Its squared Fourier weight is \((\tau^2+|q|^2)^2/16\). Time support gives the Poincaré estimate for the low frequencies, so this curvature norm is equivalent to \(H^2\). Restoring the known positive time-dependent factor on the fixed observation interval changes only the constants.

## Sharpness on common compact spacetime support

Take a nonzero smooth compact spatial transverse trace-free tensor \(\Psi\). For example the polynomial tensor projector applied to a compact bump times \(\operatorname{diag}(1,-1,0)\) has a nonzero symbol near a frequency along the third axis. Let \(\rho\) be a smooth even probability bump with a closed ball as its support and positive on the open ball. Define \(\rho_n(x)=n^3\rho(nx)\) and \(\Psi_n=\rho_n^{*n}*\Psi\). These tensors obey the transverse and trace constraints and share the compact spatial support bound \(\operatorname{supp}\Psi+\operatorname{supp}\rho\). Their Fourier multiplier is \(\varphi(q/n)^n\), where \(\varphi(v)=\int e^{-iv\cdot x}\rho(x)\,dx\). Since \(|\varphi|\le1\) and \(\varphi(v)=1+O(|v|^2)\) at zero, \(\Psi_n\to\Psi\) in each fixed Sobolev norm. For each \(\kappa>0\), the strict triangle inequality off zero and decay at infinity give \(\sup_{|v|\ge\kappa}|\varphi(v)|=\sigma_\kappa<1\). The part of \(\Psi_n\) with \(|q|\ge\kappa n\) is thus exponentially small in each fixed Sobolev norm. [Compact tensor projector](https://github.com/the-omega-institute/trureturing-experiments/blob/d8bce4f5724b58ebf36213e8d5b2f6affede281e/experiments/quantum-geometry/radiation-tt-source/README.md)

Let \(w_n\) be the unit \(L^2\) smooth history with its first \(n\) polynomial moments zero, supplied by the compact bump construction in the fixed-mode proof. On \(h_n=c_0 M n^{-s-2} w_n\Psi_n\), the product derivative bounds and interpolation give prior at most \(M\) for small fixed \(c_0>0\). The second time derivative gives \(\|h_n\|_{H^2}\ge c M n^{-s}\). For \(k\le\kappa n\), the late stress kernel has a Taylor remainder bounded by \(C e^{Ck}(r/R)^n\) on the temporal support subinterval, using the radii \(r<R\) of the fixed-mode proof. Choose \(\kappa>0\) small enough that \(e^{C\kappa}r/R<1\). Moment cancellation then leaves exponentially small data on this spatial band. Above the band the real-axis kernel bound \(C(1+k)^2\) and the exponentially small spatial tail give the same conclusion. Both estimates combine to \(\|G[h_n]\|_{L^2(J\times\mathbb R^3)}\le C M e^{-c n}\). Taking \(n\) proportional to \(\log(CM/\delta)\) gives the matching lower bound. The result uses the full spatial observation on the separated time window and the specified one-loop linear response.

## Replay

The companion checks that the three time-frequency shifts cover a grid of both resonances. It also computes the convolution support and characteristic-function power on an exact compact lattice measure. The proof above uses a smooth probability density and its strict characteristic-function bound off the origin.

    python3 ch39-tt-stress-spacetime.py
