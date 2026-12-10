# Escaping packets from a strictly postcritical source

Fix a compact simple-root interval of the actual coupled two-standing radiation polynomial and a strictly postcritical source \(s\) in its interior. The established moving outgoing reference can be localized in the compactified radial coordinate and transported at its actual leading velocity. This constructs an orthonormal sequence of arbitrarily high-radius initial states whose bulk norms at every fixed later target tend to zero. In particular the outgoing record is asymptotically isometric on these states at the same strictly postcritical pairs where mixed periodic-ray beams can retain their bulk norm.

## Transported moving reference

Use the fixed physical canonical coordinates and the increasing analytic time of the coupled generator \(A(t)\). On the compact strict interval let \(y=y_o(t)\), \(g=p_\xi(t,0,1,y)>0\), \(d=p_t(t,0,1,y)>0\), so that \(y'=-d/g\). Fix a transverse index \(n\) and one spatial end \(\sigma\). The previously constructed compensated moving reference at that end is
\[
 \varphi(t,x)=\chi(x)e^{iy(t)x^2/2}|x|^{-3/2-i\lambda_n(t)/g(t)}
       \big(\phi_n(t)+|x|^{-1}\psi_{n,\sigma}(t)\big).
\]
Its combined residual \(F=(A-i\partial_t)\varphi\) has transverse Hilbert norm bounded by \(C|x|^{-3/2}(1+\log|x|)\) on its tail uniformly on the interval. The correction cancels the growing cubic term in the actual Weyl expression. The reference and its combined residual have analytic lower-shift approximants, which converge in continuous Hilbert norm. See the [moving reference construction](https://github.com/the-omega-institute/trureturing-experiments/blob/ceea3ecf7c1d98fac5200525a919a11d7b034216/experiments/quantum-geometry/radiation-two-standing-moving-loss/README.md).

Let \(\ell=1/(2x^2)\) on the selected end and take a nonzero smooth profile \(b\) supported in a compact subinterval of \((1,2)\), with \(\int |b|^2=1\). At large \(R\), define
\[
 \gamma(t)=\int_s^t g(v)\,dv,\qquad
 b_R(t,\ell)=R b(R^2(\ell+\gamma(t))),\qquad
 w_R(t)=b_R(t,\ell)\varphi(t).
\]
The profile is supported at \(0<\ell<2R^{-2}\) for \(t\ge s\), and is identically zero as a Hilbert vector once \(\gamma(t)\ge2R^{-2}\). Since \(g\) has a strict positive lower bound, this occurs at a time \(s+O(R^{-2})\). The initial state has norm \(1+O(R^{-1})\): on the positive or negative end the half-density satisfies \(|x|^{-3}d|x|=|d\ell|\), and the correction is uniformly \(O(R^{-1})\) in transverse norm there. Its spatial support is an annulus with endpoint magnitudes constant multiples of \(R\). Choosing disjoint initial annuli and normalizing gives an orthonormal family, within either fixed first-oscillator parity.

## Uniform residual on the short escape segment

The compensated real Weyl polynomial after removal of the outgoing chirp has leading radial generator \(ig\partial_\ell\) on the half-density. This follows exactly from the longitudinal term \(g(x^3D_x-3ix^2/2)\). Therefore the commutator of this leading generator with \(b_R\) cancels the term \(-i\partial_t b_R\) because \(\partial_t b_R=g\partial_\ell b_R\). The leading transverse potential \(x^2 L(t)^w\) and the multiplication terms commute with \(b_R\). The cancellation applies to both the leading reference and its inverse-radius correction.

For precision, remove also the transverse diagonalization and the fixed-channel logarithmic phase. On the compactified end the reference then corresponds to a bounded transverse vector of the form \(\phi_n+O(\sqrt\ell)\), with differentiated bounds after applying any fixed number of logarithmic radial derivatives and fixed transverse polynomial actions. The logarithmic phase of the inverse-radius correction can be kept in the same demodulation; its remaining derivatives obey these bounds also. The actual diagonal longitudinal remainder consists of differential powers of radial order \(k\le4\). The highest derivative coefficients for orders 2, 3, 4 have respective weights \(\ell^2,\ell^4,\ell^6\), and lowered derivative orders reduce the exponent by the same number of derivatives removed. The first-order lower terms have at least \(\ell\). The mixed terms with a radial derivative have leading weights \(\ell\partial_\ell\), \(\ell^3\partial_\ell^2\), or \(\ell^{3/2}\partial_\ell\), with lower derivative terms obtained by differentiation. The mixed and pure transverse multiplication terms and the cubic potential have zero commutator with the scalar profile. These are the same full-polynomial derivative weights used in the [temporal compactness proof](https://github.com/the-omega-institute/trureturing-experiments/blob/92518bc88765213af1ba3e120e3643d31578236f/experiments/quantum-geometry/radiation-coupled-trace-saturation/README.md).

Every remaining commutator term in half-density coordinates has at least one radial derivative on \(b_R\). If its coefficient has radial power \(a\) and \(j\ge1\) derivatives of \(b_R\) remain after using the derivative bounds of the reference, then \(a\ge j\). In fact the second-order row has initial power 2, the third-order row 4 and the fourth-order row 6, and the logarithmic derivatives of the reference cost at most one inverse power of \(\ell\) per derivative. The same inequality holds for all the listed mixed and first-order rows. On the support \(\ell\le2R^{-2}\), the estimate
\[
 |\ell^a\partial_\ell^j b_R|\le C\ell^{a-j}(R^2\ell)^jR\le C R
\]
holds for each such term and fixed profile. Its radial Hilbert norm is bounded by a fixed constant, since its support has length at most \(2R^{-2}\). This calculation includes derivative terms arising from the logarithmic phase and the correction. The other contribution to the residual is \(b_R F\), with squared norm at most
\[
 C R^2\int_0^{2R^{-2}} (1+|\log\ell|)^2d\ell
       \le C'(1+\log R)^2 .
\]
The fixed spatial cutoff derivatives vanish on the packet for sufficiently large \(R\). Consequently the real combined residual \(F_R=(A-i\partial_t)w_R\) belongs to the Hilbert space and satisfies
\[
 \int_s^t\|F_R(v)\|dv\le C R^{-2}(1+\log R)
\]
for any fixed later target in the interval. The support in time of the residual has length \(O(R^{-2})\). The same proof applies to both spatial ends.

## Lower-shift comparison and the essential spectral endpoint

At each fixed \(R\) evaluate the analytic coefficients of the reference at \(t-i\delta\) while keeping the real scalar profile \(b_R\). For sufficiently small \(\delta>0\) the imaginary part of the outgoing slope is positive, so its chirp damps the spatial tail. This gives a Schwartz path for each fixed shifted height. Its combined residual has the same commutator cancellations except for the leading velocity difference \(g(t-i\delta)-g(t)=O(\delta)\) multiplying \(\partial_\ell b_R\). At fixed \(R\) that derivative is bounded and supported on the fixed compactified shell down to \(\ell=0\), and the lower-shift reference factor has an integrable uniform majorant in the half-density. In the terms with logarithmic derivatives the bounded change in the exponent allows an additional factor \(\ell^{-C\delta}\), with square integrable logarithms for small \(\delta\). Thus the shifted paths and their combined residuals converge to the real paths and residuals in time-integrated Hilbert norm, and the initial and terminal vectors converge strongly. The shifted comparison follows from the variational Duhamel identity, or from the finite-section identity since the manufactured shifted path is Schwartz. Taking the lower shift to zero at fixed \(R\), using the established strong real limit, gives
\[
 \|V(t,s)w_R(s)-w_R(t)\|\le\int_s^t\|F_R(v)\|dv.
\]
For any fixed later strict target and sufficiently large \(R\), the terminal vector is zero. Normalize its initial vector to obtain \(\psi_R\). Then
\[
 \|V(t,s)\psi_R\|\le C R^{-2}(1+\log R)\to0.
\]
A disjoint annulus sequence is orthonormal. It follows from contractivity and the weak-null test of compact operators that \(\|1-V(t,s)^*V(t,s)\|_{\rm ess}=1\) in each first-oscillator parity. With the exact physical trace balance, the outgoing coherent record Gram has essential norm one as well. Composition extends this conclusion to any later target for which the established contraction cocycle is available.

The rate is a strict-source statement with constants depending on the compact simple-root interval. It does not supply a uniform rate as the source approaches the critical reading. It gives the complementary high-loss sequence on every strictly postcritical pair, so one can combine it with the mixed-orbit retained sequence at those pairs where the latter construction applies.

## Replay

The companion script reuses the frozen and moving actual coefficient producers together with the radial derivative exponent expansion of the temporal compactness experiment. At the fixed reading X=0.02746 it checks that every nonleading longitudinal differential row has radial power at least its derivative count. It also checks the compactified unit-norm profile and escape duration 2/(g R²) in a constant-speed polynomial transport comparison at three radii. The uniform shifted residual estimate in the actual time-dependent model is established by the written argument above. The replay uses Python and mpmath and accepts the four pinned script paths in a separate scratch layout.
