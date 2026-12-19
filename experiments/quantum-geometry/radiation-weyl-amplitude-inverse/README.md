# Recovering Poisson marks from a local Weyl amplitude curve

Use the stationary compensated Poisson displacement on the exact late radiation model. Hold the Gaussian vacuum factor, the spatial Poisson intensity, and one real smearing envelope \(g\in L^2\cap L^\infty\) with \(\|g\|_2>0\) fixed and known. In the radiation experiment the intensity is one, as used below. Let \(\nu\) be a symmetric probability law for the real mark \(m\), with finite second moment. The exact curve of Weyl expectations on the ray of the chosen smearing identifies \(\nu\). If both candidate laws have a positive exponential moment, any open amplitude interval suffices. Under polynomial moment bounds alone there are distinct laws that yield exactly the same curve up to any prescribed finite amplitude. [Compensated Poisson construction and admissible envelopes](https://github.com/the-omega-institute/trureturing-experiments/blob/14554f9b2e7ba67fc7f16c33db9a6929d46fccc4/experiments/quantum-geometry/radiation-clustering-weyl-indeterminacy/README.md)

## Full-curve recovery

Divide the Weyl curve by its known, strictly positive vacuum expectation. Its real logarithm is
\[
 \Psi_\nu(r)=\iint [\cos(rmg(y))-1]\,d\nu(m)\,dy.
\]
The integral converges absolutely by the second-moment bound. Because \(|mg\sin(rmg)|\le |r|m^2g^2\), differentiation gives
\[
 -\Psi_\nu''(r)=\iint m^2g(y)^2\cos(rmg(y))\,d\nu(m)\,dy .
\]
This is the Fourier transform of a finite symmetric measure on the signed product \(mg(y)\), with weight \(m^2g(y)^2\). The product measure has zero mass at zero. Equality of the whole curves gives equality of these finite measures by Fourier uniqueness.

Take the image under \(z\mapsto\log|z|\). The resulting convolution on the real line has factors
\[
 \rho_\nu=(\log|m|)_\#(m^2\,d\nu(m)),\qquad
 \eta_g=(\log|g(y)|)_\#(|g(y)|^2\,dy),
\]
where zero factors are omitted. The second factor is supported above by \(\log\|g\|_\infty\) and has positive mass \(\|g\|_2^2\). Its Fourier transform with sign convention \(e^{i\xi x}\) extends holomorphically to \(\operatorname{Im}\xi<0\) and continuously to the real axis. To see the holomorphic extension, first translate the upper support bound to zero and then dominate each differentiated integrand on compact subsets by the exponential decay at \(x\to-\infty\). Continuity to the boundary follows by dominated convergence. If the boundary values vanished on an open interval, Schwarz reflection across its zero boundary values and the identity theorem would make the transform vanish identically in the lower half-plane. This contradicts its boundary value at zero. Consequently the real nonzero set is dense. Equality \(\rho_{\nu_1}*\eta_g=\rho_{\nu_2}*\eta_g\) then gives equal transforms of the two unknown factors on that set and everywhere by continuity. Fourier uniqueness recovers \(\rho_\nu\). Lift symmetrically under \(x\mapsto\pm e^x\) and divide by \(m^2\) on \(m\ne0\); probability normalization fixes the possible atom at zero.

If \(\int e^{c|m|}d\nu(m)<\infty\) for some \(c>0\), then \(-\Psi_\nu''\) is holomorphic on the strip \(|\operatorname{Im}r|<c/\|g\|_\infty\). On each smaller strip the polynomial weight \(m^2\) is absorbed by the unused exponential bound and the spatial weight \(|g|^2\) is integrable. Curves equal on a real open interval have equal second derivatives there, hence on all real amplitudes by the identity theorem on a common strip. The recovery just proved then applies.

## Exact coincidence on an amplitude band

Fix \(B>0\) and \(\ell>0\). Choose a smooth real even Gevrey-order-two bump \(\psi\), supported in the union of \([B,B+\ell]\) and its reflection, with \(\psi>0\) in the interiors. Let \(h=(2\pi)^{-1}\int e^{-ism}\psi(s)\,ds\). It is even, real and decays like \(O(e^{-c_1\sqrt{|m|}})\) by integrating by parts at a Gevrey order proportional to \(\sqrt{|m|}\). Its moments of every order vanish, since all derivatives of its Fourier transform \(\psi\) at zero vanish. Fix a smooth positive even density proportional to \(\exp[-(1+m^2)^{1/8}]\), dilated to have variance one. Its slower tail dominates \(|h|\), and it has a positive minimum on every compact interval. Adding or subtracting a sufficiently small multiple \(\epsilon h\) gives two positive probability densities of variance one with exactly the same moments of every order. They define two clustered radiation states by the same compensated Poisson construction and the same smooth covariance.

Their exponent difference is \(2\epsilon\int\psi(rg(y))dy\). It vanishes for \(|r|\|g\|_\infty\le B\). For \(B<|r|\|g\|_\infty<B+\ell\), the set \(|g(y)|>B/|r|\) has positive measure by the definition of essential supremum. On that set the integral is strictly positive, and its measure is finite by the \(L^2\) bound. Therefore the two curves first separate immediately above \(B/\|g\|_\infty\). For a collection of envelopes with known common supremum bound \(M>0\), the same two laws are indistinguishable throughout \(|r|\le B/M\) for every envelope in the collection. The finite-amplitude claim refers to this family of Weyl expectations and the stipulated envelope normalization.

## Replay

Run the Python 3 companion. It checks the variance bias and additive convolution on logarithms with atomic fixtures, the recovered probability at zero, and the sharp first-visible amplitude for a step envelope. Supply the pinned Poisson and moment-indeterminate mixture READMEs in that order to replay against the cited versions.
