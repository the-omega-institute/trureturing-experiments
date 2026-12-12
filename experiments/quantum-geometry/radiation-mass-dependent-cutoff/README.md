# Mass-dependent scalar cuts in the regulated flat tensor equation

For a real scalar of mass \(m\), the flat-space spin-two spectral density in Anderson, Molina-París and Mottola is \(2b_0s^2(1-4m^2/s)_+^{5/2}\), where \(b_0=1/(1920\pi^2)\) and \(s\) is the squared invariant energy. Here we take the signed sum of these tensor cuts at squared mass thresholds \(0,B,2B\) with coefficients \(1,-2,1\), \(B>0\). Set the local Weyl contact by requiring the resulting logarithmic coefficient to vanish at large positive wave symbol \(z\). This fixes a specific flat linear response model. Let \(\lambda=16\pi G_{\rm N}\epsilon b_0>0\). Its symbols are
\[
 w(s)=1-2(1-B/s)_+^{5/2}+(1-2B/s)_+^{5/2},\qquad
 K(z)=-\int_0^\infty\frac{w(s)}{z+s}\,ds,\qquad
 Q(z)=1+\lambda zK(z),\quad F(z)=\frac1{zQ(z)} .
\]
To see the matching of local terms, fix a reference \(z_0>0\). The difference of the spin-two response coefficients divided by two is \(b_0\int_0^\infty w(s)[(s+z_0)^{-1}-(s+z)^{-1}]\,ds\), by taking the difference at positive arguments in the dispersive integrand. Fixing the large-\(z\) limit to zero gives exactly \(b_0 K(z)\). The sign convention gives \(z=|q|^2+\zeta^2\) for the Laplace argument \(\zeta\). The cut convention is the upper value on the negative real axis. The definition of \(K\) fixes the additive real constant in this dispersive model, including at the massless threshold, where the individual zero-momentum subtraction cannot be used literally. [AMM spin-two density and response, Eqs. (2.1), (2.3), (2.4b)](https://arxiv.org/pdf/0907.0823#page=11) · [Sharp-cutoff comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/6df4392ec7140ace987c35068e177f8f3aba2054/experiments/quantum-geometry/radiation-finite-regulator/README.md)

## Exact weight and pole count

For \(f_s(a)=(1-a/s)_+^{5/2}\), take its second finite difference as an integral of \(f_s''\):
\[
 w(s)=\frac{15}{4s^2}\int_0^B\int_0^B (1-(u+v)/s)_+^{1/2}\,du\,dv .
\]
It is strictly positive for every \(s>0\), equals one on \(0<s<B\), and has tail \(w(s)=c s^{-2}+O(s^{-3})\) with \(c=15B^2/4\). The nonnegative integrand permits exchanging the integrals. For \(u+v=d>0\),
\(\int_d^\infty s^{-2}\sqrt{1-d/s}\,ds=2/(3d)\). It follows that
\[
 S=\int_0^\infty w(s)\,ds
 =\frac52\int_0^B\int_0^B\frac{du\,dv}{u+v}
 =5B\log 2.
\]
Write \(A=1-\lambda S\). Then \(Q(z)=A+\lambda\int_0^\infty s w(s)/(z+s)\,ds\). Its imaginary part strictly opposes \({\rm Im}\,z\). On positive real \(z\), \(Q\) decreases strictly from one to \(A\). At every point of the negative cut, \(Q(-s+i0)\) has imaginary part \(-\pi\lambda s w(s)<0\). Thus the inverse has no nonzero pole on the principal slit sheet for \(A\ge0\), and exactly one simple pole \(p>0\) for \(A<0\). Its residue \(R=[pQ'(p)]^{-1}\) is negative. This pole contributes an exponentially growing retarded solution at \(|q|<\sqrt p\).

## Spectral representation and the critical tail

The massless residue is one. The upper-lip inverse density is
\[
 \rho_{\rm inv}(s)=
 \frac{\lambda w(s)}
 {[A+\lambda\,{\rm pv}\int_0^\infty u w(u)/(u-s)\,du]^2
   +\pi^2\lambda^2 s^2 w(s)^2}.
\]
For large \(z\) on the principal slit plane,
\[
 \int_0^\infty\frac{s w(s)}{z+s}\,ds
     = \frac{c\log(z/B)+O(1)}{z},
 \quad
 Q(-s+i0)= A-\frac{\lambda c}{s}\big[\log(s/B)+i\pi\big]+O(1/s).
\]
Here the first estimate is uniform on large circles up to either side of the cut. To see this, subtract \(c/(s+B)\) from \(s w(s)\). The difference \(d(s)\) is integrable, is \(O(s^{-2})\) at large \(s\), and has derivative \(O(s^{-3})\) there. The subtracted transform is \(c\log(z/B)/(z-B)\). The transform of \(d\) is \(O(1/|z|)\). Away from the negative real direction this follows by a direct bound. Near that direction write \(z=-x+iy\) and split the integral into \(s\in[x/2,3x/2]\) and its complement. On the middle interval subtract \(d(x)\). The difference is bounded by \(C|s-x|/x^3\) and the integral of the constant against \((s-x+iy)^{-1}\) on that symmetric interval has modulus at most \(\pi\). The complement costs \(O(1/x)\). This also proves the upper-lip estimate by taking \(y\downarrow0\).

Off threshold the density is asymptotic to \(\lambda c/(A^2s^2)\). At \(\lambda S=1\) the inverse decays as \(1/[\lambda c\log(z/B)]\) on the positive real axis and
\(\rho_{\rm inv}(s)\sim1/[\lambda c\log^2(s/B)]\). Thus the total continuum weight is infinite at equality, while its integral against \((1+s)^{-1}\) remains finite. There is no local delta contact: \(F(z)\) tends to zero at infinity in every regime.

For all three regimes the exact dispersion relation is
\[
 F(z)=\frac1z+\int_0^\infty\frac{\rho_{\rm inv}(s)}{z+s}\,ds
       +\frac{R}{z-p},
\]
omitting the last term when \(A\ge0\). To justify this, subtract the isolated poles and apply the Cauchy formula on a slit annulus. As \(z\to0\), \(w=1\) on a fixed interval, \(K=\log z+O(1)\), and the remaining singularity after subtracting \(1/z\) is \(O(1+|\log|z||)\). On large circles the remaining function is \(O(1/|z|)\) away from threshold and \(O(1/\log|z|)\) at threshold by the preceding uniform estimates. Both arcs give zero as their radii tend to the endpoints. Interior upper and lower boundary values exist continuously because \(w\) is continuously differentiable and the boundary imaginary part of \(Q\) is nonzero. Their jump gives the displayed density, whose weighted integrability controls the large-\(s\) limit. When \(A\ne0\), comparing \(zF(z)\) at positive infinity gives \(1+\int\rho_{\rm inv}+R=1/A\), with no residue term in the subcritical case.

For \(\lambda 5B\log 2\le1\) this yields a positive spectral measure on nonnegative squared masses. Each resolvent takes its retarded Klein–Gordon prescription. The integral also defines a causal operator on smooth zero-incoming sources on finite Minkowski slabs: the massive resolvent on such sources has a \(C^j\) bound of order \(1/(1+s)\) in every fixed output seminorm at the cost of higher input seminorms. Thus the weighted integrability suffices at the critical coupling. The supercritical case requires the additional negative-residue tachyonic term and its retarded kernel. [Finite-slab massive resolvent estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/af7084b1ba03421e7be8a45085e02334aab6170d/experiments/quantum-geometry/radiation-covariant-frozen-inverse/README.md)

## One massive subtraction

Using only one massive term with opposite sign gives \(w_1(s)=1-(1-B/s)_+^{5/2}>0\), with \(w_1(s)\sim5B/(2s)\). The same dispersive definition of \(K\) converges, but \(\int w_1=\infty\). For positive \(z\) the function \(z\int w_1(s)/(z+s)\,ds\) strictly increases from zero to infinity by monotone convergence. It follows that \(Q\) has exactly one positive real root for every \(\lambda>0\). The imaginary-part argument still applies by writing \(Q=1-\lambda\int z w_1(s)/(z+s)\,ds\), whose imaginary part strictly opposes that of \(z\). The upper cut has nonzero imaginary part everywhere. The unique nonzero pole is therefore simple with negative residue. A single massive subtraction leaves the instability in this flat model.

The signed sum here specifies the flat spin-two density and its contact convention. A finite-regulator stress tensor on FLRW also requires the scalar sector, the massive curved response and a background solution with those fields.

## Replay

Run the script from this directory.

    python3 ch39-radiation-mass-dependent-cutoff.py

The script compares the total cut weight with \(5B\log 2\) for \(B=1\), checks the rescaled critical inverse at three large arguments, and finds the positive pole and its residue for the supercritical double subtraction and the single subtraction.
