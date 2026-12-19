# Uniform longitudinal transfer for small nonzero charge

Fix the shear \(S>0\), Einstein coupling \(\kappa>0\), radiation parameter \(A>0\), and the metric normalization on the regular volume slice \(v_*>0\). Write \(L=\sqrt{S^2+3\kappa J^2/2}\), \(\ell=2(1-S/L)/3\), \(y(v)=\sqrt{L^2+A v^{2/3}}\). Choose a fixed sufficiently small charge range so \(0<\ell\le\ell_0<2/3\). The formulas of the exact charged geometry give \(a=A_J v^{\ell/2}f_J(v)\), \(b=v/a^2\), \(f_J=((y+L)/(2L))^{S/L}\). The constants \(A_J,L\) stay in compact positive intervals, and the smooth remainders in all the factored terms are uniform in \(J\) as functions of \(v^{2/3}\).

For mass \(\mu\) and longitudinal and transverse wave numbers \(k,K\), use longitudinal conformal time \(d\eta=dv/(by)\), with \(\eta=0\) at the endpoint for \(J\ne0\). Set \(s=\log v\), \(D_\eta=P D_s\), \(P=by/v=P_0 v^{-\ell}F(v)\), where \(P_0=L/A_J^2,\ F=(y/L)f_J^{-2}\). Write \(M=D_s\log f_J\) and \(N=D_s\log F\). These satisfy \(M,D_s M,N=O(v^{2/3})\) uniformly. Direct differentiation cancels the mixed linear term in \(M\).
\[
 \frac{a_{\eta\eta}}{a}
 =P^2\left(-\frac{\ell^2}4+D_sM+M^2+
                  N\left(\frac{\ell}2+M\right)\right).
\]
In the integral for \(\eta\), \(F^{-1}-1=O(v^{2/3})\). Therefore
\[
 P_0\ell\,v^{-\ell}\eta=
  1+O\left(\frac{\ell}{\ell+2/3}v^{2/3}\right),
 \qquad \frac{a_{\eta\eta}}a+\frac1{4\eta^2}
                  =O(P_0^2v^{2/3-2\ell}).
\]
The volume weight for this remainder in the conformal integral is \(O(v^{2/3-\ell-1})\,dv\). The other two potential terms \(K^2b^2/a^2,\mu^2 b^2\) have conformal weights \(O(K^2v^{1-2\ell})\,dv\) and \(O(\mu^2v^{1-\ell})\,dv\), respectively. All three are uniformly integrable, with charge-independent bound \(C(1+K^2+\mu^2)\). The parts from a fixed endpoint neighborhood to \(v_*\) are uniformly bounded by the same order by regularity.

The normalized mode \(\psi=a\chi\) has equation \(\psi_{\eta\eta}+[h^2+1/(4\eta^2)+\mathcal R]\psi=0,\ h=|k|\), with the resulting charge-uniform \(L^1(d\eta)\) bound on \(\mathcal R\). For \(z=h\eta\), the order-zero Bessel basis \(\sqrt z J_0,\sqrt z Y_0\) is bounded and has constant nonzero Wronskian. The coefficient equation is the one in #2991 and its integrated norm is bounded by \(C(1+K^2+\mu^2)/h\).

On the fixed volume slice use the single instantaneous positive unit-current prescription of #2995 in the physical variables. In conformal variables \(\psi_*=(2\omega_*)^{-1/2}\), \(\psi_{\eta,*}=[(a_\eta/a)_*-i\omega_*]\psi_*\), \(\omega_*^2=h^2+K^2b_*^2/a_*^2+\mu^2 b_*^2\). The regular-slice ratio \(a_\eta/a\) is uniformly bounded and \(\eta_*\) has a uniform positive lower bound. Up to phase, the incoming Bessel coefficients differ from the positive-current Hankel coefficients by \(O(1/h+(K^2+\mu^2)/h^2)\). The uniform Gronwall bound gives endpoint coefficients differing by \(O((1+K^2+\mu^2)/h)\) when this error is small.

At the endpoint \(\eta\sim v^\ell/(P_0\ell)\), \(\psi/\sqrt{\eta}=\sqrt{\ell L}\,\chi(1+O(v^{2/3}))\), and \(\log z=\ell\log t+\mathrm{const}+o(1)\) in proper-time distance \(t\). The fixed-charge Hankel formula gives
\[
  |B(J,k,K,\mu)|^2=\frac{\ell}{\pi L}
       \left[1+O\left(\frac{1+K^2+\mu^2}{h}\right)\right].
\]
Thus on every simultaneous sequence \(J\to0\) through \(J\ne 0,\ h\to\infty\), \((K^2+\mu^2)/h\to0\), the normalized bare vacuum mode stress \(m=\hbar L^2 |B|^2/J^2\) converges to \(\hbar\kappa/(2\pi S)\). This follows from \(\ell=\kappa J^2/[L(L+S)]\). This regime includes arbitrary rates of \(J\to0\), fixed \(K,\mu\), and \(K=o(\sqrt h)\) for fixed mass. The logarithmic endpoint is taken for each nonzero charge at its own finite wave numbers. Directional transition scalings, charge zero at finite frequency, and continuum renormalized stress have separate hypotheses.

The exact solution is the immutable geometry from experiment revision 966df0b17007b96b8d3c040ae1fb86a083910e43. #2991 proves the axis asymptotic at fixed charge and provides the Bessel coefficient equation. #2995 provides the common physical fixed-slice normalization and states the simultaneous limit as open. #2988 treats small charge at fixed longitudinal wave number with rotating real data.

## A rational bound for the standard normalization

Take \(S=A=v_*=a_*=1\) and \(1<L\le4/3\). Then \(\ell\le1/6\), \(P_0\le25/12\), \(1\le f_J\le5/4\), and \(16/25\le F\le3/2\). Set \(x=v^{2/3}\). The formulas for \(y=\sqrt{L^2+x}\) and \(f_J\) give \(|F-1|\le x\), \(|F^{-1}-1|\le25x/16\), \(0\le M\le x/6\), \(|D_sM|\le5x/36\), and \(|N|\le x/3\). The latter follows from \(N=(D_sy)/y-2M\) with both terms in \([0,x/3]\). For \(E=P_0\ell v^{-\ell}\eta\), the weighted integral gives \(2/3\le E\le25/16\) and \(|E-1|\le5x/16\). Hence \(|F^2-E^{-2}|\le(5/2+1845/1024)x<9x/2\).

The charge-uniform bound on the geometric potential is \(P_0^2(19/32)v^{2/3-2\ell}\). Indeed the terms \(D_sM+M^2+N(\ell/2+M)\) have absolute value at most \(x/4\), then \(F^2\le9/4\) and \(\ell^2/4\le1/144\) give \(9/16+(9/2)/144=19/32\). Integrating geometric, transverse and mass terms gives the exact upper estimate
\[
 \|\mathcal R\|_{L^1(d\eta)}<
       4+4K^2+3\mu^2 .
\]
Here the two coefficients bound the integrals multiplying \(K^2,\mu^2\). The replay checks these rational inequalities and the charge normalization on a sample covering \(L\downarrow1\).

Run the assertion-enabled standard-library calculation from this directory.

~~~sh
python3 -IB check-small-charge-uniform-transfer.py
~~~

It checks the constants in the integrable majorant using exact fractions. Seven rational choices of \(L\) check the charge factor, with the smallest positive \(L-S\) equal to \(10^{-10}\). The uniform endpoint estimate uses the derivative, integration and Bessel transfer arguments above.

[Exact charged geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md) · [Fixed-charge longitudinal limit](https://github.com/the-omega-institute/trureturing-experiments/blob/13665e15ae1039b5fabe1a55b03376c496ebdbc0/experiments/quantum-geometry/radiation-charged-longitudinal-ultraviolet/README.md) · [Physical slice prescription](https://github.com/the-omega-institute/trureturing-experiments/blob/2ebc2e73c9d0edc556ec13f2d62c8aac054982ab/experiments/quantum-geometry/radiation-charged-directional-ultraviolet/README.md) · [Fixed-wave-number small-charge transfer](https://github.com/the-omega-institute/trureturing-experiments/blob/182487f8e0c1c26cfe74cd6416a100714caf54d3/experiments/quantum-geometry/radiation-charged-test-field-transfer/README.md)
