# Positivity in the two flat stress channels under scalar mass subtraction

For a collection of free real scalars in the flat-space vacuum, let \(c_i\) denote the real weights in a finite signed spectral sum and \(x_i=4m_i^2\) their squared mass thresholds. Set \(a=\sum_{x_i=0}c_i>0\) and assume \(\sum_i c_i=0\). The tensor cut has weight
\[
 w(s)=\sum_i c_i(1-x_i/s)_+^{5/2},\qquad
 \rho_{\rm T}(s)=\frac{s^2}{960\pi^2}w(s).
\]
A local curvature counterterm has a polynomial Fourier symbol and hence no discontinuity across the cut. Its choice cannot change the sign of either of the matter spectral densities considered here. [Anderson, Molina-París and Mottola, Eqs. (2.3) and (2.4)](https://arxiv.org/pdf/0907.0823#page=11)

## A sum rule for a common conformal curvature coupling

For \(\xi_i=1/6\) for every species, the scalar cut is
\[
 \rho_{\rm S}(s)=\frac{1}{384\pi^2}\sum_i c_ix_i^2(1-x_i/s)_+^{1/2}.
\]
For \(x>0\) and \(\phi_x(s)=(1-x/s)_+^{5/2}\), differentiation gives
\[
 (s^2\phi_x'(s))'=\frac{15x^2}{4s^2}(1-x/s)_+^{1/2}.
\]
The derivatives on the two sides of the threshold meet continuously, so the identity holds without any threshold delta. For \(x=0\) the derivative is zero. Thus \(1440\pi^2\rho_{\rm S}=s^2(s^2w')'\). At zero, \(w=a\) and both derivative terms vanish in a neighborhood. At infinity \(w\to0,\ sw'\to0\) and \(s^2w'\to (5/2)\sum_i c_ix_i\). Integration by parts gives
\[
 \int_0^\infty\frac{\rho_{\rm S}(s)}{s^3}\,ds=-\frac{a}{1440\pi^2},
 \qquad
 \int_0^\infty\frac{\rho_{\rm S}(s)}{s^2}\,ds=\frac{\sum_i c_i x_i}{576\pi^2}.
\]
Indeed the first primitive is \(sw'+w\), and the second is \(s^2w'\). Both integrals converge, since the massless terms in the scalar density are zero and the other terms start at strictly positive thresholds and are bounded at infinity. The first sum rule gives an open interval with negative scalar weight. If the signed mass moment \(\sum_i c_i x_i\) vanishes, the second rule forces an open positive interval as well. These conclusions hold for equal or unequal threshold spacings, including lists with a positive tensor cut.

## Independent curvature couplings

For general \(\xi_i\), put \(u_i=2(1-6\xi_i)\). The scalar numerator is now
\[
 384\pi^2\rho_{\rm S}(s)=\sum_i c_i(x_i+u_i s)^2(1-x_i/s)_+^{1/2}.
\]
If all species have \(\xi_i=1/4\), then \(u_i=-1\) and \(\rho_{\rm S}=(5/2)\rho_{\rm T}\). If the massless field stays conformally coupled, a first massive threshold with strictly negative weights at that threshold produces a negative scalar interval up to the next threshold, for every choice of those massive curvature couplings. Each nonzero weighted square has at most one zero. This applies to the minimal alternating matched lists.

A finite list with repeated masses can keep the massless field conformal and make both cuts nonnegative. Start from the conformal list \((x_i,c_i)=(0,1),(B,-2),(2B,1)\), with \(B>0\). Add a pair at threshold \(B\) with \((c_i,u_i)=(1,1/2),(-1,-1/2)\), and another pair at \(2B\) with \((c_i,u_i)=(1,-1/4),(-1,1/4)\). Each pair has total weight zero at its threshold, so the tensor cut is the same strictly positive second difference. Write \(j=(1-B/s)_+^{1/2}\) and \(k=(1-2B/s)_+^{1/2}\). Above the first threshold the scalar numerator is
\[
 B^2(-2j+4k)+2Bs(j-k)
    =2B(s-B)(j-k)+2B^2k .
\]
It is nonnegative since \(j\ge k\), and below \(B\) it is zero. Since \(j-k=B/(2s)+O(s^{-2})\), the scalar numerator tends to \(3B^2\) at infinity. The example extends to any finite conformally coupled list. Let \(a_*>0\) be its lowest massive threshold, choose \(b_*>a_*\), and set \(C_0=\sum_{x_i>0}|c_i|x_i^2\). At \(a_*\) add a pair with weights \(+1,-1\) and couplings \(u=\pm D/(4a_*)\). At \(b_*\) add the reverse pair with couplings \(u=\mp D/(4b_*)\). The tensor cut is preserved exactly and the scalar numerator gains
\[
 D s\big[\sqrt{(1-a_*/s)_+}-\sqrt{(1-b_*/s)_+}\big].
\]
For \(a_*<s<b_*\) the magnitude of the old numerator is at most \(C_0\sqrt{1-a_*/s}\), while the added term is at least \(D a_*\sqrt{1-a_*/s}\). For \(s\ge b_*\) the magnitude of the old numerator is at most \(C_0\). Rationalizing the difference of roots shows that the added term is at least \(D(b_*-a_*)/2\). Hence \(D>C_0\max(1/a_*,2/(b_*-a_*))\) yields strict scalar positivity for \(s>a_*\). The added term stays bounded at infinity and the two cuts both retain their stated high-energy orders. This proves that scalar and tensor cut positivity can coexist for any initially positive tensor list with a conformal massless sector.

The signed list specifies two flat matter cut densities. A covariant curved-background regulator and the associated coupled gravitational inverse require separate conditions.

## Replay

Run the script from this directory.

    python3 ch39-radiation-cross-channel-subtraction.py

It evaluates both conformal sum rules analytically per species and independently by quadrature, compares the explicit paired spectral sum to its factored expression, and checks the repeated-mass construction for an unequal-threshold list.
