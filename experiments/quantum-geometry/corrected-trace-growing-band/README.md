# Trace positivity with growing time and spatial momentum bounds

Fix a cubic-corrected finite signed list and its smooth expanding late radiation branch. Use the connected trace covariance with the independent conformal vacuum. For a real spacetime test \(h\), let \(g=a^{-4}h\) and set \(A_T=a(T)\). Its time support starts at or after conformal time \(T\), lies in a window of proper duration at most \(\ell\), and its spatial Fourier support lies in \(|p|\le A_T P_*\). In fixed time and momentum units, there is a constant \(\gamma>0\) such that for sufficiently large \(T\) the covariance has a strictly positive lower bound for all such tests when
\[
 \ell\ge1,\qquad \ell(1+P_*)\le \gamma\log(T/T_{\rm ref}).
\]
Here \(T_{\rm ref}>0\) is fixed. In particular the allowed physical momentum band at the start of a fixed proper-duration window can grow proportionally to \(\log(T/T_{\rm ref})\). [Bounded external momentum comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/3622) · [Cubic correction](../curved-trace-cubic-correction/README.md)

## The operator estimate

Use stretched time \(\tau=A_T(t-T)\) and physical external momentum \(P=p/A_T\), so \(\ell\) also bounds the stretched duration by expansion. Write \(C_{T,P}\) for the temporal trace covariance divided by \(A_T^3\) on each comoving Fourier fiber with \(g(t)=G_P(\tau)\). The temporal kernel is symmetrized as required by pairing \(p\) and \(-p\) for real spatial tests. Let \(C_{{\rm flat},P}\) be the corresponding compressed flat operator on \(J=[0,\ell]\). For every fixed \(c>0\) and all sufficiently late \(T\), the following bound holds uniformly for \(\ell\le c\log(T/T_{\rm ref})\) and \(P_*\ge0\):
\[
 \sup_{|P|\le P_*}\|C_{T,P}-C_{{\rm flat},P}\|_{L^2(J)\to L^2(J)}
 \le C T^{-2}(1+\ell)^3(1+P_*)^5 .
 \tag{1}
\]
The constants depend on the fixed species list and geometry. Fix \(R=K(1+P_*)\) for a sufficiently large constant \(K\) and put \(D_T=(1+\ell)T^{-2}\). Use the stretched scale factor \(b=a/A_T\), \(H=b'/b\) and \(X=b''/b\). On \(J\) with a fixed unit collar, \(b-1=O(D_T)\) and all fixed positive-order time jets are \(O(T^{-2})\). The scaled trial frequency at either internal radius \(q_\pm=|\rho n\pm P/2|\) differs from its flat value by \(C D_T\langle q_\pm\rangle^{-1}\), including the required finite time jets. Uniform lower bounds proportional to \(\langle q_\pm\rangle\) follow from the fixed positive masses. Here \(n\) is a unit vector, \(\rho\) an internal radial coordinate and \(\langle u\rangle=(1+u^2)^{1/2}\).

First consider the part of the trial kernel supported in \(\rho\le C_1 R\). One can use the complement of the common frequency cutoff introduced below, since this complement has bounded \(\rho/R\). Put \(w=(\langle q_+\rangle\langle q_-\rangle)^{-1/2}\). The trace row with the pair phase removed has size \(C R^2w\), because at most two time derivatives or a spatial factor \(|P|^2\) act on the pair. Its difference from the flat row is bounded by \(C D_T R^2w\), using the trial expansions and the bounds on time jets. The pair phase accumulated across a lag \(r\) differs by at most \(C D_T|r|\). The scaled frequency cutoff differences are bounded by \(C D_T/R\) on any transition region. In the entire internal ball,
\[
 \int_{\rho\le C_1R} w^2\,d^3q
 \le \prod_{\pm}\left(\int_{\rho\le C_1R}
                   \langle q_\pm\rangle^{-2}\,d^3q\right)^{1/2}
 \le C R .
\]
The first inequality is Cauchy–Schwarz, and each translated domain lies in a ball of radius \(C_2R\). Thus the kernel difference on this portion is bounded by \(C D_T R^5(1+|r|)\). It has operator norm at most \(C D_T R^5(1+\ell)^2\) by integration in either time slot. This estimate includes the regions where either internal momentum is zero.

The true modes are compared to the high-order outgoing trials before forming the high-frequency symbol. A fixed trial of sufficiently high order gives the relative \(T^{-14}\langle q_\pm\rangle^{-7}\) first-jet bound, and the oscillator identity gives the necessary second-jet estimate. The resulting kernel error on the internal ball is bounded by \(C T^{-14}R^5\), by the same integral of \(w^2\). Outside the ball both internal radii are comparable to \(\rho\), so the error after the radial measure is bounded by \(C T^{-14}\langle\rho\rangle^{-3}d\rho\). The total kernel error contributes at most \(C(1+\ell)T^{-14}R^5\) to (1).

## Uniform large-momentum reduction

Use the dimensionless radial coordinate \(z=\rho/R\), momentum \(p_0=P/R\), and averaged pair frequency \(\nu=\omega/R\). Since \(|p_0|\le1/K\), on \(z\ge c_1>0\) both internal radii divided by \(R\) are comparable to \(z\), with uniform radial symbol estimates. Use a common smooth cutoff of \(\nu\), supported in such an invertible region and equal to one for \(\rho\ge C_1R\). The one-mode frequencies divided by \(R\) have uniform finite symbol bounds of order one there. Their differences from the flat symbols have order \(-1\) and size \(O(D_T R^{-2})\). Their finite homogeneous coefficients follow from the square-root expansion and the same trial recursion. For the averaged pair frequency the radial derivative \(\partial_z\nu\) stays bounded away from zero, by comparison with its leading value \(2\). Each lag derivative is an average of time derivatives times bounded powers of the averaging variable. The inverse map and all finite coefficient bounds are therefore uniform in \(R\). The same bounds hold in every internal direction \(n\) used in the angular integral.

For the trial pair put \(F=d e^{-i\theta}\), \(S=\theta'\), \(d_*=Rd\) and \(S_*=S/R\). In these normalized variables the trace row with its pair phase removed, divided by \(R\), equals
\[
 m^2 b^2 \frac{d_*}{R^2}
 +\frac{\alpha}{2}\left[
 R^{-2}(d_*''-2H d_*'-2H'd_*)
 +( |p_0|^2-S_*^2)d_*
 -iR^{-1}(2S_*d_*'+S_*'d_*-2H S_*d_*)
 \right].
\]
This shows directly that the row has uniform symbol bounds of order one and difference seminorms of size \(O(D_T)\). Its leading coefficients and remainders follow from the same finite expansions as the centered pair calculation. The product of the two normalized rows, the radial measure and the inverse-frequency Jacobian has an overall factor \(R^4\) in the amplitude with respect to the physical differential \(d\omega\). The four matched moments, including the canceled cubic moment, remove degrees four through one at each lag and internal angle, as in the bounded-\(P\) calculation. The positive and negative symmetrized branches therefore have order zero in \(\nu\). The difference seminorms for this signed, normalized amplitude are \(O(D_T)\), including the order-\(-1\) remainder after its leading coefficient is extracted. Restoring \(\omega\) bounds the degree-zero coefficient difference by \(C D_T R^4\) and the order-\(-1\) remainder by \(C D_T R^5\langle\omega\rangle^{-1}\) on the high region, with the corresponding derivative estimates.

Use a fixed lag cutoff near zero. The leading degree-zero amplitude evaluated at zero lag gives a multiplication coefficient. Replacing the even cutoff in \(|\omega|/R\) in this term by one adds a kernel on a bounded frequency band of width \(O(R)\), bounded pointwise by \(C D_T R^5\). The remaining part of its lag Taylor formula has a factor \(r\). A frequency derivative puts it at order \(-1\) with the same sufficient \(O(D_T R^5)\) seminorms. Fourier transform in lag bounds the Hilbert–Schmidt norm of this near-diagonal error by \(C D_T R^5\sqrt{1+\ell}\). Away from zero lag, integrate by parts twice in frequency, which gives \(C D_T R^5|r|^{-2}\) as an integrable bound in the other time slot. The same argument applies after angular integration. Adding the bounded-momentum estimates proves (1).

## Positivity when the time-band product grows logarithmically

The flat symmetrized multiplier is \(\epsilon\hbar^2 U_{\rm flat}(\omega^2-|P|^2)/(128\pi)\). The flat scalar cut \(U_{\rm flat}\) is nonnegative and has strictly positive high-energy limit for the corrected list. Choose a common high-frequency lower bound \(p_*>0\) valid for \(|\omega|\ge\sqrt{P_*^2+s_0}\) with a fixed \(s_0>0\). For each spatial fiber, Nazarov's inequality gives a flat coercive lower bound
\[
 c_0 e^{-C_0\ell(1+P_*)}\|G_P\|_2^2
\]
with \(c_0,C_0>0\) independent of \(\ell\) and \(P_*\). This uses the angular-frequency band length divided by \(2\pi\) in the exponential and the time support of \(G_P\). [Nazarov's uncertainty inequality](https://www.mathnet.ru/eng/aa397)

For \(\ell\ge1\), \((1+\ell)^3(1+P_*)^5\le8[\ell(1+P_*)]^5\). Compare (1) with the flat lower bound. When \(C_0\gamma<2\) and \(\ell(1+P_*)\le\gamma\log(T/T_{\rm ref})\), the ratio of the error to that bound tends uniformly to zero. Thus the exact fiber has at least half the flat lower bound at sufficiently late \(T\). Integrating by spatial Plancherel and undoing the time dilation gives a lower bound proportional to \(a(T)^4 e^{-C_0\ell(1+P_*)}\|a^{-4}h\|_{L^2(dt\,d^3x)}^2\) for the original covariance. The independent conformal vacuum has zero centered trace. The result leaves positivity on arbitrary time supports and unrestricted spatial Fourier support open.

## Replay

The companion checks the translated internal-ball weight estimate by a containing-ball comparison and the final bound for time and momentum cutoffs sharing a logarithmic budget. The operator proof uses the exact modes and the full three-dimensional loop measure above.
