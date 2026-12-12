# A trace covariance obstruction at unbounded spatial momentum

There is a fixed finite cubic-corrected list with nonnegative flat scalar and tensor cuts for which the centered curved trace covariance is negative on real spacetime tests in arbitrarily short late proper-time windows. The spatial frequencies of the tests may be arbitrarily large. The construction retains the repaired vacuum cancellations and uses the smooth expanding branch for the resulting fixed list. The centered conformal trace again vanishes. [Cubic correction](../curved-trace-cubic-correction/README.md) · [Large-momentum null limit](https://github.com/the-omega-institute/trureturing-experiments/pull/3627)

## Exact diagonal after compression of the null kernel

Use the stretching centered at conformal time \(T\), with \(b(0)=1\), \(H=b'/b\), \(X=b''/b\), and \(U_i=m_i^2 b^2+\alpha_i X\). Primes denote derivatives in stretched time. Write \(w_i=c_i\alpha_i^2\). The moments ensure \(\sum_i w_i=\sum_i w_i U_i=0\) identically. On a fixed small stretched window let \(L\) be the signed null kernel of the large-momentum limit. Integrating the envelope derivative \(f'+Hf\) by parts in both time slots gives the kernel
\[
 K(t,s)=(-\partial_t+H(t))(-\partial_s+H(s))L(t,s).
\]
This kernel is continuous. Its diagonal, for sufficiently late times with positive \(U_i\), is
\[
 K(t,t)=\sum_i\frac{w_i U_i(t)^2}{12}
 +\lim_{B\to\infty}\int_0^B 4 k^2
   \sum_i w_i\left[|(\partial_t-H)V_i(t,k)|^2
                        +\frac{k^2}{3}|V_i(t,k)|^2\right]dk .
 \tag{1}
\]

To justify the radial boundary term, write \(t_\pm=\tau\pm r/2\). Freeze each potential at \(U_i(\tau)\) in the null kernel and subtract those constant-potential modes inside the signed cutoff. The frozen signed kernel has the value \(\sum_i w_i U_i(\tau)\log\sqrt{U_i(\tau)}\), independent of \(r\). Its cutoff lag derivative \(-\partial_r^2\) at \(r=0\), however, is
\[
 \frac{2}{3}\sum_i w_i B^3 \sqrt{B^2+U_i(\tau)}
 \ \longrightarrow\ -\frac{1}{12}\sum_i w_i U_i(\tau)^2 .
\]
The primitive follows by differentiating \(k^3\sqrt{k^2+U_i}\). The other derivatives of the frozen cutoff on the diagonal converge by its explicit diagonal primitive and the matched moments. For example \(\partial_t\partial_s=\frac14\partial_\tau^2-\partial_r^2\). The subtracted lag derivative above is the only finite discrepancy between the cutoff derivative and the derivative of the limiting frozen kernel.

For the variable-minus-frozen remainder, the high-momentum signed mode product after removing its free phase has real even and imaginary odd inverse powers of \(k\) through order five. This follows by using a sufficiently high outgoing trial and writing its product as
\[
 (1+a_2/k^2+a_4/k^4+\cdots)\exp[-i(j_1/k+j_3/k^3+\cdots)],
\]
where \(a_2=-(U_++U_-)/4,\ j_1=\int_{t_-}^{t_+}U/2,\ j_3=-\int_{t_-}^{t_+}(U^2+U'')/8\). The remainder has bound \(O(k^{-6})\) in two time derivatives after taking enough trial orders. In the signed difference from the frozen product, the coefficients at orders zero and one vanish by the moments. The real order-\(k^{-2}\) coefficient is \(O(r^4)\), because the amplitude contribution vanishes in the sum and \(j_1-r U(\tau)/2=O(r^3)\). The imaginary order-\(k^{-3}\) coefficient is \(O(r^3)\), because the term linear in lag that differs from freezing is proportional to \(\sum_i w_i U_i''=0\). The real order-\(k^{-4}\) coefficient is \(O(r^2)\), by evenness in \(r\) and the same cancellation of the diagonal difference proportional to \(U_i''\). The imaginary order-\(k^{-5}\) coefficient is \(O(r)\) by oddness. The lag parity refers to the coefficients after the free phase is removed.

In the real null integral these coefficients multiply \(\sin(2kr)/r\) for the real part and \((1-\cos(2kr))/r\) for the imaginary part. Integrating over \(k\ge1\), the four resulting lag factors have orders \(O(1+|\log|r||)\), \(O(r(1+|\log|r||))\), a constant plus \(O(r^2(1+|\log|r||))\), and a linear term plus \(O(r^3(1+|\log|r||))\), respectively. The corresponding differentiated bounds through order two follow by substitution \(z=2k|r|\) and subtraction of the small-\(z\) Taylor terms. Multiplying by the four coefficient bounds gives two continuous derivatives at zero lag. Those derivatives agree with the limit of the cutoff derivatives for the variable-minus-frozen part. In the first two cases the second derivative vanishes. In the last two cases its defining Taylor terms are absolutely integrable in \(k\). The \(O(k^{-6})\) remainder is dominated even after two lag derivatives, since the trigonometric kernel derivatives cost at most \(O(k^3)\). Midpoint derivatives follow from the same expansions, all of whose cancellations are smooth identities in \(\tau\). This proves continuity and identifies the finite difference between the derivative of the limiting kernel and the limit of its radial-cutoff derivative. Applying the two envelope operators at finite cutoff gives the integral in (1), because \(\partial_t\partial_s(\sin(kr)/r)|_{r=0}=k^3/3\). Adding the frozen discrepancy proves (1).

## The late coefficient

At the center \(H\asymp T^{-2}\), \(b^{(j)}=O(T^{-2j})\) for positive \(j\), and \(X^{(j)}=O(T^{-8-2j})\). The scale factor and its differentiated expansion follow from the smooth coupled solution. For each species keep the exact \(E^2=k^2+U\) in the frozen standing terms. The frozen integral for \(H=0\) cancels its boundary term in (1) exactly after the signed sum. In the remaining terms use the adiabatic frequency correction
\[
 \Delta W=-\frac{U''}{8E^3}+\frac{5(U')^2}{32E^5}.
\]
For \(V=e^{-i\int W}/\sqrt{2W}\), the factor \(|(\partial_t-H)V|^2\) is \([W^2+(H+W'/2W)^2]/(2W)\). Inserting it into (1) gives the order-two radial integrand
\[
 2k^2\left[\left(1-\frac{k^2}{3E^2}\right)\Delta W
         +\frac{H^2}{E}+\frac{HU'}{2E^3}+\frac{(U')^2}{16E^5}\right].
\]
The common large-\(k\) terms \(2H^2k+(-H^2U+HU'-U''/6)/k\) vanish in the signed sum. Subtract them on \(k\ge1\) before replacing the jets by the radiation values \(U=m^2,\ U'=2m^2H,\ U''=2m^2H^2\). The resulting substitution error is \(O(T^{-8}\langle k\rangle^{-3})\) after the radial factor. Indeed \(U-m^2=O(T^{-8})\), the derivative differences obey the stated symbol estimates, and the subtracted large-\(k\) expansion begins at \(k^{-3}\). The higher adiabatic terms are also \(O(T^{-8}\langle k\rangle^{-3})\), by the smooth scaled jet estimates. A fourth-order trial gives relative first-jet error \(O(T^{-10}\langle k\rangle^{-5})\) from the outgoing comparison, yielding \(O(T^{-10}\langle k\rangle^{-2})\) for the exact integrated radial error. Thus the following radiation integral gives the leading coefficient.

With \(E=\sqrt{k^2+m^2}\), the integrand at those jets is
\[
 2H^2 k^2\left[\frac1E+\frac{5m^2}{6E^3}
                  +\frac{7m^4}{12E^5}+\frac{5m^6}{24E^7}\right].
\]
Its common-cutoff integral is \(H^2m^2[(B/m)^2+\frac23\log(B/m)+C+O(m^2/B^2)]\), by scaling \(k=ms\) and expanding at large \(s\). Both the quadratic term and the common part of the logarithm and constant cancel by \(\sum_i w_i=\sum_i w_i m_i^2=0\). Hence
\[
 K(0,0)=-\frac23 H(0)^2 A_{\log}+O(T^{-8}),
 \qquad A_{\log}=\sum_i c_i \alpha_i^2m_i^2\log m_i .
 \tag{2}
\]
Any fixed mass unit in the logarithm gives the same signed sum.

## A list with negative covariance

Start with an instance of the repaired finite list built from the original three stencils and the finite midpoint grid, with its strict scalar-cut reserve on the grid interval. Keep the grid fixed. Add a positive stencil of midpoint \(1/4\), fixed half-width \(d>0\), and center \(Y\) above all existing thresholds. Set its strength \(D_Y\) by \(D_Y d^2=\kappa Y\), for a fixed positive \(\kappa\). At each stencil threshold \(x=4m^2\) the signed difference of \(\alpha^2\) is \(L/4\), with \(L\) equal to \(D_Y,-2D_Y,D_Y\) across its three thresholds. Its change of \(A_{\log}\) is therefore \(D_Y\Delta_d^2(x\log x)/32\) at \(x=Y\), tending to \(\kappa/32\). The linear term from converting \(\log m\) to \(\log x\) vanishes. Here \(\Delta_d^2 F(x)=F(x-d)-2F(x)+F(x+d)\) and the second derivative of \(x\log x\) is \(1/x\).

The six radiation cancellation moments change by \(O(\kappa Y^{-2})\) or smaller, because \(D_Y\Delta_d^2(x^{-j})=O(\kappa Y^{-j-1})\) for \(j\ge1\). Restore them by retuning the original three separated stencils using their nonsingular six-moment Jacobian. This retune goes to zero as \(Y\to\infty\) with \(\kappa\) fixed. Those three and the added far stencil all have midpoint \(1/4\), so the curvature moment of the fixed grid is unchanged and the first curved coefficient still vanishes. The extra \(3/2\)-power stencil contribution to the scalar cut is nonnegative by convexity. The small retune preserves the strict scalar-cut reserve on the grid interval. Off that interval the grid correction has its original favorable sign or vanishes, and all midpoint-\(1/4\) contributions are nonnegative. The tensor cut and the four mixed heat moments remain matched. Pick \(\kappa\) large enough and then fix one finite \(Y\) large enough to give \(A_{\log}>0\). Reset the equal-mass cubic correction for this fixed list. Its quadratic coupling moment is zero at that mass, so it contributes zero to \(A_{\log}\) and leaves both flat cuts and the repaired cancellations intact. [Paired stencil moments and grid reserve](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils)

Use one sufficiently small fixed positive backreaction coefficient for this finite list and construct its smooth branch. Equation (2) gives \(K(0,0)<0\) sufficiently late. Continuity gives a small interval after the center with \(K<0\) on its square. Choose a nonzero smooth nonnegative envelope supported there. Its null limiting quadratic form is strictly negative. The high-spatial-momentum result gives negative covariance in the corresponding symmetrized fiber for all sufficiently large \(p\) at this fixed window. For any such \(p\) the exact time-tested fiber is continuous in spatial momentum locally, by the bounded internal integrals and the uniformly rapidly decaying high-momentum tail for a fixed smooth time test. A smooth spatial Fourier bump supported near that momentum, together with its reflected conjugate and conjugate temporal envelope, gives a real spacetime test with negative covariance by Plancherel. Its spatial profile is Schwartz. At fixed finite carrier the time-tested fiber has at most polynomial growth in external momentum. Split the internal integral at twice the external momentum plus a constant. The bounded-radius portion has polynomial volume and mode bounds, and the exterior portion is rapidly decreasing by repeated time integration by parts in the pair phase. Multiplying the spatial test by smooth compact cutoffs tending to one converges in the Schwartz topology, so some compact spatial test retains the strict negative sign. The envelope interval can be chosen inside any prescribed positive proper-duration allowance at the late observation time. This proves failure of covariance positivity on unrestricted momentum supports for this corrected model.

## Replay

The companion checks the frozen boundary term, the radiation logarithm and the far-stencil mass-log increment against their explicit cutoff expressions. The exact late sign uses the mode estimates and the moment retune above.
