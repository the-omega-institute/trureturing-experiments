# Pole classification with a finite local Weyl contact

Extend the finite invariant-mass cutoff for the flat retarded tensor response to a dimensionless local Weyl contact \(\alpha\) in units of the loop coefficient. Use \(M>0\), \(z\) for the wave symbol, \(B=M^2\), \(\beta=\lambda B>0\), \(x=z/B\), and
\[
Q_\alpha(x)=1+\beta x\left[\alpha+\log\frac{x}{x+1}\right].
\]
The logarithmic difference has cut \([-1,0]\). On its upper lip at \(x=-s\), \(0<s<1\), \(\operatorname{Im}Q_\alpha=-\pi\beta s\). Thus there are no cut zeros. Here \(\alpha\) is the independently prescribed local coefficient in this finite-cutoff scheme.

If \(\alpha<0\), the exact integral representation
\[
Q_\alpha(x)=1-\beta+\beta\alpha x+\beta\int_0^1\frac{s}{x+s}\,ds
\]
has imaginary part strictly opposite to that of \(x\) whenever \(x\) is nonreal. The real function strictly decreases on each connected real component outside the cut. Its limits are \(+\infty\) at \(-\infty\), \(-\infty\) at \(-1^-\), \(1\) at \(0^+\), and \(-\infty\) at \(+\infty\). Hence it has one simple massive pole and one simple tachyonic pole. The residues of the inverse \(1/[z Q_\alpha(z/B)]\) are positive and negative, respectively.

If \(\alpha=0\), the finite-cutoff classification in the companion proof applies. In particular for \(\beta=1\) the limit of the inverse at infinity is a nonzero contact.

If \(\alpha>0\), \(Q_\alpha\) has exactly two roots counted with multiplicity in the slit plane. For example, use a large positively oriented circle and a small clockwise boundary around the cut. The outer winding is \(+1\) from \(Q_\alpha\sim\beta\alpha x\). On the top edge traversed from \(-1\) to 0 the argument increases continuously in total by \(\pi\), from the negative real direction approached from below to the positive real direction approached from below. The lower edge contributes another \(\pi\) in the opposite traversal, and the endpoint arcs connect the directions with vanishing angular variation. This follows because \(Q_\alpha\) tends uniformly to 1 near 0 and its real part tends uniformly to \(-\infty\) near \(-1\) while its imaginary part stays bounded. Thus the total winding is two.

On the real components,
\[
\frac{Q_\alpha(x)}{\beta x}=\alpha-f_\beta(x),\qquad
f_\beta(x)=\log\left(1+\frac1x\right)-\frac{1}{\beta x},\quad
f_\beta'(x)=\frac{1+(1-\beta)x}{\beta x^2(x+1)}.
\]
For \(\beta>1\), \(f_\beta\) has a positive maximum on \(x>0\) at \(x=(\beta-1)^{-1}\), and is negative on \(x<-1\). For \(\beta<1\), \(f_\beta\) has a positive maximum on \(x<-1\) at the same algebraic expression for \(x\), and is negative on \(x>0\). The maximum is
\[
\alpha_*(\beta)=\log\beta-1+\beta^{-1}.
\]
This is positive for \(\beta\ne1\). In each case \(0<\alpha<\alpha_*\) gives two real simple roots on that component, \(\alpha=\alpha_*\) one double root, and \(\alpha>\alpha_*\) a nonreal conjugate pair by the winding count. For \(\beta=1\), both real functions are strictly negative, so every \(\alpha>0\) gives the complex pair. At a simple zero the sign of \(xQ_\alpha'\) is the sign of \(-f_\beta'\). On either real component \(f_\beta'\) is positive to the left of its maximum and negative to the right. Thus the first root in increasing \(x\) has negative residue and the second has positive residue.

There is a short independent obstruction to a nonnegative spectral representation when \(\alpha\ne0\). The massless pole has unit residue and the high positive-real-\(z\) asymptotic is \(F(z)\sim 1/(\lambda\alpha z^2)\). Any putative nonnegative mass mixture would give \(F(z)\ge1/z\) for \(z>0\) above all poles, even before including an allowed nonnegative local contact. Thus the previous positive-inverse result depends sharply on the choice \(\alpha=0\). The location and multiplicity of the poles determine the time evolution. When \(0<\beta<1\) and \(0<\alpha<\alpha_*\), both poles give nonnegative squared mass and simple oscillators, but the negative residue persists. A double massive pole gives polynomial growth at fixed frequency. A nonreal \(x\) gives a right-half-plane time pole by the same square-root selection used in the unfiltered experiment. This is a flat classification. The full regulator-dependent stress variation on FLRW remains open.

## Quantitative approach to the double massive pole

Set \(\beta<1\) and \(z_*=B/(\beta-1)<0\). At \(\alpha=\alpha_*(\beta)\) expansion of \(zQ_\alpha(z/B)\) gives double-pole coefficient \(A_2=2B\beta/(\beta-1)^2\) and simple Laurent coefficient \(-4/3\). In particular the continuum weight at equality is \(1/3\), because the massless residue is \(1\) and the inverse is \(O(z^{-2})\) at infinity. This follows directly from \(Q''_\alpha(x)=\beta/[x(x+1)^2]\) and its derivative.

On a spatial Fourier patch in a fixed nonzero frequency shell, set \(\Omega(q)=\sqrt{|q|^2-z_*}\). The doubled retarded pole has exact time kernel \([\sin(\Omega t)-\Omega t\cos(\Omega t)]/(2\Omega^3)\). Take a real compact time bump \(j\) and compact spatial TT data with Fourier amplitude \(E\), such that \(\widehat j(\Omega(q))E(q)\) is nonzero on a positive-volume part of the patch. Then the limit of \(t^{-2}\) times the squared spatial norm on this patch equals
\[
 \frac{A_2^2}{8}\int_{\mathrm{patch}}\frac{|E(q)|^2|\widehat j(\Omega(q))|^2}{\Omega(q)^4}\,dq .
\]
The massless and regular spectral terms have uniformly bounded norms on the patch. The radial derivative of \(\Omega\) is positive there, so the oscillatory interference vanishes by Riemann–Lebesgue after the radial change of variable. The polynomial growth holds throughout any nonzero patch that sees the pulse. The parameter curve itself has codimension one.

Approach from the simple massive side. Put \(\delta=\alpha_*-\alpha>0\), and \(h=B\sqrt{2\delta/(-f_\beta''(x_*))}\) with \(x_*=z_*/B\). The roots are \(z_*\pm h+O(h^2)\), their residues \(\pm A_2/(2h)+O(1)\) with the sign attached to the root, and the corresponding frequencies are \(\Omega\mp h/(2\Omega)+O(h^2)\). At time \(t=u/h\) for fixed \(u>0\), the beat profile yields
\[
 \lim_{h\downarrow0}h^2\|h_{\rm metric}(u/h)\|_{2,\mathrm{patch}}^2
  = \frac{A_2^2}{2}\int_{\mathrm{patch}}
     \frac{|E(q)|^2|\widehat j(\Omega(q))|^2}{\Omega(q)^2}
           \sin^2\left(\frac{u}{2\Omega(q)}\right)\,dq .
\]
For small fixed \(u>0\) the limit is strictly positive. The same pulse has a uniform \(O(h^{-1})\) norm upper bound on the patch. Along this approach the continuum densities are dominated by an integrable function on \([0,B]\), since their denominators stay uniformly nonzero in the interior by the discontinuity's imaginary part and near 0 by \(Q_\alpha(0)=1\). The cut endpoint is harmless by the endpoint logarithmic divergence. Both oscillatory limits use the same radial Riemann–Lebesgue argument as the compact-history stress. 

## Replay

Run the script from this directory.

    python3 ch39-radiation-weyl-contact.py

It independently samples the two Cauchy contours in all sign regimes, checks the real pole and residue signs, checks the Laurent coefficients at the massive double pole, and evaluates the nearby beating against its scaled limit.
