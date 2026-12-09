# Optical area across a measurement shell

An initially parallel pencil of light can probe the Ricci curvature of the measurement shell in the [frozen-source calculation](measurement-shell-averaging.md). Centering three screens on the crossing gives a finite-interval observable. A second calculation quantifies measurement error when the shell is followed by an optically flat interval.

## A logarithmic area difference across the cone

Use affine parameter \(s\) with the cone crossing at zero. In a parallel-transported orthonormal screen, the Jacobi map \(D\) obeys \(D''=-\mathcal R D\), with \(\operatorname{tr}\mathcal R=R_{\alpha\beta}N^\alpha N^\beta\). Use the curvature sign convention that positive null Ricci curvature focuses a parallel beam. An ideal shell has integrated tidal matrix \(K\) and jump \(D'(0^+)-D'(0^-)=-K D(0)\), with \(D\) continuous. Before a caustic, let \(A=|\det D|\) and \(B=D'D^{-1}\). For a twist-free beam \(B\) is symmetric. The trace of the matrix evolution gives
\[
(\log A)''=-\operatorname{tr}K\,\delta_0-R_{\rm reg}-\operatorname{tr}(B^2),
\qquad R_{\rm reg}=R_{\alpha\beta}^{\rm reg}N^\alpha N^\beta .
\]
The identity applies when the regular terms are locally integrable and the shell is a single transverse jump with finite one-sided optical matrices. [Perlick, §§2.3–2.5](https://doi.org/10.12942/lrr-2004-9) · [Mars, §7.1](https://arxiv.org/abs/0906.5566)

The normalized difference of log area at \(-H,0,H\) is
\[
C=\frac{\log A(-H)-2\log A(0)+\log A(H)}{H}
  =-\operatorname{tr}K-\int_{-H}^H
      \left(1-\frac{|s|}{H}\right)
      [R_{\rm reg}(s)+\operatorname{tr}(B(s)^2)]\,ds .
\]
The piecewise linear kernel follows by integrating \((\log A)''\) on each side. Common multiplicative area calibration cancels. Independent bounded log errors of size \(\delta\) contribute at most \(4\delta/H\), attained by the sign pattern \(+,-,+\). If each relative area error is at most \(\xi<1\), one can take \(\delta=-\log(1-\xi)\).

If \(|R_{\rm reg}|\le U\) and \(\operatorname{tr}(B^2)\le V\) on the interval, then
\[
|C_{\rm measured}+\operatorname{tr}K|\le H(U+V)+4\delta/H.
\]
The finite window includes regular curvature from the apparatus. Sources after the last screen contribute zero to this kernel. The bound \(V\) concerns the optical matrix of the actual congruence, so a trace-free Weyl kick can affect the budget. When \(R_{\rm reg}\ge0\), symmetry of \(B\) implies \(C\le-\operatorname{tr}K\). Under this assumption an observed \(C_{\rm measured}>4\delta/H\) certifies a negative Ricci kick without a numerical upper bound on \(V\).

If the crossing is at \(s_0\) and \(|s_0|<H\), its kick contribution has weight \(1-|s_0|/H\). A symmetric constant profile of the same total strength spread over \([-w,w]\), for \(w\le H\), has weight \(1-w/(2H)\). The distinction between a transverse shell and a thin distributed pulse can therefore be quantified with the same screens.

## Gaussian and compact control

Use the null line of the source replay, with widths and affine coordinates in units of the packet separation \(L=1\). Write \(\varepsilon=Gm/(c^2 L)\) and let \(\tau=s-2/5\) denote the original position along the line. The screens with \(H=1/10\) have \(\tau=-1/2,-2/5,-3/10\). The Einstein equation and the singular source integral give \(-\operatorname{tr}K\simeq 7.2\varepsilon\). This calculation uses the singular contribution to the source at the crossing and the normalizing Jacobian \(9/5\). [Fedida and Kent, Eqs. (223)–(227), (287)–(289)](https://arxiv.org/html/2611.24227v1#S9.SS1.SSS2)

The ordinary density at each screen and between screens is bounded by \(m(2\pi\sigma^2)^{-3/2}e^{-36}\) in these units, since \(\tau^2+(3/10)^2\ge18/100\) and \(\sigma=1/20\). Its contribution to \(C/\varepsilon\) lies between zero and \(8\pi H(2\pi\sigma^2)^{-3/2}e^{-36}<3.0\times10^{-13}\) in magnitude and reduces expansion. Around a parallel weak-field bundle, \(B=O(\varepsilon)\) in dimensionless coordinates if the full optical tidal matrix is perturbative. Thus the first-order unnormalized log-area contrast \(HC\) is approximately \(0.72\varepsilon\). At fixed optical and source calibrations the sign reverses at the shell when the displaced branch is selected. A compact radial packet control has bulk term zero on this window and first-order \(HC=0.72\varepsilon\) exactly for the centered outcome. These predictions concern the prescribed first-order source and a specified initial bundle.

## Exact calibration after a shell in the free optical model

Suppose the outgoing optical matrix at the shell is \(M\) and \(\mathcal R=0\) from the shell to the last screen. If the Jacobi map stays nonsingular and the crossing area is \(A_0>0\), the exact area is
\[
A(t)=A_0\det(I+tM)=A_0[1+t\operatorname{tr}M+t^2\det M].
\]
For collimated incidence \(M=-K\). More generally, compare the recovered outgoing slope to the independently specified incoming slope to obtain the jump. The sign of \(A'(0)\) equals the sign of \(\operatorname{tr}M\).

With area readings \(Y_0,Y_x,Y_H\) at \(0<x<H\), recover \(A'(0)\) by
\[
\widehat s=\frac{H^2(Y_x-Y_0)-x^2(Y_H-Y_0)}{H x(H-x)}.
\]
All three area readings have independently bounded absolute error \(\eta\), including the intercept. The sum of absolute weights is \(2H/[x(H-x)]\). The error radius \(2H\eta/[x(H-x)]\) is minimized at \(x=H/2\) and then equals \(8\eta/H\).

The radius is also a lower bound for any estimator on this class. Put \(P(t)=2\eta\,t(H-t)/[x(H-x)]\). The two curves \(1+2\eta\) and \(1+2P(t)\) give the same allowed readings \(1+\eta+P(t)\) at the three screens. Their derivatives at zero differ by twice the error radius. Both curves stay strictly positive on \([0,H]\). For \(\eta>0\), the second curve has negative quadratic coefficient, so it factors over the reals as a product of two linear factors initially equal to one. Neither factor vanishes in the interval. This is a real diagonal optical realization with no caustic. The constant curve uses the zero kick and a different positive initial area. For \(\eta=0\), exact interpolation determines the derivative.

An independently exact \(A_0\) defines a different calibration budget. The two remaining weights then give error radius \(\eta(H^2+x^2)/[H x(H-x)]\), minimized at \(x/H=\sqrt2-1\). The finite-window logarithmic test above handles nonzero regular curvature under its stated bounds. Vacuum of the Ricci source alone permits regular Weyl curvature, so using the exact free model requires a constraint on the complete optical tidal matrix.

## Replay

Run the sibling Python replay, `python3 ch39-measurement-shell-optics.py`. It compares screen readings, the source kick and regular curvature controls, and checks the bounded-error calibration with independent forward propagation.

The [five-screen readout](measurement-shell-five-screens.md) controls a varying background and the attenuation of a finite-width optical impulse.
