# A mean-zero trace witness at unbounded spatial momentum

On the smooth coupled branch of a fixed cubic-corrected list, a nonzero signed mass-log moment gives negative trace covariance on arbitrarily short late proper-time windows at sufficiently large spatial momentum. A positive moment gives the negative diagonal of the compressed null kernel. For a negative moment the diagonal is positive and a mixed derivative gives a negative direction on a mean-zero envelope. The case of a vanishing mass-log moment remains open. [High-momentum limit](../corrected-trace-null-limit/README.md) · [Compressed null diagonal](../corrected-trace-null-sign/README.md)

## Null kernel and scaled jets

At late conformal time \(T\), scale as in the high-momentum limit and put \(b(0)=1\), \(H=b'/b\), \(X=b''/b\), and \(h=H(0)>0\). Then \(h\asymp T^{-2}\). Here \(h\) denotes the expansion rate at the center. For each massive species put \(U_i=m_i^2b^2+\alpha_iX\), \(w_i=c_i\alpha_i^2\), and
\[
 A_{\log}=\sum_i w_i m_i^2\log m_i.
\]
The moment cancellations give \(\sum_i w_i=0\) and \(\sum_i w_i U_i(\tau)=0\) at every time. The signed null kernel \(L(t,s)\) is \(8\pi^2\) times the signed rescaled field covariance at spatial separation \((t-s)n\), for any fixed unit vector \(n\). Its derivative-compressed form is
\[
 K=(-\partial_t+H(t))(-\partial_s+H(s))L.
\]
On a fixed sufficiently small stretched square around the center we prove
\[
 \partial_t\partial_s K(t,s)
 =\frac23 A_{\log}h^4+O(h^5).
 \tag{1}
\]

The signed null kernel is smooth across coincidence. For the rescaled field the differential operator has flat principal part and potential \(U_i\). In a convex patch the local Hadamard expansion has a universal pole and a leading logarithm with coefficient proportional to the straight-segment average of \(U_i\). The corresponding transport equation in flat coordinates integrates the potential along that segment. The two signed moments cancel these terms identically. Every subsequent logarithm is multiplied by a positive power of squared separation. To compute the null restriction, subtract the Hadamard expansion to any fixed finite order on the spacelike side, then restrict its remainder to the smooth null map \((t,s)\mapsto(t,(t-s)n;s,0)\). The subtracted higher terms tend to zero there and the remainder is as differentiable as needed by taking enough terms. These smooth restrictions for different orders agree with the ordinary spacelike limit in the radial kernel. This proves smoothness to every finite order on this square. [Local transport with a smooth potential](https://arxiv.org/abs/gr-qc/0109048)

The metric symbol yields, in each fixed finite time-jet norm on the stretched square,
\[
 b(\tau)=1+h\tau+\tfrac12 b''(0)\tau^2+O(h^5),\qquad
 X(\tau)=X(0)+O(h^5),\qquad b''(0),X(0)=O(h^4).
\]
We will use the polynomial potential through degree four in \(h\). It consists of \(m_i^2(1+h\tau)^2\) and the order-\(h^4\) addition \(m_i^2 b''(0)\tau^2+\alpha_i X(0)\). The ratios \(b''(0)/h^4\) and \(X(0)/h^4\) are bounded parameters. All time derivatives here are in stretched coordinates. The polynomial potential preserves the two signed moments, including at every intermediate order of this coefficient calculation.

## Calculation of the null Taylor coefficients

At fixed radial momentum \(k\), expand the outgoing adiabatic pair through degree four in \(h\). Its coefficients have the form of \(e^{-iE_i(t-s)}\) times polynomials in \(t,s\), with \(E_i=\sqrt{k^2+m_i^2}\). The finite trial recursion satisfies the oscillator equation and the unit Wronskian through this degree. To evaluate these particular coefficients, Wick rotate the polynomial variables, \(t=-iy,\ s=-iz\), and use the ordered expression on \(y>z\), with the arguments interchanged on \(z>y\). The continued coefficients decay as \(e^{-E_i|y-z|}\) times endpoint polynomials. The derivative jump at \(y=z\) is that of the inverse of \(-\partial_y^2+E_i^2\) by the unit Wronskian. At each order they solve the linear Euclidean recurrence with the polynomial potential insertions just specified. Uniqueness of the decaying forced solution with that jump identifies the coefficients with the finite resolvent expansion about the constant potential. In particular the coefficient calculation requires only the continuation of polynomials at each fixed order.

The same finite resolvent coefficients can be evaluated by inserting the polynomial potential into the Gaussian heat kernel. In the heat variable \(u>0\), a product of ordered insertions is the corresponding moment of the Gaussian bridge between the two Euclidean endpoints. This follows by multiplying the intervening Gaussian kernels and dividing by the free endpoint kernel. The mean of the bridge is the straight segment and its centered Gaussian part is proportional to \(\sqrt u\). In degree \(h^j\), the inserted polynomials have total degree at most \(j\) in the time variables. Any contribution with fluctuations has at least two bridge factors, since Gaussian odd moments vanish, so its polynomial degree in the endpoints is at most \(j-2\). The pair of bridge factors contributes at least one power of \(u\) in addition to the integrated insertion measure. These contributions are therefore integrable at \(u=0\) even on the null segment, despite the free \(u^{-2}\) kernel in four dimensions. The exponential \(e^{-um_i^2}\) controls \(u\to\infty\). The order-four curved-geometry insertions have polynomial degree at most two, including their straight segment contribution.

For the continuation of the spatial inverse transform, first keep a fixed spatial distance \(R>|t-s|\). At positive real Euclidean lag \(\zeta\) both the resolvent and heat expressions are equal. The fixed-momentum spatial integral continues to \(\operatorname{Re}\zeta>0\) because of \(e^{-E_i\zeta}\). The heat expression is holomorphic where \(\operatorname{Re}(R^2+\zeta^2)>0\). Their common domain connects the positive real lag to \(\zeta=\delta+i(t-s)\) as \(\delta\downarrow0\). Continue there by uniqueness of analytic continuation and then send \(R\downarrow|t-s|\) in the signed coefficients. The fluctuation terms remain absolutely integrable and polynomial in the endpoints on the null segment. This argument uses finite Gaussian moments and the finite Taylor recursion. [Gaussian bridge heat-kernel representation](https://arxiv.org/abs/math-ph/9907022)

For the terms evaluated on the straight segment, write \(b_\ell(\tau)=1+h\tau\). Their heat exponential is that of a constant effective mass squared \(m_i^2\,\overline{b_\ell^2}\), where the bar is the segment average. Its signed null limit can be evaluated before expanding in \(h\). The two moments cancel the small-\(u\) divergences and give
\[
 \frac12\int_0^\infty u^{-2}\sum_i w_i e^{-u m_i^2\overline{b_\ell^2}}\,du
   = A_{\log}\overline{b_\ell^2}
   = \frac{A_{\log}}{3}
       \bigl(b_\ell(t)^2+b_\ell(t)b_\ell(s)+b_\ell(s)^2\bigr).
 \tag{2}
\]
For the first equality, integrate the signed Laplace combination by parts, using
\(\int_0^\infty (e^{-uy}-e^{-uz})\,du/u=\log(z/y)\) for \(y,z>0\). The factor \(1/2\) is \(8\pi^2(4\pi)^{-2}\). The common term containing \(\log\overline{b_\ell^2}\) vanishes by \(\sum w_i m_i^2=0\).

## Estimate for the exact four-derivative remainder

Use a sixth-order outgoing trial. The relative errors of the mode and its first time jet are \(O(h^7\langle k\rangle^{-7})\) on a fixed stretched square, by the physical outgoing bound with \(t(t+k_{\rm physical})\asymp h^{-1}\langle k\rangle\). The exact and trial oscillator equations give the higher derivatives, losing at most one power of \(\langle k\rangle\) per derivative. Including the null radial factor, the exact-to-trial difference is absolutely integrable after four endpoint derivatives, with majorant \(C h^7\langle k\rangle^{-2}\). At bounded \(k\) the fixed positive masses bound all denominators in the trial recursion, so the remainder in the Taylor expansion through degree four is \(O(h^5)\) in the time jets used.

At high \(k\) put \(z=1/k\). The normalized trial frequency \(W/k\) is a smooth even function of \(z\) and of finitely many bounded potential jets, with \(W/k=1+O(z^2)\). After the free phase is removed the trial pair is the product of the two inverse square roots of \(W/k\) and the exponential of \(-i\int_s^t(W/k-1)/z\). These expressions are smooth in \(z\) and the finite jets. Taylor expansion in \(h\) through degree four and then in \(z\) through degree six gives a remainder with coefficient time norms \(O(h^5)\) and a \(C^4\) symbol remainder \(O(h^5\langle k\rangle^{-7})\) after removing its six coefficients. The bounded higher time derivatives of the scaled metric provide all the jets in these expansions. The signed coefficients of \(k^0\) and \(k^{-1}\) vanish by the two moments.

At each order \(j=2,\ldots,6\), the remaining radial monomial with a high-momentum cutoff has a null integral with \(\sin(2kr)/r\) for a real even inverse power and \((1-\cos(2kr))/r\) for an imaginary odd one. For either family, the integral against \(k^{-j}\) on \(k\ge1\) is an analytic power series near \(r=0\) plus a constant multiple of a power of \(r\) times \(\log|r|\). Substitute \(v=2k|r|\), integrate the finite Taylor terms of the trigonometric function at the lower endpoint, and use the single \(v^{-1}\) term for the logarithm. Changing the cutoff at bounded momentum gives a smooth term. Both the signed exact null kernel and the finite heat coefficients are \(C^4\) there, so the first four Taylor derivatives of the combined logarithmic coefficient vanish in the difference, including order zero. The coefficient norms are \(O(h^5)\) in sufficiently many derivatives. Multiplication of the remaining \(O(r^5)\) logarithmic factor retains \(C^4\) norm \(O(h^5)\) on a fixed small window. The analytic terms and the absolutely integrable radial remainder have this same bound. This proves a \(C^4\) error estimate for the finite null expansion and includes the finite terms arising at infinite radial cutoff. [Outgoing trial estimates](../massive-friedmann-hadamard/README.md#exact-state-and-stress)

## Mixed coefficient and negative envelope

The derivative \(\partial_t\partial_s K\) applies
\[
 (-\partial_t^2+H(t)\partial_t+H'(t))
 (-\partial_s^2+H(s)\partial_s+H'(s))
\]
to \(L\). Here \(H=O(h)\) and \(H'=O(h^2)\). A polynomial fluctuation term of order \(h^j\) and endpoint degree at most \(j-2\) is either killed by the derivatives or has total order at least \(h^6\) after these factors are counted. The order-four curvature insertions obey the same count. Replacing \(H\) by \(h/(1+h\tau)\) in the compressed derivative of (2) changes only orders above four, by the displayed metric jets. In fact applying the two original compression operators to (2) with \(b_\ell=1+h\tau\) gives
\[
 -\frac{A_{\log}h^2}{3}
     \left(\frac{b_\ell(t)}{b_\ell(s)}+\frac{b_\ell(s)}{b_\ell(t)}\right).
\]
Its mixed derivative at the center is \(2A_{\log}h^4/3\). On a fixed compact square the difference from this value is \(O(h^5)\), proving (1).

For \(A_{\log}<0\), choose a nonzero nonnegative smooth bump \(\psi\) on a short interval after the center and use \(f=\psi'\) as the high-momentum envelope. Twice integrating by parts in the kernel gives \(2A_{\log}h^4(\int\psi)^2/3+O(h^5)<0\). The null-limit estimate then gives a strictly negative covariance at sufficiently large external momentum for each such late window. Reflected smooth spatial Fourier bumps give a real test. Its strict sign persists under spatial cutoff by the polynomial external-momentum bound of the diagonal construction. Because the stretched and proper time differentials agree to leading order, the support can fit any prescribed positive proper duration.

## Replay

The companion computes the segment average, the mixed derivative of the compressed segment kernel, and the derivative count for Gaussian corrections through order four. The radial remainder and the exact state are controlled by the proof above.
