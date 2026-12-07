# Transfer of the dispersive logarithm to the massive doublet

The original noncommuting massive doublet has the same leading transverse high-momentum logarithm as the massless diagonal reference. After accounting for fixed real local polynomials, the normalized massive and massless matrices converge to one another on the outgoing frequency disk near the free spin-one speed. The logarithmic double scaling and its leading damping coefficient therefore transfer to the massive Gaussian matter response. [Massless dispersive matrix](https://github.com/the-omega-institute/trureturing-experiments/pull/1651) · [Massive free-shell cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1649) · [Research issue #1652](https://github.com/the-omega-institute/trureturing-experiments/issues/1652)

## Euclidean difference at an imaginary-frequency anchor

Use the original \(C=\operatorname{diag}(1/4,3/4)\) and mass matrix \(M^2\succ0\), and the reference with the same \(C\) and zero masses. Use fixed half-density coordinates for both quadratic operators. The matrix \(M^2\) is independent of the external metric and vector sources in these coordinates. Their first and second operator variations are therefore the same for both theories. The flat Euclidean resolvents obey
\[
 G_M(p)-G_0(p)=-G_0(p) M^2 G_M(p),\qquad
 \|G_M(p)-G_0(p)\|\lesssim\min(|p|^{-2},|p|^{-4}) .
\]
The second bound uses positive mass for the massive theory and uniform ellipticity of the common principal part. Every Euclidean bubble difference contains at least one such insertion. Each source vertex is polynomial of total degree at most two. The one-line second-variation term is local in the external momentum.

Let \(Q\) be a real Euclidean external four-momentum. For the bubble difference integrand \(\Delta f(p,Q)\), subtract
\(\chi(p)T_Q^{\le 2}\Delta f(p,0)\) inside the integral. Here \(T_Q^{\le 2}\) is the Taylor polynomial at zero transfer and \(\chi\) is fixed, vanishes near \(p=0\), and equals one for \(|p|\ge 2\). This makes the difference integrable without introducing an infrared subtraction at zero loop momentum. The subtraction is a fixed local prescription for the difference. Both physical extensions can have additional fixed real reciprocal local polynomials of total degree at most four. Denote their difference relative to this prescription by \(P(z,K)\). The Euclidean two-line kernels at nonzero imaginary time agree with the paired spectral construction by the free-mode formula \(P_a e^{-E_a|\tau|}/(2E_a)\), where \(P_a\) is the species projector. Temporal derivatives of \(|\tau|\) and the second source variation supply local terms. Thus the Euclidean and retarded conventions can be matched by that polynomial. [Half-density Ward construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1636)

For \(Q=Kq\) with \(q\) in a small real Euclidean neighborhood of \((1,0,0,1)\), the subtracted integral and its first two \(q_0\) derivatives are \(O(K^2\log K)\). To see this, split into two disjoint soft regions around \(p=0\) and \(p+Q=0\), the region with both lines of order \(K\), and the tail \(|p|>A K\). Use smooth partitions whose derivatives have the corresponding scaled bounds.

- Near the first soft center the other denominator is \(O(K^{-2})\) and the vertices contribute at most \(O(K^4)\). With the mass insertion on the soft line the contribution is bounded by \(K^2 \int_{|p|\lesssim K}\min(|p|^{-2},|p|^{-4})\,d^4p=O(K^2\log K)\). If the insertion is on the hard line, the bound is \(O(K^2)\). Near the second soft center change variables so the soft momentum is the integration variable. In either representation derivatives in \(q_0\) then act on the hard line, the degree-two vertices or the scaled cutoffs, preserving those orders.
- If both lines have momenta of order \(K\), a mass insertion reduces two hard powers, giving \(O(K^2)\) after integration, with the same estimate for derivatives in \(q_0\).
- At \(|p|>AK\) derivatives of order \(n\) in the unscaled external momentum give \(O(|p|^{-2-n})\). The second-order Taylor remainder and its first two scaled derivatives are \(O(K^3|p|^{-5})\), giving \(O(K^2)\) after integration. Over \(1\lesssim |p|\lesssim AK\) the polynomial subtraction terms also contribute at most \(O(K^2\log K)\) by their three respective powers of \(Q\).

Take \(w=z/K\) and \(u=w^2\). At the Euclidean anchor \(w=i\), \(u=-1\), these bounds give \(O(K^{-2}\log K)\) for the first three Taylor coefficients in \(u\) of \(K^{-4}(\Pi_M-\Pi_0-P)(Kw,K)\). The even sector applies because the two transverse momentum sources have the same spatial parity and their pair form factors have real symmetric products. Fixed local terms outside this even representation may be kept in \(P\).

## Transfer through the outgoing cut

The normalized spectral measures \(K^{-4}\rho(Ks,K)\,ds\) equal the measures at unit total momentum and mass-squared matrix \(M^2/K^2\), using the two derivative factors in each source. Their integrals over bounded energy windows converge weakly to the massless measures. This follows directly in the three-momentum integral. On each bounded momentum region the singular factors are at worst \(1/(|\mathbf p|\,|\hat z-\mathbf p|)\), which is integrable at the two distinct soft centers. The projectors converge away from these centers. The measure up to energy \(R\) is uniformly \(O((1+R)^5)\), since the cubic volume, squared vertices and two energy denominators give five net powers.

The even dispersion integral with three subtractions at \(u=-1\) uses
\[
 \frac{2s(u+1)^3}{(s^2+1)^3(s^2-u)} .
\]
The kernel is \(O(s^{-7})\) for bounded \(u\) at large \(s\), and the measure bound controls the tail uniformly. Away from a real energy interval containing \(1/\sqrt2\), the integral of the normalized difference tends to zero uniformly on a smaller complex disk by the weak convergence and this tail bound.

Within that interval the two light-containing shells for large \(K\) stay uniformly away from zero daughter radii. A soft daughter in the limiting shell would require \(s\) equal to a principal speed. The interval can be chosen strictly between the two speeds, so the heavy–heavy channel is closed. The two active triangle edges and the integrated radius are transverse in the limiting light–light and heavy–light shells. The implicit radius and interval endpoints therefore vary holomorphically with \(s\) and \(K^{-2}\) on a smaller neighborhood. The matrix density extends holomorphically there. It converges uniformly to the massless density, including the mixed channel whose principal-order overlap vanishes. In the interval Cauchy integral, subtract the analytic numerator at the pole before integrating, leaving the explicit local logarithm. Both pieces converge uniformly on the outgoing disk with the continued logarithm. Combining the two interval parts and the Euclidean anchor gives
\[
 K^{-4}(\Pi_M-\Pi_0-P)(Kw,K)\longrightarrow0
\]
uniformly on this outgoing disk.

## Constrained pole

Let \(L=\log(K^2/\mu^2)\), \(g=\lambda/(K^2 L)\), and let \(s_\lambda\) be the simple real limiting Schur root in the massless calculation for fixed small \(\lambda>0\). The scaled massive inverse has the same limiting matrix and the same \(L^{-1}\) correction apart from the degree-four part of \(P\) on the ray and an \(o(L^{-1})\) remainder. The shift stays invertible. Analytic simplicity transfers the nearby pole on the outgoing continuation. The real part of the leading correction can depend on \(P\). Its imaginary part is the same strictly negative coefficient at order \(L^{-1}\), because \(P\) is real reciprocal and the limiting constrained eigenvector is real. This transfers the double-scaling damping result to the original massive Gaussian matter resummation.

The replay checks the noncommuting resolvent insertion identity using rational arithmetic. It also integrates the first dispersion moment left after the anchor subtractions in the normalized three-momentum variables. The recorded matrix differences decrease as the scaled masses approach zero.

~~~sh
python3 ch39-aether-spin-one-massive-dispersion.py
~~~
