# Polynomial spectral growth from two or more real longitudinal harmonics

For the exact homogeneous material-area Hamiltonian with fixed means, retaining the full sine and cosine pairs through degree two changes the high-energy growth of the classical phase volume. There are open families of scaled configurations whose momentum amplitudes grow as a positive power of energy. This gives a variational exponent for every fixed degree and, starting at degree two, the same logarithmic growth exponent for the quantum spectral counting function of the reciprocal coherent Hamiltonian.

## The sign constraint on scaled profiles

Fix a smooth expanding reference reading, the positive homogeneous rest coefficient and arbitrary prescribed means of the logarithmic trace and canonical momentum. Let \(\mathcal T_m^0\) be the real mean-zero trigonometric space of degree at most \(m\), with \(d=2m\) nonconstant real modes normalized in \(L^2(dx)\). The energy is comparable above and below by positive multiples of

\[
 \int e^q\,dx+\int e^{u-q}\,dx+\operatorname{TV}(u-2q/3),
 \qquad u=\frac{P}{R_*e^q}.
 \tag{1}
\]

[Exact reciprocal energy](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

Define \(\beta_m\) as the maximum of \(\beta\ge0\) over \(Q,p\in\mathcal T_m^0\), with \(\|p\|_2=1\), subject to

\[
       \max Q\le1,\qquad
       \beta-\min Q\le1,\qquad
       p(x)>0\ \Longrightarrow\ Q(x)\ge\beta.
 \tag{2}
\]

The feasible set contains \(\beta=0,Q=0\). By mean-zero normalization the fixed-dimensional configuration coefficients are bounded by a uniform multiple of \(\max Q\). The constraints give \(0\le\beta\le1\). All constraints are closed under coefficient convergence, including the final implication since strict positivity persists at a fixed point. Consequently the maximum exists.

To see necessity, let \(L=\log E\), with \(E\to\infty\), and consider any sequence of sublevel points \(H\le E\). If \(a=\|q-\bar q\|_2\), fixed-dimensional norm equivalence and mean-zero normalization give \(\max(q-\bar q)\ge c_m a\) and \(\|q_x\|_\infty\le C_m a\). Integrating the first exponential in a one-unit neighborhood of the maximum gives \(\max q\le L+O(\log(1+a))\). Hence \(a=O(L)\) and any limiting rescaled \(q/L\to Q\) has \(\max Q\le1\).

There exists a point of the circle with \(P=\bar P\), so the variation estimate (1) bounds \(\|u\|_\infty\) by the value \(|\bar P|/(R_*e^{\min q})\) plus \(O(E+L)\). Both this bound and the upper bound for \(R\) are polynomial in \(E\). Thus the momentum coefficient norm is polynomial in \(E\), and a subsequence of points with momentum norm growing as a positive power of \(E\) has

\[
 \frac{\log\|P-\bar P\|_2}{L}\to\beta>0,
 \qquad \frac{P-\bar P}{\|P-\bar P\|_2}\to p
\]

with \(\|p\|_2=1\). The limiting \(p\) has zero mean and changes sign. For large \(E\) the full \(P\) also changes sign and has a zero. The variation bound now gives \(\|u\|_\infty\le C(E+L)\). At points with \(p\ne0\), the exponent of \(|u|\) is \(\beta-Q(x)\), hence \(\beta-Q(x)\le1\). A nonzero trigonometric polynomial has no interval of zeros. Continuity yields \(\beta-\min Q\le1\).

If a point satisfied \(p(x)>0\) and \(Q(x)<\beta\), both inequalities would be strict with margins on a fixed spatial neighborhood. There \(u>0\) would grow exponentially in \(L\). The second integral of (1) would then grow faster than every power of \(E\). This is incompatible with the sublevel. Thus all of (2) holds.

In particular for every fixed \(\epsilon>0\), the sublevel satisfies \(\|P-\bar P\|_2\le E^{\beta_m+\epsilon}\) for sufficiently large \(E\). Failure would give a subsequence contradicting (2). Together with the \(O(L)\) bound for the configuration this gives the logarithmic upper bound \(d\beta_m\) for its phase-volume growth.

## Open recovery families

Suppose \(\beta_m>0\). For every \(0<\beta<\beta_m\) sufficiently near the maximum, a recovery family with strictly positive margins can be obtained as follows. Start with an optimizer. Multiply \(Q\) and its associated \(\beta_m\) by \(s<1\) sufficiently near one. The first two inequalities in (2) are now strict. Lower the scaled exponent by an additional sufficiently small positive amount. The resulting \(\beta\) can approach \(\beta_m\) from below.

On a compact sublevel of \(Q\) slightly above this new \(\beta\), the original \(p\) is nonpositive on a uniform spatial neighborhood. Convolve \(p\) on the circle with a smooth nonnegative kernel of integral one, supported in a sufficiently short interval and positive near zero. At every point of the compact sublevel the convolution is strictly negative, because a nonzero trigonometric polynomial cannot vanish on a spatial interval. Convolution preserves the real mean-zero degree-\(m\) profile space. Taking the kernel narrow also preserves nonzero norm. Renormalizing it gives a new profile, still denoted \(p\).

There are now uniform coefficient neighborhoods \(\mathcal U_Q,\mathcal U_p\) of \(Q,p\) and \(\delta>0\) such that for every pair in those neighborhoods

\[
 \max Q<1-\delta,\qquad
 \beta-\min Q<1-\delta,\qquad
 p<-\delta\ \text{on}\ \{Q\le\beta+\delta\}.
 \tag{3}
\]

The neighborhoods need not preserve unit norm of \(p\). Set \(q=\bar q+LQ\), \(P=\bar P+E^\beta p\). On \(\{Q\le\beta+\delta\}\), \(P<0\) for large \(E\) and \(e^{u-q}\le e^{-q}\). The second margin yields \(-\min Q<1-\delta-\beta\). On the complement \(Q>\beta+\delta\), \(u\) is uniformly bounded by \(CE^{-\delta}\), since \(\beta>0\). There \(e^{-q}\) is bounded. The first integral of (1) is at most \(CE^{1-\delta}\). Direct differentiation gives the variation estimate

\[
 \operatorname{TV}(u-2q/3)
 \le C(1+L)(E^{\beta-\min Q}+E^{-\min Q}+1)
 \le CE^{1-\delta/2}
\]

for sufficiently large \(E\). Uniformly throughout the recovery family, \(H\le E^\gamma\) with a fixed \(\gamma<1\).

The open neighborhoods have positive fixed coefficient volumes. Dilation in \(q\) by \(L\) and in \(P\) by \(E^\beta\) yields a region of phase volume at least \(c L^d E^{d\beta}\), contained in \(H\le E\). With the preceding upper bound, and letting \(\beta\) approach \(\beta_m\), this proves

\[
 \lim_{E\to\infty}\frac{\log\operatorname{vol}_{2d}\{H\le E\}}
                         {\log E}=d\beta_m
 \quad\text{when }\beta_m>0.
 \tag{4}
\]

If \(\beta_m=0\), the upper bound and a single fixed positive-volume sublevel give the same zero exponent.

## The transition from degree one to degree two

For \(m=1\) every nonzero mean-zero \(p\) is a single sinusoid. Its positive set is half the circle. The mean-zero \(Q\) obeys \(Q(x+\pi)=-Q(x)\). By continuity (2) requires \(Q\ge\beta\) at both antipodal endpoints of the positive half-circle, which implies \(\beta=0\). [One-pair logarithmic phase volume](https://github.com/the-omega-institute/trureturing-experiments/blob/84e8cf4f21c695822e0c789538b16d204c5dc807/experiments/quantum-geometry/radiation-one-pair-phase-volume/README.md)

For \(m\ge2\) take the explicit profiles

\[
 Q(x)=\tfrac12\cos x-\tfrac16\cos 2x,\qquad
 p_*(x)=\cos x+\tfrac12\cos2x .
\]

Set \(p=p_*/\|p_*\|_2\). As a function of \(z=\cos x\), \(Q=1/6+z/2-z^2/3\), with minimum \(-2/3\) and maximum \(17/48\). The positive set of \(p_*\) is \(z>(\sqrt3-1)/2\). On its closure the concave quadratic \(Q\) has minimum \((5\sqrt3-5)/12>3/10\); at the other endpoint \(Q(1)=1/3\). Thus \(\beta=3/10\) is feasible and \(d\beta_m\ge3m/5>1\) for \(m\ge2\).

There is also a simple finite-degree upper bound. Take a maximum point of \(Q\) and the \(m\) other points of its equally spaced \((m+1)\)-point grid. The sample average of a mean-zero trigonometric polynomial of degree \(m\) equals zero on this grid. Because a nonzero \(p\) is positive somewhere, \(\max Q\ge\beta\). The other values of \(Q\) are at least \(\beta-1\). Summing gives \(0\ge(m+1)\beta-m\), hence

\[
                   \frac3{10}\le\beta_m\le\frac m{m+1}
                         \qquad(m\ge2).
 \tag{5}
\]

The lower bound also shows that increasing the finite mode space from degree one to degree two changes the energy growth class itself. No continuum limit is used in this argument.

## The same quantum exponent for every fixed degree at least two

Fix \(m\ge2\), \(\hbar>0\) and one fixed Gaussian coherent metric on the coefficient space. Let \(B=\operatorname{AW}((1+H)^{-1})\) and \(K=B^{-1}-1\). The finite nonconstant mode Hamiltonian has compact resolvent. Write \(n_K(E)\) for the number of its eigenvalues at most \(E\), counted with multiplicity.

For \(r>d\beta_m>1\), (4) gives integrability of \((1+H)^{-r}\) in Liouville measure by the layer-cake identity. The coherent resolution measure is \(dz/(2\pi\hbar)^d\). Scalar convex Jensen applied to each normalized eigenvector of \(B\), followed by the orthonormal eigenbasis sum and the resolution of identity, gives

\[
       \operatorname{Tr}B^r
       \le\int (1+H(z))^{-r}\frac{dz}{(2\pi\hbar)^d}<\infty .
\]

Each eigenvalue of \(K\) at most \(E\) contributes at least \((1+E)^{-r}\) to the trace. Therefore \(\limsup\log n_K(E)/\log E\le r\), and one can decrease \(r\) to \(d\beta_m\).

For the reverse bound, use an open recovery family \(\Omega_E\) as in (3), choosing fixed rectangular coefficient boxes in the two neighborhoods. Its localization operator \(A_E=\operatorname{AW}(1_{\Omega_E})\) lies between zero and one. Its trace is its normalized phase volume \(V_E\). The trace of its square is the double integral of the squared coherent overlap over that region. The inner half of each dilated rectangular box has volume a fixed fraction of the original and contains a fixed-radius phase ball at every center for large \(E\). For a fixed Gaussian metric the squared overlap is uniformly positive on every such translated ball. Hence \(\operatorname{Tr}A_E^2\ge c_0 V_E\) for some \(0<c_0<1\). For its eigenvalues \(0\le\lambda_j\le1\), the contribution of \(\lambda_j<c_0/2\) to \(\sum\lambda_j^2\) is at most \(c_0V_E/2\), and each other eigenvalue contributes at most one. Thus at least \(c_0V_E/2\) eigenvalues are at least \(c_0/2\). Positivity of coherent quantization gives \(B\ge (1+E)^{-1}A_E\), so by the variational principle \(n_K(C E)\ge c V_E\) for a fixed \(C>0\) and large \(E\). Inserting the recovered volume and approaching \(\beta_m\) proves

\[
           \lim_{E\to\infty}\frac{\log n_K(E)}{\log E}
                             =2m\beta_m,\qquad m\ge2.       \tag{6}
\]

The variational characterization (2) supplies a finite-degree optimization problem for the spectral growth exponent. Finding its exact value as a function of \(m\), its maximizers, and its subleading spectral asymptotics remain open.

## Replay

The standard-library companion checks immutable inputs, algebraic signs and extremal bounds for the degree-two fixture, the equally spaced sample identities, and numerical growth of the three positive energy terms along strict recovery rays.

~~~sh
python3 -B ch39-radiation-two-harmonic-polynomial-spectrum.py
~~~
