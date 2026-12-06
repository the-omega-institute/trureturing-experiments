# Equality of relative soft TT profiles on the staggered lattice

In the first-order scalar recoil model at strict massless CFL, the relative infrared logarithm cancels for two stationary hard modes, or for two moving modes with the same pair \((\sin\theta_p,b_p)\), where \(b_{p,i}=\sin(a_ip_i)/a_i\). Equal energy can give different profiles. Two distinct energies can give the same profile. [Research issue #1457](https://github.com/the-omega-institute/trureturing-experiments/issues/1457) · [Single-mode soft primitive #1455](https://github.com/the-omega-institute/trureturing-experiments/issues/1455)

## Common TT coordinates

Use fixed nonzero hard physical momenta \(p,q\) in the Brillouin torus, the same spacings \(a_i>0\) and time step \(\tau\), and \(\sum_i(\tau/a_i)^2<1\). The angle per time step is on the positive branch,
\[
 \theta_p=2\arcsin\sqrt{\sum_i(\tau/a_i)^2\sin^2(a_ip_i/2)}.
\]
Use the canonical oscillator normalization \(\nu_p^2=\tau/(2\sin\theta_p)\) and the group velocity \(v_p=\tau^{-1}\nabla_p\theta_p=2\nu_p^2 b_p\). The strict speed bound gives \(|v_p|<1\) at each retained hard mode. [Strict velocity bound #1429](https://github.com/the-omega-institute/trureturing-experiments/issues/1429)

In the total-momentum-\(p\) fiber, an emitted graviton of physical momentum \(k\) leaves an outgoing scalar at \(p-k\). Match this coordinate with \(k\) and the outgoing scalar \(q-k\) in the other fiber, using the same single-particle normalization. Represent TT vectors as spatial symmetric matrices with Frobenius inner product, traceless and transverse to \(s(k)_i=2\sin(a_i k_i/2)/a_i\). Use a common staggered Fourier frame for the components. The resulting space of radiative coordinates is shared by the two fiber representations. The relative norm is computed in this chosen representation.

For a real unit vector \(n\), put \(P_n=I-nn^{\mathsf T}\) and
\[
 \operatorname{TT}_n(b\otimes b)
   =(P_n b)\otimes(P_n b)-\tfrac12|P_n b|^2 P_n .
\]
It has squared Frobenius norm \(|P_n b|^4/2\). At \(k=rn\) with \(r\downarrow0\), \(s(k)/|s(k)|=n+O(r^2)\). The recoil detuning is \(\Delta_p=\theta_k+\theta_{p-k}-\theta_p=\tau r(1-v_p\cdot n)+O(r^2)\). Also \(\nu_k=(2r)^{-1/2}(1+O(r^2))\), and the spatial bilocal covector tends to \(b_p\) with error \(O(r)\). Thus the primitive in the common embedded tensor coordinates is
\[
 G_p(rn)=\frac{A_p(n)}{i r^{3/2}}+O(r^{-1/2}),\qquad
 A_p(n)=\frac{\nu_p^2\,\operatorname{TT}_n(b_p\otimes b_p)}
                  {\sqrt{2}\,\tau(1-v_p\cdot n)} .
\]
The phase convention here divides the vertex by \(e^{i\Delta_p}-1\). The estimates are uniform in \(n\) for each fixed hard mode. A common change of orthonormal TT coordinates, including a polarization sign, preserves the relative norm. The embedded formula works across polarization-frame charts. Using a consistent momentum lift, the hard input and outgoing scalar have cancelling reciprocal rephasings in the soft limit. Smooth scalar-mode phases also cancel in that limit between \(p\) and \(p-k\). The projection removes longitudinal and trace changes before taking the relative norm. [Soft recoil expansion #1455](https://github.com/the-omega-institute/trureturing-experiments/issues/1455)

## When the logarithm cancels

With the continuum box measure \(d^3k/(2\pi)^3\), the coefficient of \(\log(1/\varepsilon)\) in the squared relative norm with \(|k|>\varepsilon\) is
\[
 L(p,q)=(2\pi)^{-3}\int_{S^2}\|A_p(n)-A_q(n)\|_{\rm F}^2\,d\Omega .
\]
The cross term between the leading and remainder amplitudes is integrable since its radial density is \(O(1)\,dr\). The profiles are continuous because their denominators are positive. Therefore \(L(p,q)>0\) whenever the profiles differ at any direction.

If \(b_p=0\), the entire profile vanishes. A nonzero \(b_p\) has only the two vanishing directions \(\pm b_p/|b_p|\). Thus equal nonzero profiles require \(b_q=\lambda b_p\) for some real \(\lambda\ne0\). Write \(\alpha_p=\nu_p^2\). On the common equator the denominators are both one. Equality there gives \(\alpha_p=\alpha_q\lambda^2\). At a tilted direction off the common axis with \(b_p\cdot n\ne0\), this numerator agreement forces equal denominators, so \(\alpha_p=\alpha_q\lambda\). Positivity and \(\lambda\ne0\) imply \(\lambda=1\) and \(\alpha_p=\alpha_q\). Conversely, those equalities give equal profiles by the displayed formula. Since \(\alpha_p=\tau/(2\sin\theta_p)\), the nonstationary condition is equality of \(b_p\) and \(\sin\theta_p\).

When the leading profiles agree, the relative amplitude is \(O(r^{-1/2})\) near zero graviton momentum, with radial squared density \(O(r)\,dr\). The other endpoint in each fiber is where the outgoing scalar tends to zero. For the \(p\) fiber write \(s=p-k\to0\). The detuning is then \(\tau|s|(1-v_p\cdot\widehat s)+O(|s|^2)\) and the bilocal covector differs from half the TT spatial covector at \(k\) by \(O(|s|)\). Its transverse part is \(O(|s|)\), so the TT quadratic factor is \(O(|s|^2)\). The soft scalar oscillator and inverse detuning give an amplitude \(O(|s|^{1/2})\), which is square integrable. The two fiber endpoints may be at different \(k\). On the remaining compact region, strict triad nonresonance bounds the inverse detuning. Thus the relative primitive has a square-integrable limit exactly in the cases just classified. [Outgoing-scalar endpoint #1455](https://github.com/the-omega-institute/trureturing-experiments/issues/1455) · [Strict cubic nonresonance #1447](https://github.com/the-omega-institute/trureturing-experiments/issues/1447)

## Exact examples

Take \(\tau=1\), \(a_i=2\), and write step angles \(a_ip_i\) in units of \(\pi/3\). The CFL sum is \(3/4\).

| Step-angle pair | Energy or signature | Relative profile |
|---|---|---|
| \((1,0,0),(0,1,0)\) | Equal energy and speed | Different axes, so \(L>0\) |
| \((1,2,0),(2,1,0)\) | Equal energy, equal \(b\) | Same profile |
| \((1,2,2),(2,2,2)\) | \(\sin^2(\theta/2)=7/16,9/16\), so equal \(\sin\theta\) | Same moving profile at distinct energies |
| \((1,2,0),(-1,-2,0)\) | Equal energy and opposite \(b\) | Different Doppler denominators, so \(L>0\) |
| \((3,0,0),(3,3,0)\) | Distinct stationary hard modes | Both profiles vanish |

The replay uses rational squared amplitudes in common embedded TT coordinates. For the first pair, the squared relative profile at \(n=(1,0,0)\) is \(3/320\). For the opposite pair it is \(1/192\) at the same direction. It checks nonzero matching tensors for the two distinct-energy modes and exact agreement in their sine signatures.

~~~sh
python3 experiments/quantum-geometry/staggered-relative-soft-tt/ch39-staggered-relative-soft-tt.py
~~~

## Continuum angular contraction

For the physical kick \(\exp(-i\kappa\tau V)\), multiply the profile by \(\tau\) and the squared-norm coefficient by \(\tau^2\). Refine at strict CFL with fixed nonzero physical momenta \(P,Q\). Then \(b_P\to P\), \(\nu_P^2\to(2|P|)^{-1}\), and \(v_P\to\widehat P\). The limit of the physical profile is
\[
 A_P^{\rm cont}(n)=
 \frac{\operatorname{TT}_n(P\otimes P)}{2\sqrt{2}|P|(1-\widehat P\cdot n)} .
\]
To pass to angular integrals, use \(v_p\parallel b_p\), with the same orientation at a moving mode. Writing \(x=\widehat b_p\cdot n\), the ratio \((1-x^2)/(1-|v_p|x)\) is at most \(2\) for \(x\ge0\) and at most \(1\) for \(x\le0\). The remaining factor \(\nu_p^2|b_p|^2\) stays bounded on refinement. Pointwise convergence except at the forward directions therefore gives convergence of the squared and cross angular integrals by dominated convergence. In any bounded physical momentum set, sufficiently fine spatial steps give \(|a_i p_i|<\pi/2\). The sines are then injective and the only stationary momentum in that set is zero, so distinct nonzero momenta in the set cannot have matching lattice profiles.

Let \(a=\widehat P\), \(b=\widehat Q\), \(s=a\cdot b\), and \(d=1-s\). The normalized spherical average of the two unit-direction TT tensors contracted and divided by \((1-a\cdot n)(1-b\cdot n)\) is
\[
 f(s)=\tfrac12+\tfrac{s}{6}+d\log(d/2),\qquad f(1)=\tfrac23 .
\]
To derive it, set \(A=1-a\cdot n\) and \(B=1-b\cdot n\). The undivided contraction is \((s-(a\cdot n)(b\cdot n))^2-\tfrac12(1-(a\cdot n)^2)(1-(b\cdot n)^2)\). Dividing by \(AB\) splits it into
\[
 \frac{A-d}{B}+\frac{B-d}{A}-A-B+\frac{AB}{2}+2d
 +\frac{d^2}{AB}-d\left(\frac1A+\frac1B\right).
\]
The first two terms each have spherical average \(s\), by azimuthal averaging about the axis in their denominator. Also \(\langle A\rangle=\langle B\rangle=1\) and \(\langle AB\rangle=1+s/3\), giving \(1/2+s/6\) for the regular part.

For \(d>0\), replace \(A,B\) in the last three denominators by \(A+\epsilon,B+\epsilon\). The spherical average of \(1/(A+\epsilon)\) is \(\tfrac12\log((2+\epsilon)/\epsilon)\). Combining the product of denominators with a parameter \(t\in[0,1]\), its average is
\[
 \int_0^1\frac{dt}{\epsilon(2+\epsilon)+2dt(1-t)}
 =\frac{1}{d z}\log\frac{z+1}{z-1},
 \qquad z=\sqrt{1+2\epsilon(2+\epsilon)/d}.
\]
The regulator combination tends to \(d\log(d/2)\). Near either forward pole at angular distance \(\alpha\), its combined integrand is bounded by a constant times \((\alpha+\epsilon)/(\alpha^2+\epsilon)\le 1/\alpha+1\), which is integrable on the sphere. This justifies removing the regulator in the integral. The result is continuous at \(s=1\) since \(d\log d\to0\). At \(s=1\) the contraction reduces directly to \((1+a\cdot n)^2/2\), whose average is \(2/3\).

The cross coefficient with measure \((2\pi)^{-3}d\Omega\) is \(|P||Q|f(s)/(16\pi^2)\). The individual coefficient is \(|P|^2/(24\pi^2)\), giving the relative coefficient
\[
 \frac{(|P|-|Q|)^2}{24\pi^2}
 +\frac{|P||Q|}{8\pi^2}d\left(\tfrac16-\log(d/2)\right).
\]
It vanishes exactly when \(P=Q\). The replay compares direct spherical quadrature of the contraction at \(s=-1,0,1\) with the formula, retaining the exact lattice checks above.
