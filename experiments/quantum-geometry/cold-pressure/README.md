# A pressure cutoff for frozen dust growth

The physical scalar wave and a moving material reference can share a characteristic speed on the curved LRS slice. At positive fixed density the cold resonance has a growing eigenvalue on the wave-number cube-root scale. When the sound speed shrinks with wave number, its first effect on that scale is governed by \(c_f k^{2/3}\). The resulting cubic has an explicit threshold for growth on this scale. [Research issue #1838](https://github.com/the-omega-institute/trureturing-experiments/issues/1838)

## A family at fixed drift

Fix small positive matter amplitude and use the balanced normal-energy and current profiles for a fluid with \(p=w\rho_{\rm f}\), where \(c_f=\sqrt w\) is its rest-frame sound speed. The constraint inverse and the momentum-to-velocity map of the pressure-supported reference extend smoothly to \(w=0\) near a strictly timelike profile. For example take a constant positive normal-energy profile \(\mu\) and \(j/\mu=-R(\cos z,\sin z,0)\) at \(s=1\). This current is balanced for every \(R\). At the selected point \(z=0\) the physical velocity is positive along \(e=e_x\). At zero amplitude and \(w=0\) its length is \(R\), so the derivative with respect to \(R\) is one. The projected conformal correction and source inversion depend smoothly on \((a,w,R)\). The scalar implicit function theorem gives \(R(a,w)\) such that the physical drift \(b=c_s e\) there, \(c_s=\sqrt7/5\). Fix \(a>0\) in this family. In the orthonormal Gaussian frame, let \(D_0>0\) be the densitized mass of the limiting dust. [Pressure-supported material data](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference) · [Curved scalar resonance](https://github.com/the-omega-institute/trureturing-experiments/tree/99cf05f5415c075e0236ddbebc88cfb1f36717a3/experiments/quantum-geometry/dust-characteristics)

Use the conserved number density \(n=\rho_* (\rho_{\rm f}/\rho_*)^{1/(1+w)}\) for a fixed \(\rho_*>0\). The fluid energy equation implies \(\nabla_\mu(nu^\mu)=0\). Its coordinate density \(D=\sqrt{-g}\,n u^0\) obeys the same divergence form \(\partial_tD+\partial_i(Db^i)=0\) as cold dust. At \(w=0\), \(n=\rho_{\rm f}\). In these variables the pressure force in the equation for coordinate velocity \(b\), in addition to the Christoffel terms, is
\[
 -\frac{w}{(u^0)^2}(g^{i\alpha}-b^i g^{0\alpha})\partial_\alpha\log n.
\]
This follows by writing the pressure gradient in the covariant Euler equation as \(-w(g^{\mu\alpha}+u^\mu u^\alpha)\partial_\alpha\log n\), then subtracting \(b^i\) times the zeroth equation before converting to coordinate time. [Covariant fluid frame equations](https://arxiv.org/abs/gr-qc/0202014)

## Competition on the cube-root scale

Write \(k>0\) for spatial wave number along \(e\), \(d=\delta D\), \(\nu=ik\,\delta b\), and keep the signed scalar amplitude \(s\) in the compatible harmonic companion. Use
\[
 \lambda=-ic_s k+k^{1/3}\zeta,\qquad
 c_f=\chi k^{-2/3},\qquad
 \sigma=(1-c_s^2)\chi.
\]
The scaling keeps \(a,\chi\) fixed. The factor \(1-c_s^2\) is the first-order relativistic velocity-addition factor for the rest-frame sound speed about a moving reference. The density pressure term produces the same factor directly. At the selected orthonormal cell, the longitudinal differential on \(d/D\) is \(c_s\lambda+ik=ik(1-c_s^2)+c_s k^{1/3}\zeta\), and \((u^0)^{-2}=1-c_s^2\). Therefore the leading pressure increment in the \(\nu\) equation is \(w k^2(1-c_s^2)^2 e\,d/D\).

The signed scalar source of the number-density variation is smooth through \(w=0\). Its leading value is \(B_s=-\mathcal S/(2c_s m\mathcal K)\) with \(\mathcal S=32u^0/25\), \(\mathcal K=50/7\), and \(m=M_P^2\). Indeed \(\partial\rho_{\rm f}/\partial n=(1+w)\rho_{\rm f}/n\) tends to one, so the stress variation reduces to the Ward-compatible dust source. The metric geodesic force entry tends to the same \(\mathcal F=576/625\). The defining geometric derivative auxiliaries are enforced just as in the cold harmonic companion. [Cold scalar-density feedback](https://github.com/the-omega-institute/trureturing-experiments/tree/0107921638d07a97b46d7f784076994cead49016/experiments/quantum-geometry/dust-spectral)

For clarity, use \(s\) at order one, \(\nu=k^{2/3}u_1\), \(d=k^{1/3}d_1\). The other wave bands are still separated in speed from the selected signed scalar. Eliminating them by the \(O(k^{-1})\) resolvent gives an amplitude \(O(k^{-2/3})(|s|+|u_1|+|d_1|)\). The fluid pressure depends on \(\delta\log n=d/D-\delta\log\sqrt{-g}-\delta\log u^0\). In this scaling \(\delta b=O(k^{-1/3})\) and the retained metric variation is \(O(k^{-1})\) for bounded normalized amplitudes. The last two terms in the logarithm are therefore at least \(k^{-2/3}\) smaller than the coefficient scale of \(d/D\). The temporal offset in the pressure differential also has relative order \(k^{-2/3}\). Smooth coefficient drift along the small-\(w\) family is \(O(w)\). Other frozen terms after scaling are \(O(k^{-1/3})\) at worst, by the same row estimates as for cold dust. This controls the spectral pencil uniformly on bounded complex \(\zeta\) disks.

The limiting equations are
\[
 \zeta s=B_s d_1,\qquad
 \zeta u_1=i\mathcal F e\,s+\frac{\sigma^2}{D_0}e\,d_1,\qquad
 \zeta d_1=-D_0 e\cdot u_1.
\]
The two transverse directions give a factor \(\zeta^2\). The longitudinal factor is
\[
 \zeta^3+\sigma^2\zeta-i\kappa_0=0,\qquad
 \kappa_0=\frac{D_0\mathcal F\mathcal S}{2 c_s m\mathcal K}>0 .
\]
At \(\chi=0\) this is the cold cubic. For each simple nonzero limiting root the frozen spectral pencil has a corresponding root with error \(O(k^{-1/3})\) in \(\zeta\), by the simple-root argument on the eliminated determinant.

## The sharp leading-order threshold

Substituting \(\zeta=iy\) yields the real depressed cubic \(y^3-\sigma^2 y+\kappa_0=0\). If \(4\sigma^6<27\kappa_0^2\), it has one real root and a nonreal conjugate pair. Hence one tracked branch has positive real growth at order \(k^{1/3}\). If \(4\sigma^6>27\kappa_0^2\), all three roots are real and distinct, giving three imaginary leading offsets. Their real parts in \(\lambda\) are \(O(1)\) at the stated exact scaling. One can obtain the root count by evaluating the cubic at \(y=\pm\sigma/\sqrt3\), with \(\sigma=0\) handled by monotonicity. Thus the cutoff occurs at
\[
 \chi_*=\frac{(27\kappa_0^2/4)^{1/6}}{1-c_s^2}
\]
for \(c_f k^{2/3}\). The discriminant-zero pair is repeated and needs the next corrections. The claims concern frozen derivative-compatible harmonic evolution. Finite-frequency physical subsidiary constraints and the nonlinear cold limit remain open.

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-cold-pressure.py

The replay checks the rational threshold sign in units of \(\kappa_0\), including an exact three-real-root fixture. It computes finite-frequency roots of the scalar oscillator plus longitudinal pressure model on both sides, with the opposite scalar branch retained. The Schur reduction controls the full frozen system.
