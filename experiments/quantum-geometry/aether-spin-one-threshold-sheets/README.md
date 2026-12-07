# Two mixed-channel sheets at the bare spin-one opening

At the first mixed matter opening, the free transverse æther wave has energy \(F=K_*/\sqrt2\), with \(8<K_*<9\). The Gaussian matter resummation has two nearby poles on the two mixed-channel sheets after continuation through the already open light–light cut. Their positions agree through second order in the coefficient \(g\) multiplying the canonical matter Hessian and separate at order \(g^{5/2}\). [Exact mixed onset](https://github.com/the-omega-institute/trureturing-experiments/pull/1641) · [Spin-one Schur complement and retarded convention](https://github.com/the-omega-institute/trureturing-experiments/pull/1642) · [Research issue #1643](https://github.com/the-omega-institute/trureturing-experiments/issues/1643)

## An open regular light–light channel

Keep the original matter doublet and the free spin-one speed \(s_1=1/\sqrt 2\). At every \(K\in[8,9]\), the heavy–heavy continuum is above \(K/\sqrt2\) because each heavy energy is at least \(\sqrt3\,r/2\). A light–light stationary split is forward and collinear by the positive radial velocities. For the light branch put \(f(r)=\sqrt{147/64+r^2/4}\), which bounds \(E_L(r)\) from above and satisfies \(f'<1/2\).

If the smaller radius is at most one, \(E_L\) on that radius is at most \(\sqrt{19/32+3/4}<7/6\). The bound uses \(E_L(0)^2\le19/32\) and the largest spatial kinetic entry \(3/4\). The larger radius is at most \(K\). The sum is less than \(7/6+43/10+(K-8)/2\), using \(f(8)<43/10\). If both radii are at least one, convexity gives \(f(p)+f(K-p)\le f(1)+f(K-1)<8/5+77/20+(K-8)/2\). Each upper bound is strictly below the free energy at \(K=8\), and its growth rate is below \(s_1\). Thus all these critical values lie strictly below \(K/\sqrt2\).

The light–light energy level at \(F\) is regular and compact. Starting from its symmetric longitudinal split, add transverse momentum until both daughter energies sum to \(F\); the result is noncollinear. Perturb the two radii along that regular level to make their energies unequal. The light eigenvectors can be chosen proportional to \((-u(r),1)\), \(u(r)>0\), so their matrix element of the positive diagonal \(I-C\) is positive. With nonzero transverse projection and unequal energies, the light–light vector current has nonzero weight on an open patch. Its spectral matrix is real analytic around \(F\) by analytic transport of the compact regular level. This permits a common analytic continuation through the light–light cut.

## The mixed branch at the endpoint

Write \(O_A=e\cdot J/\sqrt{c_{14}}\) and \(O_b=e_i(T^{0i}-J_i)\) for the two canonical transverse sources. Near the minimum of the mixed energy map, both form factors have a factor \(e\cdot\mathbf p\) and vanish at the collinear configuration. The gap and species factors in \(O_A\) are nonzero at that minimum by the exact mixed-onset calculation. The positive Hessian and analytic Morse coordinates give
\[
 \rho_{HL}(F+x)=x^{3/2}\mathcal R(x),\qquad x\ge0 ,
\]
with \(\mathcal R\) analytic and \(\mathcal R_{AA}(0)>0\). In the Morse variables the two form factors supply at least two powers of radius together. Spherical integration kills all odd total degrees, and the remaining delta integral contributes one more power of radius. The analytic integral has a convergent series in \(x\) after factoring \(x^{3/2}\). The unique mixed minimum and the growth of the energy ensure that all nearby mixed levels are contained in the Morse patch.

Use the retarded convention in which \(\operatorname{Im}\Pi^+(\Omega)=\rho(\Omega)/2\). For \(w=F-z\), the singular positive-frequency integral near the endpoint is \(\int_0^\delta x^{3/2}\mathcal R(x)/(x+w)\,dx/(2\pi)\). Subtract \(\mathcal R(-w)\) in the numerator of the matrix factor. The difference divided by \(x+w\) is analytic in \(w\) near zero. The remaining scalar integral splits by
\[
 \frac{x^{3/2}}{x+w}
 =\sqrt x-\frac{w}{\sqrt x}+
       \frac{w^2}{\sqrt x(x+w)} .
\]
The integral of the last fraction without \(w^2\) is \(\pi/\sqrt w\) plus an analytic function, by adding and subtracting the integral over \(x>\delta\). Thus the continued response matrix is
\[
 \Pi(z)=H(z)+W(z)(F-z)^{3/2},
 \qquad W(z)=\tfrac12\mathcal R(z-F).
\]
Here \(H\) includes all holomorphic terms on the chosen outgoing light–light continuation, and \(W_{AA}(F)>0\). For \(z=F+x+i0\), the principal branch has \((F-z)^{3/2}=+ix^{3/2}\), giving the positive retarded absorption. At \(F\) the mixed density vanishes, so \(\operatorname{Im}H_{AA}(F)>0\) comes entirely from the open light–light channel. Real local reciprocal contact terms are included in \(H\). [Related sheet structure in coupled-channel pole calculations](https://doi.org/10.1103/PhysRevC.40.902)

## The pole separation

Use the constrained transverse inverse with free wave term \(F^2-z^2\) and shift stiffness \(d=-K_*^2/2\). Set \(t=\sqrt g>0\) and \(z=F+g\zeta\), and choose the two signs of \((-\zeta)^{3/2}\) for the mixed sheets. Near
\[
 \zeta_0=-\frac{H_{AA}(F)}{2F}
\]
the principal branch of this power is analytic since \(\operatorname{Im}\zeta_0<0\). The Schur inverse divided by \(g\) has free derivative \(-2F\) in \(\zeta\). The analytic implicit-function theorem on each branch gives
\[
 z_\pm=F+g\zeta_0+g^2\zeta_2\pm g^{5/2}\zeta_3+O(g^3),
\]
where
\[
 \zeta_2=-\frac{\zeta_0^2+H'_{AA}(F)\zeta_0+H_{Ab}(F)H_{bA}(F)/d}{2F},
 \qquad
 \zeta_3=-\frac{W_{AA}(F)(-\zeta_0)^{3/2}}{2F}\ne 0.
\]
The branch-dependent contribution to the shift Schur term in the scaled inverse starts at \(t^5\). The two positions therefore share the order-\(g^2\) correction from the shift and separate first through the direct wave row at order \(g^{5/2}\). Both positions have negative leading imaginary part. On the mixed double cover near \(F\), the coordinate \(u=\sqrt{F-z}\) gives free wave denominator \(2Fu^2-u^4\). On a sufficiently small fixed circle, the shift remains invertible and the interacting correction vanishes uniformly as \(g\to0\). Rouché’s theorem counts precisely two nearby zeros on this cover after fixing the outgoing continuation of the light–light channel. The split does not require specifying a real contact renormalization, although its coefficient depends on that choice through \(\zeta_0\).

The exact part of the replay checks the light–light regularity margin. The numerical part uses a small analytic two-source fixture with the same \(x^{3/2}\) branch and the shift Schur term, and compares both poles against the displayed expansion. The physical result is a local statement for the Gaussian matter resummation at the fixed bare mixed opening.

~~~sh
python3 ch39-aether-spin-one-threshold-sheets.py
~~~
