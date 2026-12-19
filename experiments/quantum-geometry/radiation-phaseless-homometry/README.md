# Exact momentum intensities for separated radiation pulses

On the spatially flat radiation background \(g_0=(At)^2\eta\), take a real massless minimally coupled scalar and the shared asymptotic free mode basis for \(\chi=a\phi\). Two positive conformal factors with compact disturbances are inequivalent under rigid spatial isometries. They have identical mode-by-mode squared magnitudes of the exact scattered positive-frequency block and of the exact pair block. A measurement of interference between two incoming packets distinguishes them. The metrics are prescribed, and the argument uses finite propagation at arbitrary finite pulse amplitude. [Construction of the two arrays](https://github.com/the-omega-institute/trureturing-experiments/blob/de8b316cba679e2e20db398d4d6acbd1db5a805c/experiments/quantum-geometry/radiation-homometric-returns/README.md)

## Exact scattered intensities

Let \(T_s\) act on free Cauchy data by \((T_s u)(t,x)=u(t,x-s)\). Use identical smooth compact conformal pulses at a finite set of spatial centers \(S\), with each interaction cylinder outside the causal future of all the others throughout their common interaction interval. Let \(\mathcal S_*\) be the full real scattering map for the pulse at the origin. Finite propagation and Cauchy uniqueness give

\[
 \mathcal S_S-I=\sum_{s\in S}T_s(\mathcal S_*-I)T_s^{-1}.
\]

In fact, the individual retarded disturbances solve the full equation when added to the common incoming wave. Products of the potential in one cylinder with the disturbance from another vanish throughout interaction. The shifted positive-frequency modes have phase \(e^{-ik\cdot s}\), and the conjugate negative-frequency modes have phase \(e^{ik\cdot s}\). Thus in the annihilation-operator convention, with free block \(\alpha=I\) and pair block \(\beta=0\) on the background,

\[
 (\alpha_S-I)(p,k)=(\alpha_*-I)(p,k)F_S(p-k),\qquad
 \beta_S(p,k)=\beta_*(p,k)F_S(p+k),\qquad
 F_S(q)=\sum_{s\in S}e^{-iq\cdot s}.
\]

These identities concern the regular scattered kernels, which are continuous away from zero individual momenta by the compact Duhamel representation and smooth Cauchy dependence. The unscattered forward identity remains a distribution in the full positive-frequency block. [Compact scattering kernels](https://github.com/the-omega-institute/trureturing-experiments/blob/ff4ae06da9c2cccb24a121501a71d016e7884b9a/experiments/quantum-geometry/radiation-vacuum-nonlinear-return/README.md)

Use the center arrays \(\{0,1,4,10,12,17\}\) and \(\{0,1,8,11,13,17\}\) along the same line, scaled by a common sufficiently large separation factor \(L>0\) and translated to have mean zero. The 36 ordered displacements, counted with multiplicity, agree. Hence the two factors \(|F_S(q)|^2=\sum_{s,s'}e^{-iq\cdot(s-s')}\) agree at every \(q\). This gives identical \(|(\alpha-I)(p,k)|^2\) and \(|\beta(p,k)|^2\) for every pair of nonzero momenta, and the same differential outgoing vacuum number \(\int|\beta(p,k)|^2\,dk\). The centered third moments of the two center arrays have unequal absolute values, so neither orientation of the line can identify them. For nonzero identical positive radial product bumps, the connected spatial interaction components at an interior time have precisely these centers, so the full factors are also inequivalent. [Bloom's six-point pair](https://doi.org/10.1016/0097-3165(77)90013-9)

## Interference of two incident packets

For a nonzero pulse \(\beta_*\) is nonzero by compact-return rigidity in the radiation vacuum. Fix a nonzero outgoing momentum \(p\) and an open incident ball of nonzero momenta on which \(\beta_*(p,k)\ne0\). Shrink it so the two exponential factors also have no zeros there. This is possible because their restrictions to the center line are analytic with common value six at zero.

If every product \(\beta_S(p,k)\overline{\beta_S(p,k')}\) agreed for the two arrays on this ball, their rows would be proportional by a constant unit phase. Divide by the common single-pulse row. The two factors would then be proportional on an open interval of the axial coordinate of \(p+k\). Analyticity would extend the proportionality to the whole axis. Evaluation at zero would make the proportionality factor one, contradicting the different third derivatives at zero. In units with \(L=1\) the centered cubic sums are \(3046/9\) and \(-1814/9\).

Therefore for some \(k,k'\) the complex products differ. A relative phase between the two incoming modes converts that difference into a nonzero difference of intensities after coherently adding the two pair amplitudes. By continuity, sufficiently narrow smooth incoming packets near \(k,k'\) and an outgoing packet near \(p\) preserve the strict inequality. For example one can first demodulate the pair amplitude using coherent field means. With incoming coherent displacement \(z\) the outgoing mean is \(m(z)=\alpha z+\beta\bar z\), so \((m(z)+i m(iz))/2=\beta\bar z\). The squared modulus of this outgoing packet component then measures the required interference.

## Replay

The companion checks the 36 ordered displacements, the unequal centered cubic sums and the exact factors at two axial phases. The fixture isolates the geometric interference factor. Nonvanishing of the physical pair channel on an open momentum ball follows separately from the exact compact-return argument.

    python3 ch39-radiation-phaseless-homometry.py
