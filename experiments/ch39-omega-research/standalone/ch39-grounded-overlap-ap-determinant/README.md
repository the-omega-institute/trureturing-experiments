# The source-free determinant of the grounded overlap with antiperiodic time

For the charge-one \(3^4\) product overlap at the two specified backgrounds, impose periodic space and antiperiodic time in both. The \((1,1)\) unit-flux background has three negative-chirality overlap zero modes. The flat background has an invertible massless overlap. For the dimensionless vectorlike regulator \(D_\mu=(1-\mu/2)D+\mu I\), the flux-to-flat determinant ratio is \(C\mu^3[1+O(\mu^2)]\) as \(\mu\downarrow0\), with \(2.4798<C<2.4800\). Under fully periodic spin structure the two massless determinants both vanish. The corresponding regulated ratio grows as \(C_{\rm per}\mu^{-9}[1+O(\mu^2)]\), where \(C_{\rm per}>0\). The following is a finite matrix proof with rational and Arb interval checks. [Replay](ch39-grounded-overlap-ap-determinant.py) · [Certificate](ch39-grounded-overlap-ap-determinant.json)

## Common spin structure and the two kernels

Keep lattice spacing and Wilson parameter equal to 1, the grounded shell projection \(P\), mass \(M=2P-I\), and the normalized overlap at the fixed periodic calculation. The three retained arithmetic lines in the grounded 18-site subspace of the nineteen-point shell give \(\operatorname{rank}P=3\) and \(\operatorname{rank}(I-P)=15\). The charge-one links act as scalars on the shell, so the full operator consists of three \(m=+1\) and fifteen \(m=-1\) copies of the 324-dimensional spin and site operator. The plaquette angles of the imposed flux links are \(2\pi/9\) in planes \(12\) and \(34\) and zero in the mixed planes. The untwisted flat gauge links are all one. [Fixed periodic action and certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md)

In the periodic site representation, antiperiodic time multiplies forward links with \(x_4=2\) in direction 4 by \(-1\), and multiplies the conjugate links by the same sign. Every plaquette meets the seam an even number of times. This flat factor has temporal holonomy \(-1\) and leaves both backgrounds' plaquettes unchanged. On the \(3^4\) lattice the seam connects pairs of sites with times \(2,0\) and equal spatial coordinates. Each such pair comes from exactly one unoriented nearest-neighbor edge. Changing both entries of each Hermitian seam block in the pinned Wilson matrix therefore implements the twist exactly.

For the flat links the Fourier momenta are \(p_i=2\pi n_i/3\) in space and \(p_4=(2n_4+1)\pi/3\) in time, with \(n_\alpha\in\{0,1,2\}\). Put \(W(p)=\sum_\alpha(1-\cos p_\alpha)\), \(a=W(p)-m\), \(s^2=\sum_\alpha\sin^2p_\alpha\) and \(h^2=a^2+s^2\). The Hermitian kernel \(H_m=\Gamma A_m\), with \(A_m=aI+i\sum_\alpha\gamma_\alpha\sin p_\alpha\) and \(\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4\), has square \(h^2 I\) and trace zero. All \(h^2\) are positive. Its sign gives \(D_m=I+\Gamma\operatorname{sgn}H_m\), whose four singular values at each momentum equal \(d=\sqrt{2+2a/h}\). The only possibility for \(d=0\) is \(s^2=0\) and \(a<0\). Here \(s^2=0\) forces the spatial origin and \(p_4=\pi\), giving \(W=2\) and \(a>0\) for both masses. For \(m=+1\), the spatial origin and \(p_4=\pm\pi/3\) give \(a=-1/2,\ h=1,\ d=1\). At all other momenta and for all \(m=-1\) momenta, \(a>0\) and \(d>\sqrt 2\). The full flat Wilson gap is 1 by the same finite Fourier calculation.

## Interval proof of the flux gap and reduced determinant

In each flux mass block the replay certifies both the inertia of \(H_m\) and the absolute eigenvalues of \(B_m=\Gamma+\operatorname{sgn}H_m\) away from the kernel. Since \(B_m=\Gamma D_m\) is Hermitian, these absolute values are the singular values of \(D_m\). The overlap index \(n_+-n_-=-\operatorname{Tr}(\operatorname{sgn}H_m)/2\) follows from the unitary \(V_m=\Gamma\operatorname{sgn}H_m\). The involution \(\Gamma\) exchanges the nonreal conjugate eigenspaces of \(V_m\), the \(+1\) eigenspace gives zero in \(\operatorname{Tr}[\Gamma(I-V_m)]\), and the \(-1\) eigenspace is \(\ker D_m\) where \(I-V_m=2I\).

| Flux block mass | Shell copies | Inertia of \(H_m\) \((+,-,0)\) | Wilson gap in open interval | Least nonzero overlap singular value in open interval |
| --- | ---: | --- | --- | --- |
| \(+1\) | 3 | \((163,161,0)\) | \((0.34166160,0.34166162)\) | \((1.36854393,1.36854394)\) |
| \(-1\) | 15 | \((162,162,0)\) | \((1.64332056,1.64332058)\) | \((1.90147083,1.90147085)\) |

For a Hermitian input matrix \(T\), the pinned routine uses numerical proposals \(Q,J\) with diagonal real \(J\). It bounds both \(Q^*Q-I\) and \(Q^*TQ-J\) in operator norm by \(\epsilon=2^{-38}\). It sums \(|\Re z|+|\Im z|\) per row with outward rounding. Hermiticity gives the operator norm bound. At a real shift \(t\), the congruence of \(T-tI\) differs from \(J-tI\) by at most \((1+|t|)\epsilon\). The replay checks separation at \(0,\pm 1/4\) to certify inertia and a gap above \(1/4\) in both \(H_m\) and \(J\).

Write \(G=Q^*Q\), \(R=G^{-1/2}\) and \(U=QR\), so \(U\) is unitary. With \(\|J\|<10\) as checked in the replay, \(\|R-I\|\le 2\epsilon\) gives
\[
\|U^*TU-J\|\le \|R\|^2\epsilon+10\|R-I\|(\|R\|+1)<50\epsilon.
\]
For two Hermitian matrices with gaps at least \(h\) about zero, their matrix signs differ in operator norm by at most the norm of their difference divided by \(h\). This follows by subtracting the integrals of \([(T-isI)^{-1}+(T+isI)^{-1}]/\pi\) over \(s\ge0\) and using \(2\int_0^\infty (h^2+s^2)^{-1}\,ds=\pi/h\). For \(T=H_m\), take \(h=1/4\). Also \(\|G^{1/2}-I\|\le\epsilon\). These bounds give
\[
\|\operatorname{sgn}H_m-Q\operatorname{sgn}(J)Q^*\|
  < 200\epsilon+(2+\epsilon)\epsilon<210\epsilon .
\]
The second congruence uses \(T=\Gamma+Q\operatorname{sgn}(J)Q^*\). Its diagonal entries approximate the ordered eigenvalues of \(B_m\) to within \(260\epsilon\), by the \(50\epsilon\) unitary bound and Hermitian eigenvalue perturbation. Taking absolute values and sorting preserves this error bound. The first block has only one singular value in \([0,1]\), forced to be an exact negative-chirality zero by its index \(-1\). The second block has every singular value above 1. Thus the full flux kernel has exactly three zero modes and all have negative chirality. [Certificate implementation](ch39-grounded-overlap-ap-determinant.py)

## Regulated weights and the periodic comparison

For either background the equal-dimensional Dirac Grassmann integral with no sources is \(\det D_\mu\), with a common Gaussian normalization. Since \(D=I+V\) with \(V\) unitary, \(\lambda\in\operatorname{spec}D\) obeys \(2\Re\lambda=|\lambda|^2\). The nonreal eigenvalues occur in conjugate pairs and the real ones are \(0,2\). For real \(\mu>0\) the determinant is positive and, with nullity \(k\), its exact value is
\[
\det D_\mu=\mu^k\prod_{s_j>0}\sqrt{\mu^2+(1-\mu^2/4)s_j^2},
\qquad s_j\text{ the singular values of }D .
\]
This formula includes every real mode at 2 and every member of each conjugate pair. In particular the source-free massless flux weight vanishes, while the antiperiodic source-free flat weight is positive.

The leading coefficient \(C=\prod_{s_j^{\rm flux}>0}s_j^{\rm flux}/\prod_j s_j^{\rm flat}\) is the ratio of these products at zero mass after the three factors of \(\mu\) are extracted. The replay adds logarithms of the nonzero flux singular-value intervals, subtracts \(2\log(2+2a/h)\) for each flat momentum, then sums with multiplicities \(3,15\) and exponentiates. This gives the asserted enclosure for \(C\). All nonzero singular values are in \([1,2]\) in the antiperiodic comparison. For \(0<\mu\le2\) a finite error bound follows from the same product,
\[
(1+3\mu^2/4)^{-5832/2}
\ \le\ \frac{\det D_{\mu,\rm flux}}{C\mu^3\det D_{\mu,\rm flat}}
\ \le\ (1+3\mu^2/4)^{5829/2}.
\]

For the fully periodic flat reference, \(p=0\) has four massless spin components per \(m=+1\) copy, split into two of each chirality. Only that momentum contributes zeros. The flat nullity is therefore 12 even though the index is zero. The pinned periodic flux has nullity 3. Its three mass factors divided by the twelve flat mass factors give the exponent \(-9\), with \(C_{\rm per}\) the ratio of strictly positive reduced determinants. The unregulated periodic comparison is \(0/0\). [Periodic mode counts](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.json)

## Weyl fields and source saturation

Set \(\widehat\Gamma=\Gamma(I-D)=-\operatorname{sgn}H\), \(P_\sigma=(I+\sigma\Gamma)/2\) and \(\widehat P_\sigma=(I+\sigma\widehat\Gamma)/2\). The overlap identity \(D\widehat\Gamma=-\Gamma D\) gives the Weyl map from \(\widehat P_\sigma\) to \(P_{-\sigma}\). In the flux background its negative-chirality version has domain dimension 2919 and target dimension 2916. It is surjective with three unpaired field variables in the kernel. For positive chirality the dimensions are 2913 and 2916, so the unpaired variables belong to the conjugate field. Each source-free Weyl integral vanishes by Berezin integration over the three unpaired variables. An insertion must saturate those variables to give a nonzero answer. The phase and cross-background normalization of a physical Weyl measure require additional data, and the vectorlike regulator used here supplies no single-Weyl scalar determinant ratio. In the flat antiperiodic background each Weyl map is square and invertible.

For independent Dirac sources \(\bar\eta,\eta\), the massive generating integral is \(\det D_\mu \exp(\bar\eta D_\mu^{-1}\eta)\) with the convention that the source terms in the exponential are \(\bar\eta\psi+\bar\psi\eta\). In an orthonormal kernel basis its flux zero-mode factor is \(\prod_{j=1}^{3}(\mu+\bar\eta_j\eta_j)\), multiplying the Gaussian on the orthogonal complement. At \(\mu=0\) the required flux factor has degree six in the sources, with one field and one conjugate insertion per zero mode. Treating the unsaturated determinant and that sourced amplitude as distinct follows directly from the Gaussian integral.

## Scope and replay

The result gives the fermion factor at two fixed backgrounds of the specified bare bilinear. A normalized dynamical probability for a flux sector additionally requires a gauge action, measure, and sector integration. This finite result bears on the fixed-background index mechanism in Question 2. A common-action derivation still requires topology selection, a full gauge representation and chiral measure, as well as the quantitative gauge–Higgs, flavor–proton and continuum gravity results in Questions 1, 3 and 4. [Four questions](../../README.md#统一问题研究图谱)

Use Python 3.12, NumPy 2.5.4 and python-flint 0.9.0. Save the replay, the certificate, and the two pinned inputs under their original filenames in one directory. Each required file is available individually. The replay checks the input hashes and uses one numerical thread and 96-bit Arb precision. Its largest individual matrix is \(324\times324\). [Replay](ch39-grounded-overlap-ap-determinant.py) · [Expected output](ch39-grounded-overlap-ap-determinant.json) · [Pinned kernel script](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py) · [Pinned projection input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

~~~sh
python3 -B ch39-grounded-overlap-ap-determinant.py > replayed.json &&
diff -u ch39-grounded-overlap-ap-determinant.json replayed.json
~~~
