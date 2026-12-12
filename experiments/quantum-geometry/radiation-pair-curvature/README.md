# Curvature detected by vacuum pair creation on radiation

Take \(g_\lambda=(At)^2(\eta+\lambda h)\) in \(1+3\) dimensions, with \(\eta=\operatorname{diag}(-1,1,1,1)\), \(A>0\), and \(h\) a real smooth symmetric tensor supported in a compact subset of \(t>0\). Compare the same incoming flat modes of \(\chi=At\,\phi\) for a real massless scalar of curvature coupling \(\xi\). Let \(B_\xi[h]\) be the first variation of the outgoing vacuum pair block. It vanishes exactly for compactly supported infinitesimal diffeomorphisms of \(g_0\) when \(\xi\ne 1/6\). At \(\xi=1/6\) its kernel consists of those diffeomorphisms plus compact conformal perturbations. This statement concerns the first variation and the compactly supported kernel. [Metric coupling and pair creation](https://arxiv.org/html/2502.12249v2) · [Ricci and Weyl terms in the quadratic pair probability](https://doi.org/10.1103/PhysRevD.111.085023)

## Angular components at timelike total momentum

Write \(\bar g_\lambda=\eta+\lambda h\), \(C'=\delta C_{\bar g}\) and \(S=(At)^2\delta R_g\), with all variations at \(\lambda=0\). The conformally coupled part of the matter action becomes the conformally coupled action of \(\chi\) in \(\bar g_\lambda\). The additional interaction is \(-\tfrac12(\xi-1/6)\int\sqrt{-\bar g_\lambda}(At)^2 R_{g_\lambda}\chi^2\). The background \(R_{g_0}=0\) means that its first variation is just the multiplication by \(S\), with no variation of the volume factor. Form \(S\) in the original radiation coordinates before transforming it. The time-dependent factor in \(S\) stays inside the Fourier integral.

Use Fourier sign \(e^{i(\tau t-q\cdot x)}\) for the creation amplitudes. For two future null momenta \(p,k\), set \(K=p+k\) and \(M^2=-K^2\). For \(M>0\), in the rest frame of \(K\) write \(p=(M/2)(1,n)\), \(k=(M/2)(1,-n)\), with \(n\in\mathbb S^2\). The conformal action variation is \(\tfrac12\int h^{\mu\nu}T_{\mu\nu}^{\rm conf}\). The flat improved stress tensor is
\[
 T_{\mu\nu}^{\rm conf}
 =\partial_\mu\chi\partial_\nu\chi
 -\tfrac12\eta_{\mu\nu}\partial^\alpha\chi\partial_\alpha\chi
 +\tfrac16(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)\chi^2 .
\]
Dividing its vacuum-to-pair matrix element by that of \(\chi^2\) gives
\[
 -p_{(\mu}k_{\nu)}+\tfrac12\eta_{\mu\nu}p\cdot k+
                         \tfrac16(K_\mu K_\nu-\eta_{\mu\nu}K^2).
\]
The temporal components vanish in the rest frame and the spatial block is \(M^2(n_i n_j-\delta_{ij}/3)/4\). Thus after removing the scalar Duhamel factor \(i/[2(2\pi)^3\sqrt{|p||k|}]\), the pair amplitude in this convention is
\[
 {\cal A}(K,n)= n_i n_j\widehat C'_{0i0j}(K)
                   -(\xi-1/6)\widehat S(K),
 \qquad
 \widehat C'_{0i0j}(K)=\frac{M^2}{4}
      \left(\widehat h_{ij}(K)-\delta_{ij}\widehat h_{\ell\ell}(K)/3\right).
\]
The tensor components in this formula are in the rest frame. To check the curvature equality, at spatial rest frequency the only potentially nonzero linearized Riemann block is \(R'_{0i0j}=M^2\widehat h_{ij}/2\). Subtracting the Schouten part leaves the electric block above and gives zero magnetic block. The remaining Weyl components are determined by the electric block. For \(h=2u\eta\), the Weyl part vanishes and \(S=6(\partial_t^2-\Delta)(tu)/t\). The angle-independent amplitude recovers the previously computed compact conformal potential \((1-6\xi)(\partial_t^2-\Delta)(tu)/t\). [Scalar Duhamel normalization and pair phase space](https://github.com/the-omega-institute/trureturing-experiments/blob/fee1447c98a0dd27b169808dea40922f63b1ff59/experiments/quantum-geometry/radiation-fourier-cone-complementarity/README.md) · [Curvature coupling in the conformal model](https://github.com/the-omega-institute/trureturing-experiments/blob/684570a2c7902a8d2665c4173b13d85a76359fd9/experiments/quantum-geometry/radiation-curvature-coupling-return/README.md)

The two-particle phase space has density \(2\pi\) at each future timelike \(K\) in the momentum convention of the scalar norm. Its conditional measure in the rest frame is uniform in \(n\), by Lorentz invariance of \(d^3p/|p|\). The moments \(\int n_i n_j\,d\omega/(4\pi)=\delta_{ij}/3\) and \(\int n_i n_j n_l n_m\,d\omega/(4\pi)=(\delta_{ij}\delta_{lm}+\delta_{il}\delta_{jm}+\delta_{im}\delta_{jl})/15\) follow from rotational invariance and taking traces. With the electric block trace-free these give the angular squared norm
\[
 \int |{\cal A}(K,n)|^2\,\frac{d\omega}{4\pi}
     =\frac{2}{15}\|\widehat C'_{0i0j}(K)\|_{\rm F}^2+
                        |\xi-1/6|^2|\widehat S(K)|^2 .
\]
In particular, the first term alone gives the known Weyl contribution. At a timelike frequency in this rest frame \(\widehat C':\overline{\widehat C'}=8\|\widehat C'_{0i0j}\|_{\rm F}^2\), so the coefficient of that invariant in the angular norm is \(1/60\). Integrating the displayed norm over the future timelike cone multiplies it by \(2\pi/[4(2\pi)^6]\) to give \(\|B_\xi[h]\|_{\rm HS}^2\). This integrates over labelled pair momenta and gives the quadratic particle-number coefficient. [Timelike Weyl spectral invariant](https://arxiv.org/html/2502.12249v2#S2)

## The compact kernel

If \(B_\xi[h]=0\), the two nonnegative angular terms vanish almost everywhere in the future cone, with the scalar term present for \(\xi\ne1/6\). By continuity they vanish everywhere there. The vanishing electric block implies the full Weyl tensor vanishes on that open Fourier set. Both \(C'\) and \(S\) are smooth compact spacetime tensors or scalars on extension by zero across \(t=0\). Their Fourier transforms are entire, so vanishing on the open real cone implies \(C'=0\), and also \(S=0\) for nonconformal coupling.

The compact support in the gauge characterization can be checked directly. Extend \(h\) by zero and choose a compact convex box \(K_0\subset\{t>0\}\) containing its support. From \(C'=0\), the flat linearized Bianchi identity makes the linearized Schouten tensor \(P'\) satisfy \(\partial_a P'_{bc}=\partial_b P'_{ac}\). Applying the Poincaré lemma to each column and then to the resulting symmetric gradient gives \(P'=\operatorname{Hess} f\). Each primitive is constant outside \(K_0\), whose complement is connected, and we choose it to vanish there. Set \(u=-f\), since \(P'[2u\eta]=-\operatorname{Hess}u\). The tensor \(h-2u\eta\) has zero linearized Riemann tensor. Each column of its linearized connection is closed by this curvature equation. Integrate it and use symmetry of the two lower connection indices to integrate a second time. This gives \(\Gamma'^c_{ab}=\partial_a\partial_b X^c\) for \(X\) supported in \(K_0\), by the same normalization of the two primitives. The connection variation of \(\mathcal L_X\eta\) is that Hessian. Metric compatibility then makes \(h-2u\eta-\mathcal L_X\eta\) constant, hence zero outside and inside \(K_0\).

Returning to \(g_0\), the physical metric direction is
\[
 (At)^2 h=\mathcal L_X g_0+2(u-X^0/t)g_0 .
\]
The curvature variation of the first term is \(\mathcal L_XR_{g_0}=0\). For the other term it gives \(S=6(\partial_t^2-\Delta)(tu-X^0)/t\). Thus \(S=0\) forces \(tu-X^0=0\) by free Cauchy uniqueness from zero incoming data. Conversely a compact physical diffeomorphism gives \(C'=S=0\). For conformal coupling, only \(C'=0\) is required and the compact conformal term remains free. These kernel statements do not impose the semiclassical equations on the pulse.

## Replay

The companion checks the stress matrix element, the flat curvature components in the total rest frame, the spherical fourth moments and the orthogonality of the monopole and quadrupole using rational data.

    python3 ch39-radiation-pair-curvature.py
