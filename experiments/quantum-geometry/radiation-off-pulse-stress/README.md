# Off-pulse stress from the spatial conformal Wick response

Let \(g_\lambda=(At)^2(1+\lambda u)^2\eta_{\rm M}\) for a smooth compact conformal perturbation \(u\) at \(t>0\) and a massless minimally coupled scalar in the incoming conformal vacuum. Write \(g_0=a_0^2\eta_{\rm M}\), \(a_0=At\), and use the fixed local stress prescription. On the open region outside \(\operatorname{supp}u\), let \(F\) be the known first variation of \(a_\lambda^2\langle\phi^2\rangle_{\rm ren}\). Put \(f=F/a_0^2\). On that region the first variation of the entire covariant stress tensor is
\[
 \delta T_{ab}
 =-\frac16\big[G_{0,ab} f+g_{0,ab}\Box_0 f-\nabla_{0,a}\nabla_{0,b}f\big]. \tag{1}
\]
The tensor and the Wick response share the first-order null-cone support in conformal coordinates. The statement concerns the incoming vacuum on prescribed conformal trials. [Spatial Wick response](https://github.com/the-omega-institute/trureturing-experiments/blob/d24b201c488707e56b6fec19c813ebfffb515eca/experiments/quantum-geometry/radiation-spatial-conformal-wick/README.md)

## Improvement and the vanishing flat correlator

For a classical field the stress from the conformal kinetic action obeys the off-shell identity
\[
 T^{\rm imp}_{ab}(g,\phi)
 =T^{\rm min}_{ab}(g,\phi)
 +\frac16[G_{ab}\phi^2+g_{ab}\Box_g\phi^2-\nabla_a\nabla_b\phi^2].
\]
Indeed the added action is \(-\int R_g\phi^2\,d\mathrm{vol}_g/12\) in signature \((-+++)\). To obtain the conformal transformation with both indices down, fix the function \(a\) and the field \(\chi=a\phi\), and vary the auxiliary metric \(\bar g\) in \(S_{\rm imp}[a^2\bar g,a^{-1}\chi]=S_{\rm imp}[\bar g,\chi]+\text{boundary term}\). For compact metric variations the boundary term drops out. The product of volume and inverse metric variation introduces the factor \(a^2\), so \(T^{\rm imp}_{ab}(a^2\bar g,a^{-1}\chi)=a^{-2}T^{\rm imp}_{ab}(\bar g,\chi)\). These identities hold for the bilinears obtained by polarization as well. [Conformally coupled scalar and Wick powers](https://arxiv.org/abs/0806.0803)

In flat coordinates, the connected vacuum correlator of \(T^{\rm imp}_{ab}(X)\) with \(\chi^2(Y)\) vanishes as a separated Wightman distribution, including on noncoincident null separations. To see this, use the analytic representative \(w=\mathfrak h/S\) with \(S=\eta_{{\rm M},ab}z^az^b\), \(z=((X^0-Y^0)-i\epsilon,\mathbf X-\mathbf Y)\), and \(\mathfrak h=\hbar/(4\pi^2)\). Keeping the same imaginary displacement in all derivatives, Wick contractions in the minimal part give
\[
 2\partial_a w\,\partial_b w-\eta_{{\rm M},ab}\partial^c w\,\partial_c w
 =\mathfrak h^2(8z_a z_b/S^4-4\eta_{{\rm M},ab}/S^3).
\]
The improvement contributes
\[
 \frac13(\eta_{{\rm M},ab}\Box_{\rm M}-\partial_a\partial_b)w^2
 =\mathfrak h^2(4\eta_{{\rm M},ab}/S^3-8z_a z_b/S^4).
\]
The algebraic cancellation precedes taking either Wightman boundary value. Its retarded product thus has support at the coincidence vertex only. Flat retarded Wick contractions use a power-counting extension of scaling degree at most six in four dimensions. Its contact terms are derivatives of the delta distribution of order at most two. Their convolution with the conformal potential variation \(V=P_0u+2\partial_tu/t\) vanishes on the off-pulse region. The compact potential variation uses the retarded differential of the exact incoming evolution, with the Wick-product normalization confined to local contact terms. [Scaling-degree extension, Theorem 5.3](https://arxiv.org/pdf/math-ph/9903028#page=24) · [Perturbative agreement for a compact quadratic potential](https://arxiv.org/abs/1502.02705)

The metric, the local scalar equation and the geometric subtraction are common on every compact subregion outside \(\operatorname{supp}u\) for the whole parameter family. There \(R_0=0\) and the minimally coupled equation agrees locally with the conformal equation. Differences of the transported Hadamard two-point functions are smooth with the common commutator removed. Apply the polarized improvement and its conformal transformation to this smooth difference before taking coincidence. The improved stress variation is \(a_0^{-2}\) times the flat one from the compact potential, which vanishes there by the separated correlator. The normalized Wick-square difference gives the remaining term in (1). This argument cancels the state-independent geometric terms using common local data at the observation points.

## Ward identities and energy

For a scalar \(f\), the contracted Bianchi identity and the commutator of the wave operator with the gradient give
\[
 \nabla_0^a[G_{0,ab} f+g_{0,ab}\Box_0f-\nabla_{0,a}\nabla_{0,b}f]
 =-\frac12R_0 \nabla_{0,b}f=0.
\]
Its trace is \(3\Box_0 f-R_0 f=3\Box_0 f\). Therefore (1) agrees with the off-pulse trace response \(-\Box_0 f/2\). In conformal coordinates, with \(f_t=\partial_t f\), the \(00\) component is
\[
 \delta T_{00}=-\tfrac16(3t^{-2}f+3t^{-1}f_t-\Delta f).
\]
Here \(G_{0,00}=3/t^2\), \(\nabla_{0,0}\nabla_{0,0}f=f_{tt}-f_t/t\) and \(g_{0,00}\Box_0f=f_{tt}+2f_t/t-\Delta f\). The unit-normal energy is \(a_0^{-2}\delta T_{00}\). For spatially homogeneous \(F\), this gives \(a_0^4\delta\rho=-F_t/(2t)+F/(2t^2)\), the homogeneous post-pulse formula. Since (1) is a local differential operator on \(f\), the tensor response vanishes on any open region where the vacuum Wick response vanishes. [Homogeneous trace and energy](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

## Replay

Run `python3 -B ch39-radiation-off-pulse-stress.py`. The companion verifies the flat Wick cancellation with exact rational contractions and checks the curved trace, divergence and homogeneous-energy identities on a polynomial field fixture. Supply the immutable spatial and homogeneous Wick response READMEs in that order if the neighboring copies have changed.
