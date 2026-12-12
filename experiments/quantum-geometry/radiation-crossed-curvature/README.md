# Curvature from massless pair creation and crossed scattering

Use the radiation comparison \(g_\lambda=(At)^2(\eta+\lambda h)\) with a real, smooth, compactly supported metric direction \(h\) in \(t>0\). We keep the incoming flat modes of \(\chi=At\phi\) and record complex first-order amplitudes, including the positive-frequency one-particle scattering amplitude with its unperturbed identity term removed. At every non-null Fourier momentum these amplitudes determine the linearized Weyl tensor \(C'=\delta C_{\eta+\lambda h}\), and for \(\xi\ne 1/6\) they also determine \(S=(At)^2\delta R_g\). Nevertheless, the two amplitude norms defined below can simultaneously approach zero while a laboratory-frame Weyl component stays bounded away from zero in \(L^2\). [Pair channel on the same radiation background](https://github.com/the-omega-institute/trureturing-experiments/blob/dbf629e22e7329a164cf8d0eda2d3d8b53860585/experiments/quantum-geometry/radiation-pair-curvature/README.md)

## Two frequency cones

Let \(p,k\) be future null momenta, set \((K,v)=(p+k,p-k)\) for pair creation and \((K,v)=(p-k,p+k)\) for one-particle scattering. In the second case the incoming mode has the opposite Fourier sign, so its numerator follows by replacing \(k\) with \(-k\) in the pair matrix element. Both matrix elements use the same normalization by the corresponding matrix element of \(\chi^2\). With \(\kappa=\eta(K,K)\) and after removing the scalar mode prefactor, their numerators are

\[
 \mathcal A(K,v)=\tfrac14\widehat h(v,v)-\tfrac1{12}\widehat h(K,K)
 +\tfrac{\kappa}{12}\operatorname{tr}_{\eta}\widehat h
 -(\xi-1/6)\widehat S.
\]

For \(\kappa\ne0\), put \(w=K/\sqrt{|\kappa|}\), \(\gamma=\eta|_{K^\perp}\), and let \(H\) be the \(\gamma\)-trace-free part of \(\widehat h|_{K^\perp}\). Since \(v\cdot K=0\) and \(v^2=-\kappa\), the first three terms equal \(H(v,v)/4\). The only potentially nonzero linearized Riemann block in an adapted frame is \(R'_{wawb}=|\kappa|\widehat h_{ab}/2\). Taking the Schouten subtraction gives \(\widehat C'_{wawb}=|\kappa|H_{ab}/4\) for either sign of \(\kappa\), with no mixed \(wabc\) block. The all-transverse block is the corresponding Schouten product with \(\gamma\) and is fixed by \(H\).

The timelike rest frame gives the spherical monopole and quadrupole of the pair calculation. For spacelike \(K=(\tau,q)\), use the Breit frame reached by the boost along \(q\) that sets \(K^0=0\). Write \(m=\sqrt\kappa\), and parameterize the future transverse hyperboloid as \(v/m=(s,\rho\cos\varphi,\rho\sin\varphi)\), with \(s=\sqrt{1+\rho^2}\). Then

\[
 \frac{H(v,v)}{m^2}=(1+3\rho^2/2)H_{00}
 +2s\rho(H_{01}\cos\varphi+H_{02}\sin\varphi)
 +\rho^2\left(\tfrac{H_{11}-H_{22}}2\cos(2\varphi)+H_{12}\sin(2\varphi)\right).
\]

At each fixed \(\rho>0\), five equally spaced azimuths determine the five trigonometric coefficients. One more reading at another \(\rho>0\), after subtracting the angular terms already determined, separates \(H_{00}\) from \((\xi-1/6)\widehat S\). For nonconformal coupling a single radius retains a one-dimensional kernel. A continuum band \(1\le s\le\Lambda\) with any fixed \(\Lambda>1\) therefore determines all six complex coefficients. At conformal coupling the five Weyl coefficients suffice. For real directions the past timelike cone follows by complex conjugation.

## Instability at the null cone

Put \(Q=|q|\) and \(E=v^0\) in the laboratory frame. Decomposing the on-shell momenta into components along \(q\) and an azimuth, the fiber of the measure \(d^3p\,d^3k/(|p||k|)\) at fixed \(K\) is \(dE\,d\varphi/(2Q)\) when \(Q>0\). In the pair channel \(E=|p|-|k|\in[-Q,Q]\) and the fiber has mass \(2\pi\). In the scattering channel \(E=|p|+|k|\ge Q\). Indeed integrating the energy delta in the polar angle of \(p\) leaves \(d|p|\,d\varphi/Q\), and \(dE=2\,d|p|\) in both channels. The Breit time component satisfies \(v^0_{\rm Breit}/m=E/Q\) in the scattering channel, since \(v_\parallel=\tau E/Q\). With the cap \(E/Q\le\Lambda\) the scattering fiber has mass \(\pi(\Lambda-1)\). Use the \(L^2\) norm of \(\mathcal A\) integrated over each cone and over these fibers. The factors \(1/(|p||k|)\) in the measure already account for the squared momentum dependence of the mode prefactor. Its remaining constant does not affect the estimates. Without a cutoff the spacelike fiber is infinite, and the nonzero polynomial harmonics generally have infinite squared norm there.

Fix a nonzero real \(\psi\in C_c^\infty(t>0)\) and set

\[
 f_N=N^{-2}\psi(t,x)\cos N(t-x_3),\qquad (h_N)_{11}=f_N,\qquad (h_N)_{22}=-f_N,
\]

with every other \(h_N\) component zero. The trace and time column vanish. In the conformal transformation of the scalar curvature the term with \(\delta\bar\Box(At)\) then vanishes, leaving exactly \(S_N=(\partial_1^2-\partial_2^2)f_N\), of order \(N^{-2}\) in \(L^2\).

For either measured fiber \(|v_{\perp q}|^2=|\kappa|\,|1-E^2/Q^2|\) and \(v_{\parallel q}=\tau E/Q\). Denote projection onto the fixed \((x_1,x_2)\)-plane by a subscript \(12\). On the scattering cap, \(\tau^2/Q^2\le1\) and \(|E|/Q\le\Lambda\), so \(|v_{12}|^2\lesssim_\Lambda |\kappa|+|q_{12}|^2\). On the pair fiber use \(|E|/Q\le1\) and \(\tau^2/Q^2=1+|\kappa|/Q^2\). The extra projected longitudinal term is bounded by \(|\kappa|\) because \(|q_{12}|\le Q\). The numerator is consequently bounded in both cases by

\[
 |\mathcal A_N(K,v)|\lesssim_{\Lambda,\xi}
    (|\kappa|+|q_{12}|^2)|\widehat f_N(K)|+|\widehat S_N(K)|.
\]

The two translates of the Schwartz envelope \(\widehat\psi\) in \(\widehat f_N\) are centered at \(\pm N\ell\), where \(\ell=(1,0,0,1)\) is null in the Fourier convention of the pair experiment. There \(\kappa=\pm2N\ell\cdot z+z^2\) and \(q_{12}=z_{12}\), with \(z\) measured from the center. Each fiber has bounded mass independent of \(K\). The last bound integrated over each cone thus gives \(O(N^{-1})\) in both amplitude norms.

Meanwhile \(R'_{0101}=-\tfrac12\partial_t^2 f_N=\tfrac12\psi\cos N(t-x_3)+O_{L^2}(N^{-1})\). The linearized Ricci tensor has \(L^2\) norm \(O(N^{-1})\) because the trace is zero, the divergence uses transverse derivatives, and the two leading second derivatives cancel in the wave operator. The same leading term survives in \(C'_{0101}\), whose \(L^2\) norm tends to \(\|\psi\|_2/(2\sqrt2)\) by oscillatory averaging. Thus these particular two measured norms give no uniform linear \(L^2\) estimate even for one laboratory-frame component of the gauge-invariant Weyl variation. This result uses finite relative energy in the spacelike channel and imposes no field equation on the direction \(h_N\).

## Sharp weight for laboratory components

Let \(D\) be the square root of the sum of squared amplitude norms defined above. At timelike \(K\) the spherical formula controls the rest-frame Weyl components and \(b=(\xi-1/6)\widehat S\). At spacelike \(K\), write \(X_{ab}=\widehat C'_{wawb}\) in the Breit frame. With \(s=E/Q\) the fiber measure is \(ds\,d\varphi/2\), and the azimuth-independent part of the amplitude is \(((3s^2-1)/2)X_{00}-b\). Its integrated norm controls both \(X_{00}\) and \(b\) because the two real basis functions are independent on \([1,\Lambda]\). The harmonics of degree one and two have nonzero radial weights on the interior and control the other four components. All constants are independent of \(K\) at fixed \(\Lambda>1\). In either adapted frame the transverse Weyl block is a signed Schouten product of \(X\) and the diagonal metric \(\gamma\), hence the entire tensor has Euclidean component norm bounded by a constant times \(\|X\|\).

View the Weyl tensor as a bilinear form on bivectors. A pure boost of rapidity \(r\) couples one time-space plane. On bivectors it preserves the boost-plane and perpendicular-plane area elements, and acts on the four other elements by two two-dimensional boost blocks. Its Euclidean operator norm on bivectors is \(e^r\). Changing both bivector indices thus increases the tensor norm by at most \(e^{2r}=(|\tau|+Q)^2/|\kappa|\). Put

\[
 w(K)=\frac{|\kappa|}{\tau^2+Q^2} .
\]

Since \(w(K)e^{2r}\le2\), integrating over the two cones gives

\[
 \|w\widehat C'_{\rm lab}\|_{L^2_K}
   +|\xi-1/6|\|S\|_{L^2_{t,x}}\le C_\Lambda D.
\]

The negative timelike integral follows from reality. The null set in Fourier space has measure zero. The constant absorbs the Fourier Plancherel normalization. The Weyl norm sums the squared absolute values of its laboratory components.

No power \(w^\alpha\) with \(0\le\alpha<1\) can replace \(w\) with a uniform constant. Choose a bounded positive-measure neighborhood of an offset \(z\) where \(\widehat\psi(z)\) and \(z_3-z_0\) are bounded away from zero. Such a neighborhood exists for every nonzero \(\psi\). On its translate by \(N\ell\), the Fourier symbol of \(C'_{0101}\) times \(N^{-2}\) tends uniformly to \(1/2\). Using the two Fourier translates of the cosine, the positive translate contributes \(\widehat\psi(z)/4+O(N^{-1})\) and the remote translate decays faster than any inverse power. On this neighborhood \(w\) is of order \(N^{-1}\). Thus \(\|w^\alpha\widehat C'_{\rm lab}\|_2\) is bounded below by a positive constant times \(N^{-\alpha}\) while \(D=O(N^{-1})\).

## Replay

The companion uses rational null momenta to check the crossed stress formula and the one-radius rank defect, then verifies the boost on bivectors and the weighted coefficient scaling in both cones along explicit null-frequency translates.

    python3 ch39-radiation-crossed-curvature.py
