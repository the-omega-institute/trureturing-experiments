# Sharp nonlinear stability from unfiltered light rays

Fix a finite time band and consider a real smooth compact spacetime potential \(Q\) in that band. Let \(\beta(Q)\) be the exact vacuum pair-creation kernel, and let \(\mathcal L Q(y,\omega)=\int Q(s,y+\omega s)\,ds\), with angular probability measure. Use the unfiltered data magnitude
\[
 D_{\rm raw}(Q)=\left(16\pi\|\beta(Q)\|_{\mathrm{HS}}^2+
                           \pi^{-1}\|\mathcal L Q\|_2^2\right)^{1/2}.
\]
For \(\sigma>1\), on any fixed \(H^\sigma\) ball and for sufficiently small \(\|Q\|_2\), the bound is
\[
 \|Q\|_2\le C D_{\rm raw}(Q)^{2\sigma/(2\sigma+1)} .
\]
The same estimate at \(\sigma=1\) holds on a sufficiently small \(H^1\) ball. The exponent is optimal even for positive compact conformal factors on a fixed support. The estimate compares to zero potential. The two scalar quantities under the square root are proportional to the outgoing vacuum particle number and the magnitude of the unfiltered forward scattering coefficient. [Forward scattering coefficient](https://github.com/the-omega-institute/trureturing-experiments/blob/c68e9d30c65fa2992e68cb69faf4c38bd71ee858/experiments/quantum-geometry/radiation-reciprocal-integrated-tail/README.md#the-signed-forward-amplitude-determines-the-pulse)

## Absorbing the scattering remainder

Write \(x=\|Q\|_2\) and assume \(\|Q\|_{H^\sigma}\le M\), with inhomogeneous Sobolev norms. The Born contribution \(BQ\) and the unfiltered ray norm control the negative Sobolev norm:
\[
 \|Q\|_{H^{-1/2}}\le
   \left(16\pi\|BQ\|_{\rm HS}^2+\pi^{-1}\|\mathcal LQ\|_2^2\right)^{1/2}.
\]
The exact pair block satisfies \(4\sqrt\pi\|\beta(Q)-BQ\|_{\mathrm{HS}}\le x\,m e^{2m}(3+m)\) for \(m\le C\|Q\|_{H^{1/2}}\), where \(m\) is the time integral of the interaction generator's operator norm. Sobolev interpolation gives the two bounds
\[
 \|Q\|_{H^{-1/2}}\ge M^{-1/(2\sigma)}x^{\,1+1/(2\sigma)},\qquad
 m\le C M^{1/(2\sigma)}x^{\,1-1/(2\sigma)}.
\]
Their combination and the reverse triangle inequality give
\[
 D_{\rm raw}(Q)\ge M^{-1/(2\sigma)}x^{\,1+1/(2\sigma)}
                        -C_M x^{\,2-1/(2\sigma)} .
\]
The difference of exponents is \(1-1/\sigma>0\) for \(\sigma>1\). This absorbs the remainder for small \(x\). At \(\sigma=1\), \(x\le M\) bounds \(m\) uniformly and the ratio of the remainder bound to the leading lower bound is \(O(M)\) as \(M\downarrow0\). A sufficiently small ball therefore works at that endpoint. [Unfiltered Born inequality](https://github.com/the-omega-institute/trureturing-experiments/blob/fee1447c98a0dd27b169808dea40922f63b1ff59/experiments/quantum-geometry/radiation-fourier-cone-complementarity/README.md) · [Exact pair remainder](https://github.com/the-omega-institute/trureturing-experiments/blob/6f7c607497fe629e65734de2f17efa1c7604f84e/experiments/quantum-geometry/radiation-nonlinear-cone-stability/README.md)

## Sharpness on admissible conformal factors

Take a nonzero smooth real \(\psi\) with fixed compact support away from \(t=0\). Use \(a_N=At\,e^{w_N}>0\) with \(w_N=\epsilon N^{-\sigma-2}\psi(t,x)\cos(Nx_1)\). Its wave potential is
\[
 Q_N=(\partial_t^2-\Delta+2t^{-1}\partial_t)w_N
                 +(\partial_t w_N)^2-|\nabla w_N|^2 .
\]
The linear part has leading term \(\epsilon N^{-\sigma}\psi\cos(Nx_1)\) and lower terms with the same two carriers and one or more additional powers of \(N^{-1}\). The quadratic part has frequencies shifted by \(0,\pm2Ne_1\) in \(q\), with fixed smooth amplitudes and \(L^2\) order \(O(N^{-2\sigma-2})\). Its \(H^\sigma\) order is \(O(N^{-\sigma-2})\). The leading part is bounded in \(H^\sigma\) by a constant times \(\epsilon\). Choosing \(\epsilon\) sufficiently small puts the family in the prescribed ball. The potential has
\[
 \|Q_N\|_2\sim \epsilon\|\psi\|_2 N^{-\sigma}/\sqrt2.
\]
In the ray norm the linear carriers concentrate on spacelike Fourier frequencies of spatial radius \(N\). The exact weight \(\pi/|q|\) from the ray formula yields
\[
 \pi^{-1/2}\|\mathcal L Q_N\|_2\sim
       \epsilon\|\psi\|_2 N^{-\sigma-1/2}/\sqrt2 .
\]
For this asymptotic, the quadratic part is negligible since \(\|\mathcal LR\|_2\le\sqrt{b-a}\|R\|_2\) for potentials supported in the band \([a,b]\). This follows by Cauchy–Schwarz in \(s\), spatial translation in \(y\) and integration over unit directions.

The linear carriers' timelike Fourier tails decay faster than every inverse power because the amplitudes are fixed smooth compact functions. The Born operator is bounded on real \(L^2\), so the Born contribution of the quadratic term is \(O(N^{-2\sigma-2})\). For the outgoing exact pair block the remainder estimate gives \(O(N^{-2\sigma+1/2})\), since \(\|Q_N\|_{H^{1/2}}=O(N^{-\sigma+1/2})\). It is \(o(N^{-\sigma-1/2})\) for \(\sigma>1\). At \(\sigma=1\) it is \(O(N^{-\sigma-1/2})\), which together with the nonzero ray term gives the same order for the data. Therefore an exponent \(\alpha>2\sigma/(2\sigma+1)\) in a uniform bound \(\|Q\|_2\le C D_{\rm raw}^\alpha\) would contradict these scalings.

The data magnitude is invariant under spatial translation, so it takes the same value on each spatial translation class. This quantitative statement is about detecting a difference from zero.

## Replay

The rational companion checks the direct Fourier ray weight on isolated spectral fixtures, the competing nonlinear orders, and the sharp Hölder threshold. The continuum estimates establish the carrier asymptotics for the compact conformal family.

    python3 ch39-radiation-unfiltered-cone-stability.py
