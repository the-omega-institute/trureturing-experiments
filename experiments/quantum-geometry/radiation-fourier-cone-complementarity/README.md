# Complementary Fourier norms from vacuum pairs and light rays

Let \(V\) be a real smooth compact spacetime potential in \(1+3\) flat dimensions. For the compact conformal pulse in radiation, \(V=t^{-1}(\partial_t^2-\Delta)(tu)\) is the first variation of the wave potential. Denote the derivative of the vacuum pair-creation kernel at zero potential by \(B V\). Let \(\mathcal L V(y,\omega)=\int_{\mathbb R}V(s,y+s\omega)\,ds\), with direction measure \(d\omega/(4\pi)\). Write \(\widehat V(\tau,q)=\int e^{-i(\tau s+q\cdot x)}V(s,x)\,ds\,dx\). In these conventions,
\[
 \|V\|_2^2=16\pi\|B V\|_{\mathrm{HS}}^2
      +\pi^{-1}\big\||D_y|^{1/2}\mathcal L V\big\|_2^2.
\]
The two terms give the Fourier mass on \(|\tau|>|q|\) and \(|\tau|<|q|\), respectively. The norms use Lebesgue measures for all momentum and position variables. The Hilbert–Schmidt norm of \(BV\) is the quadratic amplitude coefficient of the outgoing particle number. [Normalized vacuum scattering](https://github.com/the-omega-institute/trureturing-experiments/blob/ff4ae06da9c2cccb24a121501a71d016e7884b9a/experiments/quantum-geometry/radiation-vacuum-nonlinear-return/README.md)

## The pair-creation norm

With plane waves normalized by \(((2\pi)^3 2|p|)^{-1/2}\), the first Duhamel term gives \(\widehat V(|p|+|k|,p+k)/(2(2\pi)^3\sqrt{|p||k|})\) in the pair kernel, up to phase and conjugation. It suffices to compute the pushforward of \(d^3p\,d^3k/(|p||k|)\) under \((p,k)\mapsto (|p|+|k|,p+k)\).

Fix \(q=p+k\) and \(Q=|q|>0\). With \(r=|p|\), \(b=|q-p|\), the azimuthal integral and the substitution \(b^2=Q^2+r^2-2Qr\cos\vartheta\) give \(d^3p/(rb)=(2\pi/Q)\,dr\,db\) after angular integration. The domain is \(|r-b|\le Q\le r+b\). At \(\tau=r+b>Q\), the \(r\)-interval has endpoints \((\tau-Q)/2,(\tau+Q)/2\). Thus the pushforward density in \(d\tau\,d^3q\) is \(2\pi\) on \(\tau>|q|\). The interval substitution gives no boundary mass. At \(q=0\) the same density follows from \(b=r\) and \(\tau=2r\). The change of variables agrees with the labelled two-body phase-space convention. [Particle Data Group, equations (49.12) and (49.18)](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-kinematics.pdf#page=2)

Consequently
\[
 \|BV\|_{\mathrm{HS}}^2=\frac{2\pi}{4(2\pi)^6}
        \int_{\tau>|q|}|\widehat V(\tau,q)|^2\,d\tau\,dq .
\]
Real \(V\) has \(|\widehat V(-\tau,-q)|=|\widehat V(\tau,q)|\). Multiplying this expression by \(16\pi\) therefore gives the Plancherel mass on the two timelike cones, including the factor \((2\pi)^{-4}\).

## The light-ray norm and the sharp unfiltered bound

The Fourier slice \(\widehat{\mathcal L V}(q,\omega)=\widehat V(-q\cdot\omega,q)\) follows by the spatial translation \(x=y+s\omega\). The normalized direction measure pushes \(-q\cdot\omega\) to the uniform measure on \([-|q|,|q|]\), of density \(1/(2|q|)\) for \(q\ne0\). The spatial Plancherel formula gives
\[
 \|\mathcal L V\|_2^2
   =\pi(2\pi)^{-4}\int_{|\tau|<|q|}
          \frac{|\widehat V(\tau,q)|^2}{|q|}\,d\tau\,dq .
\]
Multiplication by \(|q|^{1/2}\) before squaring removes the denominator. The null cone has zero four-dimensional Lebesgue measure, so adding the two masses gives the stated identity. Both the pair kernel and the filtered ray transform extend continuously from real compact smooth potentials to real \(L^2\), by this identity. [Fourier slice and the normal operator](https://arxiv.org/pdf/1907.02210#page=4)

Define the inhomogeneous norm \(\|V\|_{H^{-s}}^2=(2\pi)^{-4}\int (1+\tau^2+|q|^2)^{-s}|\widehat V|^2\,d\tau\,dq\). The unfiltered estimate is
\[
 \|V\|_{H^{-1/2}}^2 \le 16\pi\|BV\|_{\mathrm{HS}}^2
                    +\pi^{-1}\|\mathcal L V\|_2^2.
\]
Indeed the weight is bounded by 1 on the timelike cones and by \(|q|^{-1}\) on the spacelike cone.

The exponent \(1/2\) is optimal even for conformal directions on a fixed compact subset of any nonempty pulse cylinder bounded away from \(t=0\). Choose nonzero real smooth compact \(\psi\) there and set \(u_N=N^{-2}\psi(t,x)\cos(Nx_1)\). Then \(V_N=t^{-1}(\partial_t^2-\Delta)(tu_N)\) is \(\psi\cos(Nx_1)\) plus terms with fixed smooth compact amplitudes, the same carriers at \(\pm Ne_1\), and factors \(O(N^{-1})\). The shifted Fourier packets lie in the spacelike cone up to tails that decrease faster than every inverse power of \(N\). More precisely, the regions \(|q\mp Ne_1|+|\tau|\le N/3\) are spacelike, disjoint, and have \(|q|\) comparable to \(N\). In each region, shift the matching carrier back to zero, use dominated convergence with the rapid amplitude decay, and bound the other carrier by its Schwartz tail. On the complement both tails are arbitrarily small in the weighted norms, including the locally integrable \(|q|^{-1}\) near \(q=0\). This gives
\[
 \|BV_N\|_{\mathrm{HS}}^2=O(N^{-m})\quad\text{for every }m,\qquad
 \|\mathcal LV_N\|_2^2\sim\frac{\pi}{2N}\|\psi\|_2^2,\qquad
 \|V_N\|_{H^{-s}}^2\sim\frac{\|\psi\|_2^2}{2N^{2s}}.
\]
The constants on the right side of the unfiltered estimate therefore cannot give any uniform bound in \(H^{-s}\) for \(s<1/2\).

The two terms in the norm identity are separate linearized readings. The integrated stress at finite amplitude and the scalar unfiltered forward coefficient involve other scattering terms. [Unfiltered forward coefficient](https://github.com/the-omega-institute/trureturing-experiments/blob/c6829f4a8f68384c33f1ab37d1fbb5e31ceb5d72/experiments/quantum-geometry/radiation-ray-coefficient-stability/README.md)

## Replay

The standard-library companion checks the two radial pushforward weights and their normalized Plancherel factors with rational arithmetic. It integrates polynomial spectral fixtures on time slices covering both cones and verifies the filtered identity and unfiltered inequality for these fixtures.

    python3 ch39-radiation-fourier-cone-complementarity.py
