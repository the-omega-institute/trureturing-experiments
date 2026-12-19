# Transfer of the two spectral-floor bounds to the finite torus

Use the prescribed retarded radiation response \(a=A\eta\) with proper time \(t=A\eta^2/2\). For two fixed nonnegative nonzero smooth switch shapes, translate both to the same late time \(T\). Take cubic coordinate tori with \(T,\mathcal V\to\infty\) and \(r_T=T^{1/4}/\sqrt{\mathcal V}\to r\in(0,\infty)\). For each switch use the late-volume normalized centered reading of the negative growing coefficient, with positive energy switch \(X_{j,T}\). Its real oscillator at nonzero comoving momentum \(P\) has quadratic part \(2d_{j,T}n+e_{j,T}a^2+\overline e_{j,T}(a^\dagger)^2\), with common phase origin at \(T\). Put \(a_T=\sqrt{2AT}\), \(k=2P/a_T\), \(\phi_j(s)=e^{-p_*s}\chi_j(s)\), and \(\beta_j=4b_0\int\phi_j>0\). Define
\[
 K_{j,T}=\frac{X_{j,T}-\inf\sigma(X_{j,T})}{r_T\beta_j}.
\]
This is the energy above the infimum in the common units of the radial limiting Fock construction. In the limit, \(d\nu=ck^2\,dk\) with \(c=(2A)^{3/2}b_0^2/(16\pi^2)\), and \(v_j=\sqrt2\,\overline{\widehat\phi_j}/(r\beta_jk)\). Write \(\Delta v=v_2-v_1\) and \(\delta^2=\|\sqrt{k}\Delta v\|_{L^2(d\nu)}^2\). [Late-volume oscillator coefficients](https://github.com/the-omega-institute/trureturing-experiments/blob/040ab843b6f85ada519e50424290b77713cce23a/experiments/quantum-geometry/radiation-late-volume-transition/README.md) · [Limiting Fock spectral floors](https://github.com/the-omega-institute/trureturing-experiments/blob/df0d08e3e8b47e38c5999f6e32fb2eede7bf69f0/experiments/quantum-geometry/radiation-fock-floor-compatibility/README.md)

## Uniform estimates on the reciprocal lattice

The minimum nonzero \(k\) is the reciprocal spacing \(h_T=4\pi/(\mathcal V^{1/3}a_T)\), and \(h_T\asymp T^{-2/3}\). Use \(d'_j=d_{j,T}/(r_T\beta_j)\) and \(e'_j=e_{j,T}/(r_T\beta_j)\) for each oscillator. The exact number coefficient shows uniformly over the lattice that
\[
 d'_j=\frac{k}{4}\bigl(1+O(T^{-1}+T^{-2}h_T^{-2})\bigr).
 \tag{1}
\]
Indeed the leading \(P\) term of \(a^{-4}(P+\mathcal H^2/(2P))\) gives a common multiple of \(k\). Its relative error is \(O(T^{-1})\) from the translated weight and scale factor. The \(\mathcal H^2/(2P)\) term is bounded relative to it by \(O(T^{-2}k^{-2})\), since \(\mathcal H(T+s)=a(T+s)/(2(T+s))\). The pair estimate gives \(|e'_j|\le CT^{-1}(1+T^{-1}/k)\) for \(h_T\le k\le1\) and \(|e'_j|\le C_N T^{-1}k^{-N}\) for \(k\ge1\). Thus \(\sup_k|e'_j|/d'_j=O(T^{-1/3})\), and all the modes have a strictly positive squeezed frequency for sufficiently large \(T\).

In the two weighted sums \(\sum |e'_j|^2/k^\ell\), \(\ell=1,2\), the high-\(k\) tail falls faster than any prescribed inverse power of the cutoff. At low \(k\), use \(T^{-2}\asymp h_T^3\) and count at most \(C(R/h_T)^3\) lattice points per dyadic shell of radius \(R\ge h_T\). Summing the pair bound squared over shells below \(u\le1\) gives \(C(u^2+T^{-2}[1+|\log h_T|])\) for \(\ell=1\), and \(C(u+T^{-2}/h_T)\) for \(\ell=2\). The same estimates apply to sums with \(e'_1-e'_2\). Taking the existing annular Riemann limits and then removing both tails gives
\[
 \sum_k \frac{|e'_1-e'_2|^2}{k^\ell}
 \ \longrightarrow\
 \frac{1}{r^2}\int_0^\infty
 \frac{|\widehat\phi_1/\beta_1-\widehat\phi_2/\beta_2|^2}{k^\ell}\,d\nu .
 \tag{2}
\]
The lattice sum counts one oscillator for each real mode, with the radial multiplicity of the late-volume limit.

## Squeezed ground states and the mean cost

For \(d>0\) and \(|e|<d\) the unshifted oscillator has bottom \(s(d,e)=\sqrt{d^2-|e|^2}-d\) and gap \(2\sqrt{d^2-|e|^2}\). Its ground is
\[
 \psi(z)=(1-|z|^2)^{1/4}e^{z(a^\dagger)^2/2}\Omega,\qquad
 z=-\overline e/(d+\sqrt{d^2-|e|^2}).
\]
For each sufficiently large \(T\), the estimates above give \(\sum_k |z_{j,T}|^2<\infty\) and \(\sum_k|s(d'_j,e'_j)|<\infty\). The first makes the infinite product of squeezed vacua a vector in the original nonzero-mode Fock space and permits product diagonalization there. The second makes the centering by the oscillator infima finite. This can also be checked by taking finite mode products of the squeeze unitaries. Their vacuum phases can be chosen positive and the summable vacuum deficits make them strongly Cauchy on finite mode vectors, as are their inverses. The positive floor-subtracted sum in the squeezed representation acts diagonally by the sum of the mode gaps. The homogeneous mode adds a positive multiple of the same squared momentum to both \(K_{j,T}\), with infimum zero. It admits one normalized wave packet with both expectations, or both spectral supports, arbitrarily close to zero. [Squeezed oscillator conventions](https://arxiv.org/abs/quant-ph/9509018)

The exact single-mode modulus of the overlap is
\[
 |\langle\psi(z_1),\psi(z_2)\rangle|
     =\frac{[(1-|z_1|^2)(1-|z_2|^2)]^{1/4}}
            {|1-\overline z_1z_2|^{1/2}} .
\]
The binomial series for the exponential vectors gives this expression. Its log equals \(-|z_1-z_2|^2/4+O((|z_1|+|z_2|)^4)\) uniformly when the \(z_j\) tend uniformly to zero. With (1) and the \(\ell=2\) estimate to sum the errors, the log overlap of the nonzero-mode grounds tends to \(-\|\Delta v\|^2/2\). Explicitly the leading sum is \(-\tfrac1{16}\sum_k|e'_1/d'_1-e'_2/d'_2|^2=-\sum_k|e'_1-e'_2|^2/k^2+o(1)\). Restricting the product to \(k>u\) for any fixed \(u>0\) gives the same restricted integral in the limit.

For \(0<\theta<1\), the infimum \(b_T(\theta)\) of \(\theta K_{1,T}+(1-\theta)K_{2,T}\) is
\[
 \sum_k\bigl[s(d'_\theta,e'_\theta)
        -\theta s(d'_1,e'_1)-(1-\theta)s(d'_2,e'_2)\bigr].
\]
Here \(d'_\theta,e'_\theta\) are the convex combinations of the two coefficients. The homogeneous mode has zero infimum. The expansion \(s(d,e)=-|e|^2/(2d)+O((|e|^2/d)(|e|/d)^2)\) is uniform because the ratio tends to zero. Replacing \(d'_j,d'_\theta\) by \(k/4\) in the leading terms adds \(o(1)\) by the \(\ell=1\) estimate. The leading sum is therefore \(2\theta(1-\theta)\sum_k|e'_1-e'_2|^2/k\), and (2) gives \(b_T(\theta)\to\theta(1-\theta)\delta^2\).

In particular \(\inf_\Psi\max_j\langle K_{j,T}\rangle_\Psi\to\delta^2/4\). For the lower bound use \(b_T(1/2)\). For the upper bound choose the oscillator ground of the half-weight sum and a homogeneous packet whose two mean contributions tend to zero. The mean values \(a_{1,T},a_{2,T}\) in this state are finite since the product squeezing parameters of this state differ from either ground by a sequence with finite gap-weighted squared norm, by the \(\ell=1\) bound. Their average is \(b_T(1/2)+o(1)\). The affine function \(\theta a_{1,T}+(1-\theta)a_{2,T}\) lies above \(b_T(\theta)\). For each fixed \(0<\rho<1/2\), evaluating at \(1/2\pm\rho\) gives \(\limsup_T|a_{1,T}-a_{2,T}|\le\rho\delta^2\). Letting \(\rho\downarrow0\) yields the stated upper bound.

## Arbitrarily small thresholds on the actual torus

Take any positive thresholds \(\varepsilon_{1,T},\varepsilon_{2,T}\to0\), and write \(P_{j,T}=\mathbf1_{[0,\varepsilon_{j,T}]}(K_{j,T})\). Both projections have nonzero range, even with the homogeneous free mode present. The oscillator ground vectors tensored with one common homogeneous wave packet supported inside both respective bands give
\[
 \liminf_T\|P_{1,T}P_{2,T}\|\ge e^{-\|\Delta v\|^2/2}.
\]
For the upper bound fix \(u>0\) and consider the modes \(k>u\). By (1) their gaps are at least \(u/3\) for large \(T\). Any excitation in that set exceeds either threshold. Thus the range of each \(P_{j,T}\) is contained in the corresponding hard ground ray tensored with the unrestricted rest, and the product norm is at most the hard ground overlap. The restricted product limit followed by \(u\downarrow0\) supplies the reverse bound. Consequently
\[
 \lim_T \sup_{\|\Psi\|=1} \min_{j=1,2} \langle\Psi,P_{j,T}\Psi\rangle
    =\frac{1+e^{-\|\Delta v\|^2/2}}{2}.
\]
This uses the projection probability identity for each \(T\), so no exchange of the spectral threshold and torus limits is needed. The formula is for alternative measurements on copies of one state preparation. The order of the two measurements is governed by their ordered products. [Projection probability identity](https://arxiv.org/abs/0707.4450)

## Replay

The companion verifies the individual oscillator overlap and floor expansions, the radial lattice weights, and the gap restriction by finite oscillator calculations. The limiting proofs use the actual radiation coefficients and control the infinite momentum tails with the estimates above.

~~~sh
python3 -B ch39-radiation-finite-torus-floor-limit.py
~~~
