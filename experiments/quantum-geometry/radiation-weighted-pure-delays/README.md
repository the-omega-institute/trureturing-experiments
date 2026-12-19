# Arbitrary pure radiation delays with absolute near-exponential ultraviolet moments

Use the exact flat continuum radiation model with a minimally coupled massless scalar, and its fixed stress prescription. For each \(\eta_0>0\), there is one geometry \(a(t)=At\), one classical radiation constant and one late Wick slope \(D_*>0\), with the following property. For every \(\eta_0<i<s_*<T<\infty\), there are distinct centered homogeneous isotropic pure Hadamard states with the same geometry, the same common late Wick square \(D_*t-\gamma/t^2\), and equal modewise energy spectra within the pair. Both states have finite absolute moments
\[
 \int_0^\infty e^{c k/\log^p(e+k)}
    \left[|A_k-\mathfrak h k|+E(k)+k|U_k|\right]dk<\infty
 \quad\text{for every }p>1,\ c>0 .
\]
Their finite conformal metric histories and causal local Weyl restrictions agree through \(T\) in the reconstruction setting. The ultraviolet estimate is a property of each individual covariance. Its constants can depend on the deadline and the pair. [Arbitrary phase delay](https://github.com/the-omega-institute/trureturing-experiments/blob/329be39f19c6e937cbc2a7ff0adf209e36c7f883/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md) · [Three normalization coordinates](https://github.com/the-omega-institute/trureturing-experiments/blob/315d73b57bf9d4196e65e598ed737c1f93e89cb9/experiments/quantum-geometry/radiation-pure-fixed-normalization/README.md)

## Sobolev estimates for the phase correction

Write
\[
 L_\sigma(r)=\log(e+r)[\log\log(e^e+r)]^\sigma,\qquad
 \Psi_\sigma(r)=r/L_\sigma(r).
\]
Fix \(\sigma>1\). The absolute ultraviolet existence construction supplies a strictly positive pure reference numerator \(f_*\) for the earlier start \(\eta_b<\eta_0\), bounded by \(C e^{-b\Psi_\sigma(k)}\) for some \(C,b>0\). The same estimate holds for its spectral envelope \(f_0\). Choose the three-parameter reference family \(f_x=f_*+(x_0+x_1k^2+x_2k^4)f_0\). Absorbing the polynomial factors by decreasing \(b\), the same bound holds uniformly for \(x\) on a compact neighborhood of zero. Its even second-derivative profile \(b_x\) has Fourier transform \(\pi f_x(|\xi|/2)\). For all nonnegative integers \(j\), define
\[
 M_j=j!\,L_\sigma(j)^j,\qquad M_0=1 .
\]
The reference and its derivatives obey
\[
 \|\partial_t^j b_x\|_2\le C_0 R^j M_j .
 \tag{1}
\]
To obtain this estimate from the pointwise frequency bound, absorb the factor \(|\xi|^j\) into half of the exponential and take the \(L^2\) norm of the remainder. For large \(j\), split \(r=|\xi|\) at \(j^2\). Below \(j^2\), \(L_\sigma(r)\le C_\sigma L_\sigma(j)\), so maximize \(r^j e^{-\lambda r}\) with \(\lambda\) a positive constant times \(1/L_\sigma(j)\). Above \(j^2\), \(j\log r\le b'\Psi_\sigma(r)\) for any fixed \(b'>0\) at sufficiently large \(j\), by eventual monotonicity of \(r/[\log r L_\sigma(r)]\) and its growth at \(r=j^2\). Shrinking the exponential coefficient to allow for \(\xi=2k\) in the same manner proves (1). [Absolute ultraviolet reference and its compact envelope](https://github.com/the-omega-institute/trureturing-experiments/blob/a571f859747918a0cc34774fe60abc08110dccf7/experiments/quantum-geometry/radiation-log-uv-threshold/README.md)

Choose the cutoff \(\chi\) of the all-pass correction with transition strictly between \(d\) and \(\eta_0\), where \(\eta_b<d<\eta_0\). It is obtained by integrating a compact probability density from the uniform convolution construction with summable radii \(a_j=a/[jL_\sigma(j)]\), then translating into the transition interval. Its derivatives satisfy \(\|\chi^{(j)}\|_\infty\le C_1 R_1^j M_j\) for all \(j\ge0\). In fact the Fourier decay of the density gives uniform derivative bounds by the same frequency argument, with \(L^1\) in place of \(L^2\) for the remaining exponential. The integral defining the cutoff preserves these bounds with adjusted constants.

Fix \(M\) large enough for the desired displacement. Choose any sufficiently large finite \(n\) for which the all-pass Hankel correction has norm below one in \(L^2(\langle t\rangle^6dt)\). For fixed \(n\) its real solution is
\[
 h_x=\chi(1-{\cal U}_n)b_x-\chi{\cal U}_n^2Rh_x,\qquad
 \operatorname{supp}h_x\subset[d,\infty).
\]
The unitary multiplier \({\cal U}_n\) and its inverse preserve \(\|\partial_t^j v\|_2\) for every \(j\). Reflection preserves this same norm. Bound the second term in the equation without differentiating \(h_x\): on the positive quadrant the kernel of \({\cal U}_n^2 R\) is a finite sum of polynomials in \(t+s+2M\) times \(\exp[-(t+s+2M)/\ell]\), where \(\ell=M/(2n)\). It extends as an entire function of that sum after the Dirac part is omitted on this quadrant. For each fixed positive disk radius \(\delta\), its values with complex \(t\) at distance \(\le\delta\) from real \(t\ge d\), and \(s\ge d\), are bounded by \(C_{n,M,\delta}\exp[-(t+s)/ (2\ell)]\). The polynomial factors are absorbed into the unused exponential. Cauchy's derivative estimates and the square integral on \(t,s\ge d\) yield
\[
 \bigl\|\partial_t^j ({\cal U}_n^2 R h_x)\bigr\|_{L^2([d,\infty))}
 \le C_n\delta^{-j} j!\,\|h_x\|_2
 \quad (j\ge0).
\]
There are no derivatives of the Dirac part on this quadrant because its support would require \(t+s=-2M\). Leibniz's rule controls multiplication by \(\chi\) on the full line with zero extension to the left. All derivatives vanish at \(d\) due to the cutoff. In detail, with \(0\le a\le j\),
\[
 {j\choose a}M_aM_{j-a}
 =j!\,L_\sigma(a)^aL_\sigma(j-a)^{j-a}
 \le j!\,L_\sigma(j)^j .
\]
The sum of the accompanying products of geometric factors is at most another geometric factor in \(j\). These observations and (1) in the correction equation prove \(\|\partial_t^j h_x\|_2\le C_2 R_2^j M_j\) for all \(j\), with constants for the fixed \(n,M\) and the compact \(x\) set. The weighted \(L^2\) contraction bounds \(\|h_x\|_2\) uniformly on that set. Applying the two unitary operators in the all-pass formula, the even corrected real profile
\[
 p_x=b_x+{\cal U}_n^{-1}h_x+R{\cal U}_n^{-1}h_x
\]
therefore has derivative bounds \(\|\partial_t^j p_x\|_2\le C_3 R_3^j M_j\).

## Recover the absolute weighted spectral moment

For \(r\) sufficiently large, bound the Fourier \(L^2\) tail by Plancherel:
\[
 \|\widehat p_x\|_{L^2(|\xi|\ge r)}\le C_4 (R_3/r)^j j! L_\sigma(j)^j .
\]
Take \(j=\lfloor c_0r/L_\sigma(r)\rfloor\) with \(c_0>0\) small enough that \(j\le r\) and \(R_3 j L_\sigma(j)/r\le1/2\). Using \(j!\le j^j\) gives an \(L^2\) tail of size \(C_5 e^{-c_1\Psi_\sigma(r)}\). On shells \(2^m\le|\xi|\le2^{m+1}\), Cauchy–Schwarz gives an extra factor at most \(2^{(m+2)/2}\) in \(L^1\). Since \(\Psi_\sigma\) eventually increases and \(\Psi_\sigma(2r)\le2\Psi_\sigma(r)\), the shell bound is summable after multiplying by \(e^{c_2\Psi_\sigma(|\xi|)}\) for sufficiently small \(c_2>0\). This proves the corrected numerator \(f_{n,x}(k)=\widehat p_x(2k)/\pi\) has a finite absolute weighted \(L^1\) norm with some positive coefficient of \(\Psi_\sigma\). Near zero the earlier weighted-time norm still gives even \(C^2\) regularity and positivity. The weighted estimate is used at the finite order selected by normalization.

Choose the nonzero odd compact difference input \(w\) as the derivative of another even probability density built with summable radii using \(L_\sigma\). Its Fourier transform has pointwise decay \(C e^{-c_3\Psi_\sigma(|\xi|)}\) after absorbing the derivative, and its support may be arbitrarily narrow. For the finite order \(n\), all-pass multiplication of the odd coefficient gives
\[
 Z_n(k)=(1+4\ell^2 k^2)^n z(k),\qquad
 \widehat w(2k)=i\pi z(k)/2.
\]
The polynomial can also be absorbed into a smaller decay coefficient. Both \(f_{n,x}\) and \(Z_n\) have weighted \(L^1\) moments with every additional fixed polynomial factor after decreasing the weight coefficient. The corrected covariance has
\[
 C_\pm=u_n(2k)\left[-\frac{f_{n,x}}{2k^2}\pm i\epsilon Z_n\right],\qquad
 S=\sqrt{(\mathfrak h k)^2+|C_\pm|^2}.
\]
For \(k\ge1\), the bounds \(|S-\mathfrak h k|\le |C_\pm|\) and \(|C_\pm|\le |f_{n,x}|/(2k^2)+|\epsilon Z_n|\) give the absolute weighted moments for \(A_\pm-\mathfrak h k\), \(E=k^2(2S-2\mathfrak h k)\) and \(kU_\pm\). At \(k\le1\) the established infrared asymptotics \(A_\pm=O(k^4)\), \(E=O(1)\) and \(U_\pm=O(k)\) suffice for integrability. As \(\Phi_p(r)/\Psi_\sigma(r)\to0\) for each \(p>1\), the one finite positive weighted moment for \(\Psi_\sigma\) implies every moment in the assertion.

The phase construction now has exactly the regularity needed by the three normalization coordinates. That argument fixes one common \(D_*\), vanishing intercept and \({\cal E}_*=\frac12\int E\,dk\) for every deadline. Its pure reference is chosen once using the absolute-rate construction at \(\eta_b\). The compact difference input and all-pass order can vary with \(T\). For each resulting pair, the weighted moment proved above holds at both states. Purity, positivity, Hadamard regularity and the observation-window equality follow from the earlier constructions.

## Replay

Run `python3 -B ch39-radiation-weighted-pure-delays.py`. The companion checks the factorial derivative-product estimate, the finite-order polynomial absorption and the shell estimates on explicit finite samples. The continuum exponential-tail argument and the normalization root are supplied in the proofs. Supply the pinned pure phase, fixed normalization and ultraviolet threshold READMEs in that order if the neighboring files have changed.
