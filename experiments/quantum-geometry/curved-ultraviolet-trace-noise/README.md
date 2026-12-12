# Ultraviolet trace obstruction for positive paired retunings

On the smooth coupled late radiation branch, the centered trace covariance formed from the signed massive list is negative on a compact spacetime test for every finite positive translated paired retuning in the repaired family. The sign is independent of their midpoints and of the lowest threshold. The positive massless conformal vacuum has zero centered trace, so this obstructs positivity of the combined stress covariance at every fixed positive massive coupling for which the branch exists. [Smooth coupled branch](../massive-friedmann-hadamard/README.md) · [Paired retuning](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils) · [Centered conformal trace](https://arxiv.org/abs/gr-qc/0010019)

## On-shell trace and compact ultraviolet expansion

Time \(t\) is conformal, \(X=a''/a\), \(\mathcal H=a'/a\), \(\alpha=6\xi-1\), and \(U=m^2a^2+\alpha X\). With the state-independent trace removed, the trace is the Wick version of \((\alpha/2)\Box(\phi^2)-m^2\phi^2\). Use the zero external spatial momentum covariance per unit comoving volume. Integration by parts in the homogeneous trace pair amplitude gives, up to an overall negative sign,
\[
 {\mathcal J}[g](k)=k\int
 \left[m^2a^2g+\frac{\alpha}{2}(g''+2\mathcal H g')\right]v_k^2\,dt,
 \qquad g=h a^{-4} .
\]
The variance is \((\epsilon\hbar^2/\pi^2)\sum_i c_i\|{\mathcal J}_i[g]\|_{L^2(dk)}^2\). The derivative of \(\mathcal H\) in the unintegrated trace pair cancels under the integrations by parts. Fix a real nonzero \(f\in C_c^\infty(I)\) in a compact interior late interval \(I\). Take \(g_\nu=f(e^{i\nu t}+e^{-i\nu t})\) for \(\nu>0\).

On \(I\) the smooth outgoing WKB expansion gives, after a \(k\)-dependent constant rephasing,
\[
 k v_k^2=\frac12 e^{-2ikt}
 \left[1-\frac{iB}{k}-\frac{U+B^2}{2k^2}+O_I(k^{-3})\right],
 \qquad B(t)=\int_{t_0}^t U(s)\,ds .
 \tag{1}
\]
Here \(t_0\in I\). The remainder has the same bound in any fixed finite number of time derivatives after removal of \(e^{-2ikt}\). This follows from \(W=k+U/(2k)+O_I(k^{-3})\), integration of \(2W\) from \(t_0\), expansion of \(k/(2W)\), and the first-jet error bound with trial order high enough to absorb the fixed derivatives. Rephasing leaves the radial norm invariant.

Use \(\lambda=2k-\nu\), so \(dk=d\lambda/2\), and \(\widehat f(\lambda)=\int f(t)e^{-i\lambda t}dt\). The positive carrier has input coefficients \(\nu^2 b_0+\nu b_1+b_2\), where
\[
 b_0=-\frac{\alpha}{2}f,\qquad
 b_1=i\alpha(f'+\mathcal H f),\qquad
 b_2=m^2a^2 f+\frac{\alpha}{2}(f''+2\mathcal H f').
\]
After division by \(\nu^2/2\), the pair transform expands in \(L^2(d\lambda)\) as
\[
 \widehat b_0
 +\nu^{-1}\widehat{b_1-2iB b_0}
 +\nu^{-2}\left[
 \widehat{b_2-2iB b_1-2(U+B^2)b_0}+2i\lambda\widehat{B b_0}
 \right]+o(\nu^{-2}).
 \tag{2}
\]
To justify the radial limit, first expand on \(|\lambda|\le\nu/2\), where \(k\asymp\nu\). Taylor remainders of \(1/k=2/(\nu+\lambda)\) cost at most \(\nu^{-3}\) times fixed powers of \(1+|\lambda|\). Fixed time derivatives of the symbols have the same bounds, so integration by parts in the compact supported coefficient gives an arbitrary additional \((1+|\lambda|)^{-N}\). On the complementary range for large \(k\), the outgoing trial has carrier phase derivative comparable to \(\nu+k\), for either the nonresonant part of the positive carrier or the whole negative carrier. Equivalently use the compact symbol of (1) and integrate against the free carrier. Bounded \(k\) gives the same bound by integrating against the time carrier and differentiating the exact smooth modes on \(I\). High-order trial remainders permit all the needed integrations, and the negative carrier is negligible in the radial norm. The trial tails and the Schwartz tails of each displayed Fourier coefficient also justify extending \(\lambda\) to the whole real line in (2).

## Norm coefficient and sign

The derivative term in (2) contributes \(2(Bb_0)'\) in position space. In the \(\nu^{-2}\) coefficient of the normalized squared norm, the \(B^2 b_0^2\) terms from the first-order norm and the second-order cross product cancel. The terms linear in \(B b_1\) cancel between the same two contributions. The remaining \(U\)-dependent term is
\[
 \int_I\left[-4U b_0^2+4b_0(B b_0)'\right]dt
      =-2\int_I U b_0^2dt ,
\]
since \(B'=U\) and \(b_0\) is compactly supported. The term \(2i\lambda\widehat{B b_0}\) in (2) is needed for this factor. The other contributions at that order are \(\int_I(|b_1|^2+2b_0b_2)dt\). The \(\nu^{-1}\) norm term is zero since \(b_0,B\) are real and \(b_1\) is imaginary.

Let \(\sum c_i\alpha_i^2=\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2m_i^2=0\), as in the paired-stencil repair. In the signed norm the order \(\nu^4\) and the species-independent derivative terms vanish by \(\sum c_i\alpha_i^2=0\). The mass term in \(2b_0b_2\) vanishes by \(\sum c_i\alpha_i m_i^2=0\). The mass term in \(U b_0^2\) vanishes by \(\sum c_i\alpha_i^2 m_i^2=0\). Applying Parseval with \(dk=d\lambda/2\), the remaining limit is
\[
 \lim_{\nu\to\infty}\nu^{-2}{\mathcal V}(a^4g_\nu)
  =-\frac{\epsilon\hbar^2}{8\pi}
       \left(\sum_i c_i\alpha_i^3\right)\int_I X(t) f(t)^2\,dt .
 \tag{3}
\]
Indeed the squared-norm factor from (2) and the measure is \(\nu^4/8\), and Parseval supplies \(2\pi\).

At a translated stencil the three thresholds have \(L=D(1,-2,1)\), with \(D>0\). The two curvatures at each threshold have \(\alpha_\pm=\alpha_{\rm mid}\pm L/8\) and opposite weights. Thus
\[
 \sum_{\rm stencil} c\alpha^3
  =\sum_{L=D,-2D,D}\left(\frac34\alpha_{\rm mid}^2 L+\frac{L^3}{256}\right)
  =-\frac{3D^3}{128}<0 .
\]
The base triple contributes zero because it has common coupling and zero total weight. Finite overlap of thresholds does not affect this additive identity. On the coupled late branch \(X=-2\beta A^{-2}t^{-6}+O(t^{-10})<0\). Choose any compact window far enough into that ray. The product in (3) is strictly positive and the variance is strictly negative at sufficiently large \(\nu\). The massless conformal trace anomaly gives a multiple of the identity even on the coupled geometry, so it contributes no centered trace covariance.

At a fixed large \(\nu\), multiply the time smear by a real compact smooth spatial bump \(R^{-3/2}\chi(x/R)\) of unit \(L^2\) norm. In the trace vertex at external momentum \(p\), the extra spatial term is proportional to \(-|p|^2\). For \(p\) bounded the large internal momentum phase is the sum of two comparable frequencies, so repeated time integrations by parts give an integrable majorant for the polynomial pair vertex. For unrestricted external momentum split the internal integral at \(2|p|+C\). The inner part is polynomially bounded and the outer part has the same uniform large-momentum estimate. The resulting time-smeared spectrum is continuous at zero and polynomially bounded. Integrating against the dilated Schwartz momentum density of \(\chi\) tends to the strictly negative homogeneous value. Hence the variance is negative for a compact spacetime test of finite radius.

Equation (3) constrains the specified signed covariance. A positive matter realization reproducing the mean Friedmann source through a different covariance remains open.

## Replay

The Python companion checks the cubic removal of the midpoint using exact rational arithmetic and the ultraviolet coefficient against exact oscillator modes for a smooth constant-potential test. The proof above treats a variable smooth background.
