# Every nonzero curvature log moment obstructs trace positivity

Consider the finite repaired, cubic-corrected scalar lists on the smooth late radiation branch. Define \(w_i=c_i\alpha_i^2\) and assume the signed mass-log moment \(A_{\log}=\sum_i w_i m_i^2\log m_i\) vanishes. Put
\[
 I=\sum_i w_i/m_i^2=482/3087,
 \qquad J=\sum_i w_i\alpha_i\log m_i .
\]
For every fixed list with \(J\ne0\), the signed trace covariance is negative on some real compact spacetime tests in arbitrarily short late proper-time windows. The null profile contains a positive stationary term and a finite-rank indefinite term. Finite jets can resolve the latter for any nonzero value of \(J\), including when the diagonal and mixed-derivative tests both give positive leading coefficients. [Null high-momentum limit](../corrected-trace-null-limit/README.md) · [First two coefficients at zero mass-log moment](https://github.com/the-omega-institute/trureturing-experiments/pull/3640)

## Leading profile in logarithmic endpoint variables

Use the scaled window of the null-limit calculation, its compressed kernel \(K=(-\partial_t+H(t))(-\partial_s+H(s))L\), and \(h=H(0)\). Let \(u=1+ht=e^x\), \(v=1+hs=e^y\), and \(r=x-y\). In the leading four-bridge mass term of \(L\), the heat integrals use
\[
 A=(u^2+uv+v^2)/3,quad F=(4u^2+7uv+4v^2)/180,
 \quad G=(16u^2+31uv+16v^2)/7560 .
\]
They follow from the bridge formulas with midpoint \((u+v)/2\) and slope \(u-v\). The rational bracket \(1/(10 A^3)-(48G+4F)/A^4+96F^2/A^5\) becomes \((uv)^{-3}f(r)\), where
\[
 a_r=(1+2\cosh r)/3,
 \qquad f(r)=-\frac{47}{1050a_r^3}
       +\frac{9}{175a_r^4}+\frac{2}{75a_r^5}.
\]
Since \(-\partial_t+H(t)\) has leading operator \(h u^{-1}(1-\partial_x)\), the mass term in \(h^{-6}u^4v^4 K\) is \(I k(r)\) with \(k=(16-\partial_r^2)f\).

The straight-segment curvature term of \(L\) is led by \(-2\beta Jh^4\int_0^1(v+\lambda(u-v))^{-6}\,d\lambda\). Direct integration and the difference of fifth powers give
\[
 \int_0^1(v+\lambda(u-v))^{-6}\,d\lambda
 =\frac15\sum_{i=1}^5 u^{-i}v^{-(6-i)}
\]
with continuity at equality of the endpoints. Applying \(-\partial_u+1/u\) to \(u^{-i}\) yields \((i+1)u^{-(i+1)}\). The conjugated compressed profile is therefore
\[
 \mathcal K(x,y)=I k(x-y)-2\beta J
       \sum_{j=0}^4\frac{(j+2)(6-j)}5 e^{(2-j)x+(j-2)y}.
 \tag{1}
\]
The second term pairs the endpoint coordinates \(e^{2x},e^x,1,e^{-x},e^{-2x}\) by a symmetric anti-diagonal matrix \(C\). Its restriction to the first and last coordinates has eigenvalues \(12/5\) and \(-12/5\).

For every prescribed finite degree \(d\), (1) gives all endpoint jets \(\partial_x^a\partial_y^b\) at the center with \(a,b\le d\), with error \(O(h)\) after normalization by \(h^6\). To see this, use a slow Taylor expansion of the stretched potential about the center through degree \(N\ge 6+2d\). Increase the outgoing adiabatic trial order so its relative error is \(O(h^{N+1}\langle k_{\rm rad}\rangle^{-N-1})\), or better for even trial order. This is integrable after the radial factor and \(2d+2\) endpoint derivatives. Expand the demodulated slow remainder in the inverse radial momentum through at least \(2d+4\) terms. The remaining symbol is integrable through the same derivatives. The finite radial terms are analytic functions and logarithmic monomials as in the mixed-jet proof. The signed Hadamard cancellation and the smooth finite bridge coefficients cancel the logarithmic Taylor coefficients through order \(2d+2\), yielding a \(C^{2d+2}\) remainder \(O(h^{N+1})\) in stretched time before compression. The factors \(h^{-1}\) in the derivatives \(\partial_x=u\partial_t/h\) and \(\partial_y=v\partial_s/h\) keep its normalized jet error of order \(O(h)\).

In the finite heat terms, each endpoint derivative gains one power of \(h\) before this normalization. The two-bridge term of the mass potential cancels by \(\sum w_i=0\). Its curvature correction and all terms with at least six bridge factors begin at \(h^6\) in \(L\), so their normalized compressed jets are \(O(h^2)\). Replacing the actual scale by \(1+h\tau\) in the four-bridge term also costs two powers in each jet. For the deterministic segment, \(A_{\log}=0\) leaves \(J\overline X\) and an error starting at \(h^8\), with the same derivative count. The leading curve inside a window is \(X(\tau)=-2\beta h^4(1+h\tau)^{-6}\) with derivative errors \(O(h^{6+j})\) at order \(j\). Replacing \(H\) by \(h/(1+h\tau)\) in compression respects these bounds. The use of these profiles involves only Taylor jets at the window center. [Mixed-jet radial subtraction](../corrected-trace-null-mixed-jet/README.md#estimate-for-the-exact-four-derivative-remainder)

## Positive stationary profile

Use \(\widehat f(\omega)=\int e^{-i\omega r}f(r)\,dr\). For \(|c|<1\), set
\[
 F(c,\omega)=\int_{\mathbb R}\frac{e^{-i\omega r}}{\cosh r+c}\,dr
 =\frac{2\pi\sinh(\omega\arccos c)}
          {\sqrt{1-c^2}\sinh(\pi\omega)} .
\]
For \(\omega\ne0\), integrate over a rectangle of imaginary height \(2\pi\). The two poles are at \(i(\pi-\arccos c)\) and \(i(\pi+\arccos c)\), and the top and bottom integrals differ by the exponential shift factor. The limit at zero follows by dominated convergence. Direct differentiation gives \((1-c^2)F_{cc}=3cF_c+(1+\omega^2)F\). Replacing powers of \((\cosh r+c)^{-1}\) by its first four parameter derivatives, and reducing through this differential equation at \(c=1/2\), gives, with \(z=\omega^2\),
\[
 2800\widehat f=2(z+1)(21z+23)F+(48z+9)F_c .
\]
At this point \(F>0\) and \(F_c/F=2/3-(2\omega/\sqrt3)\coth(\pi\omega/3)\). The power series of \((1+s^2/3)\sinh s-s\cosh s\) has nonnegative coefficients for \(s\ge0\), giving \(s\coth s\le1+s^2/3\). Thus \((2\omega/\sqrt3)\coth(\pi\omega/3)\le2+z/2\) and
\[
 2800\widehat f/F\ge18z^2+\tfrac{39}{2}z+34>0 .
\]
The measure \(d\mu=(16+\omega^2)\widehat f(\omega)\,d\omega/(2\pi)\) has strictly positive density and an exponential moment, using the explicit formula for \(F\) and its derivative. Fourier inversion represents \(k\) by this measure.

## Finite jets isolate an indefinite direction

For a real polynomial \(P\), apply \(P(\partial_x)P(\partial_y)\) to (1) at the center. The value is
\[
 I\left\|P(i\omega)\right\|_{L^2(\mu)}^2
       -2\beta J, b_P^{\mathsf T} C b_P,
 \qquad b_P=(P(2),P(1),P(0),P(-1),P(-2)).
 \tag{2}
\]
Let the real spectral space consist of \(g\in L^2(\mu)\) with \(g(-\omega)=\overline{g(\omega)}\), with its real inner product. The pairs \((P(i\omega),b_P)\) have dense linear span in its direct sum with \(\mathbb R^5\). Indeed an annihilator \((g,a)\) of all those pairs gives an analytic function
\[
 z\longmapsto \int e^{i\omega z}\overline{g(\omega)}d\mu
                      +\sum_{j=0}^4 a_j e^{(2-j)z}
\]
with every derivative zero at the origin. The exponential moment and Cauchy–Schwarz give analyticity on a strip containing the real line. The function vanishes throughout that strip. The integral tends to zero as real \(z\to-\infty\) by the Riemann–Lebesgue lemma. Divide by the extreme exponential and take the limit to eliminate both negative exponents in order. Using the limit as real \(z\to+\infty\) then eliminates both positive exponents, followed by the constant. Fourier injectivity gives \(g=0\), since \(\overline g\,d\mu\) has an integrable density.

For \(J\ne0\), choose \(b\) with \(-2\beta J b^{\mathsf T}Cb<0\). The density gives one polynomial \(P\) with \(b_P\) close enough to \(b\) and sufficiently small spectral norm for (2) to be strictly negative. Choose it for the fixed list before taking the late-time limit. By the fixed-jet error estimate the actual normalized kernel has that strict negative direction for sufficiently late centers. The operator \(P(\partial_x)\) at zero, including the positive weights and local coordinate change, is a real distribution supported at the center. Approximate it by real smooth compact envelopes using a shrinking mollifier and its derivatives. At each fixed sufficiently late center the \(C^{2d}\) kernel makes the strict sign survive this approximation. The high-momentum limit then provides compact real spacetime tests, as in the short-window diagonal construction. No uniform jet degree in the list or late-time threshold is needed.

When \(J=0\), (2) is strictly positive for each nonzero fixed finite jet since \(I>0\) and the spectral density is everywhere positive. The leading calculation leaves the sign of the exact covariance at \(A_{\log}=J=0\) open. In particular pointwise positivity for each fixed jet supplies no estimate uniform over jets of unbounded degree.

## Replay

The companion computes the two profiles and the Fourier recurrence by rational arithmetic. It checks one fourth-degree polynomial at \(\beta J/I=1/100\). In that example both low-order coefficients have positive sign and the higher jet is strictly negative.
