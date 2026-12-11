# Positive low longitudinal rows at common affine label

This experiment gives exact longitudinal-energy diagnostics and a conditional crossover calculation for the prescribed oscillator. The exact replay covers integer lattice membership, signed assembly, current normalization, and a rational enclosure of the first harmonic implied by the proposed coefficient. Its examples use prescribed finite cases.

## Oscillator and affine label

The model is the bare massless prescribed LRS oscillator, prepared instantaneously at \(x=1\). Its constants are \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), with transverse ray momentum \((1,0)\). For sufficiently large real \(R\) and \(p,\zeta\in[1,2]\), set
\[
 \ell=p/R,\quad \nu=1-3\ell/2,\quad L=1/\nu,\quad r=1-\ell/2,\quad
 y=(L^2+3x^{2/3})^{1/2},\quad f=((y+L)/(2L))^\nu,\quad
 c=1/f(1),\quad \lambda=c^2/L,\quad \beta=x^\nu/(c^3f^3).
\]
The ray longitudinal momentum is \(\beta(x_c)\) for \(x_c=(\ell/(R\lambda))^{1/\ell}\). With affine origin zero, select \(x_R=x_c v_R\) by \(\int_0^{v_R} d(v)\,dv=\zeta\int_0^1d(v)\,dv\) where
\[
 d(v)=\frac{v^{1-\ell}(L/y(x_cv)) f(x_cv)^{-2}}
 {\sqrt{1+v^{2\nu}[f(x_c)/f(x_cv)]^6}}.
\]
The charge derivative holds \(R,\zeta,n\) fixed and follows the resulting moving slice and the prescribed \(p\)-dependent ray. The inverse is monotone. In particular at \(\zeta=1\), \(x_R=x_c\) and \(b_R=\lambda R x_R^\ell/\ell=1\) identically, so the profile in each mode has exactly zero charge derivative there.

Let \(h=|n_1|\), \(M^2=n_2^2+n_3^2\), \(t=h/R\), \(Q=\lambda^2x^{2\ell}f^4\), \(q_L=h^2Q\), \(q_T=M^2Q\beta^2\), and \(dT/d\log x=L/y\). With primes in \(T\), \(u''+(q_L+q_T)u=0\) and \((u,u')_*=(1,-i\omega_*)/\sqrt{2\omega_*}\), where \(\omega_*=\sqrt{h^2+M^2}/L\). At \(x_R\) define
\[
 e_L=\frac{\pi}{\ell}(|u'|^2+q_L|u|^2),\quad
 F(z)=\frac{\pi^2z^2}{4}(|H_0^{(2)\prime}(z)|^2+|H_0^{(2)}(z)|^2),\quad
 D_L(B)=R^{-3}\sum_{n\in B}\big[e_L-F(b_Rt)\big].
\]
The Hankel prime is the argument derivative. A selected row is its entire transverse disk with cap \(\lfloor R^2\rfloor-h^2\) in the inclusive sphere or \(\lceil R^2\rceil-1-h^2\) in the strict sphere. Both signs of \(n_1\) contribute the same summand. Each transverse point, including the axial point \(M=0\), occurs once for each sign. The band consists of the integer \(h\) with \(1\le h<H_*=\lceil R^{1/4}\rceil\), equivalently \(h^4<R\). The plane \(h=0\) is outside this band.

## Exact assembly

Write \(u=A v_-+B\bar v_-\), with \(v_-\) the exact current-one oscillator obtained by initializing the longitudinal Hankel column at the slice. Use
\[
 D^-=\frac{\pi}{\ell}(|v_-'|^2+q_L|v_-|^2),\qquad
 C=\frac{\pi}{\ell}(v_-'{}^2+q_L v_-^2).
\]
The current gives \(|A|^2-|B|^2=1\), so the exact mode residual is
\[
 e_L-F(b_Rt)=D^- - F(b_Rt)+2|B|^2D^-+2\operatorname{Re}(A\bar B C).
\]
Let \(c_-,d_-\) be the free optical coefficients of \(v_-\) at preparation in \((1,\mp i)/\sqrt2\), and \(a_*,b_*\) the prepared state's coefficients in that basis, where \(b_*=-i\omega_*'/(4\omega_*^2)\) and \(a_*=1-b_*\). Here \(a_*\) in the coefficient pair is distinct from the fixture scale factor \(a_*=1\). The inverse gives
\[
 A=\bar c_-a_*-\bar d_-b_*,\qquad B=-d_-a_*+c_-b_*.
\]
In \(A\bar B\) the term \(-\overline{c_-d_-}(|a_*|^2+|b_*|^2)\) retains the common Hankel phase. The opposite free optical phases cancel in \(c_-d_-\). With \(U=\sqrt\omega u\) and \(d\tau_o/dT=\omega\), the product of the two coefficients for a state in the free optical basis is \((U^2+U_{\tau_o}^2)/2\).

The exact rational replay uses six Gaussian rational test states for the current, coefficient inverse, product, energy residual, and pure phase derivative. It counts the sharp signed rows at \(R=3,63/8,16,17,256,4097/4,4096\) by integer disk slicing, with direct signed enumeration at the first four radii. At \(R=3\), the first row contains 50 inclusive and 42 strict modes. At \(R=17\), the two positive bottom rows contain 3548 inclusive and 3540 strict modes. At \(R=4097/4\), both conventions give 32,958,202 signed modes on five positive rows. These checks use the same finite mode indexing as the model. Exact tests of the algebra use synthetic rational states. Direct solution of the model on whole finite disks is outside this replay's scope.

## Conditional crossover derivation

The crossover derivation supplies the proposed limiting transfer, its \(p\)-derivative, and the large-\(h\) estimate. The high-row experiment supplies the exact inverse, current-one slice forms and early Hankel transfer. The differentiated optical matching, the fixed-order Bessel scattering limit, and the uniform tail are the premises for the row statement below. [R161 slot 9 derivation](r161-derivation.md) · [Pinned #3220 estimates](oblique-resonant-low-potential-estimates.md)

With \(\lambda_0=4/9\), \(c_0=2/3\), \(a_h=h\lambda_0\), and \(\tau=T+\nu^{-1}\log M\) for \(M>0\), the fixed-\(h\) limit at \(M/R\) bounded away from zero is
\[
 u_{\tau\tau}+(a_h^2+\lambda_0^2e^{2\tau})u=0,\qquad
 u\sim e^{-ia_h\tau}/\sqrt{2a_h}\quad(\tau\to-\infty)
\]
in the stated gauge. The incoming Bessel solution is \(N J_{-ia_h}(\lambda_0 e^\tau)\) where \(N=\Gamma(1-ia_h)(\lambda_0/2)^{ia_h}/\sqrt{2a_h}\). Its outgoing coefficient product is
\[
 S_h=N^2/\pi,\qquad |S_h|=1/[2\sinh(\pi a_h)].
\]
The sign uses \(H_0^{(2)}=J_0-iY_0\), \(C\to-1\) on the bottom band, and \(-\overline{c_-d_-}\) in \(A\bar B\). The gauge gives the phase \(e^{ih\Theta_R-i\pi/2}(M/R)^{-2ia_h}\) with \(\Theta_R=2(\lambda/\ell+3\lambda_0\log c_0-\lambda_0\log R)\).

The disk moment \(\int_{|v|<1}|v|^{-2ia_h}\,d^2v=\pi/(1-ia_h)\) retains the logarithmic radial phase. The annular limit extends to the disk using the uniform mode-derivative bound \(O(hR+\log^3(2+R))\) on the centered slice residual. With the two longitudinal signs, the R161 formula for a fixed full row is
\[
 \partial_pD_L(B_R(\{h\}))=P_h(\Theta_R,p)+o(1),\qquad
 P_h(\theta,p)=-\frac{8\pi}{p^2}\operatorname{Re}
 \left(\frac{a_h\bar S_h}{1-ia_h}e^{ih\theta}\right).
\]
The error is proposed uniformly in \(p,\zeta\) and sphere convention. At \(h=1\) the normalized disk moment divided by \(\pi\) is \(81/97+i\,36/97\). Given the formula and the gamma modulus identity, the rational replay bounds \(|[e^{i\theta}]P_1(\theta,3/2)|^2\) strictly between \(357716570/10^9\) and \(357716571/10^9\). It uses Machin's identity with alternating arctangent series bounds and a positive \(\sinh\) series with a geometric tail bound.

The R161 large-\(h\) premise bounds the normalized derivative tail for \(K\le h<H_*\) by
\[
 O\big(K^{-1}+H_*^2/R+\log^3(2+R)H_*/R+\log(2+H_*)/R^2\big).
\]
Together with the fixed-row limit and exponential decay of \(|S_h|\), it gives the sum of \(P_h\) for any charge-independent subset of complete positive bottom rows, with uniform \(o(1)\) error. The full band has the nonzero first harmonic above. With \(\Theta_R'=-2\lambda_0R/p^2+O(R^{-1})\), varying \(p\) by \(O(R^{-1})\) near an interior \(p_0\) tunes its phase. Under these premises, the first row and full band thus obstruct a uniform vanishing bound, also after subtracting the \(O(H_*^2/R^2)\) low-band contribution to the old axis sum. For the tuned \(R^{-3}\) divided difference the phase changes by \(O(R^{-2})\). The same premises give a bottom residual of size \(O(R^{-1})\) and a gap bounded by \(C\min(|\Delta p|,R^{-1})\).

Adding #3220 equation (1) on \(H_*\le h\le\lfloor R\rfloor\) conditionally gives the off-plane derivative as its high-row \(T_L\) plus the absolutely convergent bottom series and a uniform \(o(1)\) remainder. Using the all-positive-row \(T_L\) in this expression changes it by \(O(H_*^2/R^2)\). A full Laurent or phase result would additionally need premises on the other sectors and the relevant uniform remainders. The \(h=0\) plane, the pure transverse energy, a fixed proper-time transport at oscillator signal scale, and coupled curvature remain separate inputs. R160 slot 9 supplies finite affine versus proper clock evidence. The R163 radiation plane receipt had no terminal result at inspection.

## Reproduce

Run from this directory with Python 3 and a C++20 compiler.

```sh
python3 -IBS oblique-low-longitudinal-check.py | diff -u oblique-low-longitudinal-check.txt -
c++ -std=c++20 -O2 -Wall -Wextra -pedantic oblique-low-longitudinal-axial.cpp -o /tmp/oblique-low-longitudinal-axial
/tmp/oblique-low-longitudinal-axial
c++ -std=c++20 -O2 -Wall -Wextra -pedantic oblique-low-longitudinal-crossover.cpp -o /tmp/oblique-low-longitudinal-crossover
/tmp/oblique-low-longitudinal-crossover
```

The C++ probes use floating-point RK4 and report current and step refinement at sample radii. The derivation specifies the matching and uniform tail estimates used to obtain the asymptotic formula. [Crossover derivation](oblique-low-longitudinal-derivation.md) · [High-row experiment](oblique-resonant-low-potential.md)
