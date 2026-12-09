# A local quadratic subtraction for the leading marked radiation phase

The leading second-order divergence after removing the vacuum phase has a spatially local quadratic representative in the fixed marked scalar chart. The same operator matches the diagonal one-phonon divergence and the vacuum-to-opposite-pair coefficient. Each of its three symbols is a quadratic polynomial in \(K^2\). [Research issue #2219](https://github.com/the-omega-institute/trureturing-experiments/issues/2219) · [Connected one-phonon phase](https://github.com/the-omega-institute/trureturing-experiments/pull/2220)

## The opposite-pair coefficient

Use the same flat expanding marked radiation model with homogeneous log-volume clock, fixed material density, and the fixed linear scalar oscillator coordinates \(\chi,\pi\). On the nonzero lattice their free frequency is \(\omega=c|k|\), with \(c=1/\sqrt3\). Write \(t=\eta-\eta_{\rm B}>0\), \(H=1/t\), \(a=a_{\rm rad}t\), \(L=(3M_P c a_{\rm rad})^{-1}\), \({\cal V}=(2\pi)^3\), and \(P_*=M_P^2 a_{\rm rad}^2L^3/(4c^{7/2}\sqrt{2{\cal V}})\). Keep the same real compact smooth time test \(f(t)\) and sharp triple momentum cutoff \(R\).

For a soft creator of momentum \(\pm k\) and two hard annihilators, let \(X+iY\) be the leading full labeled coefficient divided by \(\rho^4\), where \(\rho=|p|\) for one hard leg. For the two hard creators the corresponding leading coefficient is \(-X-iY\). To write the components, set \(K=|k|\), \(n=p/\rho\), \(\chi_n=(\widehat k\cdot n)^2\), and
\[
 Z=\frac{K^2}{4H^2},\quad
 U=Z(1-\chi_n),\quad V=\frac{3\chi_n-1}{2},\quad
 D=\frac{2P_* c^3 t^2}{3H\sqrt K}.
\]
The coefficients are
\[
 X=-D cK(U+3V),\qquad Y=-D H(2U+5V).
\]
Their squared magnitude gives the relative one-particle phase.

Consider the final normalized state \(|k,-k\rangle\). The first vertex creates a triple containing a retained spectator of momentum \(\sigma=k\) or \(\sigma=-k\). The other two momenta \(p,q\) have sum \(-\sigma\); the second vertex annihilates them and creates \(-\sigma\). If \(\nu\) is the occupation of the two hard-pair slots, the product of matrix elements is the product of the two full labeled coefficients divided by \(\nu!\). Indeed the first vertex divides by the square root of the intermediate triple factorial, and the second ladder contributes the same square root while the two annihilated labels have \(\nu!\) in their ordered coefficient. This is one half of the ordered pair sum including repeated modes. The two choices of \(\sigma\) give the same limiting integral.

The time phase is \(e^{2i\omega t}e^{-iE_{\rm int}(t-s)}\), with \(E_{\rm int}=2c\rho+O_K(1)\). Two integrations by parts in \(s<t\) give the boundary \(+i/E_{\rm int}\) times the two equal-time unphased coefficients. The error per pair is \(O_K(\rho^6)\), as in the relative diagonal estimate. The radial integral of \(\rho^7\) in three dimensions gives \(R^{10}/10\). The sharp pair cutoffs differ from the radius-\(R\) ball by a thickness-\(K\) shell. Its error and the angular Riemann error are \(O_K(R^9)\). Thus the leading pair coefficient is
\[
 \frac{iR^{10}}{20c}\int f(t)^2 e^{2i\omega t}
       \int_{S^2}\big[-(X+iY)^2\big]\,d\sigma(n)\,dt .
\]
The corresponding diagonal coefficient after vacuum subtraction is \(iR^{10}/(20c)\) times the integral of \(f(t)^2(X^2+Y^2)\) in time and angle.

## Three polynomial symbols

Write \(\langle\,\cdot\,\rangle\) for the normalized sphere average and set \(\gamma=\pi/(5c)\), where \(\pi\) in this prefactor is the circular constant. Define a quadratic Hamiltonian density, with Wick ordering in the chosen free representation, by
\[
 {\cal Q}(t)=\frac12\int
 :\big[\chi\,a_t(-\Delta_x)\chi+
     \pi\,b_t(-\Delta_x)\pi+
     \chi\,d_t(-\Delta_x)\pi+
     \pi\,d_t(-\Delta_x)\chi\big]:\,d^3x .
\]
The symbols are real. At fixed opposite momenta its diagonal matrix element relative to vacuum is \(a_t(K^2)/(2\omega)+\omega b_t(K^2)/2\). Its pair creation entry is \(a_t(K^2)/(2\omega)-\omega b_t(K^2)/2+i d_t(K^2)\). These follow from the oscillator weights \(1/\sqrt{2\omega}\) and \(i\sqrt{\omega/2}\) in the creation part of the field and its momentum. For the pair entry both Fourier label orders contribute. The opposite sign of the momentum square follows from \(i^2=-1\).

Match both leading values by setting
\[
 \frac{a_t(K^2)}{2\omega}=\gamma\langle Y^2\rangle,\qquad
 \frac{\omega b_t(K^2)}{2}=\gamma\langle X^2\rangle,\qquad
 d_t(K^2)=-2\gamma\langle XY\rangle .
\]
The angular integrals use \(\langle U^2\rangle=8Z^2/15\), \(\langle UV\rangle=-2Z/15\), and \(\langle V^2\rangle=1/5\). With \(C_t=8\pi P_*^2c^6 t^4/45\), the result is
\[
 \begin{split}
 a_t(K^2)&=C_t\left(5-\frac{8Z}{3}+\frac{32Z^2}{15}\right),\\
 b_t(K^2)&=C_t t^2\left(\frac95-\frac{4Z}{5}+\frac{8Z^2}{15}\right),\\
 d_t(K^2)&=-C_t t\left(3-\frac{22Z}{15}+\frac{16Z^2}{15}\right).
 \end{split}
\]
The highest spatial derivatives are of order four. The inverse power of \(K\) in the one-phonon phase is supplied by the field's inverse oscillator frequency. The mixed symbol \(d_t\) is nonzero at positive time. A sufficiently narrow nonzero smooth window gives a nonzero leading pair amplitude by continuity of its time integrand.

Add \(+\lambda^2 R^{10} f(t)^2{\cal Q}(t)\) to the finite-cutoff interaction Hamiltonian, with each field restricted to the cutoff modes. Its order-two contribution is \(-iR^{10}\int f(t)^2{\cal Q}_I(t)\,dt\). It cancels the displayed \(R^{10}\) coefficients of the relative diagonal and the opposite-pair matrix element. The scalar vacuum subtraction accounts for the common phase separately. Subleading divergences and convergence as an operator on a full Fock domain remain open.

## Replay

    python3 -B ch39-marked-radiation-quadratic-subtraction.py

The replay uses NumPy and SciPy. Exact rational sphere moments and nine independent oscillator-ladder fixtures check the symbols, number entry and complex pair entry. The two creator paths and Bose subtraction are checked separately. Direct compact-window quadrature at hard frequency 512 matches both retarded equal-time estimates within \(0.007\%\).
