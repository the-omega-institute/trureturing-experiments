# Absolute out-vacuum stress and an exact-radiation obstruction

Prescribe spatially flat radiation on \(\eta>0\) and \(\mathbb R^3\), with \(a=A\eta\), \(A>0\). Put \(H=a'/a^2=A/a^2\), where the prime denotes conformal-time differentiation. For a scalar of mass \(m>0\) and any fixed curvature coupling \(\xi\), use the future positive-frequency state of the oscillator with \(\omega^2=k^2+(mA\eta)^2\) and unit Wronskian. Fix the absolute stress by on-shell fourth-order adiabatic subtraction, using the physical mass in the zeroth-order frequency. Then, as \(a\to\infty\),
\[
 \rho_{\rm out}=\frac{\hbar(211-882\xi)}{10080\pi^2m^2}H^6+O(a^{-16}),
 \qquad
 P_{\rm out}=\frac{3\hbar(211-882\xi)}{10080\pi^2m^2}H^6+O(a^{-16}).
\]
The coefficient agrees with Kaya and Tarman's sixth-order stress on radiation. The argument below bounds the remainder for the exact Whittaker out state after momentum integration. [Kaya and Tarman, Eq. (26)](https://arxiv.org/pdf/1104.5562#page=10) · [Beltrán-Palau et al., Eq. (22)](https://arxiv.org/pdf/2204.05404#page=5) · [Adiabatic and DeWitt–Schwinger subtraction](https://arxiv.org/abs/1412.7570)

## The uniform expansion

Set \(\zeta=(\eta\omega)^{-1}\), \(r=(mA\eta/\omega)^2\in[0,1]\). At fixed comoving \(k\),
\[
 \eta\,\partial_\eta\{\zeta^nQ(r)\}
  =\zeta^n\{2r(1-r)Q'(r)-n(1+r)Q(r)\},\qquad \eta\omega'/\omega=r .
\]
Choose \(W=\omega(1+\sum_{j=1}^4\zeta^{2j}Q_{2j}(r))\). The real polynomials are given recursively by canceling degrees \(2,4,6,8\) in
\[
 {\cal E}(W)=W^2-\omega^2+\frac{W''}{2W}-\frac34\left(\frac{W'}{W}\right)^2 .
\]
At a degree \(2j\), the new unknown appears only as \(2\omega^2\zeta^{2j}Q_{2j}(r)\). Indeed each prime contributes one factor \(1/\eta\) and the two derivatives in \({\cal E}(W)/\omega^2\) shift the degree by two. This gives \(Q_2=(5r^2-2r)/8\) and a unique polynomial at each next degree. The rational expressions are uniformly bounded after factoring the leading remaining power because \(r\in[0,1]\), \(\zeta\le(mA\eta^2)^{-1}\), and \(W/\omega\ge1/2\) for sufficiently large \(\eta\). In particular \({\cal E}(W)=O(\omega^2\zeta^{10})\), uniformly in \(k\).

Write \(X'=W\), \(v=W^{-1/2}u(X)\). The exact equation becomes \(u_{XX}+(1-{\cal E}(W)/W^2)u=0\). Since \(\omega\) is nondecreasing at fixed \(k\), the future integral of the perturbation is bounded by
\[
 C\int_\eta^\infty \sigma^{-10}\omega(\sigma)^{-9}\,d\sigma
    \le C\zeta(\eta,k)^9 .
\]
The sine-kernel Volterra equation with outgoing comparison \(e^{-iX}/\sqrt2\) is a contraction once this integral is less than \(1/2\). The same integral bound applies to its derivative using the cosine kernel. Thus \(u\) and \(u_X\) differ from the outgoing plane wave and its derivative by \(O(\zeta^9)\), uniformly in \(k\). At fixed \(k\), \(W-\omega=O(\omega\zeta^2)\) is future integrable, so the plane wave in \(X\) fixes the out solution up to a constant phase.

## Integrating the subtracted stress

Let \(F=|v|^2\), \(\mathcal H=1/\eta\), and let \(S_\rho,S_P\) be per-mode proper stress factors with overall multiplier \(\hbar/(2a^4)\) in \(d^3k/(2\pi)^3\). With the exact mode equation, the energy and pressure factors are
\[
\begin{split}
 S_\rho &= |v'|^2+\omega^2 F
        +(6\xi-1)(\mathcal H F'-\mathcal H^2F),\\
 S_P &= (1-4\xi)|v'|^2
      +\{4\xi\omega^2-k^2/3-(ma)^2+(1-6\xi)\mathcal H^2\}F
      +(6\xi-1)\mathcal H F'.
\end{split}
\]
For example, the pressure improvement is \(\xi a^{-4}(-F''+3\mathcal H F'-3\mathcal H^2 F)\), with \(F''=2|v'|^2-2\omega^2F\). At the \(W\) trial mode, the first-jet invariants are \(F=1/(2W)\), \(F'=-W'/(2W^2)\), \(|v'|^2=W/2+W'^2/(8W^3)\). Each exact stress factor differs from its value on these trial first jets by \(O(\omega\zeta^9)\). Eliminating \(F''\) by the exact equation changes the trial pressure through \(O(\omega\zeta^{10})\) terms, so the two forms give the same subtraction coefficients.

Expand these expressions in \(\zeta\) at fixed \(r\). Only even orders occur. The zeroth, second and fourth coefficients are the specified adiabatic subtractions. The sixth is \(\omega\zeta^6\) times a polynomial in \(r\), with remainder \(O(\omega\zeta^8)\), including the exact mode error. In the radial variable \(x=k/(ma)\), a coefficient \(\omega\zeta^{2j}r^\ell\) uses the moment
\[
 \int_0^\infty x^2(1+x^2)^{-(2j-1)/2-\ell}\,dx .
\]
For \(j=3\) the moment at \(\ell=0\) is \(1/3\) and each step in \(\ell\) multiplies it by \(2\ell/(2\ell+3)\). Including \(a^{-4}\), the remaining factor for \(j=3\) is \(H^6/m^2\), and the \(j=4\) bound integrates to \(O(H^8/m^4)\). The replay evaluates the energy polynomial and its moments with rational arithmetic. Write the resulting energy as \(c\,a^{-12}+O(a^{-16})\) and the pressure expansion as \(e\,a^{-12}+O(a^{-16})\). Integrate \(\rho'=-3\mathcal H(\rho+P)\) between \(\eta\) and \(2\eta\). The two leading coefficients satisfy \(-c=-(c+e)/4\) since \(\int_\eta^{2\eta}(A\sigma)^{-12}\,d\sigma/\sigma=(1-2^{-12})a^{-12}/12\). Thus \(e=3c\), without differentiating a remainder. This supplies the stated asymptotic without interchanging an unbounded formal series and the momentum integral.

## Consequence for the matched signed list

Use the same masses and signed weights as in the positive Mellin moment experiment, with its specified auxiliary-oscillator in state. [Mellin identity, state and relative energy](https://github.com/the-omega-institute/trureturing-experiments/blob/99e0496016f61b1530eb9f6e52732770ad37f8f3/experiments/quantum-geometry/radiation-spectral-dust/README.md) For massive entries take the absolute prescription above. If present, use the conformal vacuum for the massless conformal entries and the locally covariant conformal anomaly. On radiation the Euler density is \(-24H^4\), and the scalar conformal anomaly gives \(T^\mu{}_\mu=\hbar H^4/(240\pi^2)\) in signature \((-+++)\). The conservation law \(d(a^4\rho)/da=-a^3 T^\mu{}_\mu\) gives the curvature contribution \(\hbar H^4/(960\pi^2)\) and permits a homogeneous radiation term \(C a^{-4}\). This argument allows any finite value of \(C\). [AMM, Eqs. (2.9), (2.11b) and (3.2)–(3.3)](https://arxiv.org/pdf/0907.0823#page=16) · [Wald, conformally flat vacuum stress](https://www.sciencedirect.com/science/article/abs/pii/0003491678900404)

Include any constant proper energy in the total cosmological constant. The finite Einstein term scales as \(a^{-4}\). Four-dimensional local curvature-squared variations vanish on this geometry. The condition \(R=0\) eliminates the \(R^2\) variation, \(C_{\mu\nu\rho\sigma}=0\) eliminates the Weyl-square variation, and the Euler density has zero local variation. The Ricci and Riemann squared variations are combinations of these. For a signed list with nonnegative nonzero tensor cut and the two matched moments, the prescribed in state therefore has positive energy coefficient
\[
  D=\frac{\hbar A^{3/2}}{(2\pi)^3}\sum_i c_i m_i^{5/2}>0
\]
at order \(a^{-3}\). The signed massive out stress is \(O(a^{-12})\), the relative remainder is \(O(a^{-5})\), and the absolute massless stress is \(O(a^{-4})\). The cosmological constant must vanish for an exact radiation solution with decaying matter density. After imposing this, the proper \(00\) Einstein equation on that ansatz would equate a term of order \(a^{-4}\) to \(D a^{-3}+O(a^{-4})\) if all other sources are \(O(a^{-4})\). Multiplication by \(a^3\) rules out equality as \(a\to\infty\), for fixed positive Newton coupling. This obstruction uses a prescribed state and rules out the exact radiation history in the stated model. Determining a self-consistent alternative history requires solving the coupled equations with its own state evolution.

## Replay

Run from this directory.

    python3 ch39-radiation-out-vacuum.py
