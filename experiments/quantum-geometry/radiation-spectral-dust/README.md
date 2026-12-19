# From the flat tensor cut to a relative dust term on radiation

Prescribe the spatially flat radiation metric \(g=a^2(-d\eta^2+dx^2)\), \(a(\eta)=A\eta\), \(A>0\), on \(\eta>0\) with spatial \(\mathbb R^3\). Use one specified in/out state comparison for each scalar field. The signed relative density is the sum of the differences of the renormalized proper energy densities between those two states, with the same local renormalization prescription in each difference.

Let \(c_i\in\mathbb R\) be a finite list of signed weights, \(m_i\ge0\) the scalar masses, and \(x_i=4m_i^2\). Choose the conformal vacuum as both states of each massless field. The massive state prescription below permits arbitrary fixed \(\xi_i\). Suppose
\[
\sum_i c_i=0,\qquad \sum_i c_i x_i=0,\qquad 
w(s)=\sum_i c_i(1-x_i/s)_+^{5/2}\ge0\quad(s>0).
\]
If \(w\) is nonzero, the relative density has a strictly positive dust coefficient:
\[
 \Delta\rho_{\rm signed}
   =\frac{\hbar A^{3/2}}{(2\pi)^3 a^3}\sum_i c_i m_i^{5/2}+O(a^{-5}),
 \qquad \sum_i c_i m_i^{5/2}>0 .
\]
Here the spin-two matter cut in the flat vacuum is \(s^2w(s)/(960\pi^2)\). The conclusion compares two state prescriptions on the prescribed radiation geometry. [AMM spin-two cut, Eq. (2.4b)](https://arxiv.org/pdf/0907.0823#page=11) · [Matched mass-dependent cutoff](https://github.com/the-omega-institute/trureturing-experiments/blob/5b214063e8a6a04048b07144ca57b0135a1040d1/experiments/quantum-geometry/radiation-mass-dependent-cutoff/README.md)

## Massive states and the relative proper energy

For one mass \(m>0\), write \(\mu=mA\). The rescaled modes satisfy \(\chi''+\omega^2\chi=0\) with \(\omega^2=|k|^2+\mu^2\eta^2\), since the scalar curvature of the prescribed radiation metric vanishes. The out mode \(v\) is the unit-Wronskian positive-frequency solution at \(\eta\to+\infty\). To choose the in state at some \(\eta_0>0\), solve the auxiliary oscillator with the same real polynomial frequency for all \(\eta\), imposing positive-frequency asymptotics at \(-\infty\). Restrict its Cauchy data to \(\eta_0\). This specifies a state on positive radiation times. Put \(\tau=\sqrt\mu\,\eta\). The exact Weber connection for \(\chi_{\tau\tau}+(\tau^2+|k|^2/\mu)\chi=0\) gives \(\chi_{\rm in}=\alpha_k v+\beta_k\bar v\), where
\[
 n_k=|\beta_k|^2=\exp(-\pi|k|^2/\mu),\qquad |\alpha_k|^2=1+n_k .
\]
In the scattering normalization of the cited connection formula \(|\beta_k|=|R_k/D_k|\), with reflection and transmission amplitudes \(R_k,D_k\). The radiation out state has infinite adiabatic order and is Hadamard. The difference of the two-point functions on any compact positive-time slab is smooth since \(n_k\) and \(|\alpha_k\beta_k|\) decay as Gaussians and the out modes and their time derivatives have polynomial bounds in \(|k|\). Consequently the same Hadamard subtraction applies to both states. [Weber connection, Eqs. (50)–(55)](https://arxiv.org/pdf/hep-ph/9704452#page=18) · [Radiation out mode, Eq. (22)](https://arxiv.org/pdf/2204.05404#page=5) · [Adiabatic and Hadamard states](https://arxiv.org/abs/math-ph/0109010)

Set \(\mathcal H=a'/a\), use \(\hbar\,d^3k/(2\pi)^3\), and define for an arbitrary rescaled mode \(v\)
\[
 E_\xi[v]=|v'|^2+\omega^2|v|^2
 +(6\xi-1)\bigl(2\mathcal H\operatorname{Re}(v'\bar v)-\mathcal H^2|v|^2\bigr).
\]
The proper energy per mode is \(E_\xi[v]/(2a^4)\). This follows from the minimally coupled energy plus the improvement \(\xi[G_{00}\phi^2+(g_{00}\Box-\nabla_0\nabla_0)\phi^2]\) in conformal coordinates and spatial homogeneity. Inserting the normalized in mode yields the energy difference per mode
\[
 \frac{n_k E_\xi[v]+\operatorname{Re}(\alpha_k\bar\beta_k\,C_\xi[v])}{a^4},
 \qquad
 C_\xi[v]=v'^2+\omega^2v^2+(6\xi-1)(2\mathcal H v'v-\mathcal H^2v^2).
\]

For a bound uniform in \(k\), let \(dX/d\eta=\omega\) and write \(v=\omega^{-1/2}u(X)\). Then \(u_{XX}+(1+q)u=0\), with \(q=3\omega'^2/(4\omega^4)-\omega''/(2\omega^3)\). Since \(|\omega'|\le\mu\) and \(|\omega''|\le\mu^2/\omega\), its future integral satisfies \(\int_X^\infty |q|\,dX=O((\mu\eta^2)^{-1})\) uniformly in \(k\). The outgoing Volterra integral and its derivative, with bounded sine and cosine kernels, give \((u,u_X)=2^{-1/2}e^{-iX}(1,-i)+O(\eta^{-2})\) for fixed \(\mu\) and sufficiently large \(\eta\). In detail, the integral equation on the future interval is a contraction when \(\int |q|<1/2\). The resulting uniform bound on \(u\) makes both integral errors \(O(\eta^{-2})\). Since \(v'=\sqrt{\omega}[u_X-\omega' u/(2\omega^2)]\), it follows that \(E_\xi[v]=\omega+O(\omega\eta^{-2})\) and \(C_\xi[v]=O(\omega\eta^{-2})\). The leading terms in \(v'^2+\omega^2v^2\) cancel pointwise.

On finite positive-time intervals the same integral equation at large \(|k|\) gives polynomial bounds. Indeed \(\int_X^\infty |q|\,dX\le C\mu/|k|^2\), by integrating \(\mu^2(|k|^2+\mu^2\eta^2)^{-3/2}\). The mode equation then controls higher time derivatives. On bounded \(|k|\) intervals the out data are continuous by the exact solution. This gives the two-point-function regularity used above.

Use \(0\le\omega/a-m\le |k|^2/(2ma^2)\). The Gaussian integrals then give
\[
 \Delta\rho_m
   =\frac{\hbar m}{a^3}\int_{\mathbb R^3} n_k\frac{d^3k}{(2\pi)^3}
       + O(a^{-5})
   =\frac{\hbar A^{3/2}m^{5/2}}{(2\pi)^3a^3}+O(a^{-5}).
\]
In particular the coherence terms obey the remainder bound without time averaging. At each fixed mass the leading coefficient is independent of \(\xi\), so any same-mass pair with opposite weights and this shared state prescription cancels in the leading coefficient.

## A Mellin identity fixes the sign

For \(1<p<2\), put \(r(y)=(1-y)_+^{5/2}-1+5y/2\). The two matched sums give \(w(s)=\sum_i c_i r(x_i/s)\). The massless term in this expression is zero. Here \(r(y)=O(y^2)\), \(r'(y)=O(y)\) near zero, and \(r(y)=O(y)\), \(r'(y)=O(1)\) at infinity. For each positive \(x_i\) change variables to \(y=x_i/s\), and integrate twice by parts. Both endpoint terms vanish, by \(1<p<2\), and \(r\) is \(C^2\) across \(y=1\). This gives
\[
\int_0^\infty s^{p-1}w(s)\,ds
 = \frac{15\,\mathrm B(2-p,3/2)}{4p(p-1)}
       \sum_i c_i x_i^p .
\]
The factor is strictly positive. At \(p=5/4\), nonnegative nonzero \(w\) makes the Mellin moment positive, and \(x_i^{5/4}=4^{5/4}m_i^{5/2}\). For example, \((1,-2,1)\) at \((0,m,\sqrt2m)\) gives \(m^{5/2}(2^{5/4}-2)>0\). [Euler beta integral](https://dlmf.nist.gov/5.12)

An exact radiation scale factor has geometric Einstein density proportional to \(a^{-4}\). The relative \(a^{-3}\) coefficient therefore distinguishes these state choices even when the flat tensor cut and the local heat-moment matching are fixed. An absolute semiclassical solution requires the vacuum reference stress and the remaining sectors. Those quantities are outside this relative calculation.

## Replay

Run the script from this directory.

    python3 ch39-radiation-spectral-dust.py

It compares quadrature of the tensor cut with the beta-integral formula and the signed Gaussian dust weight with its closed form.
