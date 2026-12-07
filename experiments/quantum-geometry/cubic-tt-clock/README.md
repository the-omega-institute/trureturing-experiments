# A cubic constraint coupling out of the bare tensor code

The two-axis tensor pair states of the periodic volume-clock code have a nonzero cubic matrix element to a tensor state at a third, noncollinear wave vector. Both states have exactly zero total spatial momentum. The coefficient below uses logarithmic spatial metric coordinates and a finite mode and occupation cutoff. [Quadratic Taub quantization](https://github.com/the-omega-institute/trureturing-experiments/pull/1742) · [Unequal-gap tensor code](https://github.com/the-omega-institute/trureturing-experiments/pull/1756)

## Cubic restriction after the auxiliary equations

Use the finite modified Einstein–æther mediator action on the flat marked torus, with signature \((-+++)\), Einstein action prefactor \(M_P^2/2\), \(c_{13}=0\), \(c_{14}>0\), and \(c_2>0\). Choose stable vacuum couplings as in the quadratic construction. The ADM extrinsic curvature convention is \(K_{ij}=(\dot\gamma_{ij}-\mathcal L_{\mathbf B}\gamma_{ij})/(2N)\). The spatial curvature convention gives a negative quadratic integrated curvature for a transverse-traceless tensor.

Use the spatial gauge with vanishing longitudinal part of the unimodular log metric and the nonzero-mode time gauge with vanishing longitudinal covariant æther component. Their gauge derivatives at the vacuum are Fourier isomorphisms for nonzero wave numbers. Keep the homogeneous log volume \(a=\frac13\log(\operatorname{Vol}/V_0)\) and the tensor configurations \(Q\) of zero spatial mean. Use \(\gamma=e^{2a}e^{2Q}\) on this slice of configuration space. Here \(Q\) is symmetric and trace-free and obeys the flat transverse condition. The pure tensor restriction sets the dynamical scalar, transverse æther and mediator variables to zero when evaluating the expanded functional. [Finite æther principal reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1702) · [Periodic normal constraints](https://github.com/the-omega-institute/trureturing-experiments/pull/1732)

Retain the homogeneous lapse \(N\) as the global multiplier and set the homogeneous shift to zero in the marked coordinates. Solve the zero-mean lapse and shift equations before restricting the reduced functional. At the vacuum, the lapse has its \(c_{14}M_P^2\) gradient Hessian. In the shift variables \(i|k|B_T,i|k|B_L\) the two Hessians are \(M_P^2 I/2\) and \(-M_P^2c_2\). They are invertible for nonzero \(k\). The linear auxiliary sources vanish on transverse-traceless tensors. The linear coupling of the homogeneous velocity to the longitudinal shift integrates a spatial divergence against a constant velocity and vanishes. The shifts and the mean-zero lapse therefore have vanishing linear solution on the retained fields. At cubic order, substituting a second-order auxiliary correction into the quadratic action would pair it with the linear auxiliary Euler row, which vanishes here. These statements apply to the Taylor coefficients with a finite spatial cutoff. The global homogeneous lapse equation is retained.

The cubic restriction can consequently be computed with the homogeneous lapse and zero shift, with the æther equal to the slice normal and the mediators zero. Its acceleration and twist vanish. The expansion is \(3\dot a/N\) because \(\det e^{2Q}=1\), and the æther shear coefficient is zero. The metric kinetic expression is then
\[
\operatorname{tr}K^2-(1+c_2)(\operatorname{tr}K)^2
=-9(2/3+c_2)\dot a^2/N^2+
  \operatorname{tr}\!\left(\left[\tfrac1{2N}e^{-2Q}\partial_t e^{2Q}\right]^2\right).
\]
The second term has no pure tensor cubic. Its would-be cubic trace pairs \(\dot Q\) with a commutator of \(Q\) and \(\dot Q\) and vanishes by cyclicity. This derives the retained cubic term in the finite model. A general finite-amplitude tensor profile can source the remaining dynamical sectors. [Aligned æther homogeneous dynamics](https://arxiv.org/abs/1011.6466) · [Einstein tensor cubic in exponential metric coordinates](https://arxiv.org/abs/astro-ph/0210603)

Write \(V_j=-\frac12 M_P^2\int [R(e^{2Q})]_j\,d^3x\) for the degree-\(j\) spatial curvature terms. In particular \(V_2=\frac12 M_P^2\int|\nabla Q|^2\,d^3x\). The momenta \(p_a\) and \(\Pi\) are conjugate to \(a\) and the tensor amplitudes in this chart. Multiplying the integrated lapse constraint by \(e^{3a}\), its restriction through cubic order is
\[
-bp_a^2+T_2+V_2+4aV_2+V_3,\qquad
 b=\frac{1}{18 M_P^2V_0(2/3+c_2)},\qquad
 T_2=\frac1{2M_P^2}\int\operatorname{tr}(\Pi^2)\,d^3x.
\]
The positive root of the tensor energy generates the expanding clock branch \(p_a<0\). Classically, the first correction to this generator at positive quadratic energy \(H_2\) is \((4aV_2+V_3)/(2\sqrt b\sqrt{H_2})\) on the retained slice.

## A noncollinear triad

Let \(A,B>0\), and use momenta \(p=(A,0,0)\), \(q=(0,B,0)\), and \(r=-p-q\). Choose the three real polarization matrices
\[
 E_p=\operatorname{diag}(0,1,-1),\quad
 E_q=\operatorname{diag}(1,0,-1),\quad
 E_r=(-B,A,0)^{\otimes2}-(A^2+B^2)e_z^{\otimes2}.
\]
Each has vanishing trace and annihilates its own wave vector. For \(g_Q=e^{2Q}\), the integral of its scalar curvature equals the integral of \(g_Q^{ij}\Gamma^k_{i\ell}\Gamma^\ell_{jk}\) up to a spatial boundary term, using \(\det g_Q=1\). Write
\[
 C(U)^k_{ij}=\partial_i U_{kj}+\partial_j U_{ki}-\partial_k U_{ij}.
\]
The successive connection terms are \(\Gamma_1=C(Q)\) and \(\Gamma_2=C(Q^2)-2Q C(Q)\), with \(Q\) multiplying the upper index. The cubic coefficient thus comes from \(2\delta^{ij}\Gamma_{1,i\ell}^k\Gamma_{2,jk}^\ell-2Q^{ij}\Gamma_{1,i\ell}^k\Gamma_{1,jk}^\ell\), with indices raised by the flat metric.

For complex Fourier amplitudes in these polarizations, the coefficient of the product of the three amplitudes in \(\int R_3/V_0\) is
\[
K(A,B)=8(A^4+B^4)+20A^2B^2.
\]
Each term has degree four in \(A,B\) because there are two spatial derivatives and \(E_r\) is quadratic. Independent axis reflections and exchange of the first two axes leave only the two monomials displayed. The replay sums the six ordered contractions. Values \(K(1,1)=36\) and \(K(1,2)=216\) determine both coefficients. For amplitudes of real cosine modes the product coefficient is \(K(A,B)/4\), from the two opposite triads and three factors of \(1/2\).

## Matrix element of the clock generator

Use the free tensor oscillator basis at \(a=0\), unit polarization norm \(\operatorname{tr}(E^2)=1\), and normal ordering in that Fock basis. Include the relevant nonzero modes in a finite spatial Fourier cutoff. Compress the normal-ordered Hamiltonian to a finite occupation space containing the compared states, retaining the occupied baseline pair so the unperturbed energy stays positive there. The matrix-element calculation can be made fiberwise in the common homogeneous shape momentum. Shape-dependent cubic terms have spatial momentum zero at the shape leg. Their nonzero wave labels can only form an opposite pair, so they have zero matrix element in the transition below. The term \(4aV_2\) has the same opposite-pair support. Cubics involving the scalar, æther or mediator modes cannot make the three specified tensor occupation changes at this order.

For the code at period \(4\pi\), pick the first two gap wave numbers \(A=106704/2\) and \(B=426496/2\) along distinct axes, with the polarizations above. Keep the baseline and third code modes as spectators in the compared vectors. The normal-ordered term
\[
 a^\dagger_{p+q}a_p a_q
\]
has coefficient
\[
-\frac{K(A,B)}
 {16M_P\sqrt{V_0}(A^2+B^2)\sqrt{|p||q||p+q|}}
\]
in \(V_3\). This follows by dividing the three displayed polarizations by \(\sqrt2,\sqrt2,\sqrt2(A^2+B^2)\), and using the Fourier configuration normalization \((M_P\sqrt{2V_0|k|})^{-1}(a_k+a^\dagger_{-k})\). The matrix element from one quantum at each of \(p,-p,q,-q\) to one quantum at each of \(-p,-q,p+q\) has this coefficient. Both states have total momentum zero, so projecting onto the kernel of the spatial translation charges preserves the entry.

For a positive quadratic Hamiltonian and a cubic perturbation \(H_3\) in this cutoff, differentiating the square-root clock generator gives the corresponding matrix element
\[
\frac{(H_3)_{fi}}{\sqrt b\,(\sqrt{E_f}+\sqrt{E_i})}.
\]
The formula follows by differentiating the square to get the Sylvester equation. For a common smooth shape packet, averaging against its momentum probability density preserves the sign, since the denominator is positive at every shape momentum. The nonzero entry excludes invariance of the specified bare code projector at cubic order. Since \(|p+q|<|p|+|q|\), this transition is detuned. The calculation gives the fixed-chart perturbative matrix element. A nonlinear change of canonical variables can change the bare code, and the construction of a dressed code remains open.

## Replay

The standard-library replay checks the six Fourier contractions with exact rational arithmetic, polarization transversality, the Hamiltonian sign, and zero momentum and detuning for the code transition.

~~~sh
python3 -B ch39-cubic-tt-clock.py
~~~
