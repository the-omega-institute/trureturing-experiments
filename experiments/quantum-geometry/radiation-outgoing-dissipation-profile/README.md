# The outgoing scaled-occupation profile of radiation dissipation

Consider the fixed linear curvature oscillator of the one-standing-mode marked ADM radiation quartic with its positive free oscillator and pure Wick quartic at nonzero real coupling. The analytic time reparameterization of the complex-shift construction yields a Hamiltonian \(A(t)\) with \(A'(t)\ge c(1+{\cal N})^2\) near the first threshold. Use a compact interval strictly in its first postcritical regime. All its characteristic unit roots are simple there. The following result identifies the full scaled occupation and angular profile of the positive complex-shift dissipation measure for each fixed finite Hermite source. [Complex-shift weak uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Fixed-source dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2478) · [Angular localization](https://github.com/the-omega-institute/trureturing-experiments/issues/2481) [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2484)

Writing \(\delta>0\) for the lower imaginary time shift and \(k\) for the parity occupation index, the dissipation measure is concentrated at the outgoing real characteristic. Its scaled radial variable \(x=\delta k\) has an exponential profile with no mass at \(x=0\) or \(x=\infty\). The profile is uniquely determined by the time dissipation measure. Its nonzero mass in the actual model remains an open question.

## Forms and shifted solutions

Work in one parity sector \(n=2k+\varepsilon\), \(k\ge0\), \(\varepsilon=0,1\). Put \(W=1+{\cal N}\), with entries \(w_k=2k+\varepsilon+1\). On a real compact interval strictly within the analytic drift neighborhood, \(B(t)=W^{-1}A(t)W^{-1}\) is bounded and norm-holomorphic in complex time. There are uniform bounds
\[
 c\,1\le B'(t)\le C\,1,\qquad
 -\operatorname{Im}B(t-i\delta)=\delta B'(t)+O(\delta^3)\ge c_1\delta\,1 .
\]
These follow from the positive elliptic drift and Schwarz adjoint symmetry in the preceding results. In the notation here \(c,C,c_1\) are strictly positive constants. Fix a real source time \(s\) in this neighborhood and a finite Hermite input \(\psi\) in the parity sector. Let \(u_\delta(t)=U_\delta(t,s)\psi\) be the unique forward contractive variational solution of \(i\partial_t u_\delta=A(t-i\delta)u_\delta\). With \({\cal V}=D(W)\) and its dual scale \({\cal V}^*\), it belongs to \(L^2({\cal V})\), with derivative in \(L^2({\cal V}^*)\), and is strongly continuous in the central Hilbert space. On every fixed compact forward time segment it obeys
\[
 \|u_\delta(t)\|^2+
  2\int_s^t\langle Wu_\delta(r),-\operatorname{Im}B(r-i\delta)Wu_\delta(r)\rangle dr
   =\|\psi\|^2 .
\]
Use inner products antilinear in the first argument. In particular
\[
 v_\delta(t)=\sqrt\delta\,W u_\delta(t)
\]
is bounded in \(L^2_t(\ell^2)\). The fixed-source theorem gives \(u_\delta\to u=V(t,s)\psi\) strongly in \(L^2_t(\ell^2)\) and the measures \(2\langle v_\delta,B'(t)v_\delta\rangle dt\) converge on compact interiors to the positive time dissipation measure \(\mu\). We restrict to compact time supports in \((s,T)\) strictly within the simple-root postcritical regime. This avoids asserting any limiting mass at an outer terminal endpoint.

The angular localization estimate \(B(t)v_\delta\to0\) in \(L^2_t\) can be recalled directly. For the lower common-shift propagator acting on the fixed finite input, the holomorphic derivative has the identity
\[
 \partial_z U(t+z,s+z)\psi
 =-iA(t+z)U(t+z,s+z)\psi
                  +iU(t+z,s+z)A(s+z)\psi .
\]
The finite projected identity passes to the limit in the dual scale at interior complex points, by the bounded analytic limit and the finite source action. Its left side is a Hilbert-space derivative, so the actual terminal action on the right is a Hilbert-space vector. On almost every target the analytic function has a strong nontangential boundary limit for the fixed source. This uses the Hilbert-valued boundary argument followed by the same fixed-source approximation as for vertical limits: approximate the source by countably many good sources, and use the uniform source norm continuity on finite inputs for all neighboring common lower shifts. Density extends that continuity to every fixed input, with contraction bounds independent of the shifted parameter. Cauchy's formula on a circle of radius \(\delta/2\) about \(-i\delta\) now gives \(\delta\partial_z U\psi\to0\) at almost every target, since the whole circle approaches the same strong nontangential boundary value. The uniform Cauchy bound and dominated convergence give the limit in \(L^2_t\). The finite source action has bounded norm. Hence
\[
 \delta A(t-i\delta)u_\delta(t)\longrightarrow0
                                    \quad\text{in }L^2_t(\ell^2).
\]

For \(R_\delta=\lfloor\delta^{-1/2}\rfloor\), the part of \(v_\delta\) on \(k\le R_\delta+4\) tends to zero in \(L^2_t\). Split first at a fixed radius: the fixed part vanishes by its \(\sqrt\delta\) factor, while on the rest up to \(R_\delta+4\) the factor \(\sqrt\delta\, w_k\) is uniformly bounded. Strong \(L^2_t\) convergence of \(u_\delta\) to the fixed Hilbert trajectory and the latter's vanishing fixed-radius tails give the claim. On output indices \(k>R_\delta\), use \(B(t-i\delta)v_\delta=\sqrt\delta\,W^{-1}A(t-i\delta)u_\delta\), where \(\sqrt\delta\,w_k^{-1}\le C\delta\). On the lower output indices use fixed bandwidth of \(B\) and the vanishing lower input norm. This proves \(B(t-i\delta)v_\delta\to0\). The operator difference \(B(t)-B(t-i\delta)\) is \(O(\delta)\), giving \(B(t)v_\delta\to0\).

## Positive joint occupation-angle measures

Write the principal parity recurrence coefficients of the *reparameterized* \(A(t)\) as
\[
 A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1),\quad |l|\le m,\qquad
 b(t,\theta)=\tfrac14\sum_l\alpha_l(t)e^{il\theta}.
\]
All coefficient expansions and differentiated bounds hold uniformly on the compact time interval. The factor \(1/4\) comes from \(w_k\sim2k\), so \(B(t)\) has limiting Laurent symbol \(b\). Matrix symmetry makes \(b\) real. The time derivative \(B'(t)\) has limiting symbol \(b_t=\partial_t b\). Moreover \(b_t\ge c>0\) at every angle: test \(B'(t)\ge c1\) on normalized plane waves cut off to arbitrarily long blocks arbitrarily far out in occupation. The fixed finite shifts contribute their Laurent values in the block interior while the endpoint fraction tends to zero. On the strictly postcritical interval \(b\) has exactly two simple real angular zeros \(\theta_o(t),\theta_i(t)\), with \(b_\theta(t,\theta_o)>0>b_\theta(t,\theta_i)\). These signs define outgoing and incoming orientation, since the upper-edge probability flux of a unit-root wave has sign minus the principal angular derivative.

We construct positive measures on the compactified radial coordinate \(x\in[0,\infty]\), the angular circle, and time. Extend \(v_\delta\) by zero to integer \(k\), and choose integer block lengths \(M_\delta\to\infty\) with \(\delta M_\delta\to0\). For every integer \(j\) put
\[
 v_\delta^{(j)}(t,k)=M_\delta^{-1/2}
                  \mathbf1_{j\le k<j+M_\delta}v_\delta(t,k).
\]
The sum of their squared norms equals the full squared norm exactly, since each lattice point belongs to exactly \(M_\delta\) such blocks. Assign their Fourier densities
\[
 |\widehat v_\delta^{(j)}(t,\theta)|^2\,dt\,\frac{d\theta}{2\pi},
 \qquad
 \widehat v(t,\theta)=\sum_k v(t,k)e^{-ik\theta}
\]
to radial coordinate \(\max(0,\delta j)\). Their sum defines a positive measure \(\Lambda_\delta\) of uniformly bounded total mass. Any sequence of shifts tending to zero has a weakly convergent measure subsequence on the compactified radial and angular variables and on a compact time interval. All assertions below about its limit \(\Lambda\) are local in time, tested with compactly supported time functions.

For a continuous scalar function \(a(t,x)\) on this compactification and fixed integer shift \(l\), the measure test \(a(t,x)e^{il\theta}\) agrees asymptotically with the quadratic lattice pairing
\[
 \int\sum_{k\ge0}a(t,\delta k)\overline{v_\delta(t,k)}
                                  v_\delta(t,k+l)\,dt .
\]
Indeed Fourier integration of a windowed density pairs overlapping indices. Their window overlap contributes the fraction \(1-|l|/M_\delta\) for large \(M_\delta\). The centers assigned to either overlapped index are within \(\delta M_\delta\) of \(\delta k\), also when clamped at zero. Uniform continuity of \(a\) on the compactification controls the weight error. Cauchy-Schwarz bounds the total error by the uniform squared \(L^2_t\) norm of \(v_\delta\) times a quantity tending to zero. This proves the finite-shift measure testing rule and supplies positivity without a regularity assumption on \(v_\delta\).

All compact low occupation projections of \(v_\delta\) tend strongly to zero in time. The finite-band difference of \(B\) from its limiting constant-in-\(k\) Laurent coefficients is \(O(1/k)\) at large \(k\), uniformly in time. Its action on \(v_\delta\) therefore tends to zero in \(L^2_t\), by splitting at a fixed occupation radius and then increasing that radius. Leakage of the full Laurent matrix into negative indices is supported at the first finitely many occupations, and also vanishes. The same observations apply to \(B'\). Thus \(Bv_\delta\to0\) implies
\(\int |b(t,\theta)|^2\,d\Lambda=0\) on the interior region by the finite-shift test rule and the squared Laurent symbol. Consequently \(\Lambda\) is supported on the two zero rays there. Also the time dissipation identity is
\[
 \int \eta(t)\,d\mu(t)=2\int \eta(t)b_t(t,\theta)\,d\Lambda(t,x,\theta)
\]
for every compactly supported smooth time test \(\eta\).

## A scaled radial commutator identity

Let \(f_t(\theta)\) be a real finite Laurent angular polynomial with smooth time coefficients, represented by the finite-band Hermitian multiplier \(F(t)=f_t(S)\), compressed to the available parity half-line. The shift is \((S u)_k=u_{k+1}\), so its full Fourier symbol in our convention is \(e^{i\theta}\). Choose a smooth bounded real radial function \(\chi\) on \([0,\infty)\) with \(\chi(0)=0\), and bounded derivatives. We use functions either compactly supported or with a constant limit at infinity, with their derivatives vanishing there. The ratio \(\chi(x)/x\) extends continuously to \(x=0\) with value \(\chi'(0)\), and tends to zero at infinity. Put
\[
 L_\delta(t)=\tfrac12\big(\chi(\delta k)F(t)+F(t)\chi(\delta k)\big).
\]
This bounded self-adjoint operator is uniformly bounded on \({\cal V}\). Indeed the radial multiplier is bounded and the finite angular shifts have uniformly bounded weight ratios \(w_{k+l}/w_k\). Its time derivative obeys the same bounds. Both \(L_\delta\) and its time derivative converge strongly to zero on fixed Hilbert vectors, since \(\chi(0)=0\).

For the variational solution the following scalar product identity holds in integrated form:
\[
 \begin{split}
 \partial_t\langle u_\delta,L_\delta u_\delta\rangle
   ={}&\langle u_\delta,\dot L_\delta u_\delta\rangle
      +i\langle u_\delta,[\operatorname{Re}A(t-i\delta),L_\delta]u_\delta\rangle\\
     &+\langle u_\delta,
          \{\operatorname{Im}A(t-i\delta),L_\delta\}u_\delta\rangle .
 \end{split}
\]
Here braces denote the anticommutator, and all generator pairings use the \({\cal V},{\cal V}^*\) form duality. One obtains the identity by the finite-coordinate product rule and passage of finite projections in \(L^2{\cal V}\) and \(L^2{\cal V}^*\). In more detail, replace \(u_\delta,u_\delta'\) by their finite projections and use the finite bounded operator pairing with \(L_\delta(t)\). The finite projection of \(L_\delta\) converges strongly on \({\cal V}\) and its dual, with uniform bounds. Thus each integrated term passes by Cauchy-Schwarz. With \(u_\delta'=-i(\operatorname{Re}A+i\operatorname{Im}A)u_\delta\), the imaginary part contributes the anticommutator with the sign displayed. This proves the identity for compactly supported time tests.

The real form \(\operatorname{Re}A(t-i\delta)\) differs from \(A(t)\) by \(O(\delta^2)\) between the scale spaces, and \(\operatorname{Im}A(t-i\delta)=-\delta A'(t)+O(\delta^3)\) there. The corresponding errors in the integrated product identity are \(O(\delta)\) and \(O(\delta^2)\), respectively, since \(\delta\int\|Wu_\delta\|^2\) is bounded and \(L_\delta\) has uniform scale bounds. The expectation of \(L_\delta\) on \(u_\delta\) and that of \(\dot L_\delta\) both tend to zero in \(L^1_t\), by strong \(L^2_t\) convergence to the fixed trajectory and direct strong convergence of these bounded operators on fixed vectors. Thus after integration by parts against compactly supported smooth time tests those terms disappear.

We compute the normalized remaining form symbols. For the real commutator write
\[
 D_\delta=\delta^{-1}W^{-1}i[A(t),L_\delta(t)]W^{-1}.
\]
It has fixed finite bandwidth and uniformly bounded entries. Indeed \([A,\chi(\delta k)]\) has entries bounded by \(C\delta(k+1)^2\) because the cutoff has bounded derivative and the hopping range is fixed. The commutator \([A,F]\) has entries \(O(k+1)\) by cancellation of the commuting principal Laurent matrices. In the radial-angular product it is multiplied by \(\chi(\delta k)=O(\delta(k+1))\), also after any fixed shift. This proves the claimed bound, including the finite initial block.

For clarity the principal coefficients at high \(k\) can be computed by the finite-shift product rule. The commutator \(i[A,\chi(\delta k)]\) uses
\(\chi(\delta(k+l))-\chi(\delta k)=\delta l\chi'(x)+O(\delta^2)\)
with \(x=\delta k\). Its leading angular symbol is
\(\delta k^2(\partial_\theta\sum_l\alpha_l e^{il\theta})\chi'(x)\).
The commutator \(i[A,F]\) uses the difference \(k^2-(k+l)^2=-2kl+O(1)\) in the principal rows. Its leading angular symbol is \(-2k(\sum_l\alpha_l e^{il\theta})\partial_\theta f\). Terms from the subprincipal coefficient, bounded remainders, and neighboring weights in the symmetrized radial product have one less power of \(k\) or one more power of \(\delta\). With the radial factor \(\chi=O(\delta k)\) these give errors \(O(1/k+\delta)\) after division by \(\delta w_k w_{k+l}\) at high \(k\). Equivalently expand each fixed matrix product explicitly, using \(w_k=2k+O(1)\), \((k+l)^2=k^2+2kl+O(1)\), and the uniformly bounded cutoff derivatives. In the high-index limit the normalized finite-shift symbol is therefore
\[
 d(t,x,\theta)=b_\theta(t,\theta)\chi'(x) f_t(\theta)
              -2b(t,\theta)\frac{\chi(x)}{x}\,
                        \partial_\theta f_t(\theta).
\]
The bounds and the continuous ratio at zero ensure this test extends to the whole compactified radial interval. The fixed low-index coefficient differences do not affect the limit because the corresponding part of \(v_\delta\) tends to zero. This argument applies also to a radial cutoff constant at large \(x\).

The corresponding normalized damping form is
\[
 -W^{-1}\{A'(t),L_\delta\}W^{-1}.
\]
Its high-index symbol tends to \(-2 b_t(t,\theta)\chi(x)f_t(\theta)\), because \(W^{-1}A'W^{-1}\) has limiting Laurent symbol \(b_t\), and a finite shift's adjacent \(W\) ratios differ from one by \(O(1/k)\). Cutoff variations under finite shifts are \(O(\delta)\). The normalized form is uniformly bounded and its errors at fixed low rows again vanish against \(v_\delta\).

Passing to the joint measure in the integrated product identity, using \(v_\delta=\sqrt\delta W u_\delta\), therefore yields
\[
 \int\eta(t)\left(
     b_\theta\chi' f_t
       -2 b\,\frac{\chi}{x}\partial_\theta f_t
       -2 b_t\chi f_t\right)d\Lambda=0
\]
for every compactly supported smooth time test \(\eta\). Root support makes the angular-derivative term vanish, including at \(x=0\) because \(\chi/x\) is continuous and bounded. We obtain the exact radial identity
\[
 \boxed{\ \int\eta(t) f_t(\theta)
                    \big(b_\theta(t,\theta)\chi'(x)
                              -2b_t(t,\theta)\chi(x)\big)d\Lambda=0.\ }
\]

## Orientation and absence of endpoint scale mass

The two roots are separated uniformly on a compact strictly postcritical interval, so real finite Laurent filters can isolate either root. For example
\[
 f_o(t,\theta)=
 \frac{1-\cos(\theta-\theta_i(t))}
      {1-\cos(\theta_o(t)-\theta_i(t))},
 \qquad f_i=1-f_o
\]
have values one on the selected root and zero on the other, with smooth bounded time coefficients on this interval. Their values away from the roots are immaterial to the limiting measure.

Take \(f_i\), a nonnegative smooth time test \(\eta\), and \(\chi(x)=x/(1+x)\). The expression \(b_\theta(t,\theta_i)\chi'(x)-2b_t(t,\theta_i)\chi(x)\) is strictly negative at every point of \([0,\infty]\). At zero the derivative term is strictly negative, at positive finite \(x\) both terms have the negative sign, and at infinity the damping term is strictly negative. The radial identity and positivity of the measure force zero mass on the incoming root on the entire compactified radial interval.

For the remaining outgoing mass, first take a radial cutoff \(\chi_R\) that is zero below \(R\), one above \(2R\), and increasing with derivative bounded by \(C/R\). It has \(\chi_R(0)=0\), derivative zero at infinity and value one there. Taking \(f=1\) and applying the radial identity gives
\[
 \int\eta\,b_t\chi_R\,d\Lambda
    \le (C/R)\int\eta\,d\Lambda .
\]
Here \(b_\theta\) is uniformly bounded and \(b_t\) is strictly positive. For each nonnegative compactly supported time test this controls the outgoing tail beyond \(2R\) by \(C/R\) times its total time-weighted mass. Letting \(R\to\infty\) excludes mass at \(x=\infty\).

To exclude an atom at \(x=0\), choose smooth radial functions \(\chi_h\) supported in \([0,h]\), with \(\chi_h(0)=0,\chi_h'(0)=1\), supremum \(O(h)\) and uniformly bounded derivatives of order one. Each fixed \(h>0\) has the regularity required for the preceding expansion. Apply the limiting radial identity for this fixed test and then let \(h\downarrow0\). By dominated convergence the non-atomic finite positive \(x\) contributions from \(\chi_h'\) vanish, while the damping term vanishes uniformly. The remaining equation is
\[
 \int \eta(t)b_\theta(t,\theta_o(t))\,d\Lambda(t,\{0\},\theta_o(t))=0 .
\]
The angular derivative is bounded away from zero on compact strictly postcritical intervals, so there is no atom at zero there.

The conclusions above use only tests compactly supported in the strictly postcritical time interval, so temporal atoms within this interval are permitted by the argument. If the source is precritical, the known incoming unitary endpoint and strong diagonal continuity imply zero time dissipation before and at the first threshold: the exact real finite composition through the incoming unitary endpoint passes to the fixed weak limit. Thus its norm tends to the full initial norm from the postcritical side of that endpoint. The present radial orientation theorem requires simple roots and is stated strictly on the postcritical interior.

## Exact outgoing radial law

The remaining positive measure is on the outgoing root and \(0<x<\infty\). Write \(m(dt)\) for its time marginal and disintegrate it as \(m(dt)\nu_t(dx)\), with \(\nu_t\) probability measures on the open radial half-line for \(m\)-almost every time. The root value is understood to be \(\theta_o(t)\). On compact time intervals standard disintegration for finite measures on these metric spaces applies. The radial identity with compactly supported tests in \(x>0\), and the countable dense set of such scalar tests, gives for \(m\)-almost every \(t\)
\[
 b_\theta(t,\theta_o(t))\int\chi'(x)d\nu_t(x)
           -2b_t(t,\theta_o(t))\int\chi(x)d\nu_t(x)=0 .
\]
Equivalently \(\partial_x\nu_t=-\kappa(t)\nu_t\) in distributions, where
\[
 \kappa(t)=\frac{2b_t(t,\theta_o(t))}
                    {b_\theta(t,\theta_o(t))}>0.
\]
Multiplying by \(e^{\kappa(t)x}\) gives a distribution with zero derivative on the connected open half-line. Such a distribution is a constant multiple of Lebesgue measure. Since \(\nu_t\) is a probability, it follows that
\[
 \nu_t(dx)=\kappa(t)e^{-\kappa(t)x}\,dx .
\]
The time dissipation identity gives \(\mu(dt)=2b_t(t,\theta_o(t))m(dt)\). Substituting this normalization yields the full outgoing profile
\[
 \boxed{\quad
 d\Lambda(t,x,\theta)
   =\frac{d\mu(t)}{b_\theta(t,\theta_o(t))}
          e^{-\kappa(t)x}\,dx\,\delta_{\theta_o(t)}(d\theta),
       \qquad 0<x<\infty .
 \quad}
\]
This identification is unique in terms of the already unique positive time dissipation measure. Hence the joint measures of the scaled shifted occupations have the same limit along every subsequence on compact strictly postcritical interiors. There is no incoming angular contribution and no mass at either compactified radial endpoint. The exponential rate is set by the drift derivative and the characteristic transport derivative of the actual reparameterized quartic. In the full two-parity oscillator one may apply the argument to the two parity components and add their positive measures, with the same principal angular and radial symbols.

The result describes dissipation in the analytic lower-shift dynamics of the actual radiation Hamiltonian and identifies its outgoing direction and scaled radial distribution. The proof does not establish whether \(\mu\) is nonzero, equality of the real limiting pointwise norm with its monotone representative at every time, or composition at exceptional middle times.

## Replay

    python3 -B ch39-radiation-outgoing-dissipation-profile.py

The replay uses mpmath, NumPy, and the preceding pinned dynamic-boundary-distribution replay in the sibling experiment directory. Its optional argument selects the same pinned source. The diagnostic uses the actual Wick coefficients at \(N_{\rm wave}=1\), normalized quartic factor \(1/2\), original conformal reading \(0.3317\), and discounted clock with drift constant \(600\). It resolves both real unit-root angles, evaluates the exact finite-shift commutator row from the oscillator matrix entries, and compares it with the normalized principal symbol at both roots and an off-root angle. Both parity sectors are checked at \(k=100,1000,10000\), with \(\delta=1/k\) and \(\chi(x)=x/(1+x)\). The maximum row-symbol errors decrease from approximately \(0.12375\) and \(0.23365\) to \(0.001248\) and \(0.002371\), respectively. The outgoing rate is approximately \(3.566674\), and the exponential profile satisfies the radial integral identity and the unit time-dissipation normalization. The incoming integrand has the asserted negative sign in the diagnostic. These are finite coefficient and integral checks, with the continuum profile and no-incoming result established by the proof above.
