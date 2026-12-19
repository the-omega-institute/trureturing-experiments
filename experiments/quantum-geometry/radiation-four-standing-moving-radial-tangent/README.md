# Radial cutoffs in the large-amplitude four-standing quantum limit

When an exact coherent-state packet follows a four-standing critical ray to large amplitude, the radial cutoff survives in the limiting propagator through a single scalar. For a center \(a z_*\) and radial cutoff \(R(a)\), that scalar is the limit of \(\chi(a|z_*|/R(a))\). This determines when a cutoff family gives the same limit as the completed exact symbol. The result allows growing metaplectic squeezes that keep the active shape direction bounded.

## Completed operator and moving input

Use the fixed raw canonical coordinates \(z=(q,p)\in\mathbb R^8\) and the unit oscillator coherent-state transform \(\mathcal C\). Let \(I\) be the compact time interval for the exact-symbol crossing. Let \(F_t\) be any positive completion agreeing with the exact energy on a fixed open high-radius cone around the oriented ray \(z_*\). Require the uniform exponential upper bound \(F_t(z)\le C e^{B|z|}\) and relative time comparison \(|F_t-F_s|\le C|t-s|F_s\) on \(I\). The exact trace asymptotic in that cone is \(F_t(z)e^{-\ell(z)}\to c(t)>0\), uniformly on smaller closed cones and on \(I\). Here \(\ell(z)=-u_z(\theta_*)\) is the fixed linear shape functional from the ray minimum and \(\nu_*=\ell(z_*)>0\). The cone asymptotic and crossing sources are pinned to SHA-256 \({\tt 08dab437aaf6afea0df71f8dd438334c393edcb860c4c7d694312aefaea6af5a}\) and \( {\tt aeec3a750a632308071677318dad1043591c9f721f11a699814bdb6686763f37}\), respectively. [Exponential tangent](https://github.com/the-omega-institute/trureturing-experiments/pull/2774) · [Completed coherent-state crossing](https://github.com/the-omega-institute/trureturing-experiments/pull/2769)

Let \(\chi\) be a smooth nonincreasing function on \([0,\infty)\) with values in \([0,1]\), equal to one on \([0,1]\) and zero on \([2,\infty)\). Use the same positive cutoff prescription as for fixed-data convergence:
\[
 F_{t,R}(z)=1+\chi(|z|/R)\big(F_t(z)-1\big).
\]
Here \(R\in(0,\infty]\), and \(F_{t,\infty}=F_t\). Write \(A_{t,R}\) for its self-adjoint anti-Wick operator and \(U_R(t,s)\) for its propagator. Let \(W(d)\) be Weyl translation by \(d\). For each \(a\), let \(M_a\) be a metaplectic operator of a real symplectic matrix \(S_a\) with
\[
 \|S_a\|\le C a^\beta,\qquad 0\le\beta<\tfrac12,\qquad
 S_a^{\mathsf T}\ell\longrightarrow \ell_\infty .
 \tag{1}
\]
The linear functional is written as its Euclidean column vector in (1). The metaplectic covariance convention is \(M_a^* l^w M_a=(l\circ S_a)^w\) for real linear symbols \(l\). Define \(\epsilon_a=e^{-a\nu_*}\), \(J_a=W(a z_*)M_a\), and
\[
             A_a(t)=\epsilon_a J_a^* A_{t,R(a)} J_a .
\]
When \(\chi(a|z_*|/R(a))\to\lambda\in[0,1]\), the limit of these generators is
\[
              A_\infty(t)=\lambda\,c(t)\,
                   e^{\|\ell\|^2/4}\,e^{\,\ell_\infty^w}.              \tag{2}
\]
For \(\lambda=0\) the limiting generator is the zero bounded operator. Otherwise the exponential is the positive self-adjoint operator given by spectral calculus. The frozen limits hold in strong resolvent sense. The propagators of \(A_a(t)\) converge strongly and uniformly in the source and target in \(I\), including their adjoints, to
\[
 \exp\!\left(-i\,\lambda e^{\|\ell\|^2/4}
                         \left(\int_s^t c(v)\,dv\right)e^{\,\ell_\infty^w}\right).
 \tag{3}
\]

For an interior reading \(t_*\), the same limit in the original clock on \(\epsilon_a\)-length intervals takes the form
\[
 J_a^* U_{R(a)}(t_*+\epsilon_a\tau,t_*)J_a
   \ \longrightarrow\
 \exp\!\left(-i\tau\,\lambda c(t_*)e^{\|\ell\|^2/4}e^{\,\ell_\infty^w}\right).
 \tag{4}
\]
The convergence in (4) is strong and uniform for \(\tau\) in compact intervals, also for the adjoints.

When \(R(a)/a\to r\), the multiplier is \(\lambda=\chi(|z_*|/r)\), with value one at \(r=\infty\) and zero at \(r=0\). In particular \(r\ge |z_*|\) gives the full uncut limit, and \(r\le |z_*|/2\) gives the identity propagator. A subsequence with cutoff multiplier converging to an intermediate value yields that intermediate phase in (4). Different subsequential multipliers give distinct limiting propagator families because \(c(t_*)>0\) and \(e^{\ell_\infty^w}\) is a nonzero positive operator. It follows that convergence of the multiplier is necessary and sufficient for joint strong convergence in the short-interval statement at fixed \(S_a^{\mathsf T}\ell\to\ell_\infty\).

## Controlling the squeezed packets

Weyl covariance first translates the normalized cutoff symbol to
\[
     G_{a,t}(w)=\epsilon_a F_{t,R(a)}(a z_*+w).
\]
Its common bound \(C e^{B_1|w|}\), uniform in \(R(a)\), follows by splitting at \(|w|=\eta a\) for small fixed \(\eta>0\). In the inner region the cone asymptotic gives \(F_t(a z_*+w)\le C e^{a\nu_*+\ell(w)}\). The additive constant from the cutoff contributes at most \(\epsilon_a\). On the complementary region \(a\le |w|/\eta\), the original global upper bound controls both terms of the cutoff symbol.

Fix \(\gamma\) with \(2\beta<\gamma<1\). On \(|w|\le a^\gamma\) the directions stay in a smaller fixed cone for all large \(a\). There
\[
 |G_{a,t}(w)-\lambda c(t)e^{\ell(w)}|
                   \le o(1)e^{\ell(w)}+\epsilon_a
 \tag{5}
\]
uniformly in \(w,t\). To verify uniformity of the cutoff factor, when \(R(a)\) is comparable to \(a\) its argument varies by at most \(a^\gamma/R(a)=o(1)\). When \(R(a)/a\) is sufficiently small or large, both arguments are in the same constant portion of \(\chi\). This covers arbitrary cutoff sequences with a convergent multiplier.

For a fixed finite Hermite vector \(\phi\), the norm \(\| e^\ell\mathcal C M_a\phi\|_2\) stays bounded. Its square is the expectation of \(\operatorname{AW}(e^{2\ell})\) on \(M_a\phi\). The Gaussian identity from the uncut tangent gives
\(\operatorname{AW}(e^{2\ell})=e^{\|\ell\|^2}e^{2\ell^w}\),
including the positive form domain. Metaplectic covariance turns its expectation into that of \(e^{2(S_a^{\mathsf T}\ell)^w}\) on \(\phi\), which is uniformly finite since \(S_a^{\mathsf T}\ell\) is bounded. One direct bound on a finite Hermite vector uses the coherent Gaussian and the same anti-Wick identity for the bounded family of linear functionals. Thus (5) gives a vanishing normalized symbol error on the inner region without requiring a convergence rate in the cone asymptotic.

For the exterior region one can use the Wigner transform to bound the squeezed coherent readout. The Wigner distribution \(W_\phi(u)\) of a finite Hermite vector obeys \(|W_\phi(u)|\le C_\phi e^{-c_\phi |u|^2}\), since it is a finite polynomial times a Gaussian. The squeezed Wigner distribution is \(W_\phi(S_a^{-1}\cdot)\). The coherent readout is its convolution with the fixed vacuum Wigner Gaussian, using the normalization in which the total coherent measure is the vector's squared norm. Changing phase variables in this convolution by \(S_a\), which has determinant one, gives
\[
 |\mathcal C M_a\phi(w)|^2\le
 C_\phi\int e^{-c_\phi |u|^2-c_1|w-S_a u|^2}\,du
 \le C'_\phi e^{-c_2 |w|^2/(1+\|S_a\|^2)} .
\]
For the final bound use \(|w|\le |w-S_a u|+\|S_a\||u|\) to extract half the decay exponent, then integrate the remaining Gaussian in \(u\). The uniform \(e^{B_1|w|}\) bound for the symbol error is therefore integrable against the squared coherent coefficient. Its integral outside \(|w|\ge a^\gamma\) tends to zero, since \(\gamma>2\beta\) and the negative quadratic exponent dominates the linear growth uniformly there. This proves
\[
 \sup_{t\in I}\|(G_{a,t}-\lambda c(t)e^\ell)\,\mathcal C M_a\phi\|_2
                                             \longrightarrow0.      \tag{6}
\]
At each finite \(a\) the same Gaussian estimate places \(M_a\phi\) in the operator domains in (6).

Apply the adjoint coherent-state transform and undo the squeeze. The reference operator in (6) becomes \(\lambda c(t)e^{\|\ell\|^2/4}e^{(S_a^{\mathsf T}\ell)^w}\). Its image of \(\phi\) converges to the image under (2), by representing each exponential as an anti-Wick linear exponential times its inverse Gaussian coefficient and using dominated convergence on the fixed Hermite coherent coefficient. The Gaussian prefactor in (2) is the one from the original coherent ordering, even for a varying metaplectic squeeze. These arguments prove norm convergence of \(A_a(t)\phi\) to \(A_\infty(t)\phi\) uniformly in \(t\) on the finite Hermite span.

## From the frozen generators to the propagators

Finite Hermite vectors are an operator core for (2). For \(\lambda>0\), rotate \(\ell_\infty\) by a fixed orthogonal symplectic map to the first position coordinate. Its graph weight is then \(1+e^{2\|\ell_\infty\|q_1}\) up to a fixed positive factor. After removing the Hermite Gaussian, polynomial density follows from the fact that an orthogonal function against all monomials has an entire Laplace transform, all derivatives zero at the origin, for the measure with Gaussian graph weight. Fourier uniqueness then makes it zero. If \(\ell_\infty=0\) or \(\lambda=0\), the operator is bounded and ordinary Hilbert density suffices. Convergence on this core proves strong resolvent convergence at each fixed time by the resolvent identity on its dense range at \(i\). The spectral theorem gives convergence of the frozen unitary groups uniformly in their compact duration parameters.

The relative time comparison is uniform in the radial cutoff, the translations, the squeezes and the scalar normalization. At symbol level, the time-independent contribution \(1-\chi\) is nonnegative, so \(|F_{t,R}-F_{s,R}|\le C|t-s|F_{s,R}\). The corresponding polarized form estimate survives the unitary conjugation and multiplication by \(\epsilon_a\). The initial form energies of each fixed finite Hermite vector are uniformly bounded by (6) and convergence of the reference operator. Thus the time mesh estimate for the positive crossing bounds the squared error on that vector by a constant times the mesh, uniformly in \(a\) and in both endpoints. For the limiting family the same estimate holds, or (3) follows directly because its generators are scalar multiples of a fixed operator. On each fixed finite mesh use frozen group convergence at the sampled readings. Uniformity in both endpoints follows from compactness of the duration interval and of the limiting vectors obtained by the finite products, together with unitarity. Refining the mesh then taking density proves (3), and reversing the endpoints proves the adjoint assertion. In the \(\tau\) clock of (4) the relative time constant gains a factor \(\epsilon_a\). Comparison with the frozen step at \(t_*\) has vanishing error on any compact \(\tau\)-interval, by the same estimate. Frozen group convergence and density give (4).

For example rotate to \(\ell=\kappa q_1\), expand the conjugate momentum by \(a^\beta\), and contract the first position by \(a^{-\beta}\), with \(0<\beta<1/2\). This leaves bounded active position offsets and yields \(\ell_\infty=0\), so the limiting evolution in (4) is a scalar phase. A squeeze on a mode orthogonal to this first pair leaves \(\ell_\infty=\ell\) and the full exponential operator remains. The polynomial Cook wells have a different squeeze. Their position spreads by \(h^{-1/4}\) along the ray itself, on which \(\ell\) is nonzero. At \(a\asymp h^{-1}\) the pulled active functional is then unbounded. Their microlocal profiles require an additional estimate. The moving-cutoff effect above already occurs with fixed offsets \(S_a=1\). [Polynomial moving-well widths](https://github.com/the-omega-institute/trureturing-experiments/pull/2680)

## Replay

The standard-library companion checks both source digests, the radial ratio and cutoff plateaus, and the Gaussian ordering factor under a growing squeeze. It also evaluates squeezed Gaussian marginals by quadrature.

~~~sh
python3 ch39-radiation-four-standing-moving-radial-tangent.py \
  --tangent ../radiation-four-standing-exponential-tangent/README.md \
  --crossing ../radiation-four-standing-coherent-crossing/README.md
~~~
