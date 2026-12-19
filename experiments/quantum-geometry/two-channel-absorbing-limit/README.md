# The full weak absorbing limit of the varying reflection phase model

The two-channel moving-phase transport with a varying relative logarithmic shift has exact unitary coordinate-cutoff propagators. Its frozen operators converge in strong resolvent sense to the prescribed self-adjoint reflection conditions. We consider the explicit time-dependent example in which the relative shift equals conformal time. The entire family of propagators converges weakly, uniformly for each matrix element on compact two-time squares. The forward limiting evolution is absorbing at the singular endpoint and retains reflection at the other end. It loses exactly the norm initially supported on characteristics that have reached the singular endpoint. [Two-channel model and single-packet norm loss](https://github.com/the-omega-institute/trureturing-experiments/blob/01944e755e7531725b40b6f4f7b5f6de9b81d4c2/experiments/quantum-geometry/two-channel-reflection-phase/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2458)

## The gauged characteristic equation

Work on \({\cal H}=L^2((0,1),dx;\mathbb C^2)\). The velocities of the two channels are \(v_+=1,v_-=-1\), with directed transport derivative \(D=-i\partial_x\). On the retained interval \((\epsilon,1)\), \(0<\epsilon<1\), take the self-adjoint derivative with reflection phases \(\theta_0,\theta_1\) at the inner and outer endpoints respectively. At the inner endpoint the plus amplitude equals \(e^{i\theta_0}\) times the minus amplitude, and at the outer endpoint the minus amplitude equals \(e^{i\theta_1}\) times the plus amplitude. The absolute velocities are both one, so these are the flux-normalized amplitudes.

As in the preceding model, write the physical state as \(u=U_t b\), where \(U_{t,j}(x)=\exp(iy_j(t)/(2x))\). The frozen generator in physical coordinates is \(H_{\epsilon}(t)=U_t B_\epsilon(\theta_0,\theta_1)U_t^*\), where \(B_\epsilon\) is the retained reflected derivative. Give the omitted interval \((0,\epsilon)\) the zero operator, so every cutoff generator is self-adjoint on the common Hilbert space and its evolution is the identity on the omitted component. For any fixed time, the full sequence of these frozen generators converges in strong resolvent sense to the full-interval reflected operator conjugated by the same \(U_t\), as proved in the source above.

Choose the explicit slopes
\[
 y_+(t)=2t+t^2,\qquad y_-(t)=-2t,\qquad
 \gamma_j(t)=\frac{\dot y_j(t)}{2v_j}.
\]
Thus \(\gamma_+=1+t,\gamma_-=1\) and \(\Gamma(t)=\gamma_+(t)-\gamma_-(t)=t\). These formulas define the model for every real time, including the compact positive-time intervals of the preceding example. With the unitary multiplier \(G_{t,j}=x^{-i\gamma_j(t)}\), put \(b=G_t w\). The exact central equation and reflection conditions become
\[
\begin{aligned}
 \partial_t w_+ +\partial_x w_+ &=i\log(x)\, w_+,\\
 \partial_t w_- -\partial_x w_- &=0,\\
 w_+(t,\epsilon)&=e^{i\theta_0+it\log\epsilon} w_-(t,\epsilon),\\
 w_-(t,1)&=e^{i\theta_1}w_+(t,1).
\end{aligned}
\]
The retained evolution is unitary for each fixed \(\epsilon>0\). It follows the straight characteristics and multiplies their amplitudes by phases of modulus one along each segment and at each reflection. The reflected derivative has the stated self-adjoint domain, and the smooth cutoff gauges straighten its time-dependent boundary conditions as in the preceding transport result. Thus the characteristic propagation is the strong finite-cutoff evolution on domain data and extends by unitarity to the whole retained space.

## Unfolding and the phase accumulated by every reflected path

Put \(L=1-\epsilon\). Unfold the two channels onto the oriented travel-time interval \((0,2L)\). At position \(r\in(0,L)\) take the plus amplitude at \(x=\epsilon+r\). At \(r\in(L,2L)\) take \(e^{-i\theta_1}\) times the minus amplitude at \(x=2-\epsilon-r\). This map is unitary. The far-end reflection at \(r=L\) becomes ordinary continuity, while the singular-end reflection is
\[
 g(t,0)=e^{i(\theta_0+\theta_1)+it\log\epsilon}g(t,2L).
\]
The travel direction is positive with speed one. Along an interior segment the equation is
\[
 \partial_t g+\partial_r g=i\,\widetilde f_\epsilon(r)g,\qquad
 \widetilde f_\epsilon(r)=
 \begin{cases}
 \log(\epsilon+r),&0<r<L,\\
 0,&L<r<2L.
 \end{cases}
\]

Fix times \(t\ge s\), write \(\Delta=t-s\), and let \(r\in(0,2L)\) be an initial point. Its wrapped final point is \(r+\Delta-2Ln\), where
\[
 n=\left\lfloor\frac{r+\Delta}{2L}\right\rfloor .
\]
Values on the finitely many dividing endpoints are immaterial in \(L^2\). If \(n>0\), the successive near-end hit times are
\(\tau_k=s+2Lk-r\), \(1\le k\le n\). Multiplying the near-end reflection phases gives the exact total factor
\[
 \exp\left(
   in(\theta_0+\theta_1)
     +i\log\epsilon\,\big[ns+Ln(n+1)-nr\big]\right).
\]
Each hit contributes with the same sign in the dependence on the initial position. The frequency in \(r\) is therefore \(-n\log\epsilon\) for every positive hit count. For backward time the adjoint of the exact forward propagation gives the reversed phase.

For a fixed reference interval introduce \(\rho=r/L\in(0,2)\) and rescale amplitudes by the square root of the Jacobian to make the coordinate change unitary. Set
\[
 f_\epsilon(\rho)=\mathbf1_{(0,1)}(\rho)\log(\epsilon+L\rho),
 \qquad
 f_0(\rho)=\mathbf1_{(0,1)}(\rho)\log\rho .
\]
Use their periodic extensions of period two for the following path integrals. The accumulated interior potential phase on a path starting at \(\rho\) is
\[
 I_\epsilon(\rho,\Delta)
  = L\int_\rho^{\rho+\Delta/L} f_\epsilon(u\bmod 2)\,du .
\]
Here the speed in the reference coordinate is \(1/L\). We have \(f_\epsilon\to f_0\) in \(L^1(0,2)\), because \(\epsilon+L\rho\ge\rho\) on \(0<\rho<1\) and \(|\log\rho|\) is integrable there. Thus
\[
 I_\epsilon(\rho,\Delta)\longrightarrow
 I_0(\rho,\Delta)=\int_\rho^{\rho+\Delta}f_0(u\bmod 2)\,du
\]
uniformly for \(\rho\in[0,2]\) and \(\Delta\) in any bounded nonnegative interval. To verify uniformity, the integral of the difference of the periodic functions over intervals of bounded length is bounded by a fixed multiple of their \(L^1\) difference over one period. The scalar prefactor \(L\) tends to one. The change in the integration endpoint is uniformly small because \(\Delta/L-\Delta\to0\) uniformly for bounded \(\Delta\), and the integral of the periodic \(L^1\) function \(f_0\) is uniformly absolutely continuous on bounded ranges.

## Uniform weak convergence on the two-time square

First compare all central evolutions in the fixed travel coordinate \(\rho\in(0,2)\). Let \(F,G\in L^2(0,2)\) be an initial vector and a test vector, and extend \(G\) by zero outside \((0,2)\). On a compact time interval \(J\), the differences \(0\le t-s\le |J|\) are bounded. Consequently the possible hit counts \(n\) are bounded by a number depending only on \(J\), for all sufficiently small \(\epsilon\).

The part of the matrix element of the central propagator with hit count \(n\) is
\[
 \begin{split}
 &\exp\!\left(in(\theta_0+\theta_1)
               +i[ns+Ln(n+1)]\log\epsilon\right)\\
 &\hspace{8mm}\cdot \int_0^2
     A_{\epsilon,n}(\rho,\Delta)
                   e^{-inL\rho\log\epsilon}\,d\rho ,
 \qquad
 A_{\epsilon,n}(\rho,\Delta)=
  \overline{G(\rho+\Delta/L-2n)}
             F(\rho)e^{iI_\epsilon(\rho,\Delta)} .
 \end{split}
\]
The zero extension of \(G\) enforces precisely the piece of the initial interval corresponding to the indicated hit count. Different pieces cover the interval up to endpoints of measure zero. The total matrix element is their finite sum.

For each fixed \(n\), these amplitudes converge in \(L^1(0,2)\) to
\[
 A_{0,n}(\rho,\Delta)=
    \overline{G(\rho+\Delta-2n)}
        F(\rho)e^{iI_0(\rho,\Delta)}
\]
uniformly for \(\Delta\in[0,|J|]\). Indeed the zero-extended test translates continuously in \(L^2(\mathbb R)\), with uniform translation continuity as \(\Delta/L-\Delta\to0\). The difference of the integrated phase multipliers tends uniformly to zero by the preceding estimate. Cauchy-Schwarz with the fixed \(F\in L^2\) gives the asserted \(L^1\) convergence. The map \(\Delta\mapsto A_{0,n}(\cdot,\Delta)\) is continuous into \(L^1\) by the same translation and integral bounds, so its image on this compact interval is compact.

The Riemann-Lebesgue lemma is uniform on a compact subset of \(L^1\): for any tolerance cover that subset by finitely many \(L^1\) balls of that radius, apply the lemma to their central functions, and use the bound on a Fourier integral by the \(L^1\) norm for the differences. Hence every term with \(n\ge1\) tends uniformly to zero as \(\epsilon\downarrow0\). Its frequency \(-nL\log\epsilon\) tends in magnitude to infinity, and the time-dependent prefactor outside the integral has modulus one. There are only finitely many such terms for the prescribed compact time square. Their sum also tends uniformly to zero.

For \(n=0\) the prefactor is one and there is no oscillating factor in the integral. The limit is the matrix element of the contraction
\[
 (S(\Delta)F)(r)=
 \begin{cases}
 e^{i\int_{r-\Delta}^r f_0(u)\,du}F(r-\Delta),
                      &0<r<2,\quad r\ge\Delta,\\
 0,&0<r<\Delta ,
 \end{cases}
 \qquad \Delta\ge0.
\]
The non-wrapping formula uses \(f_0\) only inside the original interval. In particular \(S(\Delta)=0\) for \(\Delta\ge2\). The part of the central evolution with no near-end hit converges strongly on vectors, uniformly for bounded \(\Delta\), by continuity of translations of the zero-extended input and uniform convergence of the interior phase integrals. The wrapped parts vanish in the uniform weak sense proved above. The entire central propagator thus converges weakly, uniformly for each matrix element throughout the ordered time region \(t\ge s\) of the compact square. The same result for \(t\le s\) follows by adjoint symmetry, with limit \(S(s-t)^*\) in the reversed order.

We now transfer back to the common physical Hilbert space. Denote the fixed full-interval unfolding by \({\cal U}:{\cal H}\to L^2(0,2)\), using the far-end phase \(\theta_1\) as above. The retained affine isometry \(J_\epsilon\) of the preceding model identifies the central retained space with the full interval and accounts for the normalized travel coordinate and its speed \(1/L\). The exact propagator \(V_\epsilon\), including the omitted zero-Hamiltonian component, is obtained by conjugating the retained central dynamics with \(U_t,G_t,J_\epsilon,{\cal U}\) at the endpoints of the time interval and their inverse maps at the source. The bounds on these maps are uniform. The maps \(J_\epsilon,J_\epsilon^*\) converge strongly to identity, and the omitted projection converges strongly to zero.

Both \(U_t\) and \(G_t\), as well as their adjoints, depend strongly continuously on time by dominated convergence. For a fixed physical test and input, the corresponding central test and input therefore range over compact vector families on any compact time square. Strong convergence of the affine maps is uniform on these families. The uniform weak convergence of the central operators extends to these varying vectors by covering the two compact families with finite nets and using the uniform operator norm bounds for all propagators and limits.

We conclude that the physical propagators converge along the full cutoff sequence to the contractions
\[
 V(t,s)=
 \begin{cases}
 U_tG_t{\cal U}^{-1}S(t-s){\cal U}G_s^*U_s^*, &t\ge s,\\
 V(s,t)^*, &t<s.
 \end{cases}
\]
For every pair \(\phi,\psi\in{\cal H}\) and every compact time interval \(J\), the convergence satisfies
\[
 \sup_{t,s\in J}
 |\langle\phi,(V_\epsilon(t,s)-V(t,s))\psi\rangle|
       \ \longrightarrow\ 0 .
\]
This is joint weak operator convergence uniformly for each fixed matrix element, with no phase subsequence choice. Also \(V(s,s)=1\). The limiting family is jointly strongly continuous on vectors because the absorbing translation semigroup and its adjoints are strongly continuous and the endpoint gauge multipliers are strongly continuous.

For a fixed smooth compactly supported interior test, it and its differential image under \(H(t)\) occupy the retained space for sufficiently small cutoff. The image is continuous in time. The finite propagator weak integral identity passes to the uniform weak limit on compact time intervals. Thus the resulting physical limiting family solves the weak Schrödinger equation for the common interior expression of the two-channel model in either time direction. This statement concerns the interior test space.

## Absorbing semigroup and exact norm deficit

The forward central \(S(\Delta)\) is the right translation with absorbing endpoint condition at \(r=0\), with a phase accumulated from \(f_0\). Its precise direction is that an incoming packet traverses toward \(r=2\), leaves the interval there, and no new packet enters from \(r=0\). In the original two channels those are the outgoing minus amplitude and the incoming plus amplitude at \(x=0\), respectively. The far-end reflection at \(r=1\) is included in the unfolding and is retained by the limit.

For \(a,b\ge0\), \(S(a)S(b)=S(a+b)\) by addition of the interior phase integrals and the no-wrap shift rule. To identify its generator, set
\[
 F_0(r)=\int_0^r f_0(u)\,du,\qquad M_F(r)=e^{iF_0(r)},
\]
and let \(T_{\rm abs}(\Delta)\) be the right translation on \((0,2)\) with zero extension at the inflow end. Then \(S(\Delta)=M_F T_{\rm abs}(\Delta)M_F^*\). The semigroup \(T_{\rm abs}\) is strongly continuous, with generator \(-\partial_r\) on \(\{h\in H^1(0,2):h(0)=0\}\), as follows from the translation difference quotients and the zero inflow trace. Since \(f_0\in L^2(0,2)\), both \(M_F\) and \(M_F^*\) preserve \(H^1\) on this finite interval by the one-dimensional \(H^1\) embedding into \(L^\infty\) and the product derivative formula. Consequently the generator of \(S\) is
\[
 {\cal A}w=-\partial_r w+i f_0(r)w,\qquad
 D({\cal A})=\{w\in H^1(0,2):w(0)=0\}.
\]
For a trajectory starting in this generator domain, the contraction semigroup preserves the domain and integration by parts gives
\[
 \frac{d}{d\Delta}\|S(\Delta)F\|^2
     =2\operatorname{Re}\langle S(\Delta)F,{\cal A}S(\Delta)F\rangle
     =-|S(\Delta)F(2)|^2 .
\]
The trace at the inflow end vanishes and the real phase potential contributes no norm change. Here the Hilbert product is antilinear in its first variable.

For general \(F\in L^2(0,2)\), direct evaluation of the no-wrap translation gives the exact forward norm loss
\[
 \|F\|^2-\|S(\Delta)F\|^2
       =\int_{\max(0,\,2-\Delta)}^2 |F(r)|^2\,dr .
\]
Thus the lost norm squared is precisely the initial mass on characteristics with a near-end hit before the target time. For the physical initial vector \(\psi\) at source time \(s\), use \(F={\cal U}G_s^*U_s^*\psi\) in this formula. The endpoint multipliers are unitary, so the same quantity is \(\|\psi\|^2-\|V(t,s)\psi\|^2\) for \(t\ge s\).

In particular the weakly disappearing wrapped part has norm squared converging to exactly this deficit, since the retained finite-cutoff evolution is unitary. No norm loss occurs on vectors supported entirely on the surviving initial portion, and there the cutoff propagators converge strongly at the fixed ordered pair of times. Conversely a positive norm deficit precludes strong convergence for that vector. The adjoint backward evolution has the analogous loss on the opposite initial end of the unfolded interval.

For ordered times \(s\le r\le t\), the middle physical gauge maps cancel and the semigroup law gives \(V(t,r)V(r,s)=V(t,s)\). For reversed ordered times the adjoint semigroup law gives the corresponding composition. Reversible composition for arbitrary triples fails when there is norm loss. For example, for \(t>s\) the product \(V(s,t)V(t,s)\) is the initial survival projection conjugated by the source gauge and unfolding, because \(S(t-s)^*S(t-s)\) is multiplication by the indicator of \(0<r<2-(t-s)\) for \(0<t-s<2\) and zero for \(t-s\ge2\).

The coefficient \(\Gamma(t)=t\) makes every multiple-hit phase have a nonzero frequency proportional to its hit count. This exact property controls the full weak limit. The reflected two-channel comparison here uses a first-order transport with explicit characteristics and a coordinate cutoff. Analysis of the additional branches and the hard occupation cutoff of the fourth-order radiation Hamiltonian remains open.

## Replay

Run `python3 ch39-two-channel-absorbing-limit.py` with Python 3.8 or later. The script uses only the standard library. It compares the exact characteristic pairing with the surviving no-wrap transport at four positive time differences, including multiple wraps. It also compares the independently integrated surviving and lost packet masses against their analytic antiderivative. The numerical comparisons illustrate the analytic uniform weak convergence above.
