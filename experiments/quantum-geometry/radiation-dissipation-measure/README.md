# A dissipation measure for the complex-shifted radiation dynamics

Use the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in the fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at nonzero real coupling. On a sufficiently short real interval crossing the first critical background, the analytic time reparameterization and scalar phase of the complex-shift construction give a Hamiltonian \(A(t)\) with positive elliptic time derivative. Its strictly lower common time shifts have unique contractive variational propagators. The original real hard occupation cutoffs have one joint weak operator limit. [Energy drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2471) · [Complex-shift weak uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2478)

We prove that for every fixed real source time and Hilbert-space input the lower-shift trajectories converge strongly in the time-integrated Hilbert norm to the real weak trajectory. Their scaled positive occupation dissipation consequently converges to a measure. This measure is the negative distributional derivative of the real trajectory's squared norm. It has no mass at the source endpoint. At continuity times of its cumulative loss it determines the limiting shifted norms. The norm of the real weak trajectory is bounded above by those limiting values, and coincides with them almost everywhere. The remaining exceptional-time issue is stated precisely below.

## Setting and the shifted energy identity

We use \(t\) for the reparameterized time in this calculation, to avoid writing the analytic conjugation in every formula. Let
\({\cal H}=\ell^2(\mathbb N_0)\), \(W=1+{\cal N}\), with \({\cal N}\) the oscillator occupation operator, and \({\cal V}=D(W)\) with norm \(\|Wv\|\). Its dual scale \({\cal V}^*\) is the completion in the norm \(\|W^{-1}v\|\), using \({\cal H}\) as central space. Pairings are antilinear in the first variable.

For precision, the reparameterization of the previous construction takes the original conformal time \(\eta\) to \(t\) by \(dt/d\eta=\exp(C(\eta-\eta_c))\), where \(C>0\) is the real energy-drift constant. The new generator before its scalar addition is \(e^{-C(\eta-\eta_c)}H(\eta)\). Adding a real linear scalar function \(d t\,1\) absorbs the constant in the drift lower bound. In this way the actual polynomial Hamiltonian becomes \(A(t)\), with
\[
 A'(t)\ge c W^2,\qquad B(t)=W^{-1}A(t)W^{-1},\qquad
 c\,1\le B'(t)\le C_1\,1
\]
for some \(c,C_1>0\), on a suitably short real interval containing the threshold in its interior. The fixed-band quartic coefficient bound makes \(B\) norm-holomorphic on a common complex neighborhood of any compact subinterval there. The derivative is Hermitian on real times. In particular \(B(\overline z)=B(z)^*\). The time change and scalar phase preserve all real norms and weak limit assertions after changing back to conformal time.

Let \(V(t,s)\) be the unique real weak Galerkin limit of this reparameterized Hamiltonian, obtained in the complex-shift result. Its scalar matrix elements are jointly continuous, it is a contraction, \(V(s,s)=1\), and its real backward family is its adjoint. For \(\delta>0\) sufficiently small write \(U_\delta(t,s)\), \(t\ge s\), for the contractive complex variational evolution of \(A(r-i\delta)\) along the horizontal real interval \(s\le r\le t\). It is the strong limit on each vector and pair of times of the finite projected shifted propagators. The shifted composition identity holds on every ordered triple. These facts follow from the strictly dissipative form estimate and its variational energy identity in the preceding construction.

On a real compact interval with some margin inside the analytic region, the Taylor estimate in operator norm gives
\[
 D_\delta(r):=-\operatorname{Im}B(r-i\delta)
         =\delta B'(r)+O(\delta^3),\qquad
 D_\delta(r)\ge \frac c2\delta\,1 .
\]
The error bound is uniform by the holomorphic coefficient bounds and the Schwarz adjoint symmetry, which cancels the even Taylor terms. For \(s\) and \(\psi\in{\cal H}\) fixed, put \(u_\delta(t)=U_\delta(t,s)\psi\). The variational trajectory is in \(L^2({\cal V})\), has derivative in \(L^2({\cal V}^*)\), and is strongly continuous in \({\cal H}\). Its exact energy identity is
\[
 \|\psi\|^2-\|u_\delta(t)\|^2
       =2\int_s^t\langle Wu_\delta(r),D_\delta(r)Wu_\delta(r)\rangle\,dr .
\]
In particular
\(\delta\int_s^t\|Wu_\delta(r)\|^2dr\le\|\psi\|^2/c\). This integrated bound is uniform in \(\delta\).

The identity can also be obtained directly from finite occupation projections of the variational solution. Since \(u_\delta\in L^2({\cal V})\) and \(u_\delta'\in L^2({\cal V}^*)\), the projected coordinate norm identities pass to the full identity by convergence in the two weighted Hilbert norms and Cauchy-Schwarz in time. This justifies the energy formula without an instantaneous maximal-domain hypothesis.

## Strong lower-shift limit for almost every target and every fixed source

First recall the strong boundary property of the common analytic shifts for almost every ordered pair. Fix real ordered times \(\sigma<\tau\) in the interior of the real interval. The complex shifted propagator
\[
 z\longmapsto U(\tau+z,\sigma+z)
\]
is defined on a small lower rectangle by the strictly dissipative variational limit for each common shift \(z=x-i\delta\). For each fixed vector it is a bounded Hilbert-space-valued holomorphic function there. Indeed the finite projected maps are holomorphic and uniformly contractive, and the variational limits are unique on the interior. Scalar normal-family convergence yields weak holomorphy of the limit and local boundedness yields Hilbert-valued holomorphy.

Such a function has strong vertical boundary limits for almost every real shift \(x\) in a smaller shift interval. The local Hilbert-valued Hardy argument uses a conformal map from the disk to a lower half-disk over the shift interval. For a bounded holomorphic Hilbert-valued function on the disk, its Taylor coefficients have summable squared norms by Parseval on concentric circles. They define an \(L^2\) Hilbert-space boundary function, and the holomorphic function is its Poisson integral. Nontangential strong convergence holds at the Bochner Lebesgue points of the boundary function, by the local Poisson approximate identity applied to the norm difference. On interior portions of the straight boundary of the half-disk the conformal map preserves nontangential approach. Thus the lower vertical approach has a strong limit for almost every real shift. The integrated Cauchy-Riemann boundary identity of the complex-shift uniqueness proof identifies the scalar pairings of these limits with those of \(V(\tau+x,\sigma+x)\). The uniform contraction bound and a countable dense family of vectors make the strong limit hold on every vector on a common set of shifts of full measure.

Fubini's theorem in coordinates given by the positive time difference and the common real shift now gives
\[
 U_\delta(t,s)\psi\longrightarrow V(t,s)\psi
                 \quad\text{in }{\cal H}
\]
for almost every ordered pair \((t,s)\), on every vector on a common set of full measure. The argument uses countably many interior shift windows to cover the pair region. The operators and their norms are measurable, as follows either from the variational limit and its finite approximants or from the weakly continuous real matrix elements and finite occupation projections. We next strengthen this to each fixed source time.

For this purpose the lower-shift propagators have uniform norm continuity in their source on fixed vectors. Let \(\psi_0\) be a finite Hermite vector. Its finite projected shifted propagators satisfy, for \(\sigma,\sigma'\le t\),
\[
 \|[U_{\delta,K}(t,\sigma')-U_{\delta,K}(t,\sigma)]\psi_0\|
   \le |\sigma'-\sigma|
          \sup_{r\in J}\|P_K A(r-i\delta)P_K\psi_0\|.
\]
Here \(J\) is the compact time interval under consideration. This follows by integrating the source derivative
\(\partial_r U_{\delta,K}(t,r)=iU_{\delta,K}(t,r)P_K A(r-i\delta)P_K\)
and using the contraction bound for forward evolution. The right-hand side is bounded by a constant depending on the finite support of \(\psi_0\), uniformly in \(K\) and all small \(\delta>0\), because the analytic coefficients are bounded and the matrix has fixed bandwidth. Passing to the strongly convergent complex variational limits gives the same norm estimate for \(U_\delta\). Density and contraction extend it to uniform norm continuity in the source on every fixed vector \(\psi\), uniformly in the target and in \(\delta\). More explicitly, approximate \(\psi\) by \(\psi_0\) with error at most \(\epsilon\). Its source difference is then bounded by \(2\epsilon+C_{\psi_0}|\sigma'-\sigma|\). The unique real family \(V\) obeys the same source continuity, either from its real finite-cutoff source derivative estimate or by passing to its weak limits.

Fix now any real source \(s\) in the interior, and choose a countable sequence \(s_n\to s\) from the full-measure set of source times for which the strong lower-shift convergence holds at almost every later target. Fix a target \(t>s\) in the common full-measure intersection of the relevant later-target sets. For all sufficiently large \(n\), \(s_n<t\). On a fixed input \(\psi\) use
\[
 \begin{split}
 \|U_\delta(t,s)\psi-V(t,s)\psi\|
 \le{}&\|[U_\delta(t,s)-U_\delta(t,s_n)]\psi\|\\
      &+\|[U_\delta(t,s_n)-V(t,s_n)]\psi\|\\
      &+\|[V(t,s_n)-V(t,s)]\psi\|.
 \end{split}
\]
First take the upper limit as \(\delta\downarrow0\), where the middle term vanishes. Then let \(n\to\infty\), using the uniform source continuity of the other two terms. We conclude that for every fixed \(s,\psi\),
\[
 u_\delta(t)=U_\delta(t,s)\psi\longrightarrow u(t):=V(t,s)\psi
           \quad\text{strongly for almost every } t>s .
\]
The argument can also be run on a countable dense set of inputs to choose a common exceptional set for all vectors with that fixed source. By the contraction bound and dominated convergence, on every fixed compact forward interval \([s,T]\) contained in the analytic region,
\[
 \int_s^T\|u_\delta(t)-u(t)\|^2dt\longrightarrow0,\qquad
 N_\delta(t):=\|u_\delta(t)\|^2\longrightarrow
 N_{\rm raw}(t):=\|u(t)\|^2
              \quad\text{in }L^1([s,T]).
\]
The weakly continuous real trajectory defines a measurable Hilbert-space function because \({\cal H}\) is separable. The same arguments apply to a source at an endpoint of a smaller compact interval by allowing a margin in the larger drift neighborhood.

We will also use weak lower-shift convergence at every fixed ordered pair, including exceptional targets. For a fixed pair and two test vectors, the scalar bounded analytic common-shift function has the continuous real matrix function of \(V\) as its boundary value almost everywhere on an interior real shift interval, by the preceding boundary identification. The scalar local Poisson integral then converges to that continuous value at every point of such an interval. With common shift \(x=0\), this yields \(U_\delta(t,s)\psi\rightharpoonup V(t,s)\psi\) for every fixed pair in the interior. This conclusion requires only scalar continuous boundary data and does not give strong boundary convergence at every pair.

## The positive dissipation measure

For fixed \(s,\psi\), define the following nonnegative measures on the forward time interval:
\[
 d\mu_\delta(r)=
           2\delta\langle Wu_\delta(r),B'(r)Wu_\delta(r)\rangle\,dr .
\]
They are positive because \(B'(r)\ge c\,1\). The norm identity and the uniform Taylor remainder imply the estimate in total variation on each fixed \([s,T]\),
\[
 \left\|d\mu_\delta-
     2\langle Wu_\delta(r),D_\delta(r)Wu_\delta(r)\rangle\,dr
        \right\|_{\rm TV}
   \le C\,\delta^3\int_s^T\|Wu_\delta(r)\|^2dr
   \le C'\delta^2\|\psi\|^2.
\]
The second measure is exactly \(-dN_\delta\) and has total mass at most \(\|\psi\|^2\). In particular the measures \(\mu_\delta\) have uniformly bounded total mass up to the vanishing error.

For any compactly supported smooth time test \(g\) in the open forward interval \((s,T)\), integrate the finite energy derivative by parts and use the error bound. This gives
\[
 \lim_{\delta\downarrow0}\int g\,d\mu_\delta
       =\int_s^T g'(r)\,N_{\rm raw}(r)\,dr .
\]
The passage to the limit on the right uses the strong time-integrated convergence of the squared norms. Thus the distribution \(-\partial_t N_{\rm raw}\) is a unique finite positive Radon measure \(\mu\) on \((s,T)\), and the entire family \(\mu_\delta\) converges to \(\mu\) against compactly supported continuous tests there. The latter follows from smooth-test density and the uniform total variation bound. In particular no further choice of weak cutoff subsequence or of lower imaginary shifts enters this measure.

The squared norm has a nonincreasing, right-continuous representative \(N\) agreeing with \(N_{\rm raw}\) almost everywhere. Indeed its distributional derivative is a nonpositive measure. The representative can equivalently be taken as the right-continuous version of the function obtained by integrating \(-\mu\), with its additive constant fixed by the almost-everywhere norm. On interior times \(r<t<T\) it obeys
\[
 N(t)-N(r)=-\mu((r,t]).
\]
It is bounded between zero and \(\|\psi\|^2\). This balance is an unconditional consequence of the lower-shift construction for the fixed-source real weak trajectory.

There is no atom accumulating at the source. To see this, the same finite-input source derivative bound used above, now comparing \(U_\delta(t,s)\psi_0\) with \(U_\delta(t,t)\psi_0=\psi_0\), proves
\(\|U_\delta(s+h,s)\psi_0-\psi_0\|\le C_{\psi_0}h\) for \(h\ge0\). Passing through density and contraction gives
\[
 \lim_{h_0\downarrow0}\ \sup_{\substack{0\le h\le h_0\\ 0<\delta<\delta_0}}
                 \|U_\delta(s+h,s)\psi-\psi\|=0 .
\]
The exact norm identity and the \(O(\delta^2)\) total variation error therefore show
\(\lim_{h_0\downarrow0}\limsup_{\delta\downarrow0}\mu_\delta([s,s+h_0])=0\).
The almost-everywhere strong boundary limit and the same near-diagonal bound give \(N(s+)=\|\psi\|^2\). We may set \(N(s)=\|\psi\|^2\) and extend \(\mu\) to have zero atom at \(s\). Thus the cumulative balance from the source reads
\[
 N(t)=\|\psi\|^2-\mu((s,t]),\qquad s<t<T.
\]
The measure statement is local in the forward time interval. If a time \(T\) is an endpoint of interest, taking a larger interval inside the drift neighborhood makes it an interior time. At an outer terminal endpoint of the available interval no limit of the total mass is asserted without the corresponding endpoint norm information.

## Pointwise qualification and composition

Each \(N_\delta\) is nonincreasing and continuous. Its \(L^1\) limit determines the representative \(N\) above. At every interior continuity time of \(N\) one has full pointwise convergence
\[
 N_\delta(t)\longrightarrow N(t).
\]
Indeed bracket \(t\) between arbitrarily nearby earlier and later times at which the almost-everywhere convergence already holds and use monotonicity of \(N_\delta\). Continuity of \(N\) makes the two limiting bounds tend to the same value. Consequently at such times the cumulative scaled dissipation converges:
\[
 \lim_{\delta\downarrow0}
      2\delta\int_s^t\langle Wu_\delta(r),B'(r)Wu_\delta(r)\rangle\,dr
                  =\|\psi\|^2-N(t)
                  =\mu((s,t]).
\]
The equivalence follows either from the energy identity with its \(O(\delta^2)\) error or from measure convergence and the absence of a source atom. In particular vanishing of the cumulative measure is equivalent to vanishing of the scaled occupation dissipation \(\delta\int_s^t\|Wu_\delta\|^2\) at a continuity time, by the positive lower and upper bounds on \(B'\).

At every interior real target, weak continuity of \(u(t)=V(t,s)\psi\) gives
\[
 \|u(t)\|^2\le N(t).
\]
To see this, take a sequence of later times decreasing to \(t\) from the full-measure set where the real squared norm equals \(N\), and apply weak lower semicontinuity followed by the right continuity of \(N\). At continuity times the same inequality also follows from weak convergence of \(u_\delta(t)\) and the shifted norm limit. The equality \(\|u(t)\|^2=N(t)\) holds for almost every \(t\). The present proof leaves possible exceptional downward discrepancies between the actual pointwise norm and its nonincreasing representative. Distributional energy convergence alone supplies no bound in the opposite direction at such times.

This qualification is relevant to the ordered composition issue. At an intermediate time \(r>s\) which is a continuity time for this fixed-source \(N\) and satisfies \(\|V(r,s)\psi\|^2=N(r)\), the weak lower-shift convergence at the pair \((r,s)\) and the shifted norm convergence imply strong convergence on that input:
\[
 U_\delta(r,s)\psi\longrightarrow V(r,s)\psi .
\]
For a later \(t\), the exact complex-shift composition gives
\(U_\delta(t,s)\psi=U_\delta(t,r)U_\delta(r,s)\psi\).
Using strong convergence of the first-stage vector, the uniform contraction bound, and weak lower-shift convergence at \((t,r)\) on fixed inputs, the product passes to the real limit. Thus
\[
 V(t,s)\psi=V(t,r)V(r,s)\psi
\]
for every later \(t\) whenever the stated fixed-source equality and continuity conditions hold at \(r\). They do hold for almost every \(r\), since \(N\) is monotone and the raw squared norm equals it almost everywhere. This gives a characterization of sufficient individual middle times in terms of the norm and the dissipation measure. It does not decide the corresponding assertion at all exceptional intermediate times.

Undoing the time reparameterization and scalar phase gives the same statements about the norms of the original radiation weak family along the physical conformal-time path, with the positive dissipation measure pushed forward under the real time map. The result settles the existence of a fixed-source positive damping measure for the actual analytic weak limit and gives its exact cumulative interpretation at continuity times of the norm representative. Establishing equality of the actual pointwise norm with that representative at every time, deciding when the dissipation measure is zero or nonzero in the actual postcritical dynamics, and extending ordered composition to all times remain open.

## Replay

Run `python3 ch39-radiation-dissipation-measure.py` with NumPy and SciPy. Optional arguments select the pinned frozen-resolvent and energy-drift source scripts. The fixture uses wave number one, canonical quartic factor 1/2, reparameterization constant 600 and scalar derivative addition $10^7$. It evolves the vacuum across the threshold with negative imaginary shifts $4\times10^{-5}$, $2\times10^{-5}$ and $10^{-5}$ at cutoffs 32 and 64. The exact integrated shifted dissipation agrees with the squared-norm loss within $10^{-9}$. The discrepancy from the scaled real derivative integral decreases from approximately $2.886\times10^{-9}$ to $5.17\times10^{-11}$ for each cutoff. These finite calculations test the energy identity and the scaled derivative approximation. The fixed-source measure convergence follows from the analytic proof above.
