# Boundary trace saturation, all-target convergence and the forward evolution law

On the first strictly postcritical neighborhood of the actual two-standing-mode radiation generator, the transverse occupation and Hardy estimates give spatial tightness of its lower-shift dissipation amplitudes. The preceding temporal high-pass estimate combines with this spatial tightness. We identify the strong dissipation profiles with the moving boundary traces, prove the exact norm loss, and eliminate possible exceptional-time norm dips of the weak real family. The last step uses the positive outgoing position current. The positive-current argument establishes strong all-target convergence and the forward composition law from the established compactness estimates.

## Hypotheses and notation

In the increasing analytic positive-drift time let \(A=a^w\) be the real coupled quadratic, cubic and quartic generator including the lower Weyl terms, \(p=a_4\), \(W=1+N_1+N_2\), and
\[
 u_\delta(t)=U_\delta(t,s)\psi,\qquad
 v_\delta=\sqrt\delta W u_\delta,\qquad
 g=p_\xi(t,0,1,y_o)>0,\quad d=p_t(t,0,1,y_o)>0,\quad
 w=(1+y_o^2)/2,\quad \kappa=d/g .
\]
Here \(y_o\) is the outgoing longitudinal pure second-mode slope, so \(y_o'=-\kappa\). We use the antilinear-first inner product. On compact strictly postcritical interiors after a fixed source \(s\) the earlier results give
\[
 \int\|v_\delta\|^2dt\le C\|\psi\|^2,\qquad
 u_\delta\longrightarrow u(t)=V(t,s)\psi
       \quad\hbox{strongly in }L^2_t\mathcal H,
 \tag{1}
\]
as well as weak convergence at every target. They give concentration of all limiting positive normalized dissipation measures on the outgoing pure directions, and the unique time dissipation measure \(\mu=-\partial_t\|u\|^2\) in distributions. With the radial coordinate \(r=\delta x^2\), all radial measure limits have no mass at \(r=0,\infty\). The transverse mode estimate gives tightness in the unscaled instantaneous outgoing oscillator index. The Hardy estimate on compact strict intervals, for \(\psi\in D(W)\) and source in such an interval, gives
\[
 \sup_t\big(\|S^w u_\delta(t)\|^2+\|T^w u_\delta(t)\|^2\big)
 +\int\big(\|S^w v_\delta\|^2+\|T^w v_\delta\|^2\big)dt
 \le C_I\|W\psi\|^2 ,
 \tag{2}
\]
where \(S=1+|U|^2+(\xi-y_o x)^2\), \(T=x(\xi-y_o x)\), and \(U\) is the transverse canonical pair. At positive shift these paths also have the graph regularity \(L^2 D(W^2)\cap C D(W)\), with time derivative in \(L^2\mathcal H\), for \(D(W)\) inputs. This is the fixed-positive-shift variational regularity.

For each end \(\sigma=\pm1\) and transverse index \(n\), let \(\phi_{o,n}(t)\) denote the normalized outgoing quadratic eigenstate, with the corresponding moving logarithmic phase exponent \(\nu_n(t)\). Write \(v_\delta(t,x)\) as a transverse Hilbert vector. On that end set \(x=\sigma\sqrt{r/\delta}\) and let
\[
 b_{\delta,n,\sigma}(t,r)
 =(2\sqrt{\delta r})^{-1/2}
 e^{-iy_o(t)x^2/2}|x|^{-i\nu_n(t)}
             \langle\phi_{o,n}(t),v_\delta(t,x)\rangle_\perp .
 \tag{3}
\]
All modes and both end coordinates together form a Hilbert-space unitary from \(v_\delta\) onto these amplitudes at each time. The radial part of (2) bounds \(\partial_r b_{\delta,n,\sigma}\) in \(L^2\) on compact radial annuli, for each fixed \(n\). Indeed \(T^w\) conjugates to \(-i(2r\partial_r+1)\) in the radial half-density and the logarithmic phase contributes only an index-dependent scalar after differentiation.

We use the temporal high-pass estimate on these same amplitudes as an input. Precisely, with a smooth compactly supported time localization and any fixed radial annulus \(0<r_1<r_2<\infty\), the preceding temporal high-pass result states that for every \(D(W)\) fixed input at a strict source, and fixed \(n,\sigma\),
\[
 \lim_{\epsilon\downarrow0}\limsup_{\delta\downarrow0}
        \|(1-P_\epsilon)b_{\delta,n,\sigma}\|_{L^2(t,r_1<r<r_2)}=0 .
 \tag{4}
\]
Here \(P_\epsilon\) may be a smooth approximate identity in time, or the equivalent compact temporal low-frequency cutoff. The estimate may be given in the smooth time coordinate that makes the radial leading velocity constant. On a compact interval the smooth time change and its inverse preserve local \(L^2\) compactness. The weighted finite-channel form argument establishes (4) for the actual generator. We use that theorem and the earlier mode-resolved trace test to obtain the all-target result below.

[Mode-resolved radial law and trace estimates](https://github.com/the-omega-institute/trureturing-experiments/issues/2533) · [Transverse action tightness](https://github.com/the-omega-institute/trureturing-experiments/issues/2535)

## Identification of the limiting profile

The bounds (2) and (4) give compactness of (3) in \(L^2\) on compact time and radial subintervals. One verification multiplies by smooth time and radial cutoffs and applies the time low-frequency approximation. For fixed \(\epsilon\), its time translations are equicontinuous in \(L^2\) and the radial translations are equicontinuous by the radial derivative estimate. The compact-domain Kolmogorov compactness criterion then gives precompactness. Sending \(\epsilon\to0\) yields the same for the original family. A diagonal subsequence in the finite mode sets, both ends and the nested compact annuli gives strong limits \(b_{n,\sigma}\). The transverse occupation tightness and the absence of radial endpoint mass in the positive measures extend this strong convergence to the full time-localized Hilbert space \(\ell^2_{n,\sigma}L^2_r\). To justify the last step one uses a time cutoff equal to one on the compact interval of interest. Along any sequence \(\delta\downarrow0\) its radial marginal has the known positive compactification limit with no endpoint mass. Thus the norms omitted by small or large radial cutoffs tend uniformly to zero in limsup. The tails in transverse mode number have the same property from the transverse action estimate.

There is also a direct identification of the amplitude and its phase using the moving trace test, in addition to the scaled transport equation in the temporal compactness proof. For one end and one fixed mode write \(B_{n,\sigma}\) for its outgoing boundary distribution from the compensated moving reference \(\varphi\),
\[
 B_{n,\sigma}=\langle(A-i\partial_t)\varphi,u\rangle
                                  -i\partial_t\langle\varphi,u\rangle .
\]
Use a smooth real radial test \(c(t,r)\) of compact support with \(c(t,0)=1\), equal to one near zero, and cut the moving reference by \(c(t,\delta x^2)\). The adjoint upper-shift residual in the normalized test slot is, up to a vanishing Hilbert-norm error,
\[
 m_\delta(t,x)=\frac{i\sqrt\delta}{w}\chi_0(|x|)
 e^{iy_o x^2/2}|x|^{1/2+i\nu_n}
       (d c-2g c_r)(t,\delta x^2)\phi_{o,n}(t)
\]
on its indicated end. Here \(\chi_0\) is the fixed large-position cutoff of the reference. The time-localized boundary distribution equals the limit of \(-\langle m_\delta,v_\delta\rangle\). This previous formula includes the upper-shift sign and the leading Weyl weight. In the coordinates (3), the test amplitude tends to \(i(d c-2g c_r)/(\sqrt2 w)\), since \(\sqrt\delta |x|^{1/2}(2\sqrt{\delta r})^{-1/2}=1/\sqrt2\). Strong profile convergence, or first the compact annulus convergence and then the small omitted test norm near zero, gives the distribution identity
\[
 B_{n,\sigma}(t)=\frac{i}{\sqrt2 w(t)}
      \int_0^\infty (d(t)c(t,r)-2g(t)c_r(t,r))b_{n,\sigma}(t,r)\,dr .
 \tag{5}
\]
The coefficient \(i\) follows from the antilinear-first convention and the preceding negative sign. All compact time tests can be used in (5).

Taking differences of two such cutoffs permits arbitrary smooth tests compactly supported in the open radial half-line. The boundary traces on the left cancel. Since \(b_{n,\sigma}\in L^2_{t,r}\), disintegration by ordinary Lebesgue time and a countable dense set of radial tests yield at almost every time the distributional equation
\[
 2g(t)\partial_r b_{n,\sigma}+d(t)b_{n,\sigma}=0 .
\]
The solution on the connected half-line is \(b_{n,\sigma}=C_{n,\sigma}(t)e^{-\kappa(t)r/2}\). For a test with \(c(t,0)=1\), integration by parts gives \(\int_0^\infty (dc-2gc_r)e^{-\kappa r/2}dr=2g\). Consequently
\[
 \boxed{\displaystyle
 b_{n,\sigma}(t,r)
     =\frac{w(t)}{i\sqrt2\,g(t)}
       B_{n,\sigma}(t)e^{-\kappa(t)r/2}.}
 \tag{6}
\]
Every strong subsequential limit is the same, so the full positive-shift family converges in the time-localized profile Hilbert norm.

For a strict fixed source with arbitrary \(\psi\in\mathcal H\), density extends these conclusions from \(D(W)\). For each approximating input difference the integrated estimate (1) bounds its normalized amplitude difference uniformly by a constant times its initial Hilbert norm, and the previous trace bound gives the analogous \(L^2(dt/g)\) estimate for the boundary traces. Thus (6) and strong profile convergence hold for all fixed inputs. For earlier fixed sources, choose a strict intermediate time \(s_0\) before the compact target interior where \(u_\delta(s_0)\to u(s_0)\) strongly, using the known almost-every-target strong boundary. Exact shifted composition and (1) show that the integrated profile difference between the actual trajectory and the trajectory of the fixed input \(u(s_0)\) at \(s_0\) tends to zero. Their unweighted trajectories also differ by at most the norm of that initial difference. This transfers (6) to the earlier-source trajectory and its own boundary distribution on the compact target interior. The intermediate time lies strictly beyond the first critical reading, so no uniform form estimate at the transition is required.

## Absolute continuity and exact local loss density

The angular concentration theorem gives \(\|(W^{-1}A'W^{-1}-d/w^2)v_\delta\|_{L^2_t}\to0\) on strict compact interiors. The actual shifted damping \(D_\delta\) differs from \(A'\) by \(O(\delta^2)\) in the weighted form norm. Let
\[
 \rho_\delta(t)=2\langle v_\delta,W^{-1}D_\delta W^{-1}v_\delta\rangle .
\]
This is the nonnegative exact norm-loss density of the shifted trajectory. By (6), the strong profile norm convergence and the normalized derivative estimate, it converges in \(L^1\) on compact strict interiors to
\[
 \boxed{\displaystyle
 \rho(t)=\sum_{n,\sigma}\frac{|B_{n,\sigma}(t)|^2}{g(t)} .}
 \tag{7}
\]
In fact the angular error in the density tends to zero in \(L^1\) by Cauchy–Schwarz and (1). The remaining scalar-weighted squared norms converge in \(L^1\) by the strong profile convergence. The normalization uses
\[
 \frac{2d}{w^2}\int_0^\infty |b_{n,\sigma}(t,r)|^2\,dr
   =\frac{|B_{n,\sigma}(t)|^2}{g(t)}
\]
from (6) and \(\int e^{-\kappa r}dr=\kappa^{-1}\). Thus all-channel boundary flux exhausts the dissipation measure. The previous distribution definition of \(\mu\) now yields \(d\mu=\rho(t)dt\) on every strict interior. This excludes positive time atoms there. It also gives uniform integrability of the unweighted normalized dissipation densities \(\|v_\delta(t)\|^2\) on those interiors as \(\delta\to0\), either by the strong profile result or the uniform positive bound \(D_\delta\ge cW^2\) and (7).

## Positive position current and uniform tail estimate

We now upgrade the weak real family at each fixed target. This step is needed even after establishing (7), since a weakly continuous Hilbert path may have exceptional times where its norm is strictly below its almost-everywhere representative.

First take a source and input \(\psi\in D(W)\) on a compact strict interval. Choose \(m_L(x)=\theta(|x|/L)\) for \(L\ge1\), where \(\theta\) is smooth nondecreasing, equal to zero below \(1/2\), equal to one above \(4\), with \(\theta'\ge c_\theta>0\) on \([1,2]\). Its derivatives are uniformly bounded at every fixed order, and \(\partial_x^j m_L=O(L^{-j})\) on their supports. Then \(x^3m_L'(x)\ge0\) on both ends, and \(x^3m_L'(x)\ge c L^2\) when \(L\le|x|\le2L\).

At every time apply the outgoing shear to the polynomial, which leaves this position multiplier unchanged. Its pure longitudinal quartic terms are \(g x^3\eta\), \(h_2x^2\eta^2\), \(h_3x\eta^3\), \(h_4\eta^4\). Its mixed quartic terms with longitudinal derivatives are \(x\eta C(U)\) and \(\eta^2 D(U)\) with transverse quadratics. The other mixed quartic, the transverse-only quartic and all terms without \(\eta\) commute with the multiplier. The cubic terms linear in \(\eta\) have transverse quadratic coefficient, and the lower terms have total degree at most two. In the Weyl commutator \(i[A,m_L]\) the leading derivative is \(a_\eta m_L'\), and the third Moyal contraction has polynomial factor of degree at most one times \(m_L'''\). The first contribution from \(g x^3\eta\) is the positive multiplication \(g x^3m_L'\). The remaining forms obey
\[
 \left|\langle u,(i[A,m_L]-g x^3m_L')u\rangle\right|
 \le C\big(\|T^w u\|^2+\|S^w u\|^2+\|u\|^2\big)
 \tag{8}
\]
uniformly in \(L\) and time. For the \(x^2\eta^2\) row, the derivative symbol is a bounded multiplier \(x m_L'\) times \(T\). Symmetrize and bound by \(C\|u\|\|T^w u\|\). For \(x\eta^3\), the multiplier \(x m_L'\) times \(\eta^2\) is bounded in form by \(C\|S^w u\|^2\), including derivatives of the bounded multiplier. The \(\eta^4\) derivative has three normal letters and coefficient \(m_L'\). Move at most two letters to each side in the form, using the canonical commutator to reorder and differentiating the multiplier as needed. The uniformly bounded coefficients give the same bound. The mixed \(x\eta C(U)\) uses bounded \(x m_L'\) times a transverse quadratic, and the \(\eta^2 D(U)\) uses three normal letters with coefficient \(m_L'\) and the same splitting. The cubic and lower terms have at most two normal letters here. The third contraction has uniformly bounded multiplier coefficients, including \(x m_L'''\), and at most one normal letter. These explicit estimates prove (8) on Schwartz vectors and then on the fixed oscillator graph forms.

Write \(N_{\delta,L}(t)=\langle u_\delta(t),m_Lu_\delta(t)\rangle\). The multiplier is bounded on \(D(W)\) uniformly because \([W,m_L]\) is a first-order operator with uniformly bounded coefficients. The real shifted difference \(C_\delta-A=O_{\Gamma^4}(\delta^2)^w\) contributes a form bounded by \(C\delta^2\|Wu_\delta\|^2\). The normalized damping form \(W^{-1}(D_\delta m_L+m_L D_\delta)W^{-1}\) is uniformly bounded. These estimates follow directly from the multiplier scale bound and the bounded normalized generator. The variational product rule, (2) and (8) give for almost every time
\[
 N_{\delta,L}'(t)
 \ge c L^2\|1_{\{L\le |x|\le2L\}}u_\delta(t)\|^2
                   -C_\psi-C\|v_\delta(t)\|^2 ,
 \tag{9}
\]
where \(C_\psi\le C_I\|W\psi\|^2\). The \(O(\delta)\|v_\delta\|^2\) error has been included. At fixed shift this product rule can be obtained by finite projections in the known graph regularity. The same bound holds from the fixed strict source through any later compact strict interval.

Since \(0\le N_{\delta,L}\le\|\psi\|^2\), integrating (9) and using (1) bounds the dyadic shells uniformly,
\[
 L^2\int_I \|1_{\{L\le |x|\le2L\}}u_\delta(t)\|^2dt
          \le C_I\|W\psi\|^2 .
\]
Summing the geometric series over dyadic radii gives
\[
 \int_I N_{\delta,L}(t)\,dt\le C_\psi L^{-2}.
 \tag{10}
\]
In particular every fixed logarithmic position moment of the bulk trajectory has uniformly small integrated tails, by the same dyadic sum with factors \((1+\log L+j\log 2)^k\).

Fix a compact strict interior \(I_0\) later than the strict source, and allow a slightly larger strict interval beyond its upper endpoint. From (9), dropping the nonnegative shell term and integrating forward over any \(0<\ell\le h\) inside this larger interval gives
\[
 N_{\delta,L}(t)\le N_{\delta,L}(t+\ell)
            +C_\psi h+C\int_t^{t+h}\|v_\delta(a)\|^2\,da .
\]
Average over \(\ell\in(0,h)\) and use (10). By uniform integrability of the dissipation density established from (7),
\[
 \limsup_{\delta\downarrow0}\sup_{t\in I_0}N_{\delta,L}(t)
 \le C_\psi/(h L^2)+C_\psi h+C\omega(h),
 \tag{11}
\]
where \(\omega(h)\to0\) as \(h\downarrow0\). Choose \(h\) sufficiently small and then send \(L\to\infty\). This proves uniform fixed-time longitudinal tail tightness in limsup. The forward interval on the strict side is essential to this positive-current estimate.

The moment \(\sup_t\|S^w u_\delta(t)\|\) controls both the transverse oscillator graph norm and the squared longitudinal momentum after removal of the outgoing chirp, uniformly on \(I_0\). For example, in the shear frame \(S^w=1+q_1^2+D_{q_1}^2+D_x^2\). These commuting positive summands give the separate graph bounds directly. After a fixed smooth longitudinal cutoff, Rellich compactness in the bounded longitudinal and transverse position regions follows from these derivative bounds. The transverse oscillator graph norm also bounds its spatial tails. The chirp is strongly continuous in \(t\) on \(\mathcal H\), and uniformly on compact subsets, so the union over \(t\in I_0\) of these cutoff compact families in the original chart is precompact. Equation (11) removes the longitudinal cutoff with arbitrarily small error. Thus any sequence \(u_{\delta_j}(t_j)\) with \(\delta_j\downarrow0,\ t_j\in I_0\) has a strongly convergent subsequence, after taking a subsequence in the compact time parameter.

The known joint weak real boundary convergence at all fixed time pairs is uniform in scalar pairings on compact time sets. It identifies the strong subsequential limit when \(t_j\to t\) as \(u(t)\). Equivalently, one may use the uniform bounded generator action on finite Hermite tests to obtain uniform weak equicontinuity in the target time. This proves strong convergence of \(u_\delta(t)\) at every fixed target in \(I_0\), and even uniform convergence there. To see the uniform assertion, the compactness just proved first implies strong continuity of the weakly continuous \(u(t)\) on \(I_0\) by taking limits at fixed times and then using precompactness for moving time sequences. Any failure of uniform convergence would give times \(t_j\to t\) violating the subsequential strong identification. This proves the claimed convergence with no exceptional times.

## Source endpoints, all fixed inputs and crossing composition

For a strict source \(s\) and arbitrary fixed \(\psi\) in the Hilbert space, approximate it by \(D(W)\) vectors. Contractivity of all \(U_\delta\) and their weak real limits transfers strong convergence at fixed targets and uniform convergence on strict compact interiors to this input. At \(t=s\) the state is exactly \(\psi\). Uniform strong continuity near the source follows from the source variation formula on each finite Hermite vector \(\phi\),
\[
 \|U_\delta(t,s)\phi-\phi\|
 \le (t-s)\sup_{s\le a\le t}\|A(a-i\delta)\phi\| ,
 \qquad t\ge s .
\]
The right side is \(O_\phi(t-s)\) uniformly on compact real intervals in the analytic strip. Density gives the same continuity with a uniform modulus for every fixed Hilbert vector. The exact shifted norm identity and \(D_\delta\ge cW^2\) then give \(\int_s^{s+h}\|v_\delta\|^2dt\to0\) uniformly as \(h\downarrow0\). In particular there is no source-time dissipation atom.

For an earlier source, including the first critical reading itself, choose a strictly postcritical intermediate time \(s_0\) before the target where the known strong almost-every-target boundary holds. The exact shifted composition and the strict fixed-source strong convergence now show
\[
 U_\delta(t,s)\psi
  =U_\delta(t,s_0)U_\delta(s_0,s)\psi
  \longrightarrow V(t,s_0)V(s_0,s)\psi
  =V(t,s)\psi .
\]
The last equality follows by the previously known weak boundary family. This establishes strong convergence at every strictly postcritical target from every earlier fixed source. For subcritical source and target pairs the prior common-domain unitary evolution gives their strong boundary, including the first critical incoming endpoint. A source at the critical endpoint itself has the uniform near-source continuity just proved. A source before it reaches that endpoint strongly by the incoming unitary result, and exact shifted composition through that endpoint, followed by the uniform near-source continuity on its fixed limiting state, gives norm continuity on approach to the critical time from the postcritical side. Thus no critical-time dissipation atom occurs for an earlier source, and no loss occurs on the precritical branch up to the incoming endpoint.

The exact positive-shift cocycle now passes in strong operator topology for every ordered triple \(s\le r\le t\) in the union of the precritical branch, its first critical endpoint, and the first strict postcritical interval where the temporal and moment estimates hold. Both factors are contractions and converge strongly on fixed inputs, so
\[
 \boxed{\displaystyle V(t,r)V(r,s)=V(t,s).}
 \tag{12}
\]
The limit is jointly strongly continuous there on the ordered time pairs. For fixed source, the strict target continuity follows from the preceding compactness and endpoint argument. For source variation on either side of a fixed source time, compare the two evolutions using the exact cocycle and \(V(a,b)\psi\to\psi\) uniformly for \(a-b\downarrow0\), from the finite-vector variation estimate and density. Combining these two continuity statements gives joint strong continuity, also at the critical reading and the diagonal. The proof concerns the forward contraction evolution.

On each compact strict interior, the exact norm identity of positive shifts and (7), now with strong convergence at both endpoints, yield
\[
 \|V(t,s)\psi\|^2=\|\psi\|^2-
               \int_s^t\sum_{n,\sigma}\frac{|B_{n,\sigma}(a)|^2}{g(a)}\,da
 \tag{13}
\]
for strict sources, with the integral extended to the source by its uniform norm continuity. The integrability up to that endpoint follows by monotone exhaustion of the nonnegative density. For a critical or earlier source and a strict target the same identity has the integral beginning at the critical endpoint, since the incoming unitary branch preserves norm until that endpoint and the path is norm-continuous there. The boundary distributions in this integral are those of the given fixed-source trajectory, with their own moving reference pairing. These conclusions remove the exceptional-time norm ambiguity and establish exact trace loss from the source. Beyond the first strict postcritical interval, the required outgoing geometry and moment estimates must be established on the new region before the same argument can be applied.


## Replay of the positive-current estimate

The companion script uses the exact outgoing transport comparison \(i\partial_t f=i\partial_\ell f-i\delta\kappa f/(4\ell^2)\) with \(\ell=x^{-2}/2>0,\ \kappa=2\) and initial amplitude \(e^{-\ell}\). Its solution is \(f_\delta(t,\ell)=e^{-(\ell+t)}\exp[-\delta\kappa(\ell^{-1}-(\ell+t)^{-1})/4]\). It checks the exact integrated norm loss and the tail inequality
\[
 N_{\delta,L}(t)\le h^{-1}\int_t^{t+h}N_{\delta,L}(v)\,dv
           +\|f_\delta(t)\|^2-\|f_\delta(t+h)\|^2
\]
on the comparison, where the lower-order commutator errors vanish. The numerical integrals use four shifts from \(10^{-2}\) to \(10^{-5}\), four radii from 4 to 32, and three target readings with \(h=0.1\). All inequalities pass. The norm-loss balance discrepancy is below \(10^{-16}\) in the replay. The pointwise loss density at \(t=0.5\) approaches the real value \(e^{-1}\), with discrepancy \(7.12\cdot10^{-5}\) at the smallest tested shift. The spatial-tail scale \(L^{-2}\) is checked separately. These finite tests concern the exact scalar transport model. The coupled polynomial's endpoint convergence uses the preceding form estimates, temporal tightness, and the positive-current bound (8).

Run the script with Python and SciPy.
