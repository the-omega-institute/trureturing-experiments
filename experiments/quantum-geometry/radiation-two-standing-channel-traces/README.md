# Weak channel traces for coupled standing radiation

In the actual two-standing-mode radiation Hamiltonian, the analytic lower common-time shifts yield a variational evolution with positive dissipation. The real weak occupation limit is defined for all Hilbert inputs. At each strictly postcritical reading the moving pure-mode references have an arbitrary integer transverse oscillator index and either longitudinal spatial end. We prove that the corresponding outgoing weak boundary distributions are functions, jointly square integrable in this channel index and in time with the flux weight. Their squared norm is bounded by the positive dissipation measure. The incoming weak boundary distributions vanish. The outgoing estimate also yields a positive lower bound on the initial dissipation rate for every nonzero finite superposition of moving outgoing references.

[Coupled complex-shift evolution](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Moving quantum channels](https://github.com/the-omega-institute/trureturing-experiments/issues/2516) · [Coupled dissipation profile](https://github.com/the-omega-institute/trureturing-experiments/issues/2518)

## Variational trajectories and the moving reference families

Use the fixed real canonical oscillator quadratures on \(\mathcal H=L^2(\mathbb R^2)\), with inner product antilinear in the first argument. Put \(W=1+N_1+N_2\) and \(\mathcal V=D(W)\) with Hilbert norm \(\|Wu\|\). Let \(A(t)\) be the actual time-reparameterized, scalar-shifted degree-four Weyl Hamiltonian. We use the analytic increasing time of the positive drift construction throughout. Its weighted form \(B(t)=W^{-1}A(t)W^{-1}\) is norm holomorphic near the real drift interval, with \(B'(t)\ge c I\) and the Schwarz adjoint identity. For \(\delta>0\), write
\[
 A_\delta=A(t-i\delta)=C_\delta+iD_\delta,\qquad
 L_\delta=-2D_\delta\ge c\delta W^2,
 \qquad
 T_\delta=\delta^{-1}W^{-1}L_\delta W^{-1}
             =2B'(t)+O(\delta^2)\ge c I .
\]
All inequalities use the associated weighted forms on \(\mathcal V\). Constants may change between estimates. For fixed source \(s\) and \(\psi\in\mathcal H\), write \(u_\delta(t)=U_\delta(t,s)\psi\) and \(u(t)=V(t,s)\psi\). On forward compact time segments, \(u_\delta\in L^2_t\mathcal V\cap C_t\mathcal H\), \(u'_\delta\in L^2_t\mathcal V^*\), and
\[
 i u_\delta'=A_\delta u_\delta,\qquad
 \|u_\delta(t)\|^2+\int_s^t\langle u_\delta,L_\delta u_\delta\rangle\,dr
                   =\|\psi\|^2 .
 \tag{1}
\]
The common-shift boundary theorem gives strong \(L^2_t\mathcal H\) convergence \(u_\delta\to u\) for every fixed Hilbert input. The positive measures
\(\langle u_\delta,L_\delta u_\delta\rangle\,dt\) converge locally to a unique measure \(\mu=-\partial_t\|u\|^2\), where the derivative is in distributions. They differ from \(2\delta\langle Wu_\delta,B'(t)Wu_\delta\rangle dt\) by \(O(\delta^2)\) in total variation by (1). All results below concern compact time supports in the simple-root postcritical region, after the fixed source.

Fix a compact strictly postcritical interval \(I\) in the first-transition neighborhood. Use \(x=q_2\), \(\xi=\xi_2\), and \(U=(q_1,\xi_1)\). Both pure second-mode characteristic rays have nonzero \(q_2\) component. Write \(p(t,y)=P_4(t,0,1,y)\), where \(P_4\) denotes the homogeneous quartic Weyl symbol in the fixed quadratures. Its outgoing and incoming slopes are \(y_o,y_i\), with gradients \(g_o=p_y(t,y_o)>0>p_y(t,y_i)=g_i\). Positivity of the time drift gives \(p_t(t,y)>0\) at the roots, hence
\[
 y_o'=-p_t(t,y_o)/g_o<0,\qquad y_i'=-p_t(t,y_i)/g_i>0 .
 \tag{2}
\]
Both slopes are real analytic on \(I\), since the characteristic roots are simple. The mixed transverse quadratic is strictly negative definite at both.

Use the moving reference construction at each root \(y\), with either end \(\sigma x>0\), \(\sigma\in\{-1,1\}\). In its longitudinal chirp gauge, write \(g=p_y(t,y)\). The pure quartic has leading longitudinal expression \(g(x^3D_x-\tfrac32 i x^2)\), and the mixed and quadratic terms with longitudinal degree two have the form \(x^2(B_y^w+c_2)\). The degree-one raising term is \(xR_y\), with \(R_y=T_y^w+c_1\) the actual cubic transverse quadratic and its linear Wick correction. The time derivative of the chirp adds \(y'/2\) to the degree-two transverse operator
\[
 \mathcal L_y=B_y^w+c_2+y'/2 .
\]
It has an orthonormal transverse Hermite basis \(\phi_{y,n}\) with real eigenvalues \(\ell_{y,n}\) given by negative harmonic oscillator eigenvalues plus the scalar shift. In this interval the explicit shear and reciprocal dilation of the moving-channel construction, with its analytic Gaussian parameters, give analytic continuations of the transverse eigenfunctions into Schwartz space on a common sufficiently small neighborhood for each fixed \(n\). Put
\[
 \rho_{y,n}=-3/2-i\ell_{y,n}/g,\qquad
 \vartheta_{y,n,\sigma}=-\sigma(\mathcal L_y-\ell_{y,n}+ig)^{-1}
                                      R_y\phi_{y,n}.
\]
The correction is a finite Hermite expansion within two indices of \(n\). Its coefficients extend analytically because the denominators at real times have modulus at least \(|g|\), bounded below on \(I\). With a smooth cutoff supported on the indicated end, equal to one there for \(|x|\ge2\), the reference is
\[
 b_{y,n,\sigma}(t)=
   \chi_\sigma(x)e^{iy(t)x^2/2}|x|^{\rho_{y,n}(t)}
      \big(\phi_{y,n}(t)+|x|^{-1}\vartheta_{y,n,\sigma}(t)\big).
 \tag{3}
\]
Here and below the symbol \(b\) for a reference denotes a vector-valued function in the fixed configuration chart. Its spatial derivative is understood distributionally. The reference is continuous with values in \(\mathcal H\). Its combined residual
\[
 F_b=(A-i\partial_t)b
\]
belongs to \(C(I;\mathcal H)\) by the two exact cancellations at longitudinal increments two and one. The full remaining residual has transverse norm \(O(|x|^{-3/2}(1+\log |x|))\) on the end. These statements also hold for the incoming root, with its nonzero negative \(g\).

For the outgoing references use analytic continuation to the lower shift, denoted \(b_\delta^o(t)=b^o(t-i\delta)\). For the incoming references use continuation to the upper shift, \(b_\delta^i(t)=b^i(t+i\delta)\). In each case (2) implies that the imaginary part of the continued slope is positive and bounded below by \(c_I\delta\). Hence the continued chirp is a Gaussian-damped tail. The analytic coefficients, eigenfunctions and corrections continue the two cancelling coefficients exactly. In particular, with \(b_\delta\) denoting either choice,
\[
 \begin{split}
 b_\delta^o&\longrightarrow b^o,\qquad
 F_\delta^o=(A_\delta-i\partial_t)b_\delta^o\longrightarrow F_{b^o},\\
 b_\delta^i&\longrightarrow b^i,\qquad
 F_\delta^i=(A_\delta^*-i\partial_t)b_\delta^i\longrightarrow F_{b^i}
                              \quad\hbox{in }C(I;\mathcal H).
 \end{split}
 \tag{4}
\]
The upper choice uses \(A_\delta^*=A(t+i\delta)\) as a weighted form, so its derivative has the same \(-i\partial_t\) sign as the real reference. At positive shift the paths are differentiable in Schwartz space for every fixed \(\delta\). For the uniform estimates and the limits in (4), the remaining tail bounds are \(C|x|^{-3/2+C_I\delta}(1+\log |x|)e^{-c_I\delta x^2/2}\), with uniformly integrable square for sufficiently small shifts. The moving \(\rho\) and transverse coefficients contribute at most the logarithm. This is precisely why \(y'/2\) enters \(\mathcal L_y\) in both continuations. On bounded configuration intervals all terms converge in transverse Schwartz seminorms uniformly in time.

## The weak boundary distribution and its dissipative representation

For any reference \(b\) define the linear distribution in time
\[
 \mathcal B_b(u)=i\,\partial_t\langle b,u\rangle-\langle F_b,u\rangle .
 \tag{5}
\]
The scalar first pairing is continuous in time, since \(b\) is Hilbert-continuous and \(V\) jointly weak continuous and contractive. The second pairing is locally bounded. This definition does not require \(A(t)u(t)\) to be a Hilbert vector.

At positive shift the variational equation permits testing against the continued Schwartz reference and using the product rule. In the antilinear-first convention,
\[
 i\partial_t\langle b_\delta,u_\delta\rangle
     =\langle A_\delta^*b_\delta-i\partial_t b_\delta,u_\delta\rangle .
 \tag{6}
\]
For the incoming choice the vector in the first slot is exactly \(F_\delta^i\). The convergence (4) and the strong time-integrated convergence of \(u_\delta\) therefore imply
\[
 \boxed{\mathcal B_{b^i}(u)=0 .}
 \tag{7}
\]
This is a weak incoming condition for all fixed Hilbert inputs.

For the outgoing choice the same first slot is \(F_\delta^o-2iD_\delta b_\delta^o=F_\delta^o+i L_\delta b_\delta^o\). Antilinearity of the first slot gives
\[
 i\partial_t\langle b_\delta^o,u_\delta\rangle
            -\langle F_\delta^o,u_\delta\rangle
        =-i\langle b_\delta^o,L_\delta u_\delta\rangle .
 \tag{8}
\]
The right side is the weighted form pairing. Equation (4) identifies its distributional limit as \(\mathcal B_{b^o}(u)\).

We next compute the norm of this testing functional with its correct flux normalization. From here on denote outgoing channels by a single index \(j=(n,\sigma)\), with \(g=g_o>0\), and write \(b_{j\delta}=b_\delta^o\), \(F_j=F_{b_j^o}\), \(b_j=b_j^o\). For a finite smooth time-dependent coefficient vector \(f=(f_j)\), define the reference
\[
 b_f=\sum_j f_j b_j,\quad
 b_{f\delta}=\sum_j f_j b_{j\delta},\quad
 F_{f\delta}=\sum_j(f_j F_{j\delta}-if_j'b_{j\delta}) ,
\]
so \(F_{f\delta}=(A_\delta-i\partial_t)b_{f\delta}\). The real residual \(F_f\) is its uniform Hilbert limit. The real pairing matrix \(G_{jk}=\langle b_j,b_k\rangle\) is \(C^1\) in time. At the same end the common quadratic chirp cancels in the pairing, leaving integrable logarithmic derivatives of the powers and uniformly Schwartz transverse coefficients. Opposite ends are disjoint. This also shows that \(\|b_f\|^2\) is \(C^1\).

At a finite longitudinal spatial cutoff, apply the spatial Green identity to the reference with combined residual \(F_f\). In the pure quartic the limit of its boundary form at each end is \(-i g\) times the inner product of its leading transverse amplitudes. The calculation uses the leading derivatives \(D_x^k b_j=(yx)^k b_j^{\mathrm{lead}}+O_{L^2(U)}(|x|^{k-5/2})\), the sum of all principal derivative terms being \(p_y(t,y)\). The lower end reverses the sign of \(x^3\) in this principal product. Mixed quartic and lower-degree longitudinal monomials have boundary order at most \(-2\) and vanish. The transverse eigenvectors for fixed root are orthonormal, so different transverse indices give zero in the limit even though their logarithmic phases differ. The remaining time derivative contributes \(-\partial_t\|b_f\|^2\) to the twice imaginary pairing. These pairings with \(F_f\) have limits because \(F_f,b_f\in\mathcal H\). Thus the exact identity is
\[
 2\operatorname{Im}\langle b_f,F_f\rangle
       =-g\sum_j|f_j|^2-\partial_t\|b_f\|^2 .
 \tag{9}
\]
Equivalently the polarized form for constant finite \(f\) is
\[
 \langle b_j,F_k\rangle-\langle F_j,b_k\rangle
        =-ig\,\delta_{jk}-iG'_{jk}.
 \tag{10}
\]
Equation (10) is a Green formula for the combined moving residuals, valid even when the separate time and spatial actions do not belong to \(\mathcal H\).

At positive shift \(b_{f\delta}\) is Schwartz and satisfies
\(i b_{f\delta}'=A_\delta b_{f\delta}-F_{f\delta}\). Its ordinary norm equation is
\[
 {d\over dt}\|b_{f\delta}\|^2
   =-\langle b_{f\delta},L_\delta b_{f\delta}\rangle
     -2\operatorname{Im}\langle b_{f\delta},F_{f\delta}\rangle.
\]
Integrate against a smooth compactly supported time test, pass to the uniform Hilbert limits, and use (9). In particular the positive reference dissipation measures converge locally:
\[
 \langle b_{f\delta},L_\delta b_{f\delta}\rangle\,dt
       \ \longrightarrow\ g(t)\sum_j|f_j(t)|^2\,dt .
 \tag{11}
\]
The formula also bounds \(\sqrt\delta W b_{f\delta}\) in \(L^2_t\mathcal H\) on compact intervals, by the positive lower bound of \(T_\delta\). The test coefficients can be replaced by one on any compact subinterval to obtain local boundedness for each reference.

## Countable outgoing trace estimate

By (8) and the Cauchy-Schwarz inequality for the positive form \(L_\delta\), for every finite smooth coefficient test \(f\) with compact time support \(K\) inside an open interval \(O\) after the source,
\[
 \left|\int \sum_j \overline{f_j(t)}
                  \mathcal B_{b_j}(u)\right|^2
       \le \left(\int g\sum_j|f_j|^2\,dt\right)\mu(O).
 \tag{12}
\]
Initially the integral on the left means distributional pairing. To verify the bound including possible temporal atoms, use a nonnegative smooth cutoff \(0\le\eta\le1\) with support in \(O\) and equal to one near \(K\) in the two positive quadratic forms in Cauchy-Schwarz. The reference term converges by (11), and the trajectory term converges to \(\int\eta\,d\mu\le\mu(O)\). The pairing of \(\bar f\) with (8) has its distributional limit by (4). No choice of boundary values of \(u\) at exceptional times enters this estimate.

Finite sequences of smooth time tests with compact support are dense in \(L^2(O,g(t)\,dt;\ell^2)\), as \(g\) is continuous and strictly positive on the compact strict interval. The Riesz representation theorem applied to (12) shows that the individual distributions are represented by measurable functions \(B_j(t)\), with
\[
 \boxed{\displaystyle
       \sum_{n,\sigma}{|B_{n,\sigma}(t)|^2\over g(t)}\,dt\ \le\ d\mu(t).
       }
 \tag{13}
\]
For clarity, on each open \(O\) the representing function in the weighted test space has components \(B_j/g\), and squared weighted norm at most \(\mu(O)\). Uniqueness of distributional representatives gives consistent functions on overlapping intervals. Regularity of locally finite measures then yields (13) for all Borel subsets of the strict interval. The same argument applies to either first-oscillator parity sector, or to the full Hilbert space. The bound is finite without requiring a finite occupation source, since (1) and the strong time-integrated limit hold for every Hilbert vector.

In particular each scalar \(\langle b_j,u\rangle\) is locally absolutely continuous; equation (5) identifies its distributional derivative by the sum of a locally square-integrable function and a bounded function. Joint weak continuity supplies its continuous representative. The squared amplitude in (13) can be interpreted as an outgoing-channel density in the pure-ray references, with phase convention \(c_j=iB_j/g\). The Green normalization of this phase convention appears in the initial-reference average (17). Formula (13) bounds these reference coefficients in the flux norm \(\int g\sum|c_j|^2\).

## Separation of the two spatial ends in the dissipation measure

The phase-space dissipation theorem gives additional end-resolved control. Denote by \(\mu_\sigma\) the time measure of any compactified Husimi limit on a chosen pure outgoing lifted ray, normalized by (10) of that theorem, with the lift now labelled by the sign of the fixed position coordinate \(x=q_2\). The two signs of this position agree with the two lifts since the characteristic chart has \(q_2\ne0\). Relabelling relative to the amplitude chart may interchange their names. The sums satisfy \(\mu_++\mu_-=\mu\). We show for each such subsequence that
\[
 \boxed{\displaystyle
       \sum_n {|B_{n,\sigma}(t)|^2\over g(t)}\,dt\ \le\ d\mu_\sigma(t).
       }
 \tag{14}
\]

First consider a finite smooth reference mixture \(b_{f\delta}\) supported on just the end \(\sigma x>0\), and \(v^f_\delta=\sqrt\delta W b_{f\delta}\). Its phase-space measures are bounded on each compact time subinterval by (11). The normalized action \(B(t)v^f_\delta\) tends to zero strongly in time. Indeed \(\|\delta A_\delta b_{f\delta}\|\le \delta\|F_{f\delta}\|+\|\delta\partial_t b_{f\delta}\|\to0\). Here the only growing part of the time derivative is the \(x^2\) chirp derivative. The square of its norm is bounded by
\[
 C_I\int_1^\infty r^{1+C_I\delta}e^{-c_I\delta r^2}\,dr
                     \le C_I'\delta^{-1-C'_I\delta} .
\]
Multiplying by \(\delta^2\) makes this bound vanish. The remaining logarithmic and transverse derivatives have bounded norm. The proof of normalized action convergence from the phase-space theorem now applies verbatim, splitting at total occupation \(\lfloor\delta^{-1/2}\rfloor\) and using the strong uniform Hilbert limit of \(b_{f\delta}\). Hence every subsequential phase-space measure of \(v^f_\delta\) is supported on the characteristic sphere.

The same normalized observable identity as in that theorem applies to the forced path \(b_{f\delta}\) with source term \(iF_{f\delta}\) in its first derivative. Its sole extra term in the expectation derivative is \(2\operatorname{Re}\langle b_{f\delta},iM_\delta F_{f\delta}\rangle\) with the real bounded self-adjoint observable \(M_\delta\). This term tends to zero in time-integrated absolute value because \(M_\delta\) tends strongly to zero, \(b_{f\delta}\) and \(F_{f\delta}\) converge uniformly in \(\mathcal H\), and the multipliers are uniformly bounded. All normalized commutator and damping estimates of the phase-space theorem are unaltered, using the reference bound on \(\sqrt\delta W b_{f\delta}\). Its slope multiplier therefore forces these reference phase-space measures onto the two pure outgoing lifts as well. This uses the phase-space theorem only as a local forced-expectation argument.

The vector \(v^f_\delta=\sqrt\delta W b_{f\delta}\) is supported on \(\sigma x\ge1\), since \(W\) is a differential harmonic oscillator and does not enlarge support. The coherent-state phase-space measures of these vectors have zero limiting mass at the opposite lift. To see this, the opposite lift has the sign \(-\sigma\) for \(q_2/|Z|\), bounded away from zero on a small angular neighborhood. In physical phase radius \(|Z|\ge M\), its coherent-state center obeys \(-\sigma q_2\ge c_I M\). Integrating the squared coherent overlaps over all momenta yields a Gaussian convolution of the configuration-space density. By the positive-end support, the integral over centers with \(-\sigma q_2\ge c_I M\) is bounded by \(C e^{-c'_I M^2}\|v^f_\delta\|^2\). This follows by the one-coordinate Gaussian tail bound and the exact coherent marginal identity. The mass of each bounded physical phase set vanishes as before because the fixed occupation projections of \(v^f_\delta\) tend to zero. Integrating in time and then sending \(M\to\infty\) proves the assertion even at zero compactified radius. Thus all subsequential measures of this reference family are supported on its own outgoing lift.

Choose a real smooth angular filter \(j_\sigma\) equal to one near its chosen lift and zero near the opposite lift, smoothly cut off near the physical phase origin, and let \(J_\sigma=j_\sigma^w\). All its time and symbol derivatives are bounded on the compact strict interval. The normalized Weyl and Husimi comparison in the phase-space theorem implies
\[
 \|(1-J_\sigma)v^f_\delta\|_{L^2_t\mathcal H}\longrightarrow0 .
\]
In fact the principal squared symbol is \((1-j_\sigma)^2\) and the composition remainder has negative Shubin order. Every possible reference phase-space measure integrates that squared symbol to zero. Also \([T_\delta,J_\sigma]v^f_\delta\to0\) strongly in time. The leading term \([2B'(t),J_\sigma]\) has negative order by the degree-zero symbol calculus, uniformly compact in time, and the operator remainder is \(O(\delta^2)\). Strong convergence to zero follows from uniform compactness and the vanishing fixed occupation projections of the references.

Now write \(v_\delta=\sqrt\delta W u_\delta\). Against finite smooth tests supported on this end the right side of (8) equals the cross form \(-i\langle v^f_\delta,T_\delta v_\delta\rangle\) integrated in time. Inserting \(J_\sigma\) on \(v_\delta\) changes the integral by a vanishing error. Indeed the difference has first slot \((1-J_\sigma)T_\delta v^f_\delta\), which tends to zero in time-integrated Hilbert norm by the preceding two bounds and the uniform boundedness of \(T_\delta\). The other factor \(v_\delta\) is bounded by (1).

On the chosen subsequence of \(v_\delta\), the positive quadratic form \(\langle J_\sigma v_\delta,T_\delta J_\sigma v_\delta\rangle\,dt\) converges locally to \(\mu_\sigma\). Its order-zero principal symbol is \(2 j_\sigma^2 p_t/w^2\), where \(w=|Z|^2/2\), and the uniform negative-order and \(O(\delta^2)\) remainders vanish. The phase-space theorem gives the pure outgoing support, where the two values of \(j_\sigma^2\) are one and zero. The normalization is exactly that theorem's time dissipation weight. After insertion of \(J_\sigma\), Cauchy-Schwarz for the positive bounded \(T_\delta\), (11) for the reference, and a nonnegative time cutoff prove (12) with \(\mu_\sigma\) and the single-end index set. The same Riesz argument proves (14). This conclusion holds for every possible sign-split subsequence, while the sum \(\mu\) is already unique.

## Positive initial trace rate on a finite channel span

Suppose the source \(s\) is itself strictly postcritical and in the moving-reference interval. Let \(a=(a_j)\) be a nonzero finite, time-independent coefficient vector, and start with \(\psi=b_a(s)=\sum_j a_j b_j(s)\). The public moving-reference identity gives
\[
 b_a(t)=V(t,s)b_a(s)+i\int_s^t V(t,r)F_a(r)\,dr .
 \tag{15}
\]
For this identity one may also pass the ordinary forced variation formula for \(b_{a\delta}\) to the real weak limit. The source and target pairings converge by contractivity, (4) and pointwise scalar boundary continuity. The integral exists as a Hilbert-vector Bochner integral by weak continuity and separability. Equation (15) needs only the joint weak family.

For fixed \(F_a(s)\), the continuous diagonal pairings of \(V\) and its contraction bound show
\[
 \sup_{s\le r\le s+h}\|V(s+h,r)F_a(s)-F_a(s)\|\longrightarrow0.
\]
Indeed the square of the norm difference is at most
\(2\|F_a(s)\|^2-2\operatorname{Re}\langle F_a(s),V(s+h,r)F_a(s)\rangle\).
Continuity of \(F_a\) allows its replacement by \(F_a(r)\). Therefore
\[
 u(s+h)=b_a(s+h)-ih F_a(s)+o(h)\quad\hbox{in }\mathcal H.
 \tag{16}
\]

The trace bound is integrable down to the source \(s\). Apply (13) on increasing open intervals approaching \(s\), using the uniform dissipation mass bound in (1), and the strict positivity of \(g\) in an interval containing \(s\). Each continuous scalar \(\langle b_j,u\rangle\) is consequently absolutely continuous there up to \(s\). The boundary value at the source is fixed by weak continuity and \(V(s,s)=1\). With the polarized Green relation (10) and (16) the trace averages have the exact limit
\[
 \begin{split}
 {1\over h}\int_s^{s+h} B_j(t)\,dt
 &= {i\over h}\big(\langle b_j(s+h),u(s+h)\rangle
                       -\langle b_j(s),b_a(s)\rangle\big)
                  -{1\over h}\int_s^{s+h}\langle F_j,u\rangle\,dt\\
 &\longrightarrow i G'_{ja}(s)
                    +\langle b_j(s),F_a(s)\rangle
                    -\langle F_j(s),b_a(s)\rangle
                 =-ig(s)a_j .
 \end{split}
 \tag{17}
\]
Here \(G_{ja}=\sum_k G_{jk}a_k\). The factor \(-i\) is fixed by the antilinear-first spatial Green form.

Apply (13), then Cauchy-Schwarz in time with weight \(g\) on each index belonging to the finite span of \(a\). This proves
\[
 \mu((s,s+h))\ \ge\
      {\sum_{j\in\operatorname{supp}a}|\int_s^{s+h} B_j(t)\,dt|^2
                  \over\int_s^{s+h} g(t)\,dt},
 \qquad
 \liminf_{h\downarrow0}{\mu((s,s+h))\over h}
                     \ge g(s)\sum_j|a_j|^2>0 .
 \tag{18}
\]
The same estimate using (14) holds separately for the portion supported on each end, when measured along any sign-split subsequence on a forward strict neighborhood. In particular nonzero finite outgoing-channel data give positive time dissipation, independently of any exceptional pointwise limiting norm. The reference map on a finite span is injective, either from the orthonormal leading transverse amplitudes or from the diagonal Green form. For any fixed finite span the convergence in (17) holds uniformly on its unit coefficient sphere by finite dimensionality and linear dependence on the input. Thus the dissipation bound is strictly positive on the entire nonzero span at all sufficiently short positive durations.

These trace estimates establish a weak incoming condition and control all countably many pure-ray transverse amplitudes of outgoing dissipation. Full saturated equality in (13) would additionally require control of the parts of the scaled quantum dissipation not detected by any fixed transverse channel. Angular concentration on the pure outgoing ray alone permits transverse occupation growing sublinearly relative to the total occupation, and gives no such completeness estimate. The result leaves the all-time composition problem and the forward loss at the critical source open.

## Finite coefficient replay

Run the accompanying Python script with mpmath and the three pinned preceding coefficient and channel scripts. The named arguments are `--two`, `--channels`, and `--moving` if their directories differ. It checks the stored SHA256 digests of all three inputs. At the actual reading \(X=0.02746\), with \(M=a_{\rm rad}=\lambda=1\), the physical Green gradients are approximately \(0.0001620958710\) and \(-0.0001628707478\). The positive damping speeds for the outgoing lower continuation and incoming upper continuation are approximately \(255.8120343\) and \(183.7778376\). The shifted slope test uses three small imaginary shifts and the physical analytic roots. It includes the moving chirp term \(y'/2\) in each transverse operator. At both roots and both ends the exact coefficient formulas and the Hermite ladder calculation verify the two leading cancellations for transverse indices \(0,1,4,9\), with residuals below \(2.2\times10^{-77}\) in 85-decimal arithmetic. An exact rational finite-span check verifies the polarized flux normalization. The proof of the countable trace inequality and the limiting end separation uses the variational and phase-space arguments above.
