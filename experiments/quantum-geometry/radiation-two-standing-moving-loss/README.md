# Moving quantum boundary channels and strict norm loss for coupled standing radiation modes

The actual two-standing-mode ADM radiation polynomial with wave numbers one and two has a unique joint weak real propagator \(V\) of the hard total-occupation sections across the principal transition, and a contractive variational propagator \(U_\delta\) at small lower common time shifts. We use its strictly postcritical outgoing rays to construct explicit time-dependent Hilbert-space tails. Every fixed transverse oscillator quantum number at either spatial end gives a positive initial squared-norm loss rate for \(V\), including the actual cubic interaction. Finite total-occupation inputs with strict loss follow by density.

[Coupled principal drift and weak propagation](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Single-mode manufactured outgoing reference](https://github.com/the-omega-institute/trureturing-experiments/issues/2476)

## Fixed canonical coordinates

Use the increasing analytic time coordinate \(\tau\) and scalar shift of the principal drift certificate. Denote the transformed real Weyl polynomial by \(H_\tau\). Its principal time derivative is positive away from the origin. Work throughout in the fixed physical curvature quadratures \(x=q_2,\xi=\xi_2\) and \(U=(q_1,\xi_1)\). The physical amplitude chart has inverse \(q_2=-(A_2+W_2/3)/(d_2 b_2)\). The repeated direction near \(W_2/A_2=1.357\) has nonzero \(q_2\), so both nearby simple pure second-mode characteristic slopes lie in this fixed position chart. A real longitudinal linear canonical change \(x'=a x+b\xi,\xi'=c x+d\xi\) with \(ad-bc=1\) changes the slope derivative by the positive factor \((a+by)^{-2}\). Similarly, the mixed transverse quadratic at a ray is transformed by congruence and a positive scale factor.

Fix a compact strictly postcritical interval sufficiently close to the crossing where the outgoing root \(y(\tau)\) of \(p(\tau,y)=H_{4,\tau}(0,1,y)\) is simple, \(g=p_y(\tau,y)>0\), and the mixed transverse quadratic is negative definite. The principal drift certificate gives \(p_\tau(\tau,y)>0\), thus
\[
y'=-p_\tau/g<0 .
\tag{1}
\]
All these strict inequalities have uniform margins on this compact interval \(I\).

Under the longitudinal shear \(\xi=\eta+yx\), the symbol has the exact form
\[
\begin{aligned}
H_{4,\tau}&=g x^3\eta+h_2x^2\eta^2+h_3x\eta^3+h_4\eta^4
+x^2B(U)+x\eta C(U)+\eta^2D(U)+E_4(U),\\
H_{3,\tau}&=xT(U)+\eta S(U),\\
H_{2,\tau}&=c_2x^2+c_{11}x\eta+c_{02}\eta^2+E_2(U),\\
H_{1,\tau}&=c_1x+d_1\eta,\qquad H_{0,\tau}=c_0.
\end{aligned}
\tag{2}
\]
All coefficients are analytic. \(B,C,D,T,S,E_2\) are transverse quadratics and \(E_4\) is quartic. The form follows from the exact bidegrees of the interaction and the Wick-to-Weyl contractions. The shear is used to compute the action on the longitudinal chirp, with its time derivative included below.

## Time-dependent reference

Set \(L_\tau=B_\tau^w+c_2+y'/2\), \(R_\tau^{(1)}=T_\tau^w+c_1\). The \(y'/2\) term comes from \(-i\partial_\tau\) acting on \(e^{iyx^2/2}\). For \(B=aq_1^2+2bq_1\xi_1+d\xi_1^2\), \(d<0\), completing the square and making a canonical reciprocal dilation with fourth power \(d/(a-b^2/d)>0\) transforms \(B^w\) into \(-\beta(q_1^2+D_{q_1}^2)\), \(\beta=\sqrt{ad-b^2}>0\). The corresponding normalized Schwartz eigenfunctions \(\phi_n\) in the fixed chart obey
\[
L_\tau\phi_n=\lambda_n\phi_n,\qquad \lambda_n=c_2+y'/2-\beta(2n+1).
\]
The chirp and dilation formulas for these Hermite functions extend holomorphically on a sufficiently small complex neighborhood of \(I\), choosing the same analytic roots of the scale factors there. The Gaussian transverse decay coefficient retains positive real part on that neighborhood. This provides bounded fixed Schwartz seminorms there for every fixed \(n\). The eigenvector equation continues analytically.

For end \(\sigma=\pm1\), define
\[
\rho=-3/2-i\lambda_n/g,\qquad
\psi=-\sigma(L_\tau-\lambda_n+ig)^{-1}R_\tau^{(1)}\phi_n .
\tag{3}
\]
In the diagonalizing transverse coordinates, the quadratic \(R_\tau^{(1)}\) has Hermite bandwidth two. Thus the inverse is a finite expansion with denominators \(\lambda_m-\lambda_n+ig\) for \(|m-n|\le2\). These are nonzero on \(I\), with modulus at least \(g\), and continue analytically on a smaller neighborhood. Here analytic continuation uses the finite expansion coefficients, given by conjugating the quadratic polynomial with the linear canonical map and using the fixed Hermite ladder formulas.

Write \(r=|x|\), with a smooth real cutoff \(\chi_\sigma\) supported on the indicated end and one for \(r\ge2\) on that end. Put
\[
u(\tau)=\chi_\sigma e^{iyx^2/2} r^\rho(\phi_n+r^{-1}\psi).
\tag{4}
\]
This is strongly continuous in Hilbert norm. At real times its squared norm is
\[
N(\tau)=\int_{\sigma x>0}\chi_\sigma^2r^{-3}
          \|\phi_n+r^{-1}\psi\|^2\,dx .
\tag{5}
\]
In particular \(N\) is continuously differentiable.

The combined residual \(F=(H_\tau-i\partial_\tau)u\) is Hilbert-valued and strongly continuous. On the tail, the longitudinal Weyl term \(g(x^3 D_x-\tfrac32 ix^2)\) and \(x^2L_\tau\) give the coefficient \((-ig(\rho+3/2)+L_\tau)\phi_n=0\) at exponent \(\rho+2\). Acting on the correction and including \(xR_\tau^{(1)}\) gives \((L_\tau-\lambda_n+ig)\psi+\sigma R_\tau^{(1)}\phi_n=0\) at exponent \(\rho+1\). Both cancellations include the time derivative of the chirp on the entire amplitude. Every other monomial \(x^a\eta^b\) of (2) satisfies \(a-b\le0\). Its Weyl commutations give products of coefficient derivatives and longitudinal amplitude derivatives with net exponent at most \(\operatorname{Re}\rho+a-b\). The remaining time derivatives give at most a factor \(1+\log r\). The transverse polynomial and time-derivative norms are bounded by fixed Schwartz seminorms. Consequently \(F\) is bounded in transverse norm by \(Cr^{-3/2}(1+\log r)\), with bounded compact cutoff terms. This proves the claimed continuity by dominated convergence.

Use now \(z=\tau-i\delta\) in every analytic coefficient of (4), producing \(u_\delta(\tau)\). By (1) the imaginary part of \(y(z)\) is at least \(c_I\delta>0\) for sufficiently small positive \(\delta\). The chirp thus damps the tail. The real part of \(\rho(z)\) is at most \(-3/2+C_I\delta\). The time derivative of a holomorphic coefficient evaluated at \(z\) equals its complex derivative there. Both cancellations continue analytically, and \(F_\delta=(H_{\tau-i\delta}-i\partial_\tau)u_\delta\) obeys the uniform transverse norm bound
\[
C r^{-3/2+C_I\delta}(1+\log r)e^{-c_I\delta r^2/2}.
\]
For each positive shift \(u_\delta\) and its time derivative are Schwartz. For sufficiently small shifts the tail bound has a common integrable square. Convergence on each bounded longitudinal interval is uniform in \(\tau\) in transverse norm. Hence
\[
u_\delta\to u,\qquad F_\delta\to F\quad\text{in }C(I;L^2).
\tag{6}
\]

## Forced weak propagation

At every fixed lower shift the variational propagator is contractive and the finite total-occupation sections converge strongly. Its scalar weak boundary values at every fixed real pair are the unique real family \(V\). This last fact follows from the analytic scalar common-shift argument. At a fixed ordered pair, finite-section scalar holomorphic functions are uniformly bounded on a lower half-disk of common shifts, converge at its real diameter to the continuous scalar pairing of \(V\), and converge in its interior to the pairing of the shifted family. Apply the harmonic measure formula to the real and imaginary parts on a smaller half-disk. Near an interior point of the diameter the harmonic measure of the semicircle and the part of the diameter outside any fixed neighborhood tends to zero. Bounded convergence of the real diameter values and continuity of their limit give pointwise convergence of the interior limiting function to that boundary value. The drift holds on an open neighborhood of the real compact interval, which allows fixed endpoint pairs as well.

For each fixed \(\delta>0\), variation of constants gives
\[
u_\delta(\tau)=U_\delta(\tau,s)u_\delta(s)
+i\int_s^\tau U_\delta(\tau,r)F_\delta(r)\,dr.
\]
This can be justified first in the finite total-occupation section. The omitted crossing action tends uniformly to zero for the manufactured Schwartz path since the generator has finite occupation increments and at most quadratic occupation growth. The finite identity then passes to the shifted family by strong convergence and the contraction bound. Using (6) and weak boundary convergence in the scalar pairings gives the exact real Hilbert-vector relation
\[
u(\tau)=V(\tau,s)u(s)+i\int_s^\tau V(\tau,r)F(r)\,dr .
\tag{7}
\]
The integral exists by separability, joint weak continuity and the norm bound. The proof requires only the established real joint weak family and does not assume its all-time ordered composition.

For a fixed source \(s\), contractivity and joint weak continuity at \(V(s,s)=1\) imply
\[
\sup_{s\le r\le s+h}\|V(s+h,r)F(r)-F(s)\|\to0 .
\]
Indeed the squared difference using the fixed vector \(F(s)\) is at most \(2\|F(s)\|^2-2\operatorname{Re}\langle F(s),V(s+h,r)F(s)\rangle\). Replacing it with \(F(r)\) adds a uniformly vanishing term by strong continuity. Therefore (7) gives
\[
V(s+h,s)u(s)=u(s+h)-ihF(s)+o(h).
\tag{8}
\]

## Exact initial norm loss

Use inner products antilinear in the first argument. Integrate the expression for \(F\) against \(u\) with a longitudinal truncation at radius \(M\) and the full transverse integral. At each cutoff the spatial Green identity has only longitudinal boundary terms, since the transverse vectors are Schwartz. A pure longitudinal monomial \(a_jx^{4-j}D_x^j\) contributes the leading skew pairing \(-ia_jx^{4-j}\sum_{k=0}^{j-1}\langle D_x^ku,D_x^{j-1-k}u\rangle\). In (4) the leading derivatives are \((yx)^k e^{iyx^2/2}r^\rho\phi_n\); differentiation of the amplitude and the inverse-radius correction produces terms at least one longitudinal power lower. Since \(\|\phi_n\|=1\) and \(\operatorname{Re}\rho=-3/2\), the limit of the upper-end leading pairing is \(-ia_jj y^{j-1}\). At the negative end the sign from \(x^3\) cancels the reversed boundary orientation. Coefficient derivatives and Weyl corrections lower the power, and all terms of longitudinal degree at most two give vanishing boundary contributions. The sum of the limits is \(-ip_y=-ig\).

The temporal part gives minus the derivative of the truncated squared norm. The real phases cancel in that norm and (5) permits dominated differentiation. Hence the truncated \(\langle u,F\rangle\) converges, and
\[
2\operatorname{Im}\langle u(s),F(s)\rangle=-g(s)-N'(s).
\tag{9}
\]
The separate terms \(H_\tau u\) and \(\partial_\tau u\) need not be Hilbert-valued. This computation uses the combined Hilbert residual. Expanding the squared norm in (8) using strong continuity and differentiability of \(N\) now gives
\[
\boxed{\displaystyle
\lim_{h\downarrow0}
\frac{\|u(s)\|^2-\|V(s+h,s)u(s)\|^2}{h}=g(s)>0 .}
\tag{10}
\]
Each fixed channel therefore has strict loss at all sufficiently close later targets. At each such target, the squared norm deficit is a continuous quadratic functional of the initial state, so density gives a finite total-occupation vector with strict loss. Both transverse parities are covered by choosing the corresponding \(n\). Undoing the time change multiplies the positive rate by its local positive derivative, while removal of the scalar phase preserves the squared norm.

## Infinite-rank defects at finite time separations

The construction is linear on every finite collection of transverse channels and spatial ends of the same outgoing root. Its references have jointly continuous Hilbert residuals. In the Green identity the leading transverse pairing is diagonal, since the eigenfunctions of the negative transverse oscillator are orthonormal. Different end cutoffs have disjoint support. Thus for a finite coefficient vector \(a\) and the corresponding sum \(u_a(\tau)\), the same calculation gives
\[
 \lim_{h\downarrow0}\frac{\|u_a(s)\|^2-\|V(s+h,s)u_a(s)\|^2}{h}
     =g(s)\sum_j |a_j|^2 .
\tag{11}
\]
The reference map is injective because cancellation of its leading finite-channel tail would require all its orthonormal coefficients to vanish (equivalently, the positive right side of (11) would vanish). By polarization the quadratic forms in (11) converge entrywise on each fixed finite-dimensional coefficient space and therefore uniformly on its unit sphere. For sufficiently small \(h>0\), the defect \(1-V(s+h,s)^*V(s+h,s)\) is strictly positive on that finite-dimensional initial subspace.

Let the source \(s\) belong to the strict postcritical neighborhood of the construction and \(t>s\) be any later target in the drift interval. The previous weak-limit theorem gives the ordered composition identity for all ordered endpoints at almost every middle time. Choose such a middle time \(r\) strictly between \(s\) and \(t\), sufficiently close to \(s\) to retain the finite-dimensional strict defect. Contractivity gives
\[
 1-V(t,s)^*V(t,s)\ \ge\ 1-V(r,s)^*V(r,s).
\]
The dimensions of the initial channel subspaces can be arbitrarily large. Thus the forward positive norm defect has infinite rank for every such pair, including within each transverse parity sector.

Time reversal replaces the analytic generator by \(\widetilde H(\sigma)=-H(-\sigma)\), with \(\widetilde H'(\sigma)=H'(-\sigma)\). Finite-section adjoint reversal implies that the corresponding real weak family equals the adjoint of \(V\) with time arguments reversed. Its outgoing root is the original incoming pure second-mode root. The derivative in the slope variable is now strictly positive, and the transverse quadratic is positive definite. The same chirp and dilation construction applies, now with oscillator eigenvalues \(c_2+y'/2+\beta(2n+1)\). Its initial loss rate is the negative of the original incoming slope derivative, hence positive. Applying (11) and the reversed composition identity proves that \(1-V(t,s)V(t,s)^*\) has infinite rank for every original strictly postcritical target \(t\) in the indicated neighborhood and every earlier source \(s<t\) in the drift interval. This includes critical and precritical sources. In particular the crossing maps are not coisometries.

The complete time-dependent boundary-domain classification, exact pointwise norm balance for arbitrary inputs, all-time composition, compactness and the forward defect for critical or precritical sources remain open.

## Replay

The accompanying Python script uses mpmath and the pinned two-standing coefficient and frozen-channel scripts. Supply their paths using --two and --channels if the directories are separate. The script reconstructs the physical Weyl symbol at \(X=0.02746\), \(M=a_{\rm rad}=\lambda=1\), with \(t_*=t\) so that the time-change factor and its inverse are one at the reading. It computes the outgoing slope and its time derivative from the implicit binary quartic root and the actual canonical change of slope. In the physical chart the slope is approximately \(6.84754793086804\), its time derivative \(-255.812034328382\), and the flux coefficient \(0.000162095871022578\). It includes the time derivative of the chirp in the sheared coefficient and verifies the cancellations for channels \(n=0,1,4,9\) at both ends. The analytic proof supplies the combined residual estimate and the norm-loss identities.
