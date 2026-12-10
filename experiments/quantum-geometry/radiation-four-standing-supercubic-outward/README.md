# Outward quantum capture with transverse energy growing with radius

In the four-standing radiation model, the two moving-well families capture outward packets throughout a range of radii larger than the cubic scale. The allowed physical transverse norm grows as \(\sqrt{x}\), where \(x\) is the longitudinal position on a positive-cubic critical ray. The estimate extends the compact cubic-scale outward result to a growing transverse energy window. A separate spectral comparison covers larger outgoing shells up to an arbitrarily small fixed fraction of the outer radius.

Use the positive analytic drift clock, with first critical reading \(c\), fixed strict source \(t_0=c-r\), and \(h=c-t\). Write \(A(t)\) for the actual degree-four real Weyl Hamiltonian. In a fixed canonical chart of a positive-cubic ray, the longitudinal pair is \(x,\eta\) and the three transverse pairs are \(U\). The critical quartic equals
\[
 -x^2(a\eta^2+B(U))+x C_3(\eta,U)+C_4(\eta,U),\qquad a>0,\quad B>0,
\]
and the critical cubic on the ray equals \(Cx^3\), \(C>0\). The opening axial coefficient is \(-\kappa h+O(h^2)\), and \(A_t\ge d|z|^4-D\) in this chart. The symbol includes all lower Weyl rows. Write \(P_{\rm out}(t_0)\) for the projection onto the two known moving oscillator families transported to this source reading. The spectral-capture and compact outward proofs are pinned to SHA-256 6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211 and ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a. The classical angular equations are those of SHA-256 29298b49974937821c76396c09d4ddab616bf3fd28784641786acad7c33d877f. [Classical outward passage](https://github.com/the-omega-institute/trureturing-experiments/pull/2721) · [Spectral capture](https://github.com/the-omega-institute/trureturing-experiments/pull/2742) · [Compact outward capture](https://github.com/the-omega-institute/trureturing-experiments/pull/2751)

Fix \(5/6<\alpha<6/7\), write \(\rho=r^{-\alpha}\). For sufficiently large fixed \(M\) and sufficiently small fixed \(b_0,f_0,u>0\), the following outward region has vanishing coherent-state probability on every unit vector orthogonal to \(P_{\rm out}(t_0)\), uniformly as \(r\downarrow0\):
\[
 \begin{split}
  M r^{-2/3}\le x\le \rho/2,\qquad \eta/\sqrt x<0,\qquad
  B(U/\sqrt x)\le b_0,\qquad
  r A(t_0,z)/x^{3/2}\ge-u/2,\qquad A(t_0,z)\le f_0 x^3 .
 \end{split}                                                        \tag{1}
\]
For \(\alpha=17/20\) the bound on this probability is \(O(r^{1/40})\). The coherent variables are the fixed physical unit oscillator variables, expressed in the constant canonical ray chart.

The angular bounds required to test (1) follow from the energy condition. The second projective null line lies in the symplectic orthogonal of the first and so has \(\eta=0\) in this chart. Its transverse \(U\) component is nonzero because the two lines are distinct. In (1), \(|U|/x\to0\), and the opening drift and the lower bound \(A(t_0,z)\ge-u x^{3/2}/(2r)\) give \(p_c(z)\le C(\langle z\rangle^3+u x^{3/2}/r)\le C'\langle z\rangle^3\). For the last inequality use \(r x^{3/2}\ge M^{3/2}\) and \(x\lesssim |z|\). Thus all limiting phase directions of (1) lie on the first line, oriented by \(x>0\). In that cone \(|z|\lesssim x\) and \(p_c(z)\gtrsim x^2|(\eta,U)|^2\). The same estimate now gives \(|\eta|\lesssim\sqrt x\), uniformly. This rules out remote momentum branches in the use of the bounded angular box. [Symplectic orthogonality of the critical lines](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## Material derivative with an outward transverse cutoff

Use time \(\tau=(t-t_0)/r\), \(0\le\tau\le1/2\), and write \(D_\tau=r(\partial_t+\{\cdot,A\})\) for the scalar material derivative. In the angular variables \(y=\eta/\sqrt x\) and \(Z=U/\sqrt x\), put
\[
 v=h x,\qquad f=A(t,x,\eta,U)/x^3,\qquad
 j=(A(t,x,\eta,0)-A(t,x,\eta,U))/x^3 .
\]
On any fixed bounded angular box, for \(x\gtrsim Mr^{-2/3}\) and \(x\le 3\rho\), one has
\[
 \begin{split}
 f&=C-\kappa v-a y^2-B(Z)+O(x^{-1/2}+h\sqrt x+h^2 x),\\
 f_y&=-2a y+O(x^{-1/2}+h\sqrt x+h),\\
 D_\tau j&=r x^{3/2}\bigl(-f_y j+O(x^{-1/2}+h\sqrt x+h)\bigr).
 \end{split}                                                        \tag{2}
\]
The pure higher opening row is \(O(h^2x)\) in \(f\) and independent of \(y,Z\). It cancels from \(j\), as does the pure axial cubic. To check the last line, use angular time with \(d\omega/dt=x^{3/2}\). The transverse fast bracket vanishes exactly because \(j_Z=-f_Z\). The angular equations give \(Z'=\sqrt{x}\,\mathbb J f_Z-f_y Z/2\), \(v'=v(f_y-(hx^{3/2})^{-1})\), and \(y'=-3f-v f_v+Z\cdot f_Z/2\), where prime denotes increasing \(\omega\). The remaining derivatives of \(j-B(Z)\) in \(y,Z,v\partial_v,h\partial_h\) have size \(O(x^{-1/2}+h\sqrt x+h)\). The first term comes from the \(x\)-linear quartic and the cubic \(x^2\)-linear normal rows. The changed \(x^3\)-linear normal quartic costs \(h\sqrt x\), the changed \(x^2\)-quadratic normal row costs \(h\), and all other rows are bounded by these. On the support \((hx^{3/2})^{-1}\) is bounded uniformly. Thus the \(-f_y Z/2\) term gives \(-f_y j\) up to the stated error. All estimates also hold after fixed derivatives in the angular variables and \(x\partial_x\) at fixed \(t\), by the same finite monomial estimates.

Take small \(b_1,f_1>0\) and use a nonincreasing cutoff in \(j\), one for \(j\le b_1\) and zero for \(j\ge2b_1\). Use a nonincreasing cutoff \(g_+(f)\) equal to one for \(f\le f_1\) and zero for \(f\ge2 f_1\). Finally put \(k_-=r A/x^{3/2}\), and choose a nondecreasing cutoff \(g_-(k_-)\) equal to one for \(k_-\ge-u/2\) and zero for \(k_-\le-u\), with \(u>0\) small. Take \(b_0<b_1\), \(f_0<f_1\), with fixed margins. The retained energy and action bounds place \(|y|\) close to \(\sqrt{C/a}\) by (2). Indeed the lower energy bound gives \(f\ge-u/(rx^{3/2})\), and \(rx^{3/2}\) is bounded below by a large fixed constant on the support. Choose a smooth negative momentum cutoff \(S(y)\) containing this whole negative branch, and a smooth bounded angular transverse cutoff \(T(Z)\) whose transition lies beyond the \(j\)-cutoff by a fixed margin in \(B(Z)\). Their material derivative terms vanish in the product. This uses \(j=B(Z)+o(1)\) on the bounded annulus of the transverse cutoff, even if the exact \(j\)-level has other components at large \(Z\).

On the retained branch \(f_y\ge d_1>0\) and \(D_\tau x=r x^{5/2} f_y\). The derivative of the \(j\) factor is nonnegative because \(j>0\) on its transition and (2) makes \(D_\tau j<0\) there. The derivative of \(g_-\) has the same sign since
\[
 D_\tau k_-=r^2 A_t/x^{3/2}-(3/2)r x^{3/2} f_y k_-\ \ge0
 \quad\text{on its negative transition}.
\]
The physical drift is nonnegative there, as the phase radius tends to infinity uniformly. Also \(D_\tau f=r A_t/x^3-3r x^{3/2}f_y f\) is negative on the \(g_+\) transition, since \(A_t\lesssim x^4\) and \(x\to\infty\). Hence its cutoff derivative is nonnegative as well.

Choose \(0<d_2<3d_1/2\) and a nonincreasing cutoff \(\Gamma\) equal to one up to \(2M^{-3/2}\) and zero from \(3M^{-3/2}\) on. Its argument is \(x^{-3/2}/r+d_2\tau\). Its material derivative has favorable sign because \(D_\tau(x^{-3/2}/r)=-(3/2)f_y\). The factor restricts \(x\gtrsim Mr^{-2/3}\) and vanishes identically from the fixed \(\tau_1=3M^{-3/2}/d_2<1/2\) on. Let \(\Theta(x/\rho)\) be nonincreasing, one for \(x/\rho\le1\) and zero for \(x/\rho\ge2\). Define
\[
 b=\Gamma(x^{-3/2}/r+d_2\tau)\Theta(x/\rho)\,
          S(y)T(Z)\chi_j(j)g_-(k_-)g_+(f) .
\]
It extends by zero to \(x\le0\). The exact lower gate in (1) puts the entire launch set on the plateau of \(g_-\), so \(b(0)=1\) there. Choose a smooth enlarged annular cutoff \(q\), equal to one near the radial transition of \(b\) on the support of its other factors. Its support has \(\rho/2<x<3\rho\), bounded \(y,Z\), \(y\le-p_0<0\), and \(k_-\ge-2u\). Enlarged plateaus in the same cutoff arguments give such a \(q\). Fix \(p_0\) before reducing \(u\). The preceding signs prove
\[
                     D_\tau b\ge -C r\rho^{3/2}q^2 .               \tag{3}
\]

## Quantum errors and annular spectral capture

Use auxiliary phase coordinates \(\widetilde z=r\rho\, z\), with Weyl parameter \(\mu=(r\rho)^2\), for bounded symbol estimates at each fixed \(r\). Every fixed derivative of \(b\) and \(q\) is uniformly bounded in these coordinates. For the most restrictive argument \(k_-\), physical axial and normal first derivatives are \(O(r\sqrt x)\) and \(O(rx)\), respectively. Higher derivatives follow by the fixed polynomial expressions and the \(x^{-3/2}\) factor. Derivatives of \(f,j,y,Z\) and of the radius and time factors have smaller costs, since \(x^{-1/2}\lesssim r^{1/3}\lesssim r\rho\) on the support. After dividing \(D_\tau b\) by \(r\rho^{3/2}\), the fixed derivative bounds are uniform in the same coordinates. For this, each displayed angular material derivative is at most \(C r x^{3/2}\) on the transition of its cutoff. The exact cancellation in \(D_\tau j\) is made before differentiating, and the terms with \(A_t\) fit the bound by its degree and \(x\le3\rho\).

The positive coherent-state quantization with auxiliary covariance of order \(\mu\) gives the form lower bound in (3) after a norm error \(C r\rho^{3/2}\mu\) by centered second-order Gaussian Taylor comparison. Weyl multiplication changes \((q^2)^w\) to \((q^w)^*q^w\) at cost \(O(\mu)\). In the exact material derivative of \(b^w\) there is only the additional third Moyal row, because \(A\) is polynomial of degree four. Its symbol is bounded by \(C r\rho(r\rho)^3=C r^4\rho^4\), since \(\partial_z^3 A=O(\rho)\) on the compact support of the differentiated \(b\). The same bound holds after fixed auxiliary derivatives. Calderón–Vaillancourt and the common strict graph product rule give, for the exact unitary trajectory,
\[
 \frac{d}{d\tau}\langle\psi,b^w\psi\rangle
 \ge -C r\rho^{3/2}\|q^w\psi\|^2
          -C(r^3\rho^{7/2}+r^4\rho^4)\|\psi\|^2 .                   \tag{4}
\]
At fixed \(r\) the phase cutoffs are smooth and compactly supported. The integrated identity first holds on the strict graph and then follows for all data by its bounded derivative.

Use the regularized adapted energy \(B_1^\#=C_0-h^3 A+h^2(m_h^\#)^w\) from spectral capture. Its correction \(m_h^\#=x\eta\) on the annular support for small \(r\). Because \(h/r=1-\tau\in[1/2,1]\), the exact symbol there is bounded by
\[
     b_E=C_0-h^3A+h^2 x\eta\le
                      C_0-(p_0-2u)h^2 x^{3/2}\le C_0-c_3\Delta,
                 \qquad \Delta=r^2\rho^{3/2}.                       \tag{5}
\]
Here \(2u<p_0/2\), and the first inequality uses \(A\ge-2u x^{3/2}/r\). All positive-order auxiliary derivatives of \(b_E\) on a slightly enlarged guard are \(O(\Delta)\). For the highest first derivative \(\partial_\zeta A=O(\rho^{5/2})\), the factors \(h^3/(r\rho)\) give this order. Remaining derivatives follow by the polynomial degrees and \(x\asymp\rho\).

For precision, let \(E_+\) project onto \(B_1^\#\ge C_0-c_3\Delta/2\). Then \(\|q^w E_+\|=O(r^N)\) for every fixed \(N\). The full energy symbol belongs to the uniformly moderate weighted class with weight
\(1+h^3p_c(z)+h^4|z|^4\)
in auxiliary coordinates. This follows from spectral capture's symbol estimates in \(\sqrt h z\), since \(\widetilde z/\sqrt h z\) is the scalar \(r\rho/\sqrt h\to\infty\). The weight is bounded on the enlarged annular guard by \(C(1+r^3\rho^3+r^4\rho^4)\), using \(p_c(z)\lesssim x^3\) there. Divide \(q\) by the symbol of \(B_1^\#-\ell\) on this guard for each \(\ell\ge C_0-c_3\Delta/2\). Its reciprocal has local derivative bounds \(C_\nu/(\Delta+\ell-(C_0-c_3\Delta/2))\) by (5) and the positive-order derivative bounds. Iterate this division to correct the right Weyl product. Each contraction supplies the factor \(\mu\) and a derivative of \(b_E-\ell\) of size \(O(\Delta)\). The coefficients retain the reciprocal bound up to those powers. In the global product they belong uniformly to the class weighted by the inverse of the full energy weight plus \(\ell\), times \(\Delta^{-1}\). The full polynomial and the regularized \(m_h^\#\) have the corresponding global direct weight bounds, so the remainder is \(O(\Delta^{-1}\mu^n)\) in norm after \(n\) terms. In particular all corrections and errors apply to the full operator on the strict graph. For eigenvalues \(\ell\le r^{-1}\), their count is \(O(r^{-10})\) by the lower form bound \(B_1^\#\gtrsim h^4 W^2\). Increasing \(n\) absorbs this count. For \(\ell>r^{-1}\), \(\|q^w (B_1^\#)^m\|\) is uniformly bounded at each fixed integer \(m\), by weighted composition since the full weight is bounded on \(\operatorname{supp}q\). The spectral theorem gives norm \(O(r^m)\) for that part. This proves the asserted leakage.

At each reading \(\psi(\tau)\) remains in the transported orthogonal complement of the wells. Apply the regularized inverse estimate of spectral capture directly at gap proportional to \(\Delta\). The scalar correction \(O(h)\) there is smaller than the gap since \(\Delta/h\to\infty\). It gives a bound \(C h^{5/2}\Delta^{-3}\) on the squared mass in \(1-E_+\) for these data. Together with the arbitrary-power leakage this bounds the first term of (4) by \(C r^{-5/2}\rho^{-3}\|\psi\|^2\) plus arbitrary powers. All three errors
\[
                     r^3\rho^{7/2},\qquad r^4\rho^4,\qquad
                     r^{-5/2}\rho^{-3}
\]
tend to zero for \(5/6<\alpha<6/7\). At \(\tau_1\), \(b=0\), so integration bounds the initial expectation with these errors. At \(\alpha=17/20\) the minimum positive exponent is \(1/40\). Finally the physical coherent-state Gaussian in the auxiliary coordinates has covariance \(O(\mu)\), including after the fixed linear ray chart. Since \(b(0)\ge\mathbf 1_{(1)}\) pointwise, the Gaussian comparison adds an \(O(\mu)\) probability error. This proves the uniform exclusion on (1). The estimate covers outward packets with small angular transverse energy and bounded positive energy ratio. The following spectral comparison extends the radial range for packets with a uniformly negative angular momentum.

## Spectral comparison on larger outgoing shells

Use the cubic-scale negative-energy estimate of the physical generator \(A\), pinned to SHA-256 f66d3465c865c697ff2f7a06f7673e6c003a1b88534b5a1c8988bf35a4550f40. Now fix the physical source datum \(f\perp\operatorname{ran}P_{\rm out}\) and write \(\psi_h=U(c-h,t_0)f\). Take \(\rho=h^{-17/20}\), \(0<\delta\ll1\), and any fixed positive \(p_0,M_{\rm n}\). Then
\[
 \limsup_{h\downarrow0}
 \mu_{\psi_h}\left\{\rho/2\le x\le\delta/h,\ 
          -M_{\rm n}\le \eta/\sqrt x\le-p_0,\quad |U|/\sqrt x\le M_{\rm n}\right\}
                      \le C\delta^2\|f\|^2 .                        \tag{6}
\]
The constants can depend on the angular bounds and the fixed ray. This step uses only comparisons at a fixed reading. [Cubic-scale energy](https://github.com/the-omega-institute/trureturing-experiments/pull/2784)

Use dyadic shells \(R\le x\le2R\) covering this interval, with \(R\) between \(\rho/4\) and \(C\delta/h\), and use enlarged smooth shell and angular cutoffs. Their \(x\) supports have uniformly bounded overlap. Write \(\Delta_R=h^2R^{3/2}\), \(\mu_R=(hR)^2\), \(e_R=h^3A/\Delta_R\), and
\[
 B_0=C_0-h^3A,\qquad B_1^\#=C_0-h^3 A+h^2(m_h^\#)^w .
\]
In these equations, \(B_0,B_1^\#\) denote the operators when applied to a vector. Inside the retained larger shell and angular guard, \(m_h^\#=x\eta\) for all small \(h\), since \(|(\eta,U)|/x=O(R^{-1/2})\) and \(\sqrt h\,R\to\infty\). Hence the normalized symbols are
\[
       b_0=(B_0-C_0)_{\rm symb}/\Delta_R=-e_R,\qquad
       b_1=(B_1^\#-C_0)_{\rm symb}/\Delta_R
                 =-e_R+(x/R)^{3/2}\,\eta/\sqrt x .
\]
Choose \(d>0\) so that \((x/R)^{3/2}\eta/\sqrt x\le-d\) on the enlarged angular shell. Use two smooth detectors \(q_{0,R},q_{1,R}\) with this support. Take the first supported on \(e_R\le-d/4\) and the second on \(e_R\ge-d/2\), using cutoffs equal to one respectively on \(e_R\le-d/3\) and \(e_R\ge-d/3\). Their squared sum dominates the indicator of the original shell sector. On their supports \(b_0\ge d/4\) and \(b_1\le-d/2\), respectively.

Here is an operator norm bound for a single detector, uniform in \(R,h\). Work in \(Y=hRz\) with Weyl parameter \(\mu_R\), and write \(L_i=(B_i-C_0)/\Delta_R\), using \(B_1^\#\) in \(L_1\). Introduce a broad smooth compact cutoff, equal to one on a neighborhood of the shell guard, in the variables \(x/R,(\eta,U)/\sqrt R\). Multiply the local polynomial formula for \(b_i\) by this cutoff to extend it as \(b_i^{\rm loc}\) on the whole phase space. On the broad support the amplitude of \(b_i^{\rm loc}\) is \(O(1+h R^{3/2})\), and each positive-order \(Y\) derivative is uniformly bounded. This follows from the critical normal expansion and \(hR\le C\delta\). In particular \(h^3A/\Delta_R=O(hR^{3/2})\) where \(|z|\lesssim R\) and \(|(\eta,U)|\lesssim\sqrt R\). A normal derivative in \(Y\) costs at most \(1/(hR^{3/2})\) relative to this amplitude, and axial derivatives cost \(1/(hR^2)\). Higher derivative bounds follow from the finite polynomial degrees and the same cutoff scales. This proves uniform derivatives for \(q_{i,R}\) as well, including its normalized energy cutoff.

Apply a smooth scalar lower clamp to \(b_0^{\rm loc}\) or an upper clamp to \(b_1^{\rm loc}\), to give respective bounded symbols \(\widetilde b_0\ge d/8\) and \(\widetilde b_1\le-d/4\) globally. Choose the clamps to agree with the identity for values at least \(d/5\) and at most \(-d/3\), respectively. They therefore agree with the original symbol near each corresponding detector support. They have uniformly bounded derivatives of every positive order. Let \(\widetilde L_i=(\widetilde b_i)^w\). The centered Gaussian comparison to positive anti-Wick quantization gives
\(\widetilde L_0\ge d/16\) and \(\widetilde L_1\le-d/8\)
for all small fixed \(\delta\), since \(\mu_R\lesssim\delta^2\). The estimate uses only positive-order derivatives of the bounded symbol, so the size \(O(1+h R^{3/2})\) of its undifferentiated part does not affect this conclusion.

We have the bounded operator estimate
\[
       \|\widetilde L_i q_{i,R}^w-q_{i,R}^w L_i\|
                         \le C\mu_R+O(h^n)                          \tag{7}
\]
for each \(n\), initially on the strict graph. For the local polynomial part of \(L_i\), Weyl multiplication with the detector has finitely many terms. Its leading term is unchanged by the broad cutoff and by the clamp. Each nonzero-order term contains derivatives of the polynomial on the detector support, where they are uniformly bounded as above. For \(\widetilde L_i q_{i,R}^w\), the Weyl product from first order on also has norm \(O(\mu_R)\), using positive-order derivatives of both factors. This last estimate follows from the derivative-integral form of the Weyl product remainder after its zeroth coefficient. Thus it has constants independent of the undifferentiated size of \(\widetilde b_i\). Only the difference \(h^2(m_h^\#-x\eta)/\Delta_R\) in \(L_1\) is nonpolynomial. It vanishes on the broad guard and is separated from \(\operatorname{supp}q_{1,R}\) by a constant times \(hR^2\) in \(Y\). Indeed before scaling that distance is of order \(R\), by the fixed inner cone and the radial regularization. The derivatives of this difference have uniform polynomial bounds in \(Y\) times a fixed power of \(h^{-1}\) for every fixed order. For the regularized part this follows from the order-two physical bounds and \(|z|\gtrsim h^{-1/2}\) on its support, so \(hR|z|\gtrsim \sqrt h\,R\gg1\). For the polynomial part it follows directly. In the separated Weyl product, use the two-offset integral and integrate by parts in the variable dual to the larger offset, of size at least a fixed multiple of \(hR^2\). Each integration improves a power of \((hR^2)^{-1}\), with \(\mu_R\) bounded. Additional integrations absorb the polynomial growth in the offsets and the fixed powers of \(h^{-1}\). The same estimates apply to the fixed number of derivatives needed for the norm. Since \(hR^2\gtrsim h^{-7/10}\) on these shells, the separated product is \(O(h^n)\) for arbitrary \(n\). This proves (7).

Let \(Q_0=\mathbf 1_{(-\infty,C_0+Lh]}(B_0)\) and \(Q_{1,R}=\mathbf 1_{[C_0-d\Delta_R/16,\infty)}(B_1^\#)\). The first normalized operator restricted to \(Q_0\) has spectrum at most \(Lh/\Delta_R\to0\), uniformly in these shells for fixed \(L\). The second normalized operator restricted to \(Q_{1,R}\) has spectrum at least \(-d/16\). Thus the restrictions on the source side and the bounded comparison operators on the other side in (7) are separated by fixed positive gaps. Integrating the corresponding Sylvester identities against the two exponentials bounds
\[
         \|q_{0,R}^w Q_0\|+\|q_{1,R}^w Q_{1,R}\|
                                     \le C\mu_R+O(h^n) .             \tag{8}
\]
The signs are opposite for the two applications. For either ordering, shift both operators by the same number in the separating gap and use the decaying exponential on each side. Their product decays integrably in operator norm and integrating the derivative gives the stated bound. The unbounded restricted generator presents no domain problem because the identity first holds on its spectral domain, the residual is bounded by (7), and the two semigroups are bounded on the relevant subspaces.

For \(Q_{1,R}\), the regularized estimate of spectral capture gives
\(\|(1-Q_{1,R})\psi_h\|^2\le C h^{5/2}\Delta_R^{-3}\|f\|^2\).
This uses the physical state at the fixed reading and its transported outer complement, as in the preceding annular estimate. The scalar shift \(O(h)\) is smaller than the gap uniformly. By (8) the sum of squared detector norms for \(q_{1,R}^w\psi_h\) is bounded by
\[
        C\left(\sum_R\mu_R^2+h^{-7/2}\sum_R R^{-9/2}+o(1)\right)\|f\|^2
                               \le C\bigl(\delta^4+o(1)\bigr)\|f\|^2 .
\]
The second dyadic sum is bounded by \(C h^{-7/2}\rho^{-9/2}=O(h^{13/40})\). For \(q_{0,R}\), decompose \(\psi_h=Q_0\psi_h+(1-Q_0)\psi_h\) once, using the common \(Q_0\). The \(Q_0\) term has squared sum bounded by \(C(\delta^4+o(1))\|f\|^2\) by (8). For the complementary vector \(v\) the squared sum of all detector norms is at most \(C\|v\|^2\). Indeed the classical shell supports have bounded overlap, and \((q_{0,R}^w)^*q_{0,R}^w=\operatorname{AW}(q_{0,R}^2)+O(\mu_R)\) with \(\sum_R\mu_R\le C\delta^2\). The anti-Wick operator here always uses the same physical coherent states. Its covariance in the shell variables \(Y\) is of order \(\mu_R\). The cubic-scale estimate bounds \(\limsup_{h\downarrow0}\|v\|\le C L^{-1}\|f\|\). Finally the same Gaussian comparison for both detectors converts the summed bounds to their coherent-state probabilities, with error \(C\delta^2\|f\|^2\). Let \(L\) increase to obtain (6).

## The complementary lower energy gate throughout the radial range

For fixed \(L\ge L_0\), the same \(B_0\) comparison treats the lower gate on every shell between the cubic and outer scales. Choose \(M\) sufficiently large depending on \(L,u\). For fixed \(M_{\rm n}\) and sufficiently small \(\delta>0\),
\[
 \limsup_{h\downarrow0}\mu_{\psi_h}
 \left\{Mh^{-2/3}\le x\le\delta/h,\quad
        |\eta|/\sqrt x,\ |U|/\sqrt x\le M_{\rm n},\quad
        hA(c-h,z)/x^{3/2}\le-u/2\right\}
             \le C\bigl(\delta^2+L^{-2}\bigr)\|f\|^2 .                \tag{9}
\]
Indeed, on each \(R\le x\le 2R\) the lower gate implies \(e_R\le-u/2\). Choose a smooth shell detector which equals one there, supported on the broadened shell and angular guard with \(e_R\le-u/4\). Its \(b_0\) is at least \(u/4\). The preceding broad cutoff and lower clamp yield a bounded comparison with spectrum at least \(u/16\) for small \(\delta\). On this whole shell range \(hR^{3/2}\) is bounded below by a large fixed multiple of \(M^{3/2}\). Thus the positive-order derivative bounds in \(Y=hRz\) used in (7) hold uniformly. The \(B_0\) part of (7) uses only the finite polynomial product and the bounded Weyl product after clamping, so it gives \(O(\mu_R)\) without the support-separation estimate for \(m_h^\#-x\eta\). On \(Q_0\), the normalized generator is at most \(Lh/\Delta_R=L/(hR^{3/2})\), which is below \(u/32\) when \(M\) is large enough. The same Sylvester estimate proves \(\|q_{0,R}^w Q_0\|\le C\mu_R\) here. Summing through the whole range uses \(\sum_R\mu_R\le C\delta^2\), \(\sum_R\mu_R^2\le C\delta^4\) and the common \(Q_0\) decomposition of \(\psi_h\). Gaussian comparison again converts the summed estimates to coherent-state probabilities. This proves (9) for the pointwise energy condition and does not require a pointwise phase-space interpretation of the spectral cutoff \(Q_0\).

Combine (1), (6) and (9) for a residual kernel input subject to the outer-origin averaged conclusion. For each fixed \(\delta\) the region \(hx\ge\delta\) has vanishing probability on a sequence of late readings, by logarithmic-time averaging. The probability in (6) has limiting upper bound \(C\delta^2\|f\|^2\) at every late reading. Thus one can choose arbitrarily late readings with arbitrarily small outgoing mass in both regions, by first limiting at fixed \(\delta\) and then reducing it. In the smaller radial region, (1) and (9) together control the two sides of the lower gate under the small normalized transverse energy, bounded positive energy ratio and outward momentum hypotheses of (1). The larger radial range uses the angular bounds in (6). The incoming and turning sectors require their own transport estimate.

## Replay

The standard-library companion checks the four source digests, the cutoff signs, the spectral separation on both larger-shell detectors, the complementary lower gate and the dyadic scale estimates using rational arithmetic.

~~~sh
python ch39-radiation-four-standing-supercubic-outward.py \
  --classical ../radiation-four-standing-classical-capture/README.md \
  --spectral ../radiation-four-standing-spectral-capture/README.md \
  --outward ../radiation-four-standing-quantum-outward-capture/README.md \
  --energy ../radiation-four-standing-cubic-energy/README.md
~~~
