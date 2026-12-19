# Escape and transverse logarithmic rotation on the coupled radiation cone

Consider the two-standing-scalar-mode marked ADM radiation Hamiltonian of wave numbers one and two in the fixed curvature oscillator chart. Freeze a positive conformal background time sufficiently close above the first loss of negative ellipticity, or take the explicit certified reading \(X=0.02746\). At this reading the homogeneous quartic has a smooth two-sphere of characteristic directions in real projective three-space. We show that its projective Hamiltonian flow has exactly two stationary rays. Every other characteristic connects these rays, escaping to infinite radial amplitude at both ends in finite Hamiltonian time. Its transverse physical oscillator variables converge after a logarithmic rotation to a nonzero asymptotic vector. The actual frozen Hamiltonian through quartic order, including the cubic interaction and the quadratic and linear corrections from Wick ordering, has an exact local finite-energy reduction and corresponding escape channels. [Coupled coefficients and first threshold](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Projective Morse geometry](https://github.com/the-omega-institute/trureturing-experiments/issues/2506)

## Symplectic chart and exact characteristic equations

Use the amplitude variables \((A_1,W_1,A_2,W_2)\) and \(X=t^2\) from the coupled trace calculation. Here \(t>0\) is the frozen conformal background parameter, distinct from the Hamiltonian evolution time denoted \(s\) below. The homogeneous quartic is
\[
 F_X=f_X(A_1,W_1)+f_{4X}(A_2,W_2)
       +\sum_{i,j=0}^2 m_{ij}(X)A_1^{2-i}W_1^i A_2^{2-j}W_2^j .
\]
In the fixed physical canonical quadratures \(q_j,\xi_j\) with \(\{q_j,\xi_k\}=\delta_{jk}\), the amplitude variables are
\[
 A_j=\alpha\sqrt{\omega_j}(\xi_j-2b_jq_j),\qquad
 W_j=-3\alpha\sqrt{\omega_j}(\xi_j-b_jq_j),\qquad
 b_j=(\omega_jt)^{-1}.
\]
The determinant of each real linear block is \(3\alpha^2\omega_j b_j=3\alpha^2/t\), independent of the mode frequency. Thus both amplitude pairs have the same positive Poisson factor
\[
 \{A_j,W_j\}=\gamma,\qquad \gamma=3\alpha^2/t>0,
\]
with vanishing brackets between the pairs. The physical homogeneous quartic is \(H_4=K_4 F_X\), where \(K_4=\lambda^2 M^2a_{\rm rad}^2{\cal V}>0\). Fix the convention \(du/ds=\{u,H_4\}\).

By the projective Morse geometry, when \(X\) is sufficiently close above \(X_c=\zeta/4\), the whole projective characteristic sphere lies in the chart \(A_2\ne0\). Here \(\zeta\) is the first repeated root parameter of the binary quartic. Take the positive representative \(R=A_2>0\). The homogeneous Hamiltonian is invariant under simultaneous sign reversal of all four amplitudes, so the results lift by that symmetry to \(A_2<0\). Put
\[
 z=(x,y)^{\mathsf T}=(A_1/R,W_1/R)^{\mathsf T},\qquad r=W_2/R .
\]
The quartic becomes \(F_X=R^4G(X,z,r)\), where
\[
 G=f(r)+z^{\mathsf T}M(r)z+f_X(z),\qquad
 f(r)=f_{4X}(1,r).
\]
The symmetric matrix \(M(r)\) has entries \(M_{11}=\sum_jm_{0j}(X)r^j\), \(2M_{12}=\sum_jm_{1j}(X)r^j\), and \(M_{22}=\sum_jm_{2j}(X)r^j\).

Define \(J=\begin{psmallmatrix}0&1\\-1&0\end{psmallmatrix}\), and rescale the Hamiltonian time by \(d\tau/ds=\gamma K_4 R^2\). This time variable is increasing wherever \(R>0\). Then Hamilton's equations, without imposing the characteristic constraint yet, give
\[
 \begin{split}
 z'&=J\nabla_zG-G_r z,\\
 r'&=-4G+z\cdot\nabla_zG,\\
 (\log R)'&=G_r .
 \end{split}
\tag{1}
\]
Primes here are derivatives in \(\tau\). For example \(dR/ds=\gamma K_4 R^3G_r\), and
\(\partial_{A_2}F_X=R^3(4G-z\cdot\nabla_zG-rG_r)\). Subtracting the radial derivative in differentiating \(W_2/R\) cancels the last term, giving (1). Energy conservation makes the level \(G=0\) invariant. Its projective equations are autonomous on the compact characteristic sphere.

## Two poles and global characteristic escape

At \(X=X_c\) the critical projective Hessian in \((z,r)\) has three negative eigenvalues, and the critical value opens strictly positively. The mixed matrix \(M\) at its unique repeated pure second-mode zero is negative definite. Its negativity persists on a fixed neighborhood of that root in the parameter and slope variables. The entire small characteristic sphere stays within this neighborhood for all sufficiently close backgrounds above \(X_c\), by the global projective Morse result. Also \(f_X(z)<0\) for all \(z\ne0\), since the first mode is still below its own first threshold.

Restrict (1) to the characteristic sphere. The slope \(r\) satisfies the exact identity
\[
 r'=2z^{\mathsf T}M(r)z+4 f_X(z)<0
                 \qquad(z\ne0).
\tag{2}
\]
Its derivative vanishes only at \(z=0\). At \(z=0\), the characteristic equation is \(f(r)=0\), with precisely the two simple pure-mode roots \(r_-<r_+\) near the former double root. The binary quartic is positive between the two roots and negative immediately on either side. Hence
\[
 g_-=f'(r_-)>0,\qquad g_+=f'(r_+)<0 .
\tag{3}
\]
These two points are stationary for the projective flow, with the radius increasing at the lower root and decreasing at the upper root in forward time. They give the outgoing and incoming stationary rays, respectively.

Every characteristic with \(z\ne0\) remains nonstationary, by uniqueness for the smooth vector field on the sphere. The projective trajectory is defined for every \(\tau\in\mathbb R\) since the sphere is compact and the vector field smooth. The monotonically decreasing \(r\) has finite limits as \(\tau\to\pm\infty\). Each forward or backward limit point is stationary. To verify this, take a convergent subsequence of points at times tending to one end. Continuity of the flow implies that each finite segment of the trajectory from the limit point has the same limit value of \(r\). Equation (2) then makes \(z=0\). The only such points are the two poles. Since \(r\) decreases strictly on any nonstationary segment, the past and future limits cannot be the same pole. They are therefore \(r_+\) in the past and \(r_-\) in the future, with \(z\to0\) at both ends. This proves that no other characteristic has recurrent or stationary projective dynamics in this regime.

The radial equation in (1) gives \(d\log R/d\tau\to g_-\) as \(\tau\to+\infty\) and \(d\log R/d\tau\to g_+\) as \(\tau\to-\infty\). Thus \(R\to\infty\) at both ends of each nonstationary characteristic, exponentially in projective time. The original Hamiltonian time has derivative \(ds/d\tau=(\gamma K_4 R^2)^{-1}\). This is integrable at both ends, showing finite-time escape in the past and future. At any finite projective time the radial equation gives a finite, strictly positive radius. On the stationary outgoing ray \(R^{-2}\) is affine decreasing in Hamiltonian time, and so \(R\to\infty\) forward in a finite time but approaches zero in the infinite past. On the stationary incoming ray the reversed statement holds. This treats the zero-radius limit separately from escape along the other trajectories.

## Global certificate at the explicit reading

The global geometric hypotheses used above can also be certified at the exact rational value \(X=0.02746\). Use the mixed-block certificate of the coupled threshold calculation, with its scaling \(a_j=X^{1/4}A_j\) and \(w_j=W_j\). The pure binary quartics are denoted here by \(F_1=f_X(A_1,W_1)\) and \(F_2=f_{4X}(A_2,W_2)\), and the bidegree-\((2,2)\) mixed polynomial is \(M_{\rm cross}\). The earlier exact disjunction was
\[
 M_{\rm cross}\le0\quad\text{or}\quad
           4F_1F_2-M_{\rm cross}^2>0 .
\tag{3a}
\]
Extend the same rational Bernstein subdivisions to the fourth-root parameter range \(0\le X^{1/4}\le0.40707566\). The latter endpoint to the fourth power is strictly greater than \(0.02746\). In all four product charts the disjunction again holds, with the following leaf counts. The fixed chart coordinates refer to the scaled variables. The certificate is invariant under the separate positive rescalings of the two amplitude pairs, as shown in the earlier mixed-block proof.

| Fixed coordinates | \(M_{\rm cross}\le0\) leaves | Positive determinant leaves | Maximum depth |
|---|---:|---:|---:|
| \(a_1,a_2\) | 1 | 0 | 0 |
| \(a_1,w_2\) | 63 | 53 | 14 |
| \(w_1,a_2\) | 6 | 7 | 7 |
| \(w_1,w_2\) | 257 | 170 | 17 |

This uses the same tensor degrees \((2,2,12)\) and \((4,4,24)\), exact midpoint subdivisions and coefficient sign tests as the pinned threshold proof. The replay below uses the original coefficient and subdivision functions with the extended endpoint.

At the explicit reading \(F_1<0\) on nonzero first-block vectors, by the single-mode Sturm result. If both blocks are nonzero and \(F_2<0\), (3a) gives \(F_1+F_2+M_{\rm cross}<0\) by the mixed-block inequality. With both blocks nonzero and \(F_2=0\), its determinant test cannot be strictly positive, so \(M_{\rm cross}\le0\) and the sum is again negative. If either block is zero the sign reduces to the appropriate pure quartic. The pure quartic at \(A_2=0\) is negative when \(W_2\ne0\). Consequently the entire projective characteristic set lies in the chart \(A_2\ne0\).

The exact Sturm root count at \(4X=0.10984\) gives precisely two simple real roots \(r_-,r_+\) of \(f_{4X}(1,r)\), with negative sign outside the root interval and positive sign inside. By the preceding mixed-block argument every characteristic has \(r\in[r_-,r_+]\), with \(z=0\) at the two endpoints. The interval replay certifies \(M(r)\) negative definite on the larger rational slope interval \([1.349,1.365]\) containing these two roots.

For each \(r\in(r_-,r_+)\) and unit transverse direction \(e\in S^1\), put \(z=\rho e\). Then
\[
 G(X,\rho e,r)=f(r)+\rho^2 e^{\mathsf T}M(r)e+\rho^4 f_X(e)
\]
decreases strictly from \(f(r)>0\) at \(\rho=0\) to \(-\infty\) as \(\rho\to\infty\). There is a unique positive radial zero, depending smoothly on \((e,r)\) by its nonzero radial derivative. As \(r\) approaches either endpoint, this radial zero tends uniformly to zero, since the negative-definite matrix has a uniform strict bound on the whole slope interval. At a pole \(G_r=g_\pm\ne0\), so the characteristic is a smooth graph in \(z\) by the implicit function theorem. The resulting compact characteristic surface is the cylinder \(S^1\times(r_-,r_+)\) with its two circle ends collapsed to the two distinct smooth poles. It is a smooth embedded two-sphere in the chart.

Thus the strict slope monotonicity (2), global escape and subsequent asymptotic formulas apply also at this explicit rational reading. The existence interval obtained abstractly from the projective Morse result is sufficient for the near-threshold statements. The additional exact certificate establishes the hypotheses at the specified reading directly.

## Logarithmic transverse rotation

Let \(g=g_->0\) and \(M_-=M(r_-)\). In a neighborhood of the outgoing pole the implicit function theorem solves \(G=0\) as the analytic graph \(r=r_-+O(|z|^2)\). The first derivative of that slope graph vanishes because \(G\) is even in \(z\). Substitution into the projective equation gives
\[
 z'=(B-g1)z+O(|z|^3),\qquad B=2J M_-.
\tag{4}
\]
In the positive quadratic norm with matrix \(Q=-M_-\), the linear operator \(B\) is skew, as \(B^{\mathsf T}Q+QB=0\). Thus its exponential is a bounded rotation in that norm, with eigenvalues \(\pm 2i\sqrt{\det M_-}\). The full projective linearization has eigenvalues \(-g\pm2i\sqrt{\det M_-}\). At the incoming pole the same formula has \(-g_+>0\). The outgoing pole is a stable focus, and its incoming counterpart is an unstable focus on the two-dimensional characteristic sphere.

Each nonstationary characteristic eventually enters any chosen outgoing neighborhood. Differentiating the squared \(Q\)-norm in (4) and shrinking the neighborhood gives the estimate
\[
 |z(\tau)|\le C_\epsilon e^{-(g-\epsilon)\tau}
 \qquad (0<\epsilon<g)
\]
for large \(\tau\). The difference \(G_r-g\) is \(O(|z|^2)\) on the same characteristic graph, so it is integrable in \(\tau\) and
\[
 \log R=g\tau+C_0+O(e^{-2(g-\epsilon)\tau}) .
\tag{5}
\]
The actual first oscillator amplitude pair \(U=(A_1,W_1)^{\mathsf T}=Rz\) has a stronger estimate. Its equation, using (1), is \(U'=RJ\nabla_zG\), so
\[
 U'=BU+E(\tau)U,\qquad \|E(\tau)\|\le C|z(\tau)|^2 .
\]
Indeed \(M(r)-M_-=O(|z|^2)\) and the derivative of \(f_X(z)\) is a homogeneous cubic, writable as a matrix of size \(O(|z|^2)\) acting on \(z\). The perturbation is integrable. Conjugate by the bounded rotation \(e^{-B\tau}\). The resulting integrable matrix equation has a convergent invertible fundamental transport matrix, by its integral equation and Gronwall. In particular \(U\) stays bounded, and the demodulated \(U\) converges to a nonzero vector if \(U\ne0\) initially. The inverse transport has the same integrable estimate, which excludes a zero limit for a nonzero vector.

Boundedness of \(U\) and (5) improve the estimates to \(z=O(e^{-g\tau})\) and \(G_r-g=O(e^{-2g\tau})\). The demodulated vector then converges with error \(O(e^{-2g\tau})\), and \(\log R-g\tau-C_0=O(e^{-2g\tau})\). Adjusting the constant rotation by \(C_0\) proves the precise asymptotic in the physical radius:
\[
 U(R)=\exp\!\left(\frac{2JM_-}{g}\log R\right)U_\infty+O(R^{-2}),
 \qquad U_\infty\ne0
\tag{6}
\]
for a nonstationary characteristic. Its slope obeys \(r-r_-=O(R^{-2})\). The transverse projective amplitude is therefore of order \(R^{-1}\), with a bounded nonzero elliptic rotation of the physical variables. The angular frequency in \(\log R\) in the \(Q\)-norm rotation coordinates has magnitude \(2\sqrt{\det M_-}/g\).

Let \(s_+\) denote the outgoing escape time. From the radial equation,
\[
 \frac{d}{ds}R^{-2}=-2\gamma K_4 G_r.
\]
Since \(G_r\to g\), this gives
\[
 R\sim\bigl[2\gamma K_4 g(s_+-s)\bigr]^{-1/2}.
\tag{7}
\]
The past asymptotics at the incoming pole follow by reversing projective and physical time with \(g_+<0\); the sign in the rotation per \(\log R\) is then reversed.

## Exact frozen finite-energy channel

The logarithmic rotation extends to local large-radius channels of the full frozen polynomial Hamiltonian at any fixed finite energy. This includes the actual cubic interaction, and can include the quadratic and linear corrections from converting the prescribed pure Wick ordering to its real Weyl symbol. In the amplitude variables the higher terms have the spatial selection structure
\[
 H(R,U,r)= K_4\bigl(R^4 f(r)+R^2 U^{\mathsf T}M(r)U+f_X(U)\bigr)
  +K_3 R\, U^{\mathsf T}N(r) U
  +R^2 h_2(r)+Q_1(U)+R h_1(r)+h_0.
\tag{8}
\]
Here \(K_3\) is the real cubic coupling with its physical normalization, \(N(r)\) is a real symmetric matrix affine in \(r\), and \(Q_1\) is a quadratic form of the first amplitude pair. The terms \(h_2,h_1,h_0\) are the remaining quadratic, linear and constant terms, evaluated on the second pair \((R,Rr)\) as displayed. For the classical trace polynomial the free quadratic is diagonal by modes, and any linear and constant ordering corrections are absent. The real Weyl symbol of the Wick polynomial also has the form (8). The quartic is even in each pair, and the cubic has degree two in the first pair and degree one in the second pair by the exact \(1+1-2=0\) Fourier selection. Wick-to-Weyl contractions lower degree by two while preserving the parity of each pair. Hence the quartic supplies quadratic terms in individual blocks and a constant, and the cubic ordering correction is linear only in the second block. The fixed linear canonical transformation preserves these block parities. All coefficients in (8) are at the fixed frozen background reading.

For a fixed energy \(E\in\mathbb R\) and bounded \(U\), divide the equation \(H=E\) by \(K_4R^4\). Put \(v=R^{-1}\). At \(v=0\) the equation is \(f(r)=0\) and its derivative in \(r\) at the outgoing root is \(g>0\). The implicit function theorem gives a real analytic large-radius energy branch \(r=r(v,U,E)\) near \(r_-\). The existence and estimates are uniform on every fixed bounded \(U\) ball and fixed compact energy interval by compactness and the same nonzero scalar derivative. The first correction in \(v\) has order two:
\[
 r(v,U,E)=r_- -
       \frac{v^2}{g}\bigl(U^{\mathsf T}M_-U+h_2(r_-)/K_4\bigr)
              +O(v^3).
\tag{9}
\]
The cubic term enters this divided energy equation at order \(v^3\). Equation (9) and its remainder can be differentiated with respect to \(U\) on slightly smaller bounded balls, by the analytic implicit function theorem. The energy parameter contributes only at order \(v^4\). The branch parameter \(W_2=P_E(R,U)=Rr(R^{-1},U,E)\) solves the exact finite-energy equation.

For these branches, \(\partial_{W_2}H=K_4gR^3+O(R)\), uniformly on bounded transverse balls. Thus \(R=A_2\) is a strictly increasing trajectory parameter for sufficiently large \(R\). Differentiating the equation \(H(R,U,P_E(R,U))=E\) with respect to \(U\), and using the common Poisson factor in both blocks, gives the exact reduced Hamiltonian equation
\[
 \frac{dU}{dR}=-J\nabla_U P_E(R,U).
\tag{10}
\]
Equivalently, in \(\ell=\log R\), the transverse system is Hamiltonian with generator \(-R P_E(R,U)\) in the standard two-dimensional \(U\) symplectic form. Removing its \(U\)-independent terms, (9) identifies the reduced Hamiltonian as
\[
 {\cal H}_\ell(U)=\frac{1}{g}U^{\mathsf T}M_-U
                                      +O_{C^2}(e^{-\ell})
\tag{11}
\]
on any fixed bounded ball. Its correction is even in \(U\), as (8) is even in \(U\) and the implicit root is unique. In particular the gradient error is bounded by \(Ce^{-\ell}|U|\) on each ball. The cubic interaction makes the leading possible error of this size. The pure quartic of the first block, the quadratic \(Q_1\), and the branch shift of the leading mixed matrix enter at higher inverse powers. Equation (11) explains the robust logarithmic rotation in the presence of the actual coupling.

Starting with any \(U\) in a fixed bounded ball at sufficiently large \(R_0\), the solution of (10) exists for all \(R\ge R_0\) on this outgoing branch and stays in a slightly larger bounded ball. Indeed the \(Q=-M_-\) energy norm obeys a differential growth bound \(C e^{-\ell}|U|_Q\), because the leading matrix \(2JM_-/g\) is skew for that norm. Choose \(R_0\) so large that the integral of this coefficient through infinity keeps the norm strictly within the larger ball. The standard continuation criterion for the exact reduced ordinary differential equation then gives global forward existence in \(\ell\). Its demodulated vector converges with error \(O(R^{-1})\) by the integrable rotation-conjugated equation, and its nonzero initial norm stays bounded below by the corresponding inverse exponential estimate. The radial derivative still tends to \(\gamma K_4 gR^3\) in relative terms. Hence the trajectory escapes in finite Hamiltonian time with the same leading law (7). The incoming energy branch similarly escapes when evolved backward.

This reduced system also gives a symplectic asymptotic transverse map. On a bounded initial ball satisfying the strict continuation bound, set \(V(\ell)=e^{-(2JM_-/g)\ell}U(\ell)\). The rotation is symplectic, and (11) gives \(\partial_\ell V\) and its derivative in \(V\) bounded by \(Ce^{-\ell}\) on a common larger bounded ball. The equation and its first variational equation show that \(V(\ell)\) and the derivative of its flow map in the initial vector converge uniformly as \(\ell\to\infty\), by Gronwall and the integrable estimates. Each finite-\(\ell\) map is symplectic, since (10) is Hamiltonian and the demodulating matrix is symplectic. Its \(C^1\) limit is symplectic as well, and its derivative is invertible. Thus the limiting transverse vector defines a local symplectic scattering map on these bounded escape-channel data. The common constant Poisson scaling of the original variables does not change this conclusion.

The homogeneous characteristic dynamics describe the entire nearby principal characteristic sphere. The finite-energy statement describes exact local large-radius escape channels of the frozen polynomial with bounded transverse amplitudes, for arbitrary fixed energy. These claims concern classical Hamiltonian flow and the real Weyl symbol of the specified truncated interaction. The resulting transverse quadratic rotation suggests that outgoing wave asymptotics require a transverse oscillator operator acting on a Hilbert-space-valued coefficient. Establishing the quantum maximal domain, its flux pairing, and a time-dependent outgoing quantum evolution needs further analysis of that operator-valued boundary problem.

## Replay

The accompanying standard-library replay takes the pinned two-standing coefficient, single-standing binary quartic and interval arithmetic scripts as named inputs. It extends the mixed-block Bernstein disjunction through the explicit reading, with all 557 product-chart leaves accepted by exact rational signs. At the explicit reading \(X=0.02746\), the exact Sturm root count and rational bisection give the two pure characteristic slopes. Interval evaluation checks both radial signs, strict negative definiteness of the mixed matrix throughout a rational slope enclosure, and strictly positive logarithmic rotation frequency squared. The global characteristic shape, escape and local symplectic reduction follow from the analytic equations above.
