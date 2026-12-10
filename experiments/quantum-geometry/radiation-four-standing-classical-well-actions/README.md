# Classical action limits at the four-standing radiation wells

Every exact classical trajectory captured by a positive-cubic four-standing ray reaches the longitudinal width of the quantum moving oscillator. With \(h=c-t\), \(K=3C/(4\kappa)\), and the fixed velocity-cancelling momentum \(b\), it obeys
\[
 x=K/h+O(h^{-1/4}),\qquad
 \eta=b+O(h^{1/4}),\qquad U=O(1).
\]
The longitudinal action in \((h^{1/4}(x-K/h),h^{-1/4}(\eta-b))\) converges. So do the three actions of the affine transverse oscillator. In co-rotating coordinates the four oscillator pairs have finite limits. The transverse rotation rates include a trajectory-dependent logarithmic correction. All constants and limits concern an individual captured trajectory or a fixed bounded set in the eventual normal coordinates.

Use the positive analytic drift clock and the constant canonical chart of the retained ray. The captured trajectories in the classical continuation have \(hx\to K\) and \(h^3p_c\to0\), where \(p_c=-A_4(c)\) is the nonnegative critical quartic. The continuation, moving-well construction and finite transverse frequency certificate are pinned to SHA-256 \(\mathtt{16128fc257dd7d52ff63c00f6fa0af1d1ff0817587c3e34fdb6a616b3ea9c691}\), \(\mathtt{809b28578733c56d4c39222c152383e6119d828561e538b746036fce536b253d}\) and \(\mathtt{1748519be96441f105700fcaf50873fddb8aba37630ebf5ca7b7dd7e3081f22f}\). [Classical well capture](https://github.com/the-omega-institute/trureturing-experiments/blob/0ae70fd8351f34d72e03c64c71eea98272dd9b32/experiments/quantum-geometry/radiation-four-standing-classical-continuation/README.md) · [Moving incoming wells](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md) · [Transverse frequency certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/40a5c5e559f35dcc1e01d535c1e56f4d110f2c52/experiments/quantum-geometry/radiation-four-standing-cubic-normal-form/README.md)

## Pointwise energy at the well

Write \(\zeta=(\eta,U)\), \(v=hx\), and
\[
 e_h(v,\zeta)=h^3 A(c-h,v/h,\zeta)
 = F(v)+hG(v,\zeta)+h^2J(v,\zeta)+h^3L_h(v,\zeta),
 \qquad F(v)=Cv^3-\kappa v^4 .
\]
The normal degrees of \(G,J,L_h\) are respectively at most two, three and four. Their coefficients are smooth at \(h=0\). The quadratic part of \(G\) in the normal coordinates is \(-v^2(a\eta^2+B(U))\) with \(a>0\) and \(B>0\). In particular the \(h\)-row contains no mixed \(\eta U\) term. The shared geometry and physical lower terms are those of the pinned moving-well polynomial.

Set \(\sigma=-\log h\). A prime denotes its forward derivative, and \(h'=-h\). With the canonical Poisson bracket \(\dot f=\partial_t f+\{f,A\}\), put
\[
 D=F(K)-e_h(v,\zeta)+Kh\eta .
\]
The axial Hamilton equation gives \(\eta'=-h^{-1}\partial_v e_h\). The fixed-physical-coordinate time derivative of \(h^3 A\) gives \(e'=-h\partial_h e_h-v\partial_v e_h\), with the partial derivatives on the right taken at fixed \(v,\zeta\). Indeed along an actual trajectory only the explicit time derivative of \(A\) survives, and at fixed \(x,\zeta\) the row \(e_h(hx,\zeta)\) also differentiates through \(v=hx\). Consequently the full physical Hamiltonian satisfies the exact identity
\[
 D'+D=F(K)+(v-K)\partial_v e_h+(h\partial_h-1)e_h .
 \tag{1}
\]

The previous pointwise result gives \(v\to K\) and \(h|\zeta|^2\to0\), using \(h^3 p_c\ge d h|\zeta|^2\) in the retained cone at \(v\) near \(K>0\). Choose \(C_0>0\) sufficiently large. For \(S=D+C_0h\) and large enough \(\sigma\),
\[
 d_0\bigl(h+(v-K)^2+h|\zeta|^2\bigr)
 \ \le S\ \le D_0\bigl(h+(v-K)^2+h|\zeta|^2\bigr).
 \tag{2}
\]
The pure axial defect is quadratic near its strict maximum. The negative \(h\)-row quadratic becomes positive in \(D\), and the normal linear terms including \(Kh\eta\) are absorbed using Young's inequality. A normal monomial of degree \(j\le3\) in the \(h^2\)-row is bounded by \(C h^{2-j/2}(h|\zeta|^2)^{j/2}\), and one of degree \(j\le4\) in the \(h^3\)-row by \(C h^{3-j/2}(h|\zeta|^2)^{j/2}\). The constant and linear terms are either \(O(h)\) or absorbed as above. The remaining terms cost an arbitrarily small fraction of \(h|\zeta|^2\) for sufficiently late readings. These estimates apply with fixed \(v,h\) derivatives on the coefficient rows as well.

In (1) the contribution of \(F\) is \(-\beta(v-K)^2+O(|v-K|^3)\), where \(\beta=3CK/2>0\). The row \(hG\) cancels from \((h\partial_h-1)e_h\). Its other contribution is bounded by \(C|v-K|h(1+|\zeta|^2)\le C S^{3/2}\). The \(h^2J\) and \(h^3L_h\) contributions, including the derivatives in (1), are \(O(S^2)\) and \(O(S^3)\) respectively by (2) and the degree bounds. Because \((\partial_\sigma+1)h=0\), this yields \(S'+S\le C S^{3/2}\). First use \(S\to0\) to obtain \(S=O(e^{-\sigma/2})\). The upper differential bound for \(\log(e^\sigma S)\) is then \(C S^{1/2}\in L^1(d\sigma)\). Hence \(S=O(h)\). In particular
\[
 Q=\sqrt h(x-K/h),\qquad P=\eta-b,\qquad U
 \tag{3}
\]
are bounded on the whole late trajectory.

## Longitudinal and transverse averaging

Set \(s=h^{-1}\), \(\epsilon=s^{-1/2}\), and use the canonical moving coordinates
\[
 X=h^{1/4}(x-K/h),\qquad \Pi=h^{-1/4}(\eta-b),
 \qquad (Q,P)=\sqrt\epsilon(X,\Pi).
\]
The transverse coordinates stay fixed. At frozen \(s\), the Poisson bracket of functions written in \(Q,P,U\) is \(\epsilon\{\cdot,\cdot\}_\parallel+\{\cdot,\cdot\}_\perp\), with unit brackets on the indicated coordinate pairs. The translation and squeeze contribute \(-K(b+P)-\epsilon QP/4\) to the \(s\)-Hamiltonian. This also follows by the time-dependent generating function \((x-K/h)(h^{1/4}\Pi+b)\), whose \(s\)-derivative is taken at fixed physical \(x,\Pi\). Here \(dt/ds=h^2\), and \(G_\eta(K,b,U)=K\) determines \(b\) independently of \(U\). Subtract the scalar function \(h^{-1}F(K)\), and expand the full remaining Hamiltonian at \(v=K+\epsilon Q\). The result is
\[
 H_s=L+A_\parallel+\epsilon R_1+\epsilon^2 R_2+O_{C^k}(\epsilon^3),
 \qquad L=G(K,b,U)-Kb,\quad A_\parallel=-aK^2P^2-\beta Q^2 ,
 \tag{4}
\]
on any fixed compact set of \(Q,P,U\), for any fixed \(k\). The retained rows are
\[
 \begin{split}
 R_1&=F'''(K)Q^3/6+QG_v(K,b+P,U)-QP/4,\\
 R_2&=F''''(K)Q^4/24+Q^2G_{vv}(K,b+P,U)/2+J(K,b+P,U).
 \end{split}
\]
Equation (4) follows from exact finite Taylor expansion. Its last term has bounded derivatives on the compact set because the remaining coefficients are smooth at \(h=0\).

Translate \(U\) by the center of the negative affine oscillator \(L\) and choose constant transverse Williamson coordinates \((u_j,v_j)\), with actions \(J_j=(u_j^2+v_j^2)/2\). Then \(L=L_0-2\sum_j\Omega_j J_j\), where \(\Omega_j>0\) are the certified transverse frequencies multiplied by the common positive well normalization. The rational certificate gives absence of resonances \(k\cdot\Omega=0\) for \(0<|k|_1\le8\), sufficient for the finite polynomial divisions below. Use \(I=-A_\parallel\) for the longitudinal quadratic, and write \(\omega=\sqrt{aK^2\beta}\).

For clarity, take a canonical change at time \(s\) of the form \(z=\Phi_{g_s}(w)\), the time-one Hamilton flow of \(g_s\) with \(s\) frozen. The new Hamiltonian is
\[
 H_s\circ\Phi_{g_s}
 -\int_0^1(\partial_s g_s)\circ\Phi_{g_s}^{\,r}\,dr,\qquad
 \partial_s a(Q,P,U)
 =-\frac{\epsilon^2}{4}(Q\partial_Q+P\partial_P)a(Q,P,U)
 \tag{5}
\]
for \(a\) independent of \(s\) in the rescaled variables. The time derivative is taken at fixed \(X,\Pi,U\). The first formula follows by differentiating the defining flow in \(s\) and pulling it back. Pullback of a fixed symbol begins \(f+\{f,g\}\). This fixes both signs of the moving terms.

Let \(\mathcal P_\perp\) be the average in the three transverse oscillator angles. First use \(g_s=\epsilon V_1\) with
\(\{L,V_1\}_\perp=-(1-\mathcal P_\perp)R_1\). In complex oscillator letters each nonaveraged monomial is divided by a nonzero multiple of \(k\cdot\Omega\), with \(|k|_1\) bounded by its normal degree. Pairing conjugate monomials gives the real solution. The only order-two contributions besides \(R_2\) are \(\{A_\parallel,V_1\}_\parallel\), \(\{R_1,V_1\}_\perp\), and \(\{\{L,V_1\}_\perp,V_1\}_\perp/2\). Their transverse degrees are at most two, since both \(R_1,V_1\) have transverse degree at most two and each transverse bracket lowers the sum by two. The \(R_2\) degree is at most three. Average this entire order-two row using \(g_s=\epsilon^2 V_2\) with the same homological equation for that row. The time terms of these two transformations start at order \(\epsilon^3\). The result is \(L+A_\parallel+\epsilon K_1+\epsilon^2K_2+O_{C^k}(\epsilon^3)\) with each \(K_i\) depending on transverse coordinates only through the actions.

The longitudinal harmonic average of \(K_1\) vanishes. Its terms are odd polynomials in \(Q,P\) or multiples of \(QP\) with invariant coefficients. Let the corresponding zero-average solution satisfy \(\{A_\parallel,G_1\}_\parallel=-K_1\). It is obtained by integration over one period with a linear weight and subtraction of its constant average. Use \(g_s=G_1\). The transverse part of its flow can have a finite phase shift. It preserves each transverse action, and the transverse brackets of \(G_1\) with \(A_\parallel,K_1,K_2,L\) vanish. The retained terms therefore gain one \(\epsilon\) for each longitudinal bracket. Equation (5) gives the order-two row
\[
 K_3=K_2+\tfrac12\{K_1,G_1\}_\parallel
                +\tfrac14(Q\partial_Q+P\partial_P)G_1 .
\]
The time term has the positive sign shown because of the minus integral in (5). It stays invariant under the transverse phases, so replacing its pullback by itself costs \(O(\epsilon^3)\). Finally use \(g_s=\epsilon G_2\), where
\(\{A_\parallel,G_2\}_\parallel=-(K_3-\mathcal P_\parallel K_3)\).
The doubly averaged \(K_3\) is a polynomial \(\mathcal K(I,J_1,J_2,J_3)\). In the region retained along the trajectory the complete transformed Hamiltonian is
\[
 \widetilde H_s=L+A_\parallel+\epsilon^2 \mathcal K(I,J)+O_{C^k}(\epsilon^3).
 \tag{6}
\]

To justify the local expansions on the entire late trajectory, extend the generators by smooth cutoffs in \(I,\sum J_j\). Take the plateau larger than the bounded set from (3), with a fixed margin in those actions. During each unit flow the longitudinal motion in \(Q,P\) costs \(O(\epsilon)\), and transverse action moves by at most \(O(\epsilon)\). For the two generators depending on transverse coordinates only through \(J\), it is preserved exactly. Thus both forward and inverse changes keep the larger plateau whenever the input lies in the bounded trajectory set and \(s\) is sufficiently large. Differentiated finite flow integrals give the same Taylor remainders on the plateau. The first two flows have vector fields \(O(\epsilon)\) there in \(Q,P,U\). For the last two, on transverse angle-invariant rows only the longitudinal \(O(\epsilon)\) derivatives act. Their full flows have uniformly bounded derivatives on the fixed compact sets and therefore preserve the \(O_{C^k}(\epsilon^3)\) remainder under pullback. This argument works at zero action using the polynomial coordinates \(u_j,v_j\).

## Convergence of the oscillator data

In the transformed moving coordinates put \(I_0=I/\epsilon=aK^2\Pi^2+\beta X^2\). It has no explicit derivative in \(s\) at fixed \(X,\Pi\). All terms retained in (6) commute with \(I_0\) and with each \(J_j\). In the bracket with the remainder, the \(1/\epsilon\) of \(I_0\) cancels the longitudinal \(\epsilon\), so \(I_0',J_j'=O(\epsilon^3)=O(s^{-3/2})\) on the bounded set, even before \(I_0\) is known bounded. Each action converges with error \(O(\epsilon)\), and then \(Q,P=O(\sqrt\epsilon)\). The canonical changes displace \(Q,P\) by \(O(\epsilon)\). Their resulting change in \(I_0\) is \(O(\sqrt\epsilon)\), and they change \(J_j\) by \(O(\epsilon)\). The same limits therefore hold in the original moving chart. This gives the claimed widths and the transverse boundedness.

Introduce constant canonical longitudinal oscillator coordinates, and use complex coordinates \(w_0,w_j\) with \(I_0=\omega|w_0|^2\) and \(J_j=|w_j|^2/2\). In the convention \(w=q+ip\), the negative oscillators \(A_\parallel\) and \(L\) give respectively the angles \(4\omega\sqrt s\) and \(2\Omega_js\), up to constants. The averaged order-two row adds \(O(\epsilon^3)\) to the longitudinal angular rate and \( -\epsilon^2\partial_{J_j}\mathcal K(I,J)\) to the transverse angular rate. Since \(I=O(\epsilon)\) and \(J-J_\infty=O(\epsilon)\), replace the latter coefficient by \(-s^{-1}\partial_{J_j}\mathcal K(0,J_\infty)\) with integrable error. The derivatives of the remainder in the canonical variables are \(O(\epsilon^3)\) transversely and \(O(\epsilon^{7/2})\) longitudinally. The logarithmic coefficient on the limiting longitudinal origin is explicit. If \(M(J)=\mathcal P_\perp G_v(K,b,U)\), then
\[
 \mathcal K(0,J)=\mathcal P_\perp[J(K,b,U)]+\frac{M(J)^2}{4\beta}.
 \tag{7}
\]
Here the polynomial called \(J(v,\eta,U)\) in the energy expansion is averaged at \(v=K,\eta=b\), and the action vector on the left is \((J_1,J_2,J_3)\). In \(K_2\) all first transverse-transform corrections vanish at \(Q=P=0\), because \(V_1=Q\) times a transverse polynomial. The linear longitudinal terms are \(M(J)Q\) in \(K_1\) and \(M(J)P/(2\beta)\) in \(G_1\). Their bracket gives \(M(J)^2/(4\beta)\) in \(K_3\). Its Euler term vanishes at the origin. Since the harmonic orbit there is a point, the last average leaves this value unchanged.

Variation of constants after the scalar rotations gives limits in all four complex coordinates, including when a limiting action is zero. In the longitudinal coordinates the changes tend to identity because \(\epsilon/\sqrt\epsilon\to0\). In the transverse coordinates the potentially finite phase shift from \(G_1\) also tends to zero. The zero-average homological solution \(G_1\) vanishes at \(Q=P=0\) identically in \(J\), hence its transverse vector field is \(O(\sqrt\epsilon)\) on the improved trajectory. The original moving coordinates give the same co-rotating limits.

## Replay

The standard-library companion checks the exact energy identity and both moving terms with rational polynomial fixtures. It verifies the pinned classical, moving-coordinate and frequency inputs. The coefficient certificate is replayed at its own entry point and the width and action limits follow from the written estimates above.

~~~sh
python ch39-radiation-four-standing-classical-well-actions.py \
  --continuation ../radiation-four-standing-classical-continuation/README.md \
  --incoming ../radiation-four-standing-incoming-loss/README.md \
  --frequencies ../radiation-four-standing-cubic-normal-form/README.md
~~~
