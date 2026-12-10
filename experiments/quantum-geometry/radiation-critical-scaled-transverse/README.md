# Critical-scale reachability at growing transverse occupation

The preceding compact longitudinal exclusion for a possible critical record complement controls fixed transverse levels and regular-flow windows with transverse index \(o(h^{-1/2})\). We now include the scale \(n\asymp h^{-1/2}\), where the physical transverse quadratic contributes to the leading longitudinal symbol. The actual mixed quadratic is diagonalized by its full parameter-dependent metaplectic transformation. Although its classical transformation tends to the identity, its quantum action on these growing transverse levels need not do so in norm. Keeping that unitary and its first Weyl connection gives uniform compact reachability at this scale. We also classify the new leading longitudinal dynamics with a fixed normalized transverse action.

[Actual two-standing coefficients and analytic drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Compact regular-flow and finite-band exclusion](https://github.com/the-omega-institute/trureturing-experiments/issues/2571)

## Actual leading symbol at this scale

Let \(c\) be the first critical reading in the increasing analytic time. Set \(h=t-c>0,\ \epsilon=\sqrt h\), and use the fixed critical shear and unitary longitudinal dilation
\[
 x=h^{-3/4}X,\qquad \eta=h^{-1/4}P,\qquad t=c+h\tau,\qquad
 0\le\tau\le1 .
\]
The longitudinal semiclassical parameter is \(h\). The transverse Hilbert coordinates remain physical, with their ordinary unit commutator. On every compact longitudinal chart separated from \(X=0\), the actual scaled generator in the equation \(ih\partial_\tau=P_h^w\) takes the exact form
\[
 P_h=p_{\rm sc}(\tau,X,P)1+\epsilon X^2 Q_\epsilon(\tau,X,P)^w
                                   +\epsilon^4 E_\epsilon(\tau)^w. \tag{1}
\]
In (1) the superscript on \(Q_\epsilon,E_\epsilon\) denotes transverse Weyl quantization, before the remaining longitudinal quantization. The scalar polynomial includes the pure longitudinal quartic and all scalar lower terms. The transverse homogeneous quadratic \(Q_\epsilon\) has negative definite leading coefficient \(Q_0\). The transverse-only polynomial \(E_\epsilon\) has degree at most four, with smooth bounded coefficients. This is the actual block bidegree decomposition: the mixed quartic has degree two in each block, the cubic has transverse degree two and longitudinal degree one, and contraction from Wick to Weyl gives exactly the indicated lower degrees. In the notation of the actual critical-packet calculation,
\[
 Q_\epsilon=B(c+h\tau,\epsilon P/X)
        +\epsilon^{3/2}X^{-1}T(c+h\tau,\epsilon P/X),
\]
with the transverse-only quadratic assigned to \(E_\epsilon\). Here \(B,T\) are real homogeneous transverse quadratics. The scalar part has
\[
 p_{\rm sc}=p_0+O(\epsilon),\quad
 p_0=\kappa\tau X^4-aX^2P^2,\qquad
 \kappa>0,\ a>0 .
\]
The bound follows from the double-root identities of the fixed critical shear, including the disappearance of the \(x^3\eta\) coefficient at criticality. All the displayed estimates hold with every fixed differentiated order on the chosen compact chart. In particular \(Q_\epsilon=Q_0+O(\epsilon)\), and its coefficient derivatives of positive longitudinal or time order are \(O(\epsilon)\).

Use the fixed oscillator basis in which \(Q_0^w=-\omega_0(2N_\perp+1)\), with \(\omega_0>0\). For a transverse index \(n\) define its normalized action
\[
 j_{n,\epsilon}=\epsilon\omega_0(2n+1).
\]
The eigenvalues of \(Q_\epsilon^w\) are \(-\omega_\epsilon(2n+1)\), where \(\omega_\epsilon=\omega_0+O(\epsilon)\) with the same fixed-order derivative bounds. Thus for bounded \(j_{n,\epsilon}\) the leading longitudinal Hamiltonian, including the transverse action, is
\[
 p_{0,j}(\tau,X,P)=\kappa\tau X^4-aX^2P^2-jX^2. \tag{2}
\]
The scalar error in replacing \(p_{\rm sc}-\epsilon X^2\omega_\epsilon(2n+1)\) by \(p_{0,j_{n,\epsilon}}\) is \(O(\epsilon)\) uniformly in this index range with all fixed longitudinal derivatives.

## Uniform finite-window metaplectic estimates

Write \(G_\epsilon\) for the positive real two-dimensional matrix of \(-Q_\epsilon\) in the fixed oscillator coordinates. Its leading value is \(\omega_0 1\). The symplectic matrix
\[
 S_\epsilon=(\det G_\epsilon)^{1/4}G_\epsilon^{-1/2}
\]
has determinant one and satisfies \(S_\epsilon^\top G_\epsilon S_\epsilon=\sqrt{\det G_\epsilon}\,1\). Its deviation from identity and all positive-order coefficient derivatives are \(O(\epsilon)\). On a compact longitudinal neighborhood it can be factored into two symplectic shears and a positive dilation, with real parameters \(O(\epsilon)\) and the same derivative estimates. For example use the ordinary two-by-two triangular factorization at the positive upper-left entry near one. Smoothly extend those parameters by zero outside a larger chart, retaining their values on the neighborhood. The metaplectic implementation \(U_\epsilon\) is the corresponding product of quadratic shear phases and dilations. Pointwise it is unitary and diagonalizes the full quadratic,
\[
 U_\epsilon^* Q_\epsilon^w U_\epsilon=-\omega_\epsilon(2N_\perp+1).
 \tag{3}
\]
The determinant-one identity and the elementary chirp and scaling covariance of the canonical letters justify this exact quantum diagonalization.

The matrix of each differentiated \(U_\epsilon^*\partial_\zeta U_\epsilon\) is a skew-adjoint quadratic transverse operator with coefficients \(O(\epsilon)\), for each longitudinal or time parameter \(\zeta\). Indeed differentiation of the three metaplectic factors inserts their fixed quadratic generators, and conjugation by the other factors transforms a quadratic to another quadratic. Higher fixed derivatives are finite sums of products of such quadratics, with their corresponding small coefficients. The operator norm of a transverse polynomial of degree \(k\) on levels \(n\le K\) is bounded by \(C_k(K+1)^{k/2}\), by the oscillator ladder matrix elements. Consequently the derivatives of \(U_\epsilon\), including its adjoint, restricted to every window \(K\le C/\epsilon\), have uniform norm bounds of every fixed differentiated order.

We specify the finite-matrix and leakage justification required for applying longitudinal symbol estimates to these growing windows. Let \(\Pi_K\) be the oscillator projection onto \(0,\ldots,K\). For each fixed quadratic generator \(L\) of the metaplectic factors, use its compression \(L_K=\Pi_K L\Pi_K\). This has norm at most \(C(K+1)\) and band width two. For \(K\le C'/\epsilon\) and a metaplectic parameter \(\theta=O(\epsilon)\), the finite exponential \(\exp(i\theta L_K)\) is unitary and \(\|\theta L_K\|\) is bounded. Its matrix elements between index sets separated by distance \(d\) obey the operator bound
\[
 \|\Pi_{\rm far}\exp(i\theta L_K)\Pi_{\rm near}\|
       \le \sum_{l\ge \lceil d/2\rceil}\frac{C_0^l}{l!}. \tag{4}
\]
This is its exponential power series and the band width. Parameter differentiation inserts finitely many bounded banded matrices \((\partial^\alpha\theta)L_K\) between such exponentials by the integrals obtained from differentiating the exponential. Expanding the exponentials in these integrals gives the same rapid decay in \(d\) for each fixed differentiated order. A finite product of the factors also has this property, using an intermediate index margin for each factor. In particular a margin at least \(d_0/\epsilon\) gives an error of arbitrarily high power of \(\epsilon\).

The compressed metaplectic product agrees with the true one to this accuracy on a window with such an interior margin. To verify it for one factor, use variation of constants between the true unitary generated by the quadratic \(L\) and the compressed exponential. Their difference on the compressed trajectory is supported within the fixed band of the upper-edge levels, with norm bounded by \(C(K+1)\) times the trajectory's edge norm. Bound that edge norm by (4) for every intermediate parameter between zero and \(\theta\). The integral then gives arbitrary-power smallness. For weighted norms use the physical oscillator graph weight \((1+N_\perp)^m\) for any fixed integer \(m\). The true quadratic unitary preserves its graph with a relative bound on the parameter interval, as seen directly from its linear action on the canonical letters. The edge estimate incurs at worst the additional finite factor \(C_m(K+1)^m\), which is absorbed by (4). Differentiated versions follow from the differentiated exponential integrals and fixed-band quadratic insertions. Applying the same argument to all finitely many factors proves agreement, with derivatives and each fixed oscillator weight, on the interior window. This also provides agreement for the conjugations of the degree-four transverse polynomials in (1).

It suffices below to choose a finite chain of index windows with fixed normalized-action upper endpoints and positive gaps between their endpoints. The largest window has \(K\le C'/\epsilon\), and every window used for actual inputs and all the finitely many banded corrections has margin \(d_0/\epsilon\) from its upper edge. If an action window has a positive lower endpoint, the same estimates hold on its lower margins. No projection below the physical index zero is needed. The resulting finite compressed \(U_\epsilon\) is a pointwise unitary matrix with uniform differentiated operator norm bounds on the largest window, and on the smaller windows its conjugations and derivatives agree with the exact metaplectic ones to all powers of \(\epsilon\).

## First longitudinal Weyl connection and residual

We work on one compact longitudinal tube with \(|X|\) separated from zero. Extend coefficients by smooth compact longitudinal cutoffs, equal to one on a larger tube, and use the finite compressed matrices from the preceding paragraph. They have uniform differentiated operator norm bounds, independently of their size \(O(1/\epsilon)\). The longitudinal Weyl calculus for these matrix-valued symbols is uniform in that size. One can see the operator estimates directly from the Weyl kernel: compact momentum support and two momentum integrations by parts give a kernel bound \(Ch^{-1}(1+|X-X'|/h)^{-2}\) in matrix operator norm, whose row and column integrals are bounded. The finite-order symbolic product expansions have the same uniformity, since the matrix products are bounded in operator norm and the derivatives have the uniform bounds just established. All expansions used below have compact or constant symbol parts. For the unbounded actual polynomial outside the tube the scalar flow localization used below supplies weighted arbitrary-power errors.

Write \(\#\) for the longitudinal Weyl product and \(C_1(A,B)=\frac i2(A_X B_P-A_P B_X)\) for its first-order term. Matrix factors in this formula keep their displayed order. Use the metaplectic \(U=U_\epsilon\) just constructed. Set
\[
 G=C_1(U^*,U),\qquad \widetilde U=U-\tfrac h2 U G.
\]
The matrix \(G\) is Hermitian, since it is the first-order term in \(U^*\# U=1+hG+O(h^2)\). Thus
\[
 \widetilde U^*\#\widetilde U=1+O(h^2),\qquad
 \widetilde U\#\widetilde U^*=1+O(h^2). \tag{5}
\]
For the second identity use \(C_1(U,U^*)=U C_1(U^*,U)U^*\), obtained by differentiating the ordinary pointwise unitary identities. These are symbol and operator estimates with all fixed derivatives. On interior windows \(G\) is a finite-band matrix in the fixed oscillator basis: the quantities \(U^*\partial U\) are quadratic and the products specifying \(G\) have finite degree. The finite compressed identities agree there with the full ones, including the differentiated remainders, by (4).

On the local tube the transformed operator, through first longitudinal Weyl order, is
\[
 \widetilde U^*\# P_h\#\widetilde U
              -ih\,\widetilde U^*\#\partial_\tau\widetilde U
                  =e+hF+O(h^2),
 \quad
 e_n=p_{\rm sc}-\epsilon X^2\omega_\epsilon(2n+1).
 \tag{6}
\]
Here \(e\) is the diagonal matrix of these real entries. The principal quadratic conjugation uses (3). The transverse-only remainder of (1) contributes to \(F\) as \(\epsilon^4 U^*E_\epsilon U/h=\epsilon^2 U^*E_\epsilon U\), of uniform operator size on the growing windows. Each first longitudinal Weyl product, the polar correction from (5) and the time connection are also of size \(h\), with uniform differentiated bounds after division by \(h\). This can be checked in finite matrices using their ordinary Weyl product expansion. In the interior windows the full \(F\) is finite-band with a width independent of \(\epsilon\). After conjugation by \(U\), every derivative of \(P_h\) remains a transverse polynomial of degree at most four, and each inserted derivative \(U^*\partial U\) is quadratic. Products of the finitely many such factors in the first-order row have bounded degree, so have fixed band width. Formula (4) identifies the compressed version with this polynomial expression on the interior to arbitrary power. We can therefore use the explicit full first-order row there and extend by an index cutoff on a larger interior window. The symbol \(F\) may be taken Hermitian. The first term on the left of (6) is self-adjoint, and the time connection is self-adjoint modulo \(O(h^3)\), because the derivative of \(\widetilde U^*\#\widetilde U\) is \(O(h^2)\). Symmetrizing the first-order row consequently alters the displayed remainder by at most \(O(h^2)\). The scalar diagonal \(F_{nn}\) is real.

The remaining separated eigenvalue gap between neighboring channels is
\[
 e_m-e_n=-2\epsilon X^2\omega_\epsilon(m-n).
\]
Choose the finite-band correction on the interior window
\[
 C_{mn}=-\frac{hF_{mn}}{e_m-e_n}\quad(m\ne n),\qquad C_{nn}=0 .
\]
Extend it by smooth longitudinal cutoffs and a larger safe index cutoff where needed. It is anti-Hermitian and has uniform differentiated operator norm \(O(\epsilon)\), because \(h/\epsilon=\epsilon\), \(|X|\) is bounded below on the tube, and the gap grows with the nonzero integer difference. Put
\[
 J_h=\widetilde U\#(1+C),\qquad
 E_h=e+h\,\operatorname{diag}F .
\]
The following direct intertwining calculation is useful because the order-one metaplectic action on the high modes is retained throughout:
\[
 (e+hF)\#(1+C)-(1+C)\# E_h-ih\,\partial_\tau C
           =hF_{\rm off}+[e,C]+O(h\epsilon)=O(h\epsilon).
\]
The pointwise commutator cancels the off-diagonal row exactly. Terms with \(hF C\) are \(O(h\epsilon)\), the derivative of \(C\) is \(O(\epsilon)\), and replacing pointwise multiplication with the Weyl product in the displayed commutator adds \(O(h\epsilon)\) by its differentiated bounds. Combining this with (5)–(6) gives on the compact tube, in the safe windows,
\[
 \begin{split}
 P_h\# J_h-J_h\# E_h-ih\,\partial_\tau J_h&=O(h\epsilon),\\
 J_h^*\#J_h&=1+O(h),\qquad J_h\#J_h^*=1+O(h).
 \end{split} \tag{7}
\]
The second line uses anti-Hermiticity of \(C\) and \(C^*C=O(\epsilon^2)=O(h)\). Multiplication by the approximate two-sided inverse in (5) has error \(O(h^2)\) in the first line, which is smaller than \(h\epsilon\).

The scalar diagonal symbol
\[
 E_{h,n}=p_{\rm sc}-\epsilon X^2\omega_\epsilon(2n+1)+hF_{nn}
\]
differs by \(O(\epsilon)\) from (2), uniformly in the growing windows, with all fixed longitudinal derivatives. Equations (5)–(7) include the actual transformed transverse quartic and the longitudinal and time metaplectic connections. Both contribute at leading order to the first correction when \(n\asymp 1/\epsilon\). Their omission could leave a nonvanishing divided residual.

## Compact reachability for bounded normalized action

Let \(\chi\in C_c^\infty(\mathbb R^2)\) be a longitudinal cutoff and \(I\subset[0,\infty)\) a compact interval of normalized actions. Suppose there is a slightly larger action interval \(I^+\) (relative to \([0,\infty)\)) and a larger longitudinal support neighborhood such that, for every \(j\in I^+\), all terminal points there at \(\tau=1\) have backward (2) trajectories regular on \([0,1]\), staying in one compact subset of \(X\ne0\). The required margin is uniform on the compact action and longitudinal parameter family. We can for example choose a product cutoff supported in the interior of any such regular subset in the combined longitudinal and action variables. Write
\[
 \Pi_{I,\epsilon}=\mathbf 1_{\{\epsilon\omega_0(2N_\perp+1)\in I\}} .
\]

Use the diagonal scalar unitary evolution \(S_h(\tau,1)\) for \(E_{h,n}^w\) after compact longitudinal extension, in the enlarged safe index window. For the indices under consideration the scalar classical flow remains in the larger compact tube for small \(\epsilon\). This follows by uniform smooth ODE dependence because the symbol and its derivatives converge uniformly to (2) for that index's action \(j_{n,\epsilon}\). The scalar microlocal localization estimate on this compact tube is uniform over these indices. In fact the successive scalar Heisenberg cutoff symbols solve finite-time transport equations with uniform coefficient derivatives, and the Weyl remainder after arbitrarily many orders can be made arbitrarily small in each fixed semiclassical weighted Sobolev norm. Gronwall bounds for these weighted propagators use the compact symbol derivatives and the factor \(h\) in their scalar commutators. This is the same compact scalar localization proof as for fixed channels, with uniform derivatives now furnished by (7).

For arbitrary scaled Hilbert input \(f\), put \(f_0=(\chi^w\otimes\Pi_{I,\epsilon})f\) at the terminal slice. Use \(J_h(1)^* f_0\) as the terminal scalar-channel state, discarding the components outside \(I^+\). That discarded norm in every required fixed oscillator weight is of arbitrarily high order by the action-window margin, (4), and the finite-band corrections in \(J_h\). The same is true of each necessary longitudinal derivative estimate. Multiplication by the smooth matrix symbol \(J_h^*\) preserves the longitudinal microlocal support up to arbitrary-power small errors. Thus the scalar state has initial norm equal to \(\|f_0\|\) up to \(C h\|f\|\) by (7). Apply \(S_h(\tau,1)\) to it and reconstruct with \(J_h(\tau)\). At \(\tau=1\) the difference from \(f_0\) is \(O(h)\|f\|\) by the second line of (7). At \(\tau=0\) its norm is also at most \(\|f_0\|+O(h)\|f\|\). This approximate trajectory uses only finitely many transverse indices at each fixed \(h\), and is Schwartz in the longitudinal coordinate because the compact cutoff is smoothing and the extended compact scalar and matrix evolutions preserve Schwartz functions.

Its divided residual for the actual full scaled generator has norm at most \(C\epsilon\|f\|\), uniformly on the interval. On the compact tube this is the first line of (7). Leakage of the transverse compression against the full generator is arbitrarily small, by (4) with its margins and the finite-degree polynomial factors in (1). In particular the true output of \(P_h\) on the finitely supported approximate state is used. Outside the compact tube, the weighted scalar microlocal estimates, the compact matrix corrections and the bounded longitudinal derivatives of the growing-window metaplectic symbols absorb the polynomial growth of the full generator. Their arbitrary-power estimates also absorb the powers of \(1/\epsilon\) in the transverse weights. Consequently the error divided by \(h\) remains \(O(\epsilon)\|f\|\).

Return the approximate path by the physical unitary \(\mathcal D_h^{-1}\) including the fixed shear. At each fixed \(h\) its positive-shift residual tends in Hilbert norm to the real residual, uniformly on the compact time interval, because its path is Schwartz. The contractive positive-shift variation formula and the weak real boundary at source \(c\) give a physical initial test \(\psi_h\) with
\[
 \|\psi_h\|\le\|\mathcal D_h^{-1} f_0\|+C\epsilon\|f\|,
 \quad
 \|V(c+h,c)\psi_h-\mathcal D_h^{-1} f_0\|\le C\epsilon\|f\|.
\]
Here the real norm inequality follows by weak lower semicontinuity after the shift is removed at that fixed \(h\).

For a contraction \(V\) and a target \(g\), if it is approximated by \(V\psi\) with error \(b\) and \(\|\psi\|\le\|g\|+b\), then
\(\|g\|^2\le\|V^*g\|(\|g\|+b)+b\|g\|\). Hence
\(\|g\|^2-\|V^*g\|^2\le C b\) on uniformly bounded targets. The positive critical atom satisfies \(Q_c(c+h)\le1-V(c+h,c)V(c+h,c)^*\). Applying this to our constructed path proves
\[
 \boxed{\displaystyle
 \left\|Q_c(c+h)^{1/2}\mathcal D_h^{-1}
                      (\chi^w\otimes\Pi_{I,\sqrt h})\right\|
       \le C_{\chi,I}h^{1/4}. }\tag{8}
\]
Unlike the fixed-mode gap corrections, the estimate is uniform over the entire bounded normalized-action interval, which contains order \(h^{-1/2}\) physical transverse levels. It follows from the full actual polynomial, including the cubic and Weyl lower rows retained in (1), (6) and (7).

The regularity condition is nonempty for every bounded interval of actions, including intervals separated from zero. For instance fix \(J>0\) with \(I^+\subset[0,J]\), choose \(L>0\) so small that
\(2aL^2<L/8\) and \(4\kappa L^3+2aL+2JL<1/8\).
For terminal data \(L/2\le X\le3L/4,\ |P|\le1/4\), the reversed equations of (2) on
\(L/4\le X\le L,\ |P|\le1/2\) have \(|X'|<L/8,\ |P'|<1/8\). The inequalities follow directly from the derivatives of the symbol. A first-exit argument on the interval of length one keeps every such ray strictly in the larger box. Cutoffs on these terminal data fulfill the hypotheses of (8) simultaneously for every \(j\) in this interval. The corresponding high transverse window is a genuine part of the unresolved critical tails.

## Classification of the new longitudinal flow

For each fixed \(j\ge0\) the reversed leading symbol is
\[
 p_{\rm rev,j}(r,X,P)=aX^2P^2-\kappa(1-r)X^4+jX^2,
 \qquad r=1-\tau .
\]
Its exact energy derivative is \(+\kappa X^4\). As for \(j=0\), a bounded-\(X\) trajectory on a finite interval has bounded \(XP\) by this energy identity, hence has a positive lower bound on \(|X|\) if initially nonzero, and bounded \(P\). The line \(X=0\) is stationary. Finite-time failure before \(r=1\) forces unbounded \(X\). Near such a failure, the positive energy lower bound and \(\tau>0\) put the ray on the eventual strictly outgoing sign of \(Y=P/X\) beyond a sufficiently large radius. The compactified equation with \(\ell=X^{-2}\) is
\[
 \ell'=-4aY,\qquad
 \ell(Y^2)_\ell=2Y^2-2\kappa\tau/a+j\ell/a,\qquad
 r_\ell=-(4aY)^{-1}.
\]
Indeed \(F(\tau,Y,\ell)=aY^2-\kappa\tau+j\ell\), so
\(\ell Y_\ell=(2F-\ell F_\ell)/F_Y\), giving the displayed extra term. Integrating its linear equation for \(Y^2\), using the lower bound on \(Y\), gives \(Y=\sqrt{\kappa\tau/a}+O(\ell)\). The same strictly outgoing compactification therefore persists for bounded normalized action.

For trajectories complete up to \(r=1\), reflect the negative half-plane and put
\[
 \sigma=-\log\tau,\quad
 q=\log |X|-\tfrac34\sigma-q_*,
 \quad v=2a\tau XP-\tfrac34,\quad
 e^{4q_*}=\frac{3}{32a\kappa}.
\]
The exact transformed classical equations are
\[
 q'=v,\qquad
 v'=-v+\tfrac34(e^{4q}-1)
             -4a e^{2q_*}j\, e^{-\sigma/2}e^{2q} . \tag{9}
\]
The extra term follows from \(d(XP)/dr=4\kappa\tau X^4-2jX^2\). It decays in logarithmic time on bounded \(q\)-sets. For \(q<0,v\le0\), the force is strictly negative and the trajectory remains in this lower outward region. It has \(q\to-\infty,\ v\to-3/4\). Eventually \(q\le C-\sigma/2\), so the forcing in the equation for \(v+3/4\) is \(O(e^{-3\sigma/2})\). Hence \(q+3\sigma/4\) tends to a finite real value and \(e^\sigma(v+3/4)\) has finite limit. This is regular continuation to \(r=1\).

For a sufficiently large fixed \(q_+\) depending on bounded \(j\), every trajectory entering \(q>q_+,v\ge0\) remains outward and reaches \(q=\infty\) in finite logarithmic time. In fact the added term in (9) is bounded by a constant times \(e^{2q}\), so for large \(q\) the positive force is bounded below by \(c e^{4q}\). The barrier \(v=d e^{2q}\) with sufficiently small fixed \(d>0\) has a positively pointing derivative for \(v e^{-2q}\) on its lower side and then gives finite-time blowup as in the \(j=0\) proof. Therefore a complete trajectory that never enters the lower outward region must have bounded \(q\): entering unbounded positive \(q\) would require an outward crossing of \(q_+\), and entering unbounded negative \(q\) would require a crossing with \(q<0,v\le0\). Its \(v\) is also bounded by the damped equation with bounded force.

For such a bounded complete trajectory, write \(F(q)=3(e^{4q}-1)/4\) and \(D=\frac12 v^2-\int_0^q F(s)ds\). The derivative from (9) is
\[
 D'\le -\tfrac12 v^2+C_j e^{-\sigma}.
\]
Since \(D\) is bounded, \(v\in L^2(d\sigma)\). Its derivative is bounded, hence \(v\to0\). If along a sequence \(F(q)\) stayed separated from zero, then \(q'=v\to0\) and the decaying perturbation would keep the same nonzero forcing sign on a fixed following time length. The equation for \(v\) would contradict \(v\to0\). Thus \(q\to0\). Such trajectories approach the identical critical-arrival saddle rather than the regular physical coordinate limit.

Equivalently augment (9) by the normalized variable \(J=je^{-\sigma/2}\), \(J'=-J/2\). The autonomous saddle \((q,v,J)=(0,0,0)\) has eigenvalues \((-1\pm\sqrt{13})/2\) and \(-1/2\), with a two-dimensional local stable manifold. The remaining complete critical-arrival trajectories lie in its global stable set. The additional stable parameter is precisely the scaled transverse action. This classification is for the leading flow in each fixed-action fiber. The compact exclusion (8) has been proved on its regular part. Uniform outgoing-packet exclusion for these growing channels, and a quantum estimate eliminating its stable set or controlling mass outside compact longitudinal coordinates or bounded normalized action, remain further requirements for deciding the critical record complement.

## Replay

The companion replay checks the actual scaled transverse quadratic coefficients using the pinned coupled critical symbol producer, verifies finite-matrix symplectic diagonalization and the first-order gap correction, and checks the exact additional action-dependent classical drift identities. It samples the regular-flow boxes at fixed positive normalized actions in the reference conformal normalization. The uniform operator inequality (8) uses the preceding finite-matrix and symbolic-calculus argument.
