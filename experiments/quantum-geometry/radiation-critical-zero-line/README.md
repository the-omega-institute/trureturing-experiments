# Gap-free critical exclusion on the longitudinal zero-position line

The compact critical-scale exclusion at bounded normalized transverse action had one remaining bounded longitudinal region. At \(X=0\) the leading instantaneous transverse gap vanishes, so the small-gap diagonal connection proof does not apply there. We instead construct finite-matrix approximate reachability with a smooth transverse action cutoff and expanding longitudinal phase-space cutoffs. The estimates are uniform on a sufficiently small neighborhood of that line after any fixed upper action cutoff is chosen. Increasing this cutoff and then shrinking the longitudinal neighborhood excludes mass on the line. Combining this with the preceding actual normalized-action saddle and escape results shows that a hypothetical critical record entrance has no detected norm on any compact longitudinal phase-space region and any bounded normalized-action interval, including those meeting \(X=0\).

[Actual two-standing polynomial and drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual finite-band and compact regular-flow estimates](https://github.com/the-omega-institute/trureturing-experiments/issues/2571)

## Scaled matrix expansion without division by \(X\)

At the critical reading \(c\) use the fixed longitudinal shear and unitary dilation
\[
 h=t_{\rm terminal}-c,\quad \epsilon=\sqrt h,\quad
 x=h^{-3/4}X,\quad \eta=h^{-1/4}P.
\]
The physical transverse Hilbert variables retain their ordinary unit commutator. Use scaled reverse time \(r=1-(t-c)/h\). In the equation \(ih\partial_r\), the actual reversed generator has a polynomial Weyl symbol in \(X,P\) and the transverse pair. The monomial expansion at the critical shear, without writing any negative powers of \(X\), takes the form
\[
 P_h^{\rm rev}
 = p_{0,0}^{\rm rev}1+\epsilon X^2 B_0^w
       +\epsilon S_1\,1
       +hD_{2,h} +h^2 D_{4,h},
 \quad
 p_{0,0}^{\rm rev}=aX^2P^2-\kappa(1-r)X^4 . \tag{1}
\]
Here \(B_0^w=\omega_0(2N_\perp+1)\) is the positive definite reversed mixed oscillator in its fixed normalized basis. The coefficient \(S_1\) is scalar. In \(D_{2,h}\) the transverse degree is at most two, and in \(D_{4,h}\) it is at most four. All their scalar longitudinal polynomial coefficients and their fixed-order derivatives remain bounded for small \(h\), uniformly for \(0\le r\le1\) on compact longitudinal sets. The coefficients may depend on powers of \(\epsilon\). This is exactly the actual block bidegree expansion from the critical monomial scale calculation. The first mixed coefficient \(X^2 B_0\) has order \(\epsilon\); the next mixed \(XP C(U)\) has order \(h\); its \(\eta^2\) and time-dependent mixed rows are of higher order. The cubic has terms starting at \(h^{5/4}\), and the pure transverse quartic has order \(h^2\). All scalar Weyl lower terms have the same or higher orders. The double-root vanishings give the displayed scalar leading symbol and the order-\(\epsilon\) scalar correction. Later scalar terms can be included in \(D_{2,h}\). Thus (1) holds on all bounded \(X,P\), including \(X=0\).

In this fixed oscillator basis use normalized transverse index
\[
 j_n=\epsilon\omega_0(2n+1).
\]
The leading diagonal longitudinal symbols in (1) are then
\[
 p_{0,j}^{\rm rev}(r,X,P)=aX^2P^2-\kappa(1-r)X^4+jX^2. \tag{2}
\]
On every fixed bounded action window \(j_n\le J\), the remaining matrix symbol in (1) differs from that diagonal row by \(O_J(\epsilon)\) in the operator norm of the window and each fixed number of nearby levels, with fixed longitudinal derivatives. Indeed each degree-two transverse matrix element has size \(O(n+1)\), the degree-four ones have size \(O((n+1)^2)\), and all matrices have fixed bandwidth. Thus \(h(n+1)=O_J(\epsilon)\), and \(h^2(n+1)^2=O_J(h)\). This matrix expansion and its diagonal row do not invoke a transverse eigenvalue gap at \(X=0\).

## Finite smooth action truncation and moment bounds

Fix a compact longitudinal momentum range \(|P|\le M\), with \(M\ge1\), and an input action interval \(I\subset[0,J_{\rm in}]\), where we may enlarge \(J_{\rm in}\) to be at least one. Choose \(J>2J_{\rm in}\) as an auxiliary upper action. Let \(C_J\) be a smooth fixed function of \(j_n/J\), between zero and one, equal to one for \(j_n\le3J\) and zero for \(j_n\ge4J\). Let \(Z_J\) be another such diagonal cutoff equal to one for \(j_n\le J\) and zero for \(j_n\ge2J\). They denote actual bounded functions of the fixed oscillator index, hence have finite ranges at every \(\epsilon>0\). Choose a transverse matrix window containing the support of \(C_J\) and its neighboring band. As \(J\) is fixed for the moment, its size is \(O_J(1/\epsilon)\).

Choose a longitudinal radius \(\delta_J\le1\) sufficiently small that, on
\[
 |X|\le4\delta_J,\qquad |P|\le M+3,\qquad 0\le j\le4J,
\]
the velocities in (2) satisfy \(|X'|\le\delta_J/4,\ |P'|\le1/4\). For example it suffices to impose
\[
 32a\delta_J^2(M+3)<\delta_J/4,\qquad
 256\kappa\delta_J^3+8a\delta_J(M+3)^2+32J\delta_J<1/4.
 \tag{3}
\]
These follow from \(X'=2aX^2P,\ P'=4\kappa(1-r)X^3-2aXP^2-2jX\). They can be achieved for every finite \(J\). Take a compact longitudinal cutoff \(\rho_J(X,P)\), between zero and one, equal to one on a smaller rectangle containing all the expanding cutoffs constructed below and zero outside the larger displayed rectangle. It can be a product of a rescaled position cutoff and a fixed momentum cutoff. In particular its derivatives in \(P\) have uniform bounds independent of \(J,\delta_J\).

For the given \(J\) and \(\epsilon\), introduce the bounded Hermitian finite-matrix compact longitudinal evolution with generator
\[
 \Gamma_h(r)=\operatorname{Op}_h^w
                   \big(\rho_J\, C_J P_h^{\rm rev} C_J\big).
\]
Let \(w_h(r)\) be its unitary evolution from terminal data
\[
 w_h(0)=f_h=(\chi^w\otimes\Pi_{I,\epsilon})f,\qquad
 \Pi_{I,\epsilon}=\mathbf1_{\{j_{N_\perp}\in I\}},
\]
for a smooth compact \(\chi\) supported on \(|X|\le\delta_J,|P|\le M\) and arbitrary Hilbert input \(f\). The compact generator preserves Schwartz longitudinal functions for each fixed \(h\), and its transverse range is finite.

All fixed transverse moments of \(j_{N_\perp}\) are bounded on this trajectory uniformly in \(J\) when \(h\) is sufficiently small for that \(J\). We justify the needed uniformity. For \(W_\perp=1+N_\perp\), the matrix of
\[
 W_\perp^{-m}\frac ih[\Gamma_h,W_\perp^{2m}]W_\perp^{-m}
\]
has finite band. The scalar and leading \(B_0\) rows commute with \(W_\perp\), as do \(C_J\) and the longitudinal cutoff. A row from the degree-two part of \(D_{2,h}\) after division by \(h\) has entries \(O(n+1)\). The difference of neighboring weights \(W_\perp^{2m}\) is \(O_m((n+1)^{2m-1})\), so this normalized matrix entry is bounded uniformly. The remaining degree-four part after division by \(h\) has entries \(O(h(n+1)^2)\), giving relative commutator entries \(O(h(n+1))=O(\epsilon J)\) on the compressed support. This is bounded by one for sufficiently small \(\epsilon\) at fixed \(J\). The longitudinal Weyl operator norms of each matrix entry are bounded by the compact-momentum kernel Schur estimate, using finitely many \(P\) derivatives of their symbols. Those derivatives are bounded uniformly because the \(P\) cutoff can be chosen with fixed derivative bounds and the \(X\) support is inside \(|X|\le4\). No \(X\)-cutoff derivative is needed for this kernel norm estimate: integrating twice in \(P\) bounds the kernel by \(Ch^{-1}(1+|X-X'|/h)^{-2}\), with the symbol position argument its midpoint. A fixed finite row and column band therefore gives the stated bounded operator commutator uniformly in \(J\). Gronwall, and the initial action bound, give
\[
 \sup_{0\le r\le1}\|j_{N_\perp}^{\,m}w_h(r)\|
       \le C_m J_{\rm in}^m\|f_h\|,\qquad \epsilon J\le c_0, \tag{4}
\]
where the constants depend on \(M\), the actual polynomial and \(m\), but can be chosen independently of \(J\). The exact commutation of the leading diagonal row is essential here. The norm of \(f_h\) remains its unitary value. For a family of cutoffs \(\chi\) with a fixed sup norm bound, its initial operator norm \(\|\chi^w\|\) is at most that sup bound plus \(o(1)\) for \(h\downarrow0\) at each fixed \(J\). This follows from the scalar nonnegative-symbol Weyl estimate applied to a constant minus its Weyl square.

## Expanding scalar longitudinal cutoffs

Although the leading diagonal velocities depend on the action, the small rectangle condition (3) permits scalar cutoffs that move with a common outward margin. We give the resulting arbitrary-order tail estimate uniformly for the finite matrix evolution at each fixed \(J\).

Choose finitely many nested smooth inside cutoffs \(\theta_\ell(r,X,P)\) between zero and one, of product form in position and momentum. Their support rectangles expand with constant speeds \(\delta_J/2\) in \(|X|\) and \(1/2\) in \(|P|\). At \(r=0\) all are equal to one on a neighborhood of \(\operatorname{supp}\chi\); at each time each successive support lies strictly inside the region where the next cutoff equals one. The transition widths and the nesting margins can be chosen to fit inside \(|X|\le3\delta_J,\ |P|\le M+2\) over the entire unit time interval, for any prescribed finite number of such cutoffs. Indeed the total expansion in radius is \(\delta_J/2\) and \(1/2\), respectively, so the remaining positive widths and margins can be divided among that many cutoffs. Choose the support of \(\rho_J=1\) to contain all these rectangles and their transitions.

For example each one-dimensional inside factor is a smooth nonincreasing cutoff of \(|X|-R_X(r)\) over a fixed positive transition width, and of \(|P|-R_P(r)\) similarly. At the transitions, their derivatives in time plus the leading Hamilton derivative are nonnegative by (3), because their outward boundary speeds exceed the corresponding absolute velocities. The leading diagonal symbol of \(\Gamma_h\) is \(C_J(n)^2\rho_J p_{0,j_n}^{\rm rev}\); its velocities on the transitions are those of (2) multiplied by \(C_J(n)^2\in[0,1]\). Thus the same sign holds for every compressed channel. The derivatives of each inside cutoff vanish outside its compact transition, with no problematic absolute-value derivative at the origin since the cutoff is constant there.

Let \(a_\ell=1-\theta_\ell\), \(A_\ell=a_\ell^w\) (acting scalarly on the transverse matrix). Its Heisenberg derivative for \(\Gamma_h\) has leading diagonal symbol
\[
 b_{\ell,n}=\partial_r a_\ell+
         \{a_\ell,C_J(n)^2\rho_J p_{0,j_n}^{\rm rev}\}\le0 .
\]
The sign and its compact transition support were just proved. The remaining symbol of the derivative has norm \(O_J(\epsilon)\) with support there, up to arbitrarily high-order operator remainders. Indeed the difference from the diagonal symbol in (1) has uniformly bounded \(O_J(\epsilon)\) matrix symbol derivatives, and any matrix Weyl commutator with a scalar cutoff gains a factor \(h\) since its pointwise commutator vanishes. All retained Weyl commutator terms beyond the leading Poisson bracket have derivatives of \(a_\ell\) and thus have that compact transition support. The finite product expansion with compact symbol bounds gives the asserted remainders uniformly in the size of the finite matrix, using operator norm derivatives. The derivatives are fixed-order and bounded at fixed \(J\); their constants may depend on \(\delta_J\) and the number of cutoff layers.

Use the exact nonnegative observable \(A_\ell^*A_\ell=A_\ell^2\), whose derivative has leading diagonal symbol \(2a_\ell b_{\ell,n}\le0\). Its remaining symbol is \(O_J(\epsilon)\) on the transition, with arbitrarily high-order remainder, by product with \(a_\ell^w\) and the same symbolic expansion. Let \(\eta_\ell\) be a fixed smooth moving scalar cutoff equal to one on a neighborhood of that transition support, and supported in the region where \(a_{\ell-1}=1\). The nesting margins ensure this for \(\ell\ge1\). For the leading nonpositive diagonal derivative symbol, put \(\eta_\ell^w\) on both sides, with arbitrary-order remainder by disjoint symbol derivative supports. The scalar Weyl positivity bound in each channel gives an upper bound \(Ch\|\eta_\ell^w w_h\|^2\) for that localized leading term, because its principal symbol is nonpositive with uniformly bounded derivatives on the finite matrix window at fixed \(J\). The compact \(O_J(\epsilon)\) remainder can be localized on the same transition with the same arbitrary-order error. Also \(\eta_\ell^w=\eta_\ell^w A_{\ell-1}+O(h^L)\) for every fixed \(L\), by its symbol support. Thus for some \(C_J\) (allowed to depend on the cutoff sequence)
\[
 \partial_r\|A_\ell(r)w_h(r)\|^2
    \le C_J\epsilon\,\|A_{\ell-1}(r)w_h(r)\|^2
                           +O(h^L)\|f_h\|^2. \tag{5}
\]
For the first layer use the bounded norm of \(w_h\) in place of the preceding cutoff norm, with the same localized estimate. All initial exterior cutoff norms are arbitrary-order small since \(\chi\) is inside every initial cutoff. Integrating (5) and inducting on the finitely many layers gives an additional factor \(\epsilon\) in the squared norm estimate at each layer. The use of the exact cutoff square avoids an unlocalized positivity error at every layer. Given any required power of \(h\), choose sufficiently many fixed layers and sufficiently high finite symbolic expansions. The resulting exterior norm is of that arbitrary order, uniformly in \(r\in[0,1]\), at the fixed \(J\).

These estimates also hold in every fixed longitudinal semiclassical graph norm. On the compact finite matrix symbol of \(\Gamma_h\), commutation with fixed powers of \(1+X^2+(hD_X)^2\) gives their ordinary relative energy bound, since the commutator gains \(h\). Symbol derivatives are bounded uniformly in matrix dimension at fixed \(J\). The initial \(\chi^w f\) is bounded into each such graph norm, and Gronwall propagates those bounds uniformly in \(r,h\) at fixed \(J\). Interpolation between a higher graph moment and the established arbitrary-order small exterior norm gives the weighted arbitrary-order smallness. The exterior cutoff is uniformly bounded in these graph norms, again by its smooth symbol. This justifies applying the actual unbounded longitudinal polynomial to the discarded high longitudinal tails. Multiplying by any fixed physical transverse graph power on the finite window costs at most a polynomial factor in \(1/\epsilon\), also absorbed by selecting higher longitudinal orders.

## Smooth-cutoff residual for the full actual evolution

The approximate reversed path for the full actual generator is now
\[
 z_h(r)=Z_J w_h(r).
\]
It has the exact terminal value \(z_h(0)=f_h\), because the input action lies inside the inner cutoff, and its source norm at \(r=1\) is at most \(\|f_h\|\). It is smooth and Schwartz for every fixed \(h\), with finite transverse range.

The smooth outer cutoff \(C_J\) equals one on the support of \(Z_J\) and every neighboring finite-band level reached by \(P_h^{\rm rev}\), for sufficiently small \(\epsilon\) at fixed \(J\). Thus the exact transverse identity
\[
 Z_J C_J P_h^{\rm rev} C_J=Z_J P_h^{\rm rev}
\]
holds, before and after longitudinal quantization. In particular the full polynomial, including neighboring output levels, is used in the residual, without a hard-wall leakage term from the finite transverse compression. The actual residual is
\[
 (P_h^{\rm rev,w}-ih\partial_r) z_h
    =[P_h^{\rm rev,w},Z_J]w_h
          +\operatorname{Op}_h^w\big(Z_J(1-\rho_J)P_h^{\rm rev}\big)w_h .
 \tag{6}
\]
The second term is of arbitrary power of \(h\) at fixed \(J\), including after division by \(h\), by the weighted longitudinal exterior estimate. Indeed \(\rho_J=1\) on a neighborhood of the last retained compact tube, and we can insert its exterior symbol on the right of this polynomial action with arbitrary-power remainder. The polynomial factors are bounded in a suitable fixed longitudinal graph norm on the finite transverse window.

For the first commutator in (6), the leading scalar and mixed diagonal rows commute with \(Z_J\). A matrix entry of a degree-two term after division by \(h\) is bounded by \(C(n+1)\), while the difference of individual neighboring cutoff values is bounded by \(C\epsilon/J\). Since nonzero such differences occur only near \(j_n\in[J,2J]\), enlarged by the fixed index band, their product is uniformly bounded. A degree-four entry after division by \(h\) costs \(O(h(n+1)^2)\), so multiplication by the cutoff difference gives \(O(\epsilon J)\), also bounded for sufficiently small \(\epsilon\) at fixed \(J\). Localizing the longitudinal symbols by \(\rho_J\) or a slightly larger fixed-shape momentum cutoff gives their uniform \(L^2\) matrix bound independently of \(J\), as in the proof of (4) using only \(P\) derivatives for this kernel estimate. Their longitudinal complement is handled by the arbitrary-order weighted estimates as before. The transition commutator therefore has norm bounded by a uniform constant times the norm of \(w_h\) on an enlarged transverse transition window \(j_n\ge J/2\), plus a vanishing remainder. From (4) this norm is bounded by \(C_m(J_{\rm in}/J)^m\|f_h\|\). We conclude
\[
 \sup_{r\in[0,1]}
 h^{-1}\|(P_h^{\rm rev,w}-ih\partial_r)z_h(r)\|
    \le C_m(J_{\rm in}/J)^m\|f_h\|+o_{h\downarrow0,J}(1)\|f\|.
 \tag{7}
\]
The constants \(C_m\) are independent of \(J\) for sufficiently small \(\epsilon\) at that fixed \(J\). Constants in the vanishing longitudinal error may depend on \(J\), the shrinking support and number of cutoff layers.

Reverse the path parameter to forward time and return by the fixed physical unitary. At fixed \(h,J\) it is an actual Schwartz approximate trajectory through the critical endpoint, with source norm no greater than the desired terminal norm. The positive-shift Duhamel inequality, followed by weak lower semicontinuity in the real boundary limit, gives reachability error bounded by the integral of (7). The shift limit is first taken at that fixed \(h,J\), using the smooth exact polynomial coefficients on the Schwartz path. Since \(Q_c(c+h)\le1-V(c+h,c)V(c+h,c)^*\), the elementary approximate reachability estimate yields, for every sufficiently small \(\delta_J\) as above,
\[
 \boxed{\displaystyle
 \limsup_{h\downarrow0}
 \|Q_c(c+h)^{1/2}\mathcal D_h^{-1}
                (\chi^w\otimes\Pi_{I,\sqrt h})\|
       \le C_m(J_{\rm in}/J)^{m/2}. }\tag{8}
\]
Here \(\operatorname{supp}\chi\subset\{|X|\le\delta_J,|P|\le M\}\), and its sup norm is bounded by a fixed constant. We absorbed this fixed bound into \(C_m\), using the preceding scalar norm estimate as \(h\downarrow0\) at each fixed \(J\). The estimate does not require a nonzero transverse gap anywhere in that support.

## All bounded longitudinal phase-space and normalized-action mass vanishes

For any transported unit critical complementary direction let \(u(c+h)\) be its actual homogeneous entrance bulk component. Its norm tends to one, and the bulk compression of the complementary projection is \(Q_c(c+h)\). Therefore the norm of a physical cutoff applied to \(u(c+h)\) is bounded by the corresponding \(Q_c(c+h)^{1/2}\) operator cutoff estimate (using the adjoint when necessary). Let \(\chi\) be any smooth compact longitudinal phase-space cutoff, and \(I\) any fixed bounded normalized-action interval.

Choose \(M,J_{\rm in}\) containing the momentum and action supports. For any arbitrarily large finite \(J\), split \(\chi\) into a near part supported in \(|X|\le\delta_J\) and a far part with support separated from zero, by multiplying it by a smooth position cutoff equal to one on a smaller neighborhood of \(X=0\). Their sup norms stay bounded by the fixed sup norm of \(\chi\). The near part has limsup detected norm bounded by (8). The far part has detected norm tending to zero by the preceding normalized-action local saddle exclusion and its exact transported-overlap proof. It is eligible for that result at each fixed \(J\), since its support is compact and separated from \(X=0\). Thus
\[
 \limsup_{h\downarrow0}
   \|(\chi^w\otimes\Pi_{I,\sqrt h})\mathcal D_h u(c+h)\|
                     \le C_m(J_{\rm in}/J)^{m/2}.
\]
Only then let \(J\) increase. It follows that
\[
 \boxed{\displaystyle
 \|(\chi^w\otimes\Pi_{I,\sqrt h})\mathcal D_h u(c+h)\|
                       \longrightarrow0
 \quad\text{for every compact }\chi\text{ and bounded }I. }\tag{9}
\]
This conclusion includes the vanishing-position line and indices of order \(h^{-1/2}\). The near-zero proof is qualitative after increasing \(J\) because the longitudinal localization constants depend on the shrinking width in (3). Equation (9) forces a putative entrance to leave every compact set in the longitudinal critical-scale phase plane or every bounded normalized transverse action window (or both). Its physical norm remains asymptotically one. The remaining problem for critical record completeness is therefore tightness at these unbounded scaled regions, rather than concentration at any of the finite scaled characteristics.

## Replay

The companion script checks the actual monomial powers without the divided slope, finite-band smooth action-cutoff identity and its normalized relative commutator bounds. It computes representative actual positive critical coefficients and verifies a sequence of shrinking rectangles (3) for growing finite action cutoffs. A finite numerical trajectory and cutoff-current diagnostic illustrates the favorable velocity margins. The norm conclusions (8)–(9) follow from the analytic matrix-moment, nested-cutoff and reachability estimates.
