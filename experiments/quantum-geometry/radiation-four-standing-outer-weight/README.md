# The outer-center projection before the four-standing threshold

The precritical unitary evolution of the actual four-standing radiation model has a canonical orthogonal projection that gives the total probability reaching its two outer well centers, in logarithmic-time average. Every fixed Hilbert vector has a unique limiting total weight there. The projection equals the identity on the two constructed incoming channel ranges and annihilates the range of the limiting precritical adjoint. On its range the outer-scale measure concentrates at the two centers at every sufficiently late reading in the limit. It also divides the part of the weak endpoint kernel orthogonal to the known channels according to whether its averaged mass reaches the centers or the origin of the outer scale.

Let \(A(t)\) be the full forward Hamiltonian in the positive analytic drift clock, \(c\) its first critical reading, \(h=c-t\), and \(\sigma=-\log h\). Work in the physical oscillator representation, with \(W=1+\sum_{j=1}^4N_j\), and put \(\psi(t)=U(t,t_0)f\) for a fixed strictly precritical source \(t_0\) in the certified drift interval. The nonnegative critical homogeneous quartic of \(-A(c)\) is \(p_c\). The positive derivative and threshold geometry are the actual model results. In particular \(p_c\) has an exact sum of squares of real homogeneous quadratic polynomials, by its positive critical Gram representation. [Four-standing threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

For \(\psi(t)\) let \(\mu_{\psi(t)}\) be its positive coherent-state measure in the fixed physical phase coordinates \(z\), and \(\widetilde\mu_\sigma\) its pushforward by \(Z=hz\). For every fixed datum these measures are tight uniformly in strict time. Their averages over \([S,S+1]\) are asymptotically supported on \(\{0,z_1,z_2\}\), where \(z_j\) are the two oriented well centers. Graph data satisfy
\[
 \sup_t h^4\|W\psi(t)\|^2<\infty,\quad
 R_h=h^3\operatorname{AW}(p_c),\quad
 r_h=\langle\psi(t),R_h\psi(t)\rangle,\quad
 \int_{\sigma_0}^\infty r_h\,d\sigma<\infty .                     \tag{1}
\]
These are the established outer localization, normal integral, and radial centers estimates. This proof uses the normal integral and radial centers manuscripts pinned to SHA-256 db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd and 7cea4ab2b29151b4760b798161c139b128526b96e461611b043bafe9ed70f593, respectively. [Integrated normal energy](https://github.com/the-omega-institute/trureturing-experiments/blob/f58250559504f82d588fe93f81396de401b6e174/experiments/quantum-geometry/radiation-four-standing-normal-integral/README.md) · [Radial-center concentration](https://github.com/the-omega-institute/trureturing-experiments/blob/c6fc96ab05bbff2ce44eb001625e91aa5f5441fc/experiments/quantum-geometry/radiation-four-standing-radial-centers/README.md)

## Monotone inverse forms

Use the real physical dilation symbol \(m\) of the normal integral estimate. It is smooth of order two, and \(|m|\le C\sqrt{p_c}\) globally. For a positive scalar \(C_0\) chosen below define the positive form \(B_h\) by the expression
\[
              B_h=C_0-h^3 A(c-h)+h^2 m^w .                         \tag{2}
\]
The outer energy inequality, Gaussian comparison of \(m^w\) with \(\operatorname{AW}(m)\), and the scalar bound
\(h^2 |m|\le \varepsilon h^3p_c+C_\varepsilon h\)
give, for sufficiently large \(C_0\) and all small \(h>0\),
\[
                   B_h\ge 1+c_1 R_h+c_1 h^4 W^2 .                \tag{3}
\]
The comparison error on \(m\) is of order zero, since its second and higher derivatives are bounded. The upper estimate \(B_h\le C_h W^2\) at each fixed positive \(h\) follows from degree-four Weyl form bounds. These lower and upper bounds make (2) a closed positive form with domain \(D(W)\), whose positive self-adjoint operator and bounded inverse are also denoted by \(B_h\) and \(B_h^{-1}\).

On each compact strictly precritical interval the unitaries \(U(t,t_0)\) and their inverses map \(D(W^2)\) onto itself, by the common-domain graph evolution. At a fixed pair of times the maps are bounded for this graph norm by the closed graph theorem, since they are bounded on Hilbert space. Interpolating the scale of the positive self-adjoint \(W\) gives bounded maps on \(D(W)\) in both directions. Thus the forms pulled back by \(U(t,t_0)\) all have the same dense domain \(D(W)\). The logarithmic derivative bound of the normal integral proof, prior to evaluating its form error on a fixed orbit, is
\[
 \frac{d}{d\sigma}\langle\psi(t),B_h\psi(t)\rangle
 \le -c_2\langle\psi(t),R_h\psi(t)\rangle
       +C_2\langle\psi(t),(h^5W^2+h^3W+h)\psi(t)\rangle .          \tag{4}
\]
The derivative holds on graph orbits by the common-domain product rule. Since \(h^3 W=h(h^2 W)\) and \(2h^2W\le 1+h^4W^2\), the last term is bounded by \(C_3 h\langle\psi,B_h\psi\rangle\) using (3). The positive forms
\[
          e^{C_3 h} U(t,t_0)^* B_h U(t,t_0)
\]
therefore decrease as \(\sigma\) increases, first tested on \(D(W^2)\). Integrating at any two fixed strict times and using graph density passes the order to their common form domain \(D(W)\). The power \(e^{C_3 h}\) has derivative \(-C_3h e^{C_3h}\) in this clock. The fixed-time inverse order follows from the variational formula \(\langle g,B^{-1}g\rangle=\sup_v(2\operatorname{Re}\langle g,v\rangle-B[v])\) on the common form domain. The inverses increase and have norm at most one. They converge strongly by the bounded monotone operator theorem, which follows here also from \(\|(D_2-D_1)g\|^2\le\langle g,(D_2-D_1)g\rangle\) for an increasing sequence of positive contractions. Since \(e^{C_3 h}\to1\), this gives the self-adjoint limit
\[
        J=\operatorname{s\!-\!lim}_{t\uparrow c}
                         U(t,t_0)^*B_h^{-1}U(t,t_0).               \tag{5}
\]

## Reconstructing inverse moments on the outer scale

Let \(A_k(t,z)\) be the degree-\(k\) homogeneous part of the Weyl symbol of \(A\), including the actual Weyl contractions at lower degrees. Define
\[
        q(Z)=C_0+\partial_t A_4(c,Z)-A_3(c,Z).
\]
Increase \(C_0\) so that \(q\ge1\), using the positive quartic derivative and the strictly lower order cubic. In the original coordinates there is the exact decomposition in forms
\[
           B_h=R_h+q(hz)^w+h^2m^w+E_h^w .
\]
The remainder \(E_h\) consists of coefficient Taylor remainders of size \(O(h\langle Z\rangle^4)\) in the scaled variable \(Z=hz\), and the \(h^3\) Weyl-to-anti-Wick correction of \(p_c\), a polynomial of physical degree at most two. In fact \(-h^3 A_4(c-h,z)=h^3 p_c(z)+\partial_t A_4(c,hz)+O(h|hz|^4)\). The cubic equals \(-A_3(c,hz)+O(h|hz|^3)\) after multiplication by \(-h^3\); the quadratic and lower rows are smaller in that scaling. No time derivative of \(Z\) occurs in these fixed-time expansions.

For a real smooth compact function \(\eta(Z)\), put \(a_h=(\eta/q)(hz)^w\) and \(\eta_h=\eta(hz)^w\). The common isotropic phase dilation \(Z=hz\) uses semiclassical parameter \(h^2\). Polynomial Weyl multiplication, finite in the polynomial factor, gives
\[
 \|q(hz)^w a_h-\eta_h\|=O_\eta(h^2),\qquad
              \|E_h^w a_h\|=O_\eta(h).
\]
For the latter, all Taylor remainders are \(O(h)\) with their fixed derivatives after the scaling and localization. Each remaining physical degree-two term carries \(h^3\), which is \(O(h)\) after scaling. These estimates are uniform in the scaled compact support. The operators \(a_h\) have uniformly bounded Hilbert norm and \(\|W a_h\|\le C_\eta h^{-2}\) by the same finite product. At fixed \(h\) they are smoothing.

To bound the part involving \(R_h\), take the exact real quadratic sum of squares \(p_c=\sum_\ell q_\ell^2\) from its critical Gram form. With \(Q_{\ell,h}=h^{3/2}q_\ell^w\), the form
\[
        R_h-\sum_\ell Q_{\ell,h}^*Q_{\ell,h}
\]
is bounded in absolute expectation by \(C h^3 W\). The product of quadratic Weyl symbols has only a bounded lower difference from the square, and the anti-Wick comparison costs order two. The commutator \([Q_{\ell,h},a_h]\) has operator norm \(O_\eta(h^{3/2})\). Indeed in the isotropic phase coordinates \(Q_{\ell,h}\) has symbol \(h^{-1/2}q_\ell(Z)\) and its polynomial Weyl commutator supplies \(h^2\) times a smooth compact symbol. Therefore
\[
 R_h[a_h\psi(t)]\le C_\eta(r_h+C_fh)
\]
for graph data. To see the error terms explicitly, bound each \(Q_{\ell,h}a_h\psi\) by \(a_h Q_{\ell,h}\psi+[Q_{\ell,h},a_h]\psi\). The form difference on \(\psi\) has size \(C h^3\langle\psi,W\psi\rangle\le C_fh\) by (1). The same difference on \(a_h\psi\) is at most \(C_\eta h\|\psi\|^2\) by the graph bound on \(a_h\).

For any unit Hilbert test \(g\), put \(v=B_h^{-1}g\). It satisfies \(R_h[v]\le C\) by (3) and \(B_h[v]=\langle v,g\rangle\le1\). By the positive form Schwarz inequality, the pairing of \(v\) with \(R_h a_h\psi\) has absolute value at most \(C_\eta(\sqrt{r_h}+C_f\sqrt h)\), interpreted in the form sense. The \(h^2 m^w\) term costs \(C_\eta\sqrt h\|\psi\|\): in coherent-state form use \(h^2|m|\le C\sqrt h (h^3 p_c)^{1/2}\), apply Schwarz to the two coherent-state transforms with the weight on \(v\), and then use the uniform bound on \(R_h[v]\). Its Weyl comparison error is \(O(h^2)\). Combining these estimates against all unit \(g\) proves the localized comparison
\[
 \|B_h^{-1}\eta_h\psi(t)-a_h\psi(t)\|
                 \le C_\eta\big(\sqrt{r_h}+C_f\sqrt h\big).        \tag{6}
\]
The identity used here is \(\langle g,B_h^{-1}\eta_h\psi-a_h\psi\rangle
=\langle B_h^{-1}g,\eta_h\psi\rangle-B_h(B_h^{-1}g,a_h\psi)\), with the form convention antilinear in the first slot. Thus the argument needs only the form domain for the inverse image of \(g\).

By (1), the squared norm on the left of (6) has vanishing integral over any sliding interval \([S,S+1]\) as \(S\to\infty\). Remove \(\eta\) by choosing it equal to one on an increasing fixed outer ball with \(0\le\eta\le1\). The norms of \((1-\eta_h)\psi\) and of \(((1-\eta)/q)(hz)^w\psi\), after squaring, are bounded by the corresponding coherent-state exterior tails plus \(O_\eta(h^2)\). For one real bounded symbol \(a(hz)\), this follows by comparing its Weyl form with the anti-Wick form by centered Gaussian Taylor expansion and using the inequality \(\|\operatorname{AW}(a)u\|^2\le\langle u,\operatorname{AW}(a^2)u\rangle\). The compact cutoffs and \(1/q\) have bounded derivatives in \(Z\). Tightness of the outer measures and \(\|B_h^{-1}\|\le1\) prove
\[
 \lim_{S\to\infty}\int_S^{S+1}
 \|B_h^{-1}\psi(t)-(1/q)(hz)^w\psi(t)\|^2\,d\sigma=0 .             \tag{7}
\]
This first follows for graph data. All operators in the difference are uniformly bounded. Approximate any datum by graph data and use unitarity for a uniform-in-time bound on the approximation. This gives (7) for all fixed Hilbert data.

Combining (5) and (7), and comparing bounded Weyl and coherent-state readouts, gives
\[
 \begin{split}
 \lim_{S\to\infty}\int_S^{S+1}\int q(Z)^{-1}\,d\widetilde\mu_\sigma(Z)\,d\sigma
       &=\langle f,J f\rangle,\\
 \lim_{S\to\infty}\int_S^{S+1}\int q(Z)^{-2}\,d\widetilde\mu_\sigma(Z)\,d\sigma
       &=\langle f,J^2 f\rangle .
 \end{split}                                                      \tag{8}
\]
The second identity uses strong convergence of the pulled inverse and norm comparison in the average. The squared norm of \((1/q)(hz)^w\psi\) differs from its \(q^{-2}\) coherent-state expectation by \(O(h^2)\|\psi\|^2\). To verify this, the finite first-order Weyl product estimate at parameter \(h^2\) bounds the difference from \((1/q^2)(hz)^w\) in norm by \(O(h^2)\), and Gaussian comparison gives the same bound against its anti-Wick form. No energy moments of the original datum are needed here.

## The projection and the part of the kernel outside known channels

At the origin \(q(0)=C_0\). Choose the positive-cubic ray representative \(r\) and write \(F(v)=-\kappa v^4+C v^3\) where \(\kappa=\partial_t A_4(c,r)>0\), \(C=A_3(c,r)>0\). At its center \(v=K=3C/(4\kappa)\), \(q(Kr)=C_0-F(K)\), with \(F(K)=CK^3/4>0\). The two centers have the same value of \(F(K)\) by the spatial half-period translation preserving the actual coefficients. These values are independent of the longitudinal ray normalization. Write
\[
                  a=C_0^{-1},\qquad b=(C_0-F(K))^{-1}>a .
\]
Outer concentration implies that the bounded continuous symbol \((q^{-1}-a)(q^{-1}-b)\) has average tending to zero on every fixed input. Equation (8) gives
\[
               J^2-(a+b)J+ab\,1=0,\qquad
                    P_{\rm out}=\frac{J-a\,1}{b-a}.
\]
Self-adjointness makes \(P_{\rm out}\) an orthogonal projection. Every averaged weak measure limit has mass \(\|P_{\rm out}f\|^2\) on the two centers combined and mass \(\|(1-P_{\rm out})f\|^2\) at the origin. Indeed the supports are those three points and (8) solves the two-value moment equation. Since these weights are independent of the subsequence, the averages evaluated at any bounded smooth phase-space symbol equal to one near both centers and zero near the origin converge to \(\|P_{\rm out}f\|^2\).

Write \(T=\operatorname{s\!-\!lim}_{t\uparrow c}U(t_0,t)\), the limiting isometry of the adjoints. For \(f=Tg\), \(\psi(t)\to g\) in norm, since \(\|U(t,t_0)Tg-g\|=\|Tg-U(t_0,t)g\|\). For a fixed Hilbert vector the rescaling \(Z=hz\) of its finite coherent-state measure concentrates at zero, and norm convergence preserves this statement. Thus \(P_{\rm out}T=0\). For each known Cook basis state, its exact trajectory is norm close to a corrected packet. In its fixed phase coordinates the packet center in \(Z\) tends to its well center, while each fluctuation width tends to zero after multiplication by \(h\). This follows on the finite Schwartz profiles from the longitudinal widths \(h^{-1/4},h^{1/4}\) and fixed transverse widths, and from the fixed Gaussian coherent-state convolution. It follows that \(P_{\rm out}\) fixes that basis state. By density it fixes the closed combined known Cook range \(\mathcal C\).

The residual space \(\ker T^*\ominus\mathcal C\) therefore reduces \(P_{\rm out}\). Its intersection with the range of \(P_{\rm out}\) has all logarithmic-time averaged outer mass at the two centers, and its intersection with the kernel of \(P_{\rm out}\) has all such mass at zero. This dichotomy holds for every actual residual vector, whether or not either intersection is nonzero. It leaves open the individual weights of the symmetry-related centers and the completeness of the constructed oscillator channels.

## Pointwise concentration on the outer projection

Let \(E_*=C_0-F(K)=1/b\) and let \(O\) be any open neighborhood of the two centers. We prove that
\[
 f\in\operatorname{ran}P_{\rm out}\quad\Longrightarrow\quad
                \widetilde\mu_\sigma(O^{\rm c})\longrightarrow0 .
 \tag{9}
\]
Consider the exact anti-Wick symbol \(b_h^{\rm AW}\) of \(B_h\), written in \(Z=hz\) but quantized with the original physical coherent-state transform. The polynomial rows in \(B_h\) have the finite inverse heat expansion in the physical coordinates. For the order-two \(m\) row use its actual Weyl symbol in the anti-Wick readout and retain the bounded \(O(h^2)\) Weyl Gaussian error as an operator. With this convention the retained symbol is
\[
 b_h^{\rm AW}(Z)=h^{-1}p_c(Z)+q(Z)+h^2m(Z/h)+e_h(Z),\qquad
     |e_h(Z)|\le C h\langle Z\rangle^4 .
\]
Indeed the finite heat correction of \(h^{-1}p_c(Z)\) is \(O(h\langle Z\rangle^2)\), since the heat operator after scaling is \(e^{-h^2\Delta_Z/4}\). The other polynomial Taylor and heat terms have the stated bound. Also \(|h^2m(Z/h)|\le C\sqrt{p_c(Z)}\), by homogeneity of \(p_c\) and the global bound on \(m\). Thus the retained symbol is bounded below by
\[
       \frac1{2h}p_c(Z)+q(Z)-C h\langle Z\rangle^4.             \tag{10}
\]
Here Young's inequality absorbs the \(m\) term with an error \(O(h)\), uniformly in \(Z\).

The drift gives \(q(Z)\ge C_0+d|Z|^4-C|Z|^3\) for some \(d>0\). Once \(h\) is small, (10) exceeds \(E_*+1\) outside a fixed ball, by increasing that ball if needed. On the two entire critical lines the restriction of \(q\) is \(C_0+\kappa v^4-Cv^3\) with \(C>0\) in each chosen orientation and \(v\in\mathbb R\). Its sole global minimum is at \(v=K>0\). The negative signed half-line has value at least \(C_0>E_*\). Thus among the compact zero set of \(p_c\), the minimum of \(q\) is \(E_*\), attained precisely at the two centers. Compactness gives the overall lower bound \(E_*-o(1)\) in (10), and a strict uniform gap \(E_*+d_O\) on \(O^{\rm c}\) for sufficiently small \(h\), with \(d_O>0\). For example if either assertion failed on the fixed ball, a convergent sequence of violating points would have \(p_c\to0\), because \(q\) is bounded there and the first term in (10) is nonnegative. The limiting point lies on the two lines, and in the second case also on the closed \(O^{\rm c}\). This contradicts the corresponding minimum or strict gap on those line sections. The proof includes the origin and both opposite signed rays.

As a result the anti-Wick form inequality, including the bounded norm error from \(m\), reads
\[
  B_h\ \ge\ (E_*-\varepsilon_h)1+
           d_O\,\operatorname{AW}\big(\mathbf1_{O^{\rm c}}(hz)\big),
   \qquad \varepsilon_h\longrightarrow0 ,
 \tag{11}
\]
after decreasing \(d_O\) if needed. Now fix \(f\in\operatorname{ran}P_{\rm out}\), so \(Jf=b f\). Strong convergence (5) gives \(\|(B_h^{-1}-b)\psi(t)\|\to0\). For every fixed \(0<\epsilon<E_*/2\), let
\(v_h=\mathbf1_{[E_*-\epsilon,E_*+\epsilon]}(B_h)\psi(t)\).
The spectral map \(E\mapsto E^{-1}\) on \([1,\infty)\) has a uniform positive distance from \(b\) outside this interval. In particular its distance on \(E\ge E_*+\epsilon\) is at least \(b-(E_*+\epsilon)^{-1}>0\), and the other side has the corresponding bound. The spectral theorem therefore gives \(\|\psi(t)-v_h\|\to0\), with no continuity assumption on this spectral cutoff. The spectral vector satisfies \(B_h[v_h]\le(E_*+\epsilon)\|v_h\|^2\). Pair (11) with \(v_h\), then replace \(v_h\) by \(\psi(t)\) in the coherent-state norm using the vanishing Hilbert difference. This gives \(\limsup_{\sigma\to\infty}\widetilde\mu_\sigma(O^{\rm c})\le \epsilon\|f\|^2/d_O\). Let \(\epsilon\downarrow0\) to obtain (9). Thus the part of the residual kernel in the range of \(P_{\rm out}\) has this pointwise concentration as well. The orthogonal part has the averaged origin assertion proved above.

The two centers are interchanged by the half-period translation, which is a fixed orthogonal symplectic transformation with a unitary implementation commuting with the Hamiltonian and preserving the physical coherent-state measure. For an input in either eigenspace of that involution, the coherent measures at every time are invariant under this interchange. Each individual logarithmic-time averaged center weight is then \(\tfrac12\|P_{\rm out}f\|^2\). If the input is also in \(\operatorname{ran}P_{\rm out}\), (9) gives pointwise convergence of its outer measures to equal point masses at the two centers. The opposite parity components of a general input need the corresponding cross readout to determine its individual weights.

## Replay

The standard-library diagnostic checks the pinned input estimates and verifies the exact ray-rescaling identity for \(F(K)\) and the two-value inverse moment formula over rational data. The diagnostic also checks the axial gap at the opposite orientations and the inverse spectral-band separation. The spectral projection and pointwise concentration use (5), the localized norm estimate (6), the two moment identities (8), and the global form bound (11).

```sh
python ch39-radiation-four-standing-outer-weight.py \
  --normal ../radiation-four-standing-normal-integral/README.md \
  --radial ../radiation-four-standing-radial-centers/README.md
```
