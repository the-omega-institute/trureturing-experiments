# Global compactified outgoing-tail exclusion at criticality

The actual high-radius outgoing estimate previously treated each annulus separately. We now treat all sufficiently large longitudinal radii at once in the compact coordinate \(\ell=X^{-2}\). In the chirped compactified radial coordinate and in the broader logarithmic radial coordinate, fixed bounded Fourier-momentum windows and bounded critical normalized transverse-action windows have an outgoing earlier-escape packet construction with a uniform error. The chart includes initial radii tending to infinity and the associated vanishing escape time. We control the corner of the ray labels there, and use two-step matrix Schur estimates without summing individual annular errors.

[Actual coupled coefficients](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical outgoing packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Actual forward crossing and trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual high-radius annular estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/bad2946c790775b88ef4d7d8ef95810d02ef0ff8/experiments/quantum-geometry/radiation-critical-high-radius-escape/README.md)

## Local scaling and the compactified envelope cutoff

Write \(h=t_{\rm terminal}-c>0\), \(\epsilon=\sqrt h\), and choose a physical longitudinal radius \(R\ge Lh^{-3/4}\), where \(L\) is a sufficiently large fixed constant. Work on the reversed outgoing positive-position end in the fixed critical canonical shear, using precisely the local scaling of the actual high-radius annular result:
\[
 x=RX,\qquad \eta=\epsilon RP,\qquad
 \lambda=(\epsilon^2R^2)^{-1},\qquad
 \hbar=(\epsilon R^2)^{-1}=\epsilon\lambda,\qquad
 \omega=\lambda/\epsilon\le L^{-2}.
\]
Increasing local reverse time \(\tau=(t_{\rm terminal}-t)/\hbar\) gives the exact full scaled Hamiltonian divided by \(\epsilon^2R^4\), in the equation \(i\hbar\partial_\tau\). On the reflected negative-position end the same derivation applies with the reflected longitudinal cubic sign. The physical transverse Hilbert coordinates are retained. Write
\[
 {\cal H}=p_{\rm sc}(\tau,X,P)1
       +\lambda X^2 K(\tau,X,Y)+\hbar^2 E_\epsilon(\tau),
 \quad Y=P/X,\quad
 K=B(t,\epsilon Y)+\epsilon\sqrt\lambda X^{-1}T(t,\epsilon Y) . \tag{1}
\]
The transverse operators are ordinary unit Weyl operators. The exact factors follow from the actual mixed quartic and cubic block degrees. The pure scalar quartic in \(p_{\rm sc}\) is \(X^4 f_{\epsilon,\omega}(\tau,Y)\), tending to \(aY^2-\kappa(1-\omega\tau)\) with \(O(\epsilon)\) derivatives uniformly on bounded strict outgoing slope and time intervals, from the actual double-root and positive time-opening signs. Scalar lower terms have the factors \(\lambda X^2\), \(\epsilon\lambda^{3/2}X\), and \(\hbar^2\). The definite transverse mixed oscillator has leading \(B_0=\omega_0(2N_\perp+1)\) in its fixed normalized basis, with \(\omega_0>0\). Denote its instantaneous eigenvalue by \(\Lambda_n(\tau,X,Y)\).

Consider a fixed bounded normalized-action interval \(I\subset[0,J]\), with physical index projection \(\Pi_{I,\epsilon}\) onto \(j_n=\epsilon\omega_0(2n+1)\in I\). On a slightly enlarged bounded window, \(n=O(1/\epsilon)\). Thus \(\lambda\Lambda_n=O(\lambda/\epsilon)=O(1)\) with all required coefficient derivatives, and the scalar eigenvalue Hamiltonian \(e_n=p_{\rm sc}+\lambda X^2\Lambda_n\) has the exact compactified form \(X^4 F\), where
\[
 \ell=X^{-2},\qquad F=f_{\epsilon,\omega}+\ell q_{\epsilon,\lambda,n}(\tau,Y,\sqrt\ell).
\]
The derivatives of \(q_{\epsilon,\lambda,n}\) on the chosen compactified chart are bounded uniformly in \(h,R,n\). Let \(\rho(\tau)\) denote the positive simple root of the pure \(f_{\epsilon,\omega}(\tau,Y)\), with \(g(\tau)=f_{\epsilon,\omega,Y}(\tau,\rho(\tau))\) uniformly separated from zero. Choose a sufficiently small fixed \(u_*>0\), a bounded real \(J_*\), and fixed compact momentum support \(|\xi|\le M\) (enlarging \(M\) slightly for the Fourier cutoffs below). Use the chirped initial phase
\[
 S_0(X,\xi)=S_0^c(X)+\xi X^{-2},\qquad
 S_0^c(X)=\tfrac12\rho(0)X^2+J_*\log X .
 \tag{2}
\]
For every initial compactified label \(u=X(0)^{-2}\in(0,u_*]\), its slope is
\(Y_0=\rho(0)+uJ_*-2u^2\xi\). The compactified momentum \(\xi\) is the Fourier momentum of the residual envelope in \(\ell\), after the prescribed chirp. Thus its boundedness is a specific phase-space restriction within the outward cone. The pure outward root \(\rho(0)\) and the chirp depend on the current actual coefficients as in the annular result. \(J_*\) need only be bounded independently of the radius.

Define the physical scaling on this end by \({\cal T}_{h,R}\) and the additional unitary compactification
\[
 ({\cal C}v)(\ell)=2^{-1/2}\ell^{-3/4}v(\ell^{-1/2}),\qquad
     {\cal C}^{-1}w(X)=\sqrt 2\,X^{-3/2}w(X^{-2}) .
\]
For fixed smooth scalar cutoffs \(a_0(\ell)\) and \(b_0(\xi)\), take \(a_0\) supported on \((-u_*,u_*)\) and \(b_0\) compactly supported in the stated bounded momentum interval. The position cutoff may be equal to one close to zero. Define the actual outgoing envelope cutoff map from the full-line compactified Hilbert space into the physical end Hilbert space by
\[
 {\cal K}_{h,R} f
 ={\cal T}_{h,R}^{-1} e^{iS_0^c(X)/\hbar}
       {\cal C}^{-1}\left[
        \mathbf1_{\ell>0} a_0(\ell)b_0(\hbar D_\ell)
                                  \Pi_{I,\epsilon} f\right]. \tag{3}
\]
Here \(f\in L^2(\mathbb R_\ell;\mathcal H_\perp)\); \(\mathbf1_{\ell>0}\) restricts to the positive half-line. This makes the cutoff bounded by the product of its ordinary multiplier norms. Its range occupies the whole high-radius tail \(X\ge u_*^{-1/2}\), and its conjugate momentum window refers to the chirped compactified coordinate just specified. We will prove a uniform bound for \(Q_c(c+h)^{1/2}{\cal K}_{h,R}\).

## Compactified ray chart including zero initial radius coordinate

Let \(u\) be the initial compactified coordinate, \(w=\sqrt u\), and use the logarithmic radial variable \(z=-\log(\ell/u)\ge0\) along the escaping ray, with \(\ell=u e^{-z}\). Put \(Y=\rho(\tau)+\ell J\). The exact scalar compactified equations are
\[
 \tau_\ell=-(2F_Y)^{-1},\qquad
 \ell Y_\ell=(2F-\ell F_\ell)/F_Y .
\]
They give the stable regular-singular equation
\[
 J_z=-J-b(\tau)-{\cal R}(\tau,J,\sqrt{\ell}),\qquad
 \tau_z=\ell/(2F_Y),
\]
where \(b=(q(\tau,\rho,0)+\rho'/2)/g\), and
\({\cal R}=O(\sqrt\ell+\ell|J|+\ell|J|^2)\), \({\cal R}_J=O(\ell)\) on bounded \(J\). The initial value is \(J_*-2u\xi\). These formulas are the same differentiated Taylor expansion as in the earlier escaping chart, and their coefficient bounds are uniform for the full unbounded physical radius family here. Choose \(u_*\) small. The \(J\) equation points inward on a fixed sufficiently large bounded interval, and \(\tau_z=O(u e^{-z})\). Hence \(J\) stays bounded and \(\tau=O(u)\), and the time neighborhood can be fixed strictly before the critical reading. Since \(\omega\le L^{-2}\), choose \(L\) large enough that \(\omega\sup\tau<1/2\) uniformly. All supported initial labels escape by a common local time \(\tau_1\le C u_*\).

For the corner \(u\downarrow0,\ \tau\downarrow0\), it is useful to keep \((w,z,\xi)\) as the independent variables. Put \(\tau=u\,T(w,z,\xi)\). Its equation is \(T_z=e^{-z}/(2F_Y)\), with initial \(T=0\). The system for \(T,J\) is smooth in \(w,z,\xi\) down to \(w=0\). As above, the first \(J\) derivative of its own remainder is \(O(u e^{-z})\), and the \(T\) equation has integrable coefficient factor \(e^{-z}\). Derivatives of positive order in \(w,\xi\) obey the same damped triangular system, with bounded previously computed inhomogeneous terms. Induction and damped Gronwall give uniform bounds for every fixed derivative order in \(w,\xi\) and in the logarithmic variable \(z\), including as \(z\to\infty\). This also follows directly by differentiating the stable equation with source depending smoothly on \(w e^{-z/2}\). Derivatives of \(T_z\) have the extra factor \(e^{-z}\). In particular at \(w=0\),
\(T=(1-e^{-z})/(2g(0))\).

More precisely \(F_Y-g(0)=O(u)\) smoothly in these variables: \(g(\tau)-g(0)\) has a factor \(\tau=uT\), and the other corrections have a factor \(\ell=u e^{-z}\). Divide each by \(u\), retaining the bounded smooth remaining coefficient functions and the \(e^{-z}\) factor in the \(T\) equation. Integrating gives
\[
 \tau(u,\ell,\xi)=\frac{u-\ell}{2g(0)}
            +u^2 T_1(\sqrt u,\log(u/\ell),\xi), \tag{4}
\]
where \(T_1\) and its fixed-order \(w,z,\xi\) derivatives are uniformly bounded, with each positive \(z\) derivative bounded by \(C e^{-z}\). This last bound follows from the factor in its exact integrated equation. In particular the following derivatives at fixed \(\ell\), or fixed \(u\), have uniform bounds:
\[
 \tau_u|_\ell=\frac1{2g(0)}+O(u),\qquad
 \tau_\ell|_u=-\frac1{2g(0)}+O(u).
\]
In the first formula the leading contribution includes the change \(\partial_u z=1/u\) at fixed \(\ell\). In the second use either the exact equation or \(T_{1,z}=O(e^{-z})\). The escape time \(\tau(u,0,\xi)\) is strictly increasing in \(u\) down to zero. At fixed \(\tau\) invert the noncaustic label map \(u=u(\tau,\ell,\xi)\), giving
\[
 0<d_0\le u_\ell=-\tau_\ell/\tau_u\le d_1,\qquad
 u_\xi=-\tau_\xi/\tau_u=O(u^2).
\]
All the fixed \(\xi\) derivatives of \(u_\ell\) are uniformly bounded. This follows by differentiating (4) and the inverse equation, keeping track of the powers of \(u\) in the derivatives. We describe the necessary corner derivative control more explicitly.

Consider smooth functions of \((w,z,\xi)\) with all required fixed-order derivatives uniformly bounded on the chart. Functions expressible in these variables by the displayed bounded coefficients and their quotients by denominators separated from zero retain these bounds. At fixed \(\tau\), the operator \(\ell\partial_\ell\) acts on such functions as
\[
 \ell\partial_\ell
 =\frac{w e^{-z}u_\ell}{2}\partial_w
                      +(e^{-z}u_\ell-1)\partial_z .
\]
At fixed \(\tau,\ell\), the \(\xi\) derivative adds the coefficients \(u_\xi/(2w)=O(u^{3/2})\), \(u_\xi/u=O(u)\) to the \(w,z\) derivatives. These are bounded functions in the chart with bounded derivatives by (4). At fixed \(\ell,\xi\), the time derivative satisfies
\[
 u\partial_\tau=\frac{1}{\tau_u}\left(\frac w2\partial_w+\partial_z\right).
 \tag{5}
\]
Thus fixed logarithmic \(\ell\) derivatives and \(\xi\) derivatives preserve the bounded-coefficient estimates, and a time derivative of a bounded coefficient costs at most one factor \(u^{-1}\). Since \(\ell\le u\), that cost is at most \(\ell^{-1}=X^2\). In particular
\[
 Y-\rho(\tau)=\ell J,\qquad \partial_\tau Y=O(1),\qquad
 d_X^k(Y-\rho)=O(X^{-2-k})
\]
with the same bounded-label derivative coefficients. The time derivative bound follows from the compensating \(\ell/u\) factor in \(\partial_\tau(\ell J)\). This corner calculation allows initial \(u\) arbitrarily close to zero; previously fixed positive initial-radius label margins were used.

For the eikonal phase \(S_n\) solving the actual scalar eigenvalue Hamilton-Jacobi equation with (2), its \(\xi\) derivative satisfies scalar transport with initial value \(u\). Thus
\[
 \partial_\xi S_n=u(\tau,\ell,\xi),\qquad
          0<d_0\le \partial_\ell\partial_\xi S_n\le d_1. \tag{6}
\]
The fixed higher \(\xi\) derivatives of this mixed derivative are bounded uniformly in the full corner chart. The eikonal itself is smooth at each finite \(X\); at \(\ell=0\) it may be singular, as allowed by the compactified Fourier construction. For any fixed time and \(\xi\), the extended surviving label interval is connected and the label-to-position map is monotone, by (4) and the positive derivative. This supplies the phase derivative bound also between any two positions with common amplitude support.

## Gauge and residual at the corner

The relative oscillator estimates from the growing-index annular proof apply to the present chart. For \(n\le C/\epsilon\), the metaplectic parameters are \(O(\epsilon)\), so each fixed derivative of the eigenvectors in its classical coefficient variables, multiplied by the corresponding small coefficient derivative, has uniform relative-index bounds. More precisely we use \(\|(1+|N_\perp-n|)^m\cdot\|\) for each fixed integer \(m\). Near-identity finite-band quadratic exponential estimates and conjugation of the oscillator number give the required uniform relative estimates, including for all fixed differentiated products and the reduced inverse on the instantaneous eigenline complement. A transverse polynomial of degree \(k\) multiplied by \(\epsilon^{k/2}\) maps a sufficiently stronger relative norm to a given one uniformly, since \(n=O(1/\epsilon)\) and each ladder factor has the usual square-root index growth. The smaller positive \(\lambda\le\epsilon/L^2\) creates no additional lower-bound hypothesis in these estimates.

For the corner chart we choose an eigenvector gauge which needs no integration from a time-dependent far-radius anchor. Start with the smooth instantaneous metaplectic eigenvector, with fixed phases chosen smoothly from its quadratic coefficients. At \(X^{-1}=0\) its raw \(\phi_\infty(\tau)\) depends only on the pure root and time. The first inverse-radius coefficient \(\widetilde\phi_1(\tau)\) comes from the cubic coefficient \(\epsilon\sqrt\lambda\) in (1), with uniform relative size \(O(\sqrt\lambda)\). The number \(\langle\phi_\infty,\widetilde\phi_1\rangle\) is purely imaginary by differentiation of its norm. Multiply the eigenvector by the scalar phase
\(\exp[-X^{-1}\langle\phi_\infty,\widetilde\phi_1\rangle]\).
The new \(\phi_1\) is perpendicular to \(\phi_\infty\). All these coefficients and their fixed time derivatives are uniformly bounded, since the infinity quadratic and its first inverse-radius coefficient are smooth in the pure root and strict-time interval. This gives the expansion on the whole graph
\[
 \phi=\phi_\infty(\tau)+X^{-1}\phi_1(\tau)+\ell\,\phi_{\rm rem},
 \qquad
 \phi_1=O(\sqrt\lambda),\quad
 \langle\phi_\infty,\phi_1\rangle=0 .
\]
Here \(\phi_{\rm rem}\) has uniformly bounded fixed \(w,z,\xi\) derivatives in all needed relative norms. In fact \(Y-\rho=\ell J\) supplies the factor \(\ell\) for the slope variation, and the second eigenvector variation in the coefficient \(\epsilon\sqrt\lambda\,X^{-1}\) is smaller. The phase correction is itself smooth in these coordinates. From (5), \(\partial_\tau\phi\) is uniformly bounded because its remainder has the factor \(\ell\). Its fixed logarithmic-position and \(\xi\) derivatives have bounded coefficient estimates as well. Since \(v=e_{n,P}=g X^3+O(X)\), this gives
\[
 D_v\phi=-gX\phi_1+O(1).
\]
We have not imposed spatial parallel gauge, but the scalar transport connection remains bounded: \(\langle\phi,d_X\phi\rangle=O(X^{-3})\), because its leading \(X^{-2}\) term projects to zero at infinity. Its term multiplied by \(v\) is consequently \(O(1)\).

Use the scalar half-density on the compactified rays, with the full imaginary scalar connection
\[
 {\cal B}=\langle\phi,\partial_\tau\phi\rangle
       +i\,\operatorname{Im}\langle\phi,{\cal H}^{(0)}_P d_X\phi\rangle,
 \quad {\cal H}^{(0)}=p_{\rm sc}+\lambda X^2 K,
\]
and the additional scalar phase term \(i\hbar\langle\phi,E_\epsilon\phi\rangle\). Indeed
\({\cal H}^{(0)}_P-v=O(\lambda X)\) in the relative norms, by its coefficient derivative and \(n=O(1/\epsilon)\). The Berry term and the diagonal transverse-only term are bounded on the chart, with bounded coefficient derivatives in its \(w,z,\xi\) variables. The scalar projection of the first divided Weyl transport vanishes by this full scalar connection, just as in the annular proof. The identity is obtained by differentiating
\(\langle\phi,{\cal H}^{(0)}_P\phi\rangle=v\), so that its real derivative pairing combines with \(v_X/2\); it does not require spatial parallel gauge.

The half-density amplitude has the form \(\sqrt2 X^{-3/2} a_0(u)\sqrt{|u_\ell|}\) times the scalar phase transported from the initial label amplitude. For each \(\xi\) include the inverse initial phase of the eigenvector gauge, so that the initial eigenvector is the fixed smooth raw metaplectic one. The scalar phase transport integral can be taken in the radial logarithmic coordinate. It is
\(u\int_0^z [\text{bounded coefficient}]e^{-v}dv\), since \(d\tau/dz=u e^{-z}/(2F_Y)\). The coefficient and all fixed \(w,z,\xi\) derivatives are bounded by the preceding estimates. Thus the amplitude is \(X^{-3/2}\) times a bounded coefficient with these derivatives, including the smooth compact label cutoff. In physical \(X\), \(d_X=-2\ell X^{-1}\partial_\ell\), so each position derivative gains \(X^{-1}\) by (5). Its time derivative may cost \(u^{-1}\le X^2\); its exact combined scalar first-order transport has the bounded connection already chosen. The same coefficient calculus applies to the subsequent amplitude corrections.

We use the two compensated corrections of the high-radius annular theorem, with the strengthened corner derivative bounds. The first correction solves
\[
 [\lambda(K_\infty-\Lambda_\infty)+i\hbar g]\zeta
                         =-i\hbar g\phi_1 .
\]
Since \(\phi_1\perp\phi_\infty\) and \(\hbar/\lambda=\epsilon\), it has relative size \(O(\epsilon\sqrt\lambda)\) with fixed time and label derivatives. Throughout this global high-radius chart use the correction \(X^{-1}\zeta\) directly. There is no need to cut it off at a finite initial radius, since \(X\ge u_*^{-1/2}\) at the initial slice and its initial amplitude error is already \(O(\epsilon\sqrt\lambda)\). The exact leading divided residual from the material derivative of \(\phi\) is \(igX A_{\rm amp}\phi_1\). It cancels against the principal gap and the inverse-radius derivative of the correction by the displayed equation, including the \(i\hbar g\) term. Its remaining relative errors are \(O(\sqrt\lambda X^{-3/2})\) or smaller: the difference \(K-K_\infty\) has relative size \(O(X^{-2}+\sqrt\lambda X^{-1})\), and is multiplied by \(\epsilon^{-1}X\zeta\). The other transport, transverse-only and higher Weyl terms have smaller bounds as in the annular proof.

Thus the intermediate amplitude \(b^{(0)}\) has exact divided residual
\[
 r^{(0)}=X^{-3/2}R_0(w,z,\xi),\qquad
   \langle\phi,r^{(0)}\rangle=O(\sqrt\epsilon X^{-3/2}).
 \tag{7}
\]
The coefficient \(R_0\) has bounded fixed \(w,z,\xi\) derivatives in each needed relative norm. To justify this derivative claim at the corner, the material derivative of the scalar amplitude has been evaluated by its exact transport equation. The material derivative of \(\ell\phi_{\rm rem}\) has bounded coefficient by \(\partial_\tau(\ell\phi_{\rm rem})=(\ell/u)\) times a bounded coefficient and \(v\,d_X(\ell\phi_{\rm rem})=O(1)\). The remaining differentiated first-order terms all have factors accounted for in (5). The exact finite higher Weyl terms use only longitudinal position derivatives of the amplitude and of \(S_X\), with their spatial symbol bounds; each explicit power of \(\hbar\) reduces two longitudinal powers. The terms of order at least two cost \(O(\hbar X^{-3/2})\) after division. The inverse-radius cancellation eliminates the sole growing term as an exact function of the chart variables, so the remaining coefficients retain their differentiated bounds. The scalar projection in (7) comes from the chosen scalar transport and the exact eigenline orthogonality of the principal gap term. For the leading transport of \(X^{-1}\zeta\), the projection has the additional factor from \(\zeta\perp\phi_\infty\) and \(\phi-\phi_\infty=O(X^{-1})\), hence no growing scalar term.

The second amplitude correction is
\[
 b^{(1)}=-\epsilon X^{-2}(K-\Lambda_n)^{-1}_\perp
                          (1-\Pi_\phi)r^{(0)} .
\]
It has size \(\epsilon X^{-7/2}\) times a bounded chart coefficient, with its fixed spatial and label derivatives and relative weights. Its principal gap term cancels the off-diagonal residual (7) exactly. Divided transport terms are \(O(\epsilon X^{-3/2})\), including the time derivative at the corner. The latter costs at most \(u^{-1}\le X^2\) on the bounded coefficient of \(b^{(1)}\) by (5), which is compensated by its two extra inverse-radius powers. The spatial velocity and divergence give the same estimate by their \(X^3,X^2\) bounds. Transverse-only and higher Weyl terms have smaller orders. Thus the full divided residual is \(O(\sqrt\epsilon X^{-3/2})\), with uniform fixed \(\xi\) derivatives in all needed relative norms. The proof allows arbitrarily early outgoing escape of labels \(u\downarrow0\), with no finite-radius lower bound on the label.

## Superposition on the entire outgoing tail

In the compactified radial coordinate the initial scalar profile has label cutoff \(a_0(u)\) and a compact Fourier cutoff \(b_1(\xi)\) on a slightly larger interval than the desired \(b_0\) in (3). Its eikonal family is (2) and its input is the full-line semiclassical Fourier transform of each scalar channel \(G_n\), using the normalization \((2\pi\hbar)^{-1/2}\). Restrict the packet construction to positive compactified labels \(u>0\). A cutoff nonzero at \(u=0\) is allowed: the physical initial amplitude still has the integrable \(X^{-3/2}\) half-density, and no finite-position label boundary occurs at \(u=0\). The packet vanishes smoothly at its finite upper label support. All supported labels escape before a common \(\tau_1\), and there is zero packet at that time for every finite physical coordinate.

After the output unitary compactification in \(\ell\), the \(X^{-3/2}\) amplitude factor cancels. In each fixed channel matrix component \(m,n\), its divided residual amplitude and the two needed \(\xi\) derivatives are bounded by \(C_{M\prime}\sqrt\epsilon(1+|m-n|)^{-M'}\) for any fixed \(M'>1\), uniformly throughout \(\tau\in[0,\tau_1]\) and \(\ell>0\). The support lies in the compact \(\ell\) interval, now including its zero endpoint. The \(TT^*\) kernel integrates in the compact Fourier momentum \(\xi\). By (6) the \(\xi\) derivative of the phase difference at \(\ell,\ell'\) has magnitude at least \(d_0|\ell-\ell'|\) on the common amplitude support, with differentiated upper bounds \(C_k|\ell-\ell'|\). Two integrations by parts, and the direct bound for \(|\ell-\ell'|\le\hbar\), yield the component kernel bound
\[
 C \epsilon (1+|m-n|)^{-2M'}\hbar^{-1}
                               (1+|\ell-\ell'|/\hbar)^{-2}.
\]
The one-dimensional Schur bound gives component norm \(C\sqrt\epsilon(1+|m-n|)^{-M'}\), and its row and column sums in oscillator indices give the full operator residual norm \(O(\sqrt\epsilon)\). The same argument gives uniform norm bounds for the packet operator. This treats the compactified radial domain as a whole, requiring no sum over dyadic annular cutoffs.

We verify the initial match to the desired physical cutoff (3). In the compactified coordinate, the raw initial metaplectic field has the (left-ordered) Fourier kernel of the instantaneous symbol
\[
 U_\epsilon(\ell,\xi)
       =U_\epsilon\big(0,X=\ell^{-1/2},
                  Y=\rho(0)+J_*\ell-2\xi\ell^2\big).
\]
The fixed chirp is applied separately. Its matrix derivatives in \(\xi\), on the retained enlarged finite channel windows, are uniformly bounded; their dependence on \(\ell\) is uniformly Hölder \(1/2\) because its coefficient dependence and the metaplectic estimates are smooth in \(\sqrt\ell\) down to zero. Extend this symbol to \(\ell<0\) by the constant infinity frame, and smoothly at larger positive \(\ell\) by a near-identity symplectic frame with bounded coefficients, retaining its values on the positive support. Use a larger compact \(\xi\) interval if needed. These extensions give the same Hölder seminorms in \(\ell\) for each required \(\xi\) derivative. The finite matrix metaplectic compression can be taken pointwise unitary on a larger safe window, agreeing with the full operator on the desired interior action window to arbitrary power in \(\epsilon\), including those derivative and Hölder bounds by its differentiated finite-band exponential representation. The initial Fourier kernel therefore represents a uniformly bounded left-quantized matrix symbol \(a_0(\ell)U_\epsilon(\ell,\xi)b_1(\xi)\), restricted to \(\ell>0\), up to the corrections \(O(\epsilon)\) in initial norm. The initial gauge phase has been canceled in the scalar amplitude.

For these initial symbols, left-ordered composition on the full line differs from pointwise symbol multiplication by \(O(\hbar^{1/2})\) in operator norm, uniformly in the retained matrix sizes. An elementary kernel estimate proves this. A left-ordered symbol smooth in compact \(\xi\) has kernel bounded by \(C_N\hbar^{-1}(1+|\ell-\ell'|/\hbar)^{-N}\). When in the composition one replaces the second symbol's position \(\ell'\) by \(\ell\), its difference Fourier kernel gains the factor \(C|\ell-\ell'|^{1/2}\), with the same rapid rescaled distance decay, by the \(\ell\) Hölder estimate for its \(\xi\) derivatives. Integrating both bounds in the two kernel variables by the Schur estimate gives an \(O(\hbar^{1/2})\) operator error. With the position frozen, the product of the Fourier multipliers is exactly the pointwise ordered product of their matrix symbols. This proof uses bounded matrix operator derivatives, so is uniform on the growing channel windows.

Take full-line scalar input
\[
 G=\Pi_{I^+,\epsilon}
     \operatorname{Op}_\hbar^{\rm left}
                           (U_\epsilon^*(\ell,\xi)b_0(\xi))
                                  \Pi_{I,\epsilon}f
\]
in the outgoing packet, with a slightly larger safe action interval \(I^+\) and with \(b_1=1\) on the support of \(b_0\). Its norm is uniformly bounded by \(C\|f\|\). By the metaplectic finite-band estimates, its leakage across the fixed normalized-action margin is arbitrary-order small, including its bounded derivatives needed for kernel estimates. The preceding composition estimate and pointwise unitary identity imply that the initial physical packet equals the desired map (3) up to \(O(\hbar^{1/2}+\epsilon)\|f\|\). Indeed \(U_\epsilon b_1 U_\epsilon^* b_0=b_0\) on the safe input range, up to its arbitrary-order compression error. All composition is on the full line before restriction to \(\ell>0\); thus no additional composition at the endpoint is required. This proves the initial match even for a cutoff \(a_0\) which is nonzero at \(\ell=0\).

## Positive-shift limit and the global outgoing estimate

The real packet is square integrable despite its arbitrarily high initial radius tail. At each fixed \(h,R\), its positive lower shift is justified by transported damping with an already positive initial profile. In the reversed local time, the pure quartic coefficient derivative \(\partial_\tau f_{\epsilon,\omega}\) is positive on the outgoing graph, by the actual positive drift certificate and \(\omega>0\). For these fixed parameters it is bounded above and below by positive constants on the chart. Let \({\cal D}\) solve the scalar transport equation with source \(X^4\partial_\tau f_{\epsilon,\omega}\) and initial \({\cal D}(0,X)=X^2=u^{-1}\). In the compactified characteristic coordinate it satisfies
\[
 {\cal D}(\tau,\ell)
     =u^{-1}+\int_\ell^u
       \frac{\partial_\tau f_{\epsilon,\omega}}{2F_Y}\,v^{-2}\,dv
             \asymp \ell^{-1}.
\]
The integrand is evaluated on that ray. The comparability constants can depend on the fixed \(h,R\), as can all coefficients in the shift convergence proof. For position derivative bounds write
\[
 \ell{\cal D}=e^{-z}
       +e^{-z}\int_0^z
             \frac{\partial_\tau f_{\epsilon,\omega}}{2F_Y}
                       (w,v,\xi)e^v\,dv.
\]
Its fixed \(w,z,\xi\) derivatives are bounded in the corner variables. Indeed the quotient under the integral has bounded derivatives there, by the scalar compactification and positive root margin, and the prefactor controls the exponential integral. Thus \({\cal D}\) has the needed \(d_X^k{\cal D}=O(X^{2-k})\) bounds, using (5). Its time derivative may grow polynomially as permitted by that calculation.

For a lower imaginary time shift of size \(\hbar\delta\prime\) in the local \(\tau\) variable, multiply the complete packet by \(\exp(-\delta'{\cal D})\). The leading imaginary pure quartic term cancels its exact scalar transport derivative. The other shifted residual terms have factors \(\delta' X^2\) or \((\delta' X^2)^2\) times the damping and the integrable \(X^{-3/2}\) amplitude bound, including their finite Weyl derivative contributions. The second amplitude correction has two additional inverse-radius powers and obeys the same estimates. At fixed \(h,R\) these errors are dominated by \(C_{h,R}X^{-3/2}\) and tend pointwise to zero. This also holds for the integrable compact \(\xi\) coefficient windows and their finite input channels. Consequently the shifted divided residual and the packet kernels converge in time-integrated Hilbert–Schmidt norm at these fixed parameters to the real ones. Positive shifts give graph-regular actual paths, since the Gaussian damps both the initial infinite-radius tail and all later position and time derivative powers from the corner estimates. For the latter the possible fixed-time growth cost \(X^2\) per derivative is polynomial, controlled by the Gaussian for each positive shift. In particular the variational Duhamel identity applies. The Gaussian also gives the corresponding strong initial norm limit at shift zero by dominated convergence.

Take the shift to zero at fixed \(h,R\) in this identity. The real packet has divided residual operator norm \(O(\sqrt\epsilon)\), and is zero at the common local time \(\tau_1\). The initial match (3)–(7) has error \(O(\hbar^{1/2}+\epsilon)\le O(\epsilon)\), since \(\hbar\le\epsilon^2/L^2\). The reverse contraction bound and the Hilbert weak boundary consequently give
\[
 \|V(c+h,c+h-\hbar\tau_1)^*{\cal K}_{h,R}\|
                             \le C\sqrt\epsilon .
\]
Here the analytic reverse lower shift is the upper-adjoint original evolution, by its reversed sign and time argument. The target time \(c+h-\hbar\tau_1\) is strictly postcritical, so the real strict composition and critical atom propagation apply. They yield
\[
 \boxed{\displaystyle
 \sup_{R\ge L h^{-3/4}}\|Q_c(c+h)^{1/2}{\cal K}_{h,R}\|
                                 \le C h^{1/4}. }\tag{8}
\]
All constants are uniform in the chosen physical radius and the bounded normalized-action window, with the fixed compactified momentum and chirp parameters. The uniform real estimate comes after removing the shift at each fixed \(h,R\).

For a possible actual entrance, the bulk compression identity bounds the norm detected by the adjoint of this envelope map by the left side of (8). In particular the bounded compactified outgoing radial momentum windows of its chirped high-radius tail have vanishing norm, simultaneously over all radii represented by a single map (3). There is no annular summation in this conclusion. Outgoing tail states with unbounded conjugate compactified radial momentum, other slope or time-phase charts, the reverse inward cone, and unbounded normalized transverse action remain further regions for deciding the critical atom.

## The broader logarithmic momentum window

The previous observable resolves the compactified momentum after a fixed logarithmic chirp. We can also control the full bounded logarithmic momentum window on all radii at once. This permits the leading logarithmic chirp itself to vary over a bounded interval. Define the initial logarithmic coordinate \(s=\log X\), the output threshold \(s_*=-\tfrac12\log u_*\), and the unitary
\[
 ({\cal L}v)(s)=e^{s/2}v(e^s),\qquad
 ({\cal L}^{-1}w)(X)=X^{-1/2}w(\log X).
\]
Choose a smooth scalar cutoff \(a_{\log}(s)\) supported in \(s>s_*\), with all fixed derivatives bounded and allowed to equal one for all sufficiently large \(s\). Let \(b_{\log}(\zeta)\) be a fixed compactly supported smooth momentum cutoff. The logarithmic observable is
\[
 {\cal K}^{\log}_{h,R}
 ={\cal T}_{h,R}^{-1} e^{i\rho(0)X^2/(2\hbar)}
       {\cal L}^{-1}a_{\log}(s)b_{\log}(\hbar D_s)\Pi_{I,\epsilon}.
 \tag{9}
\]
Its input space is \(L^2(\mathbb R_s;{\cal H}_\perp)\). In this phase chart the classical logarithmic momentum is \(J=X^2(Y-\rho(0))\). Thus this observable includes any fixed bounded \(J\)-window, with a cutoff at the lower radial threshold. The absolute observed longitudinal slope correction still decreases as \(X^{-2}\).

Use the initial phase
\[
 S_0(X,\zeta)=\tfrac12\rho(0)X^2+\zeta\log X.
\]
In the same compactified ray equations this means \(J(0)=\zeta\). For \(\zeta\) in a fixed bounded interval the uniform corner equation and its differentiated proof apply verbatim, since the initial value is smooth and bounded in \(w,\zeta\), including at \(w=0\). In particular
\[
 \tau=\frac{u-\ell}{2g(0)}+u^2T_1(\sqrt u,\log(u/\ell),\zeta),\qquad
 u_\zeta=O(u^2),\qquad
 u_\ell\asymp1,\qquad u\asymp\ell+\tau .
 \tag{10}
\]
The last comparison also follows by integrating the exact positive equation for \(-\tau_\ell\): \(\tau\asymp u-\ell\). Positive logarithmic derivatives of \(T_1\) remain bounded by \(Ce^{-z}\). The eikonal differentiation now gives
\[
 \partial_\zeta S=-\tfrac12\log u.
 \tag{11}
\]
The half-density in physical \(X\) is
\[
 A_{\log}
 =X^{-3/2}u^{-1/2}\sqrt{u_\ell}\,
          a_{\log}(-\tfrac12\log u)\,
          e^{i\text{scalar transport phase}} .
\]
Indeed the absolute Jacobian from \(X\) to the input logarithmic label is \(X^{-3}u_\ell/u\). Relative to the preceding half-density, this replaces its compactified initial-position factor by \(u^{-1/2}a_{\log}(-\tfrac12\log u)\) and an irrelevant fixed numerical factor. Every logarithmic \(\ell\) derivative or \(\zeta\) derivative of this new factor is bounded by \(C u^{-1/2}\). This follows from \(\ell u_\ell/u\le C\), \(u_\zeta/u=O(u)\), and bounded chart coefficient derivatives. A time derivative has the additional cost \(u^{-1}\). These assertions include the products and repeated derivatives obtained by (5). For example, even though \(a_{\log}\) itself need not extend smoothly in \(w\) at zero, the operators \(w\partial_w\), \(\partial_z\), and \(\partial_\zeta\) preserve its stated weighted bounds. All differentiated estimates in the earlier proof use these logarithmic derivatives and the cost \(u^{-1}\) in (5). In the coefficients \(T_1,J\), ordinary \(w\) derivatives are still bounded from the scalar corner equations. The two classes of estimates combine by the product rule.

The exact scalar half-density transport, including the Berry and transverse-only scalar phases, applies to \(A_{\log}\). Thus differentiating the new prefactor does not introduce a new principal transport remainder. The first inverse-radius correction cancels the growing material derivative of the eigenvectors with the same equation for \(\zeta\) in that correction, here denoting its vector unknown by \(\zeta_{\rm corr}\) to distinguish the Fourier momentum. The coefficient of the remaining divided residual is now weighted by \(u^{-1/2}\), with every needed logarithmic derivative and bounded Fourier-momentum derivative having the same weight. The second inverse-gap correction has the physical size \(C\epsilon X^{-7/2}u^{-1/2}\). Its time derivative is bounded by
\[
 C\epsilon X^{-7/2}u^{-3/2}
                   \le C\epsilon X^{-3/2}u^{-1/2},
\]
since \(u^{-1}\le X^2\). The transport contribution of its time-dependent initial-label weight is included in this estimate. The scalar projection in (7) uses the full transport equation for the half-density and the exact eigenline orthogonality, so the same factor \(\sqrt\epsilon\) remains. All fixed longitudinal spatial derivatives gain \(X^{-1}\), including those acting on \(u^{-1/2}\) or the logarithmic cutoff. The higher finite Weyl terms therefore have exactly the earlier bounds with the weight \(u^{-1/2}\). In summary, the full physical divided residual and its fixed \(\zeta\) derivatives in relative transverse norms are bounded by
\[
 C\sqrt\epsilon X^{-3/2}u^{-1/2}. \tag{12}
\]

At each output time change the radial coordinate to
\[
 r=-\tfrac12\log(\ell+\tau).
\]
The derivative of (11) is
\[
 \partial_r\partial_\zeta S
          =\frac{(\ell+\tau)u_\ell}{u}\asymp1. \tag{13}
\]
All fixed higher \(\zeta\) derivatives of (13) are uniformly bounded by (10). These bounds hold on every interval between two output positions on the common momentum-label chart. As before, define the rays on a slightly enlarged upper-label interval, beyond the support of the transported cutoff, so integrations by parts are permitted throughout the compact Fourier interval. This coordinate is \(s=\log X\) exactly at \(\tau=0\). At \(\tau>0\) the upper endpoint satisfies \(r<-\tfrac12\log\tau\). Since \(dX/dr=X^3(\ell+\tau)\), the unitary output half-density factor converts (12) into
\[
 C\sqrt\epsilon\sqrt{\frac{\ell+\tau}{u}}\le C'\sqrt\epsilon .
\]
Its \(\zeta\) derivatives obey the same bound at fixed \(r,\tau\). The output Lebesgue measure \(dr\) is essential at this time corner. The initial scalar channels use the ordinary semiclassical transform in \(s\), with compact Fourier variable \(\zeta\). For each matrix component the \(TT^*\) kernel in \(r\) has bound
\[
 C_M\epsilon(1+|m-n|)^{-2M}
          \hbar^{-1}(1+|r-r'|/\hbar)^{-2}.
\]
The integration is valid on the half-line at \(\tau=0\) and on the time-dependent output interval at \(\tau>0\), since the Schur bound uses the full-line integral. The constants are uniform down to \(\tau=0\). Summing the relative channel weights gives the uniform divided residual operator bound \(C\sqrt\epsilon\). The packet itself has a uniformly bounded operator norm by the identical argument without that small prefactor.

The initial matrix symbol is the actual raw metaplectic eigenframe at \(Y=\rho(0)+\zeta e^{-2s}\). Its coefficients are smooth in \(e^{-s}\), with uniformly bounded \(s,\zeta\) derivatives for \(s\ge s_*\), including arbitrarily large \(s\). Extend across smaller \(s\) through a uniformly near-identity coefficient chart. On enlarged finite transverse windows use the same unitary finite-band compression as before, including all derivatives. The left symbol composition estimate now holds with the Lipschitz factor \(|s-s'|\) in place of its square root, hence an \(O(\hbar)\) operator error. Apply the precompensating left-ordered symbol \(U_\epsilon^*(s,\zeta)b_{\log}(\zeta)\) to the input, use a Fourier cutoff equal to one on \(\operatorname{supp} b_{\log}\) in the outgoing packet, and apply the actual longitudinal cutoff \(a_{\log}\) only at the output of this initial composition. The pointwise unitary identity then gives initial match to (9) with norm error \(O(\hbar+\epsilon)\). Because the scalar correction equations already give uniformly bounded packet operators at \(\tau=0\), this initial approximation holds over the full unbounded \(s\)-half-line.

For the lower imaginary shift, again use size \(\hbar\delta\prime\) in the local \(\tau\) variable and the damping \(\exp(-\delta\prime {\cal D})\) with \({\cal D}(0,X)=X^2\) and the same transported quartic derivative. Its uniform spatial derivative bounds at fixed \(h,R\), positive comparison with \(X^2\), exact cancellation of the leading imaginary transport term, and remaining factors polynomial in \(\delta\prime X^2\) are unchanged. All remaining shifted residual errors are dominated pointwise by \(C_{h,R}X^{-3/2}u^{-1/2}\) on the compact momentum interval, and tend pointwise to zero. The initial vector corrections are included before multiplication by the damping, which at \(\tau=0\) is simply \(e^{-\delta\prime X^2}\). For each fixed input, the initial strong norm convergence follows from this bounded multiplication operator tending strongly to the identity on \(L^2\), applied to the bounded initial packet operator.

For each fixed \(h,R\), the number of input channels is finite. The square of the dominant physical amplitude, integrated over the surviving output positions at a positive time, is bounded by \(C_{h,R}(1+|\log\tau|)\). In fact
\[
 \int_{X\ge u_*^{-1/2}}\frac{X^{-3}}{u}\,dX
 \le C\int_0^{u_*}\frac{d\ell}{\ell+\tau}
 \le C(1+|\log\tau|),\qquad 0<\tau\le\tau_1 .
\]
The upper label support and the fixed noncaustic comparabilities were used here. Consequently after integrating in the finite Fourier interval and summing the relative output-channel weights, the relevant shifted packet and residual operator kernels are dominated in \(L^1_\tau\) Hilbert–Schmidt norm by \(C_{h,R}\sqrt{1+|\log\tau|}\). Although the initial packet on the full logarithmic half-line need not be Hilbert–Schmidt, this time-integrable bound on the positive-time kernels supplies convergence of their integrated errors by dominated convergence. No initial Hilbert–Schmidt convergence is needed. At positive shift the exponential \(e^{-\delta\prime{\cal D}}\) controls polynomial position and time derivative growth, including the \(u^{-1}\) factors, even at the initial time. Each fixed input packet therefore gives a graph-regular path with the regulated residual in the variational Duhamel identity. This can also be justified by truncating the initial \(s\)-labels smoothly, passing to the full packet at fixed positive shift using the same Gaussian bounds for the truncated derivative terms. The graph convergence and continuity at \(\tau=0\) then follow from an integrable Gaussian majorant. Every surviving label escapes before the common \(\tau_1\), and all damping multipliers retain this support property.

Taking the shift to zero at fixed \(h,R\) and using the uniform real residual operator estimate gives the same reverse contraction bound at \(\tau_1\). The propagation identity for the critical atom thus proves
\[
 \boxed{\displaystyle
 \sup_{R\ge Lh^{-3/4}}
       \|Q_c(c+h)^{1/2}{\cal K}^{\log}_{h,R}\|
                  \le C h^{1/4}. }\tag{14}
\]
This eliminates bounded logarithmic momentum windows near the outgoing root, over the entire unbounded tail at each chosen physical scale. The two observables use distinct Fourier variables: (3) resolves the correction to a fixed logarithmic chirp in \(\ell\), while (9) permits bounded variation of the leading logarithmic momentum itself. The full outgoing cone also contains states for which \(X^2(Y-\rho(0))\) is unbounded. The present theorem retains a fixed bounded logarithmic momentum interval and bounded normalized transverse action.

## Replay

The companion replay checks the compactified and logarithmic initial phases and local scalings exactly, the differentiated label identities in (4)–(5), the logarithmic half-density identity in (13), and the corner bounds in a finite set of actual outgoing scalar trajectories with \(u\downarrow0\). It also checks the elementary Hölder kernel-composition power and the correction's additional inverse-radius time-derivative weight. These finite diagnostics supplement the analytical uniform ray, compensated residual and operator-norm proof.


Run the companion script with the three pinned sources. Its default paths address the corresponding sibling experiment directories. Explicit source arguments are available if replaying from isolated scratch directories.

```sh
python ch39-radiation-critical-global-outgoing-tail.py \
  --annular ../radiation-critical-high-radius-escape/ch39-radiation-critical-high-radius-escape.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py
```

The replay checks the annular coefficient producer at SHA-256 `7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7`, and its two underlying pinned sources. The exact rational chirp, label differentiation and scaling assertions passed. Using the actual coefficients and \(\epsilon=0.00025\), normalized action samples approximately \(0.02,0.08\), initial compactified labels from \(2\times10^{-3}\) down to \(2\times10^{-6}\), \(\omega=10^{-2},10^{-6}\), and the two compactified momentum samples \(\xi=\pm0.4\), the maximum relative scaled-time error from the leading corner formula was \(4.1240\times10^{-5}\). The maximum relative fixed-position label-derivative error was \(8.3170\times10^{-5}\). Each sampled derivative was strictly positive. These floating trajectory diagnostics verify representative finite cases of the analytic corner mechanism.
For the broader logarithmic momentum samples \(\zeta=\pm0.4\), the maximum relative scaled-time error was \(2.0436\times10^{-4}\) and the maximum fixed-position relative label-derivative error was \(4.0878\times10^{-4}\). The sampled mixed derivative in (13) lay in \((10.4435,11.4973)\). Its ratio to the leading corner expression \(\ell/u+(1-\ell/u)/(2g(0))\) stayed within the replay's \(5\%\) tolerance, including the sampled ratio \(\ell/u=10^{-6}\).
