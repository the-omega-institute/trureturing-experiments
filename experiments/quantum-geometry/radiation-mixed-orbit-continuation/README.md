# Uniform continuation of the mixed radiation orbit through criticality

The mixed elliptic periodic orbit extends across the full rational interval
\[
 J_X=[0.027455373,0.02746].
\]
It persists through the first loss of quartic ellipticity at \(X_c=\zeta/4\), since the exact binary Sturm enclosure is \(0.109821495<\zeta<0.109821498\). We certify its half-return trace in \((-1.393831,-1.390547)\) throughout \(J_X\). This gives a uniform finite nonresonance margin for the time-dependent quantum beam construction through criticality. In each first-oscillator parity sector there are closed infinite-dimensional retained bulk codes at every target in this interval reached from the critical source. Where the established outgoing boundary balance holds, the same source and target have orthogonal infinite-dimensional retained and escaping codes.

[Exact coupled quartic and drift interval](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical projective Hessian](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [Critical-source escaping packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Exact forward norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md)

## Periodic boundary-value equation

Use the actual quartic \(F_X(U,V)=f_X(U)+M_X(U,V)+f_{4X}(V)\) in the amplitude coordinates \(U=(A_1,W_1),V=(A_2,W_2)\), whose positive common Poisson scale was derived in the coupled model. Write \(U=R e(\theta)\), \(V=Rz\), \(e(\theta)=(\cos\theta,\sin\theta)\), with \(R>0\). Set
\[
 G=f_X(e)+M_X(e,z)+f_{4X}(z),\qquad D=-4f_X(e)-2M_X(e,z).
\]
The previous mixed-orbit calculation gives, on \(G<0,D>0\),
\[
 \frac{dz}{d\theta}=\frac{J G_z-G_\theta z}{D},\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]
Here \(G_\theta\) fixes \(z\). Use two angle charts, first \(\theta=2\arctan v\), then \(\theta=\pi/2+2\arctan v\), \(v\in[0,1]\). Regard their concatenation as an interval of length two, whose local coordinate is \(v\). Let \(\mathscr F\) denote the right side after multiplication by \(2/(1+v^2)\). The reduced boundary condition is \(z(2)=-z(0)\), because the antipodal map is canonical and the quartic is even. On a regular negative energy \(E\), the radial variable is determined by \(R^4G=E\). Consequently the anti-periodic solution extends to a closed orbit by the symmetry over the second half-turn.

The exact certificate builds continuous piecewise polynomial predictors \(z_a\) and \(T_a\), a vector and a two-by-two matrix, with \(z_a(2)=-z_a(0)\) and \(T_a(0)=1\). The derivatives below are taken on interiors of the finitely many chart cells. They define integrable functions across all cells. The normal parameter
\[
 X=\frac{\inf J_X+\sup J_X}{2}+\lambda\frac{\sup J_X-\inf J_X}{2},
 \qquad -1\le\lambda\le1
\]
is held fixed during the boundary-value equation.

## Exact polynomial bounds

On each cell the predictors have degree eight in the centered cell coordinate \(\sigma\in[-1,1]\) and degree two in \(\lambda\). Numerical solutions and variational matrices at the three parameter readings \(\lambda=-1,0,1\), sampled at nine equally spaced points per cell, supply rational interpolation data by converting their decimal values to rationals. The replay enforces anti-periodicity at the final vector sample and checks every exact polynomial junction, the anti-periodic endpoint and the matrix initial condition. Its proof of the bounds below uses these polynomials and exact arithmetic. The floating-point shooting and integration supply candidate interpolation coefficients.

For exact cancellation of polynomial residuals, put \(H=1+v^2\), \(b=(1-v^2,2v)\), or its quarter rotation in the second chart. Multiply every monomial of \(G\) by \(H^4\), substituting \(e=b/H\). Thus a monomial of degree \(d\) in \(e\) contributes its power of \(b\) times \(H^{4-d}\). Call the resulting polynomial \(\widetilde G\). Apply the same rule to \(G_\theta=(-e_2\partial_{e_1}+e_1\partial_{e_2})G\), which preserves the degree \(d\). Denote its polynomial by \(\widetilde G_\theta\). Set
\[
 Q=H^5D,\qquad N=2(J\partial_z\widetilde G-\widetilde G_\theta z).
\]
The rational field is \(\mathscr F=N/Q\), with Jacobian \(\mathscr F_z=(N_zQ-NQ_z)/Q^2\). Thus the residuals can be bounded by polynomial cancellation before division,
\[
 Qz_a'-N,\qquad
 Q^2 T_a'-(N_zQ-NQ_z)T_a.
\]

The replay represents each polynomial by coefficients on a dyadic mesh of denominator \(2^{160}\) through total degree ten in \((\sigma,\lambda)\), plus a uniform scalar error radius. Each discarded coefficient is bounded by its absolute value because both variables belong to \([-1,1]\). Multiplication includes the two input errors times the respective coefficient absolute sums, the product of the input errors, the discarded coefficients and the rounding error of each retained coefficient. The rational predictor derivatives are formed before this representation, so no derivative of an error radius is used. Enclosing the constant coefficient by the absolute sum of the remaining coefficients and the error gives an interval for the entire cell. Subsequent interval arithmetic has outward rounding with denominator \(2^{384}\).

There are 64 cells per chart. The replay verifies the following bounds in the vector infinity norm and its induced matrix norm, uniformly in both cell variables. The Hessian bound uses \(\|z-z_a\|_\infty\le b_0=10^{-7}\) by adding the uniform correction radius to each vector polynomial before evaluating the rational derivatives. The strict geometry \(G<0\), \(D>0\) holds on that entire tube.

| Quantity | Verified upper bound |
|---|---:|
| \(R_0=\sup\|\mathscr F(z_a)-z_a'\|_\infty\) | \(1.245\cdot10^{-9}\) |
| \(R_1=\sup\|\mathscr F_z(z_a)T_a-T_a'\|_\infty\) | \(3.075\cdot10^{-8}\) |
| \(H_2=\sup\|\partial_z^2\mathscr F\|_{\infty,\infty\to\infty}\) | \(134\) |
| \(M=\sup\|T_a\|_\infty\) | \(2.968\) |
| \(M_i=\sup\|T_a^{-1}\|_\infty\) | \(3.193\) |
| \(M_e=\|(1+T_a(2))^{-1}T_a(2)\|_\infty\) | \(0.854\) |

The estimate for \(H_2\) is the maximum over output coordinates of the sum of the four absolute second partial derivative bounds. The inverse matrices use the two-by-two determinant formula on cell enclosures. The replay requires that every denominator has nonzero interval separation.

## Existence, continuation and trace

Let \(A_a=T_a'T_a^{-1}\). On the space of continuous anti-periodic corrections, the piecewise first-order operator \(L_aw=w'-A_aw\) has inverse
\[
 w(v)=T_a(v)\left(w_0+\int_0^v T_a(r)^{-1}b(r)\,dr\right),\qquad
 w_0=-(1+T_a(2))^{-1}T_a(2)\int_0^2 T_a(r)^{-1}b(r)\,dr .
\]
Here \(b=L_aw\), and the variable ranges over the concatenated charts. Hence \(\|L_a^{-1}\|_{\infty\to\infty}\le C=2MM_i(1+M_e)\). The replay bounds \(C\) directly by \(35.106\) using the unrounded rational enclosure values.

On the radius-\(b_0\) ball the nonlinear correction equation is
\[
 w=L_a^{-1}\big(\mathscr F(z_a+w)-z_a'-A_aw\big).
\]
Its derivative bound is at most \(Cg_0\), with \(g_0=R_1M_i+H_2b_0\). The displacement at zero is at most \(CR_0\). The exact replay certifies \(CR_0<4.371\cdot10^{-8}\) and \(Cg_0<0.000474\). Thus \(CR_0+Cg_0 b_0<b_0\). Banach's theorem gives an exact anti-periodic orbit, uniformly for every \(X\in J_X\). The fixed point solves the chart equation on each cell and is continuous at the joins.

At the upper parameter endpoint the previous isolated initial root lay within radius \(10^{-9}\) of \((0.62377897703618979,-0.20142110957685871)\). Using this box and the exact current predictor at the first cell, the variation-of-constants estimate on a putative first-exit interval bounds its entire trajectory's distance from \(z_a\) by
\[
 M\left(\|w(0)\|_\infty+2M_i(R_0+g_0b_0)\right)<2.658\cdot10^{-8}.
\]
This is strictly within \(b_0\). The previous trajectory therefore lies in the new uniqueness ball throughout the two charts. The branch constructed here is its continuation.

The exact variational fundamental along the corrected orbit can be written \(T=T_a B\), where \(B(0)=1\) and
\[
 B'=T_a^{-1}(\mathscr F_z(z)-A_a)T_aB.
\]
It follows that \(\|B(2)-1\|_\infty\le e^{r_0}-1\le r_0/(1-r_0)\) for \(r_0=2MM_ig_0<1\). In particular
\[
 |\operatorname{tr}(-T(2))-\operatorname{tr}(-T_a(2))|
 \le \frac{2Mr_0}{1-r_0}.
\]
With the actual rational bounds the right side is less than \(0.001516\). The approximate trace is enclosed in \([-1.392314781,-1.392063251]\), giving the certified strict bound
\[
 \boxed{-1.393831<\operatorname{tr}(-T(2))<-1.390547.}
\]

The anti-return map preserves the area form of the negative-energy Poincaré section, whose density in \(z\) is proportional to \(R^2(-D)/(4G)>0\). Its derivative therefore has determinant one at the fixed point. As in the isolated-orbit proof, the anti-return eigenvalues are \(e^{\pm i\alpha}\), with \(2\cos\alpha=\operatorname{tr}(-T(2))\), and the full-return eigenvalues are \(e^{\pm2i\alpha}\). The trace interval is separated from the finite set \(2\cos(\pi k/j)\) for integers \(k\) and \(1\le j\le6\), including \(-\sqrt2<-1.4\). In particular there is no full-return eigenvalue 1, and the implicit function theorem applied to the regular energy-section return map gives smooth continuation in \(X\). The compact interval gives uniform separation. The uniform isolated-root certificate and smooth dependence of the ODE on parameter imply that these local continuations agree on overlaps.

## Retained quantum states from criticality

The prior time-dependent Gaussian beam construction about the mixed orbit applies uniformly on this compact interval. To include all cubic, quadratic and ordering terms, put \(h=R^{-2}\) for the physical large-radius scale and use the complete scaled symbol
\[
 P_h(t)=p_4(t)+\sqrt h\,p_3(t)+hp_2(t)+h^{3/2}p_1(t)+h^2p_0(t).
\]
It is a smooth perturbation in \(\sqrt h\) of the principal quartic. The full-return monodromy has no eigenvalue 1, and the periodic orbit remains regular at negative energy. The energy can be varied smoothly to preserve its nonzero signed action \(S\) because \(dS/dE=T_{\rm per}>0\). The interval is contractible, so the smooth orbit, its real transverse Floquet frame and its local microlocal normal coordinates can be chosen along the full parameter path. The nonresonance through order six persists for sufficiently small \(h\), by compactness. The critical degeneracy at the pure second-mode direction is separated from the mixed orbit.

Use \(h_N=|S|/(2\pi N)\) to keep the longitudinal twist fixed, and the leading normal ground state plus its first two corrections from the isolated mixed-orbit construction. The smooth time connection in the microlocal tube contributes at order \(h\). The correction equations solve on transverse levels at most six and use the uniform nonresonance just established. All coefficient derivatives and remainders used on these levels are uniformly bounded on the compact time interval. This furnishes asymptotically unit Schwartz states \(u_h(a)\) with \(\|(A(a)-i\partial_a)u_h(a)\|\le C\sqrt h\) uniformly, for the real time-changed generator \(A\) on the interval. Their scaled phase-space support is separated from the origin.

The actual cubic and quartic symbols preserve the first-oscillator reflection \(\Pi_1\), taking \(U\mapsto-U\) at fixed \(V\). The mixed orbit and its image under \(\Pi_1\) are disjoint. Indeed the anti-periodicity and \(D>0\) fix a unique point on the positive first-axis section, while the reflected orbit has opposite \(z\) there. The replay bounds the first coordinate of that section's \(z\) strictly above \(0.62\). The two compact orbits are separated, uniformly in the parameter. Their continuations for the full \(P_h\) are likewise separated and exchanged by \(\Pi_1\). A beam in either parity sector is obtained from \((u_h\pm\Pi_1u_h)/\sqrt2\). The two terms have vanishing overlap by microlocal separation, and the same residual estimate follows because \(\Pi_1\) commutes with the generator.

For critical source \(s=t_c\) and any later target \(t\) with \(X(t)\le0.02746\), Duhamel's formula for the analytic lower shifts gives
\[
 \|U_\delta(t,s)u_h(s)-u_h(t)\|
 \le\int_s^t\|(A(a-i\delta)-i\partial_a)u_h(a)\|\,da.
\]
At fixed \(h\) the right side converges to the real residual integral, by the smooth Schwartz construction. The lower-shift weak boundary exists throughout this drift interval by the positive discounted derivative certificate. Weak lower semicontinuity gives the same estimate for \(V(t,s)\), bounded by \(C(t-s)\sqrt h\), including at the critical source. Thus for normalized initial states in either parity sector
\[
 \psi_h\rightharpoonup0,\qquad
 \|\psi_h\|=1,\qquad
 \|V(t,s)\psi_h\|\longrightarrow1.
\]
Weak convergence follows from phase-space localization away from the origin after scaling, since fixed physical finite Hermite vectors concentrate at the scaled origin and form a dense span. In particular the actual forward contraction has essential norm one for every such target. For precritical sources one transports the states by the established unitary incoming endpoint and uses crossing composition. This extends the essential norm conclusion to precritical sources covered by that incoming theorem.

## Orthogonal retained and escaping codes

Restrict to one parity sector. Let \(E=V(t,s)^*V(t,s)\), a positive contraction. For every \(0<\epsilon^2<1/2\), its spectral projection \(P_+=1_{[1-\epsilon^2,1]}(E)\) has infinite rank. If its rank were finite, the weak-null retained beam sequence would satisfy \(\|P_+\psi_h\|\to0\), and the spectral theorem would give
\[
 \limsup_h\langle\psi_h,E\psi_h\rangle\le1-\epsilon^2.
\]
This contradicts norm retention. Its closed range is therefore an infinite-dimensional code on which \(\|Vf\|^2\ge(1-\epsilon^2)\|f\|^2\) simultaneously for all code vectors.

Take a target in the established first strictly postcritical interval where the all-target boundary balance and escaping packet theorems both hold. The escaping packets from this same critical or precritical source form an orthonormal sequence with bulk norm tending to zero. The spectral projection argument applied at the lower edge of \(E\) gives infinite rank for \(P_-=1_{[0,\epsilon^2]}(E)\). These projection ranges are orthogonal. The time-resolved outgoing record \(O\) satisfies \(O^*O=1-E\) by exact forward norm balance. Thus the retained code has outgoing norm at most \(\epsilon\|f\|\), and the escaping code has bulk norm at most \(\epsilon\|f\|\). Both hold uniformly on closed infinite-dimensional spans, including arbitrary superpositions.

For a chosen isometric encoding \(J_+\) onto a retained code, set \(B=VJ_+\), \(G=B^*B\). Then \((1-\epsilon^2)1\le G\le1\), and the contraction \(\sqrt{1-\epsilon^2}\,G^{-1}B^*\) recovers every code vector from the bulk with common success probability \(1-\epsilon^2\). The corresponding filter on \(OJ_-\) recovers every escaping code vector from the coherent record with the same probability. The linear identities tensor with the identity on an arbitrary reference Hilbert space, giving coherent recovery also for entangled inputs. Each decoder has a failure flag and defines a trace-preserving channel by replacing the failed logical output with a fixed state. Its joint trace-norm error is at most \(2\epsilon^2\).

The high-retention and high-escape spectral subspaces thus occur in the same critical or precritical source sector. The exact trace-loss identification is used on the region established by the outgoing boundary theorem. The classical continuation and high-retention estimate cover the entire certified \(J_X\).

## Replay

Run the companion Python script with NumPy and SciPy to propose interpolation data and the two pinned coefficient and interval replays. The default paths expect the adjacent experiment directories. For other layouts use the named first and two source path arguments. The script verifies both dependency hashes before computing the polynomials. It checks every rational polynomial junction, exact geometry throughout the nonlinear tube, fixed-point displacement, contraction, prior-orbit first-exit bound, and variational trace. A replay with SciPy 1.18.1 took approximately 22 seconds. Its acceptance criteria are the exact rational inequalities above.
