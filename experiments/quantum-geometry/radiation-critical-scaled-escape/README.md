# Earlier reverse escape at growing transverse radiation occupation

For the actual two-standing radiation polynomial, the normalized transverse action \(j=\sqrt h\,\omega_0(2n+1)\) contributes \(-jX^2\) to the leading forward longitudinal symbol at the critical scale. The preceding compact regular-flow argument excludes the reverse critical atom on the regular regions of that enlarged phase space. Here we prove its exclusion on the earlier-escaping regions, uniformly over windows containing order \(h^{-1/2}\) transverse indices. An additional local transverse correction cancels the bounded residual left after the inverse-radius transport correction. The outgoing packet superposition is then bounded uniformly in the growing channel window. Together these results constrain all compact longitudinal phase-space mass at bounded normalized transverse action, away from the vanishing position line, to the stable set of the leading augmented critical saddle.

[Actual coupled polynomial](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Exact forward crossing and trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Scaled outgoing charts with bounded normalized action

Use the increasing analytic time \(t\), the first critical reading \(c\), and the fixed critical longitudinal shear. Set \(h=t_{\rm terminal}-c>0\), \(\epsilon=\sqrt h\), and the scaled reverse time \(r=1-(t-c)/h\). In the fixed longitudinal dilation \(x=h^{-3/4}X,\ \eta=h^{-1/4}P\), the actual reversed scaled generator is
\[
 {\cal H}_\epsilon(r,X,P)=p_{\rm sc}(r,X,P)1
      +\epsilon X^2 K_\epsilon(r,X,P/X)+\epsilon^4 E_\epsilon(r).
 \tag{1}
\]
The scalar \(p_{\rm sc}\) is the pure longitudinal polynomial including its scalar lower coefficients. All transverse operators here are in ordinary unit Weyl quantization. The homogeneous transverse quadratic \(K_\epsilon\) has positive definite leading coefficient \(K_0\) after reversal. The transverse-only \(E_\epsilon\) has degree at most four. The actual coefficient grouping on a positive-position chart has
\[
 K_\epsilon=B(c+h(1-r),\epsilon Y)
       +\epsilon^{3/2} X^{-1} T(c+h(1-r),\epsilon Y),
       \qquad Y=P/X,
\]
where \(B,T\) are transverse quadratics, with the reversed sign included. The scalar lower terms could equivalently be added to \(K_\epsilon\). We retain them in \(p_{\rm sc}\). For the negative-position end apply its joint canonical reflection. The odd longitudinal cubic changes the sign of the corresponding \(X^{-1}T\), and obeys the same estimates.

Let \(\phi_n^0\) be the eigenbasis of \(K_0=\omega_0(2N_\perp+1)\), and put \(j_{n,\epsilon}=\epsilon\omega_0(2n+1)\). The eigenvalues of \(K_\epsilon\) are \(\lambda_n=\omega_\epsilon(2n+1)\), with \(\omega_\epsilon>0\) smooth. On compact ranges of \(r,Y\) and \(X^{-1}\) in the outgoing chart, \(\omega_\epsilon-\omega_0=O(\epsilon)\) with all fixed derivatives, and \(\epsilon\lambda_n\) has uniformly bounded derivatives for \(n\le C/\epsilon\).

Use the scalar eikonal Hamiltonian
\[
 e_{n,\epsilon}=p_{\rm sc}+\epsilon X^2\lambda_n.
\]
In the variable \(\ell=X^{-2}\) it has the form \(X^4 F_{n,\epsilon}\), with
\[
 F_{n,\epsilon}(r,Y,\ell)
  = f_\epsilon(r,Y)+\ell q_{n,\epsilon}(r,Y,\sqrt\ell),
 \qquad f_\epsilon \longrightarrow aY^2-\kappa(1-r).
 \tag{2}
\]
The scalar lower terms have the same form; any bounded scalar constant can be retained additionally in the transverse-only residual. On the bounded action windows, \(q_{n,\epsilon}\) and its fixed-order derivatives are uniformly bounded, and it converges uniformly to \(j_{n,\epsilon}\) on compact sets. Thus the leading scalar symbol is
\(aX^2P^2-\kappa(1-r)X^4+jX^2\), as in the preceding normalized-action classification.

Choose a compact earlier-escaping region of the combined terminal longitudinal and action variables, whose leading escape times are bounded strictly below \(r=1\). Each ray in it reaches a sufficiently large finite positive radius in the strictly outgoing chart, with
\(Y=\sqrt{\kappa(1-r)/a}+O(X^{-2})\). This property and its finite-time persistence were proved in the leading classification with \(j\ge0\). By compactness and finite covers, it suffices to work near one such large-radius ray, in a fixed interval of normalized actions with a slightly larger action margin. The leading root and its velocity coefficient depend on \(r\) and not on \(j\),
\[
 f_\epsilon(r,\rho_\epsilon(r))=0,\qquad
 g_\epsilon(r)=f_{\epsilon,Y}(r,\rho_\epsilon(r))>0 .
\]
Both are smooth with uniform bounds on the chosen strict-time neighborhood, including a positive lower bound on \(g_\epsilon\).

At finite entry time \(r_0\), take the familiar noncaustic phases
\[
 S_0(A,\xi)
   =\tfrac12\rho_\epsilon(r_0)A^2+J_*\log A+A\xi ,
\]
where \(A\) is near a fixed large entry radius \(A_0\), \(|\xi|\le d/A_0\), and \(J_*\) is the bounded initial slope correction of its central leading ray. Thus the initial value of \(J=(Y-\rho_\epsilon(r))/\ell\) is \(J_*+A\xi\). The two compactified equations
\[
 r_\ell=-(2F_Y)^{-1},\qquad
 \ell Y_\ell=(2F-\ell F_\ell)/F_Y
\]
give
\[
 \ell J_\ell=J+b(r)+R(r,J,\sqrt\ell),
 \qquad b=\frac{q_{n,\epsilon}(r,\rho_\epsilon,0)+\rho_\epsilon'/2}{g_\epsilon}.
\]
The remainder has the previous bounded-graph estimates \(R=O(\sqrt\ell+\ell|J|+\ell|J|^2)\), \(\partial_J R=O(\ell)\). The only change from the fixed-channel proof is that \(q_{n,\epsilon}=O(1)\), in place of a small quantity. The stable \(J\) equation in \(s=-\log(\ell A^2)\), together with \(r_s=\ell/(2F_Y)\), uses boundedness and the positive lower bound on \(g_\epsilon\). Therefore its entire proof remains uniform on the bounded-action window. Choosing \(A_0\) large and then \(\epsilon\) small gives the uniform escape chart, with all supported escape times before a fixed \(r_1<1\). The differentiated \(A,\xi\) equations remain damped in \(J\) and integrable in \(r\), giving all fixed-order label estimates. In particular
\[
 \left.r_A\right|_\ell=-1/(g_\epsilon(r_0)A^3)+O(A_0^{-5})<0
\]
by integrating the leading \(-\ell/(A g_\epsilon(r_0))\) term at fixed \(s\), then subtracting \(2r_s/A\) to fix \(\ell\). The fixed large \(A_0\) is uniform in the growing index window. Inverting in \(A\) gives \(|A_\ell|\) bounded above and below, and all its fixed \(\xi\) derivatives bounded. For the real eikonal phase \(S_n(r,X,\xi)\),
\[
 \partial_\xi S_n=A(r,\ell,\xi),\qquad
 0<d_0\le|\partial_\ell\partial_\xi S_n|\le d_1. \tag{3}
\]
This is the same phase identity from the Hamilton–Jacobi derivative in the initial Fourier label. All estimates, including the support extension and strict escape time, hold for all indices in the chosen action window with uniform constants.

## Relative oscillator bounds

The high transverse index requires estimates which retain polynomial powers of the physical oscillator index. In the fixed oscillator basis introduce the relative weights
\[
 D_{n,M}=(1+|N_\perp-n|)^M,\qquad M=0,1,2,\ldots .
\]
For \(n\le J'/\epsilon\), the nearby metaplectic eigenvector \(\phi=U_\epsilon(r,X,Y)\phi_n^0\) has uniformly bounded \(D_{n,M}\) norms. Its differentiated bounds, with the indicated powers below, hold in these norms as well. The proof is the finite-window metaplectic argument from the compact normalized-action estimate. Each near-identity quadratic exponential is centered at a matrix of bandwidth two with exponent coefficient \(O(\epsilon)\). On a window of size \(C/\epsilon\) its exponent has uniformly bounded norm. Across any index distance \(d\) the exponential power series is bounded by \(\sum_{l\ge d/2}C_0^l/l!\). Its differentiated products obey the same distance estimate with a fixed finite shift in \(d\), since differentiated parameters are small and insert bounded banded matrices. This bounds arbitrary polynomial relative-index moments uniformly. Upper windows separated by a margin \(d_0/\epsilon\) approximate the full metaplectic operators with arbitrary-power error, including every fixed physical oscillator moment, by the same compressed-generator variation-of-constants argument. Hence these relative bounds extend to the true metaplectic operators and every differentiated product on the indices under consideration.

For amplitude families that need not have a finite-band initial expansion, these estimates also follow directly from the exact near-identity symplectic covariance of the oscillator number:
\[
 U_\epsilon^*(N_\perp-n)U_\epsilon
        =(N_\perp-n)+L_\epsilon,\qquad
 L_\epsilon\text{ is quadratic with coefficients }O(\epsilon).
\]
There may also be a scalar of order \(O(\epsilon)\), included in \(L_\epsilon\). Each entry of \(L_\epsilon\) in the fixed basis has finite band and is bounded by \(C\epsilon(m+1)\) at index \(m\). For the indices \(n\le J'/\epsilon\), this is bounded by \(C'(1+|m-n|)\). Expanding the integer powers of the conjugated operator as noncommuting products, and using the fixed band and this entry estimate, gives
\(\|D_{n,M}U_\epsilon z\|\le C_M\|D_{n,M}z\|\) on the graph domain by density. The same argument applies to \(U_\epsilon^*\). A differentiated metaplectic factor is a near-identity covariance followed by a finite product of quadratics of order \(\epsilon\), so it maps sufficiently higher relative-weight norms to any prescribed one with uniform bound. This supplies the uniform graph estimates needed when the reduced inverse acts on a residual vector with small but infinite transverse tails.

A transverse polynomial of degree \(k\), multiplied by \(\epsilon^{k/2}\), is uniformly bounded from any sufficiently stronger relative-weight norm to a given one. Indeed each ladder factor shifts the relative index by at most one and has size \(O((m+1)^{1/2})\) at output index \(m\). Since \(n\le J'/\epsilon\), one has \(\epsilon(m+1)\le C(1+|m-n|)\), and the fixed degree absorbs a finite extra relative weight. This estimates in particular \(\epsilon^2 E_\epsilon\), the transverse-only operator divided by \(h\), on such amplitude families. The same bounds hold for the instantaneous reduced inverse \((K_\epsilon-\lambda_n)^{-1}_\perp\) on the eigenline complement and its differentiated products. In the \(U_\epsilon\) oscillator coordinates the inverse is diagonal with gaps \(2\omega_\epsilon(m-n)\). The frequency is uniformly bounded away from zero, and its derivatives are bounded. Conjugating this diagonal inverse and differentiating it uses the metaplectic products just described, hence preserves the relative estimates.

Select the instantaneous normalized eigenvector in the spatial parallel gauge, \(\langle\phi,d_X\phi\rangle=0\), where \(d_X\) differentiates along the eikonal graph at fixed \(r\). Such a gauge is obtained by integrating the scalar imaginary connection from a smaller extended label as in the fixed-channel construction. The differentiated metaplectic parameters along the graph are \(O(\epsilon X^{-3}+\epsilon^{3/2}X^{-2})\), since \(Y-\rho_\epsilon=O(X^{-2})\). At \(n\le C/\epsilon\), the relative norms of \(d_X\phi\) are therefore \(O(X^{-3}+\sqrt\epsilon X^{-2})\). The connection is integrable and has all the same fixed-label derivative estimates. It has a finite limit at infinity, and one can expand in the first inverse-radius term:
\[
 \phi=\phi_\infty+X^{-1}\phi_1+O(X^{-2}),\qquad
 \|\phi_1\|_{n,M}=O(\sqrt\epsilon),\qquad
 \langle\phi_\infty,\phi_1\rangle=0 . \tag{4}
\]
Here and in the sequel the \(O\)-bounds for vector amplitudes hold in every fixed relative norm with constants allowed to depend on that norm. To see the uniform order in (4), the first inverse-radius coefficient of the quadratic is \(O(\epsilon^{3/2})\) and the corresponding eigenvector derivative grows by at most \(n+1\), giving \(O(\sqrt\epsilon)\). The remainder from the slope variation has size \(O(\epsilon X^{-2})(n+1)=O(X^{-2})\). A second eigenvector variation in the first inverse-radius coefficient gives \(O(\epsilon^3)(n+1)^2 X^{-2}=O(\epsilon X^{-2})\). Higher derivatives and the parallel phase obey these bounds by the differentiated metaplectic estimates. Orthogonality follows from the spatial parallel condition at its first inverse-radius order. The expansions hold after fixed time and Fourier-label derivatives, and after \(l\) position derivatives with factor \(X^{-l}\). Since the Hamilton velocity \(v=e_{n,\epsilon,P}=g_\epsilon X^3+O(X)\),
\[
 D_v\phi=-g_\epsilon X\phi_1+O(1),\qquad
 D_v=\partial_r+v\partial_X . \tag{5}
\]
The bounded remainder follows by differentiating the \(X^{-2}\) remainder in (4) and using the symbol-order estimates.

## Actual transport and two corrections at the growing level

Let \({\cal H}^{(0)}_\epsilon=p_{\rm sc}+\epsilon X^2 K_\epsilon\) and write \(C_\epsilon={\cal H}^{(0)}_{\epsilon,P}-v\,1\) on the phase graph. Hellmann–Feynman gives \(\langle\phi,C_\epsilon\phi\rangle=0\). Its transverse degree is at most two and its coefficients have order \(O(\epsilon^2 X)\), from the \(\epsilon\) argument of the slope. On the relative weighted amplitude families this has operator size \(O(\epsilon X)\), with differentiated symbol-order bounds. Define the purely imaginary scalar connection from the first longitudinal Weyl transport,
\[
 {\cal B}=\langle\phi,\partial_r\phi\rangle
        +i\,\operatorname{Im}\langle\phi,{\cal H}^{(0)}_{\epsilon,P}
                                                    d_X\phi\rangle.
\]
The parallel gauge removes its term proportional to \(v\). Thus \({\cal B}=O(1)\) uniformly, including fixed-order label and time derivatives. Its position dependence obeys the compactified symbol bounds. Also let \(E_{nn}=\langle\phi,E_\epsilon\phi\rangle\), real. Since \(E_\epsilon\) has degree at most four, \(\epsilon^2 E_{nn}=O(1)\) uniformly and with the same differentiated bounds.

Use the scalar half-density amplitude \(A_{\rm amp}\), with the additional scalar transport phase defined by
\[
 (D_v+\tfrac12 d_Xv+{\cal B}+i\epsilon^2E_{nn})A_{\rm amp}=0.
 \tag{6}
\]
The extra term retains the scalar projection of the actual transverse quartic, whose divided residual size is now order one. Both imaginary scalar terms preserve the transported half-density modulus. The noncaustic chart gives
\[
 |\partial_\xi^k d_X^l A_{\rm amp}|\le C_{k,l}X^{-3/2-l}
\]
for any fixed derivative orders, including time derivatives in the compactified chart. These estimates follow from \(|A_X|^{1/2}\), (3) and the scalar phase integral along characteristics. The new phase term in (6) has uniformly bounded scalar coefficient and fixed label derivatives; its integral in the compactified tail has the additional bounded factor \(r_\ell\). Thus it has the same differentiated symbol bounds as the original scalar connection. At the initial slice the amplitude is a smooth compact label cutoff. If the spatial parallel gauge differs from the fixed chosen metaplectic vector by a scalar phase, include its inverse in that initial amplitude. Its derivatives are bounded by the same relative connection estimates.

The exact finite Weyl expansion, conjugated by the eikonal phase and divided by \(h=\epsilon^2\), for an amplitude \(b\) is
\[
 \begin{split}
 h^{-1}e^{-iS/h}({\cal H}_\epsilon-ih\partial_r)(e^{iS/h}b)
 &=\epsilon^{-1}X^2(K_\epsilon-\lambda_n)b+\epsilon^2 E_\epsilon b\\
 &\quad-i\left[\partial_r b+{\cal H}^{(0)}_{\epsilon,P}d_X b+
                    \tfrac12 d_X({\cal H}^{(0)}_{\epsilon,P})b\right]
       +{\cal R}_h(b).
 \end{split} \tag{7}
\]
The eikonal cancels the scalar value at order zero. For amplitudes with absolute position derivative bounds \(X^{-m-l}\), the remainder satisfies \({\cal R}_h(b)=O(hX^{-m})\) in each fixed relative norm. Indeed the exact finite normal-order formula for each longitudinal monomial shows each explicit Weyl factor \(h\) reduces the power of \(X\) multiplying the amplitude by at least two, using \(S_X=O(X)\) and \(d_X^l S_X=O(X^{1-l})\). The pure longitudinal coefficients are uniformly bounded, with the two critical-root vanishings giving the required scale. The mixed coefficients multiply transverse degree-two operators by \(\epsilon\); their effective norm on the relative families is therefore uniform. The terms with at least two powers of \(h\), after dividing by \(h\), have at most zero excess longitudinal power. This proves the estimate and its differentiated versions for all the bounded relative moment families used below. No operator domain statement beyond the actual finite differential action on these smooth amplitudes is being used.

For the amplitude \(A_{\rm amp}\phi\), the scalar projection of the leading divided residual vanishes by (6). The remaining divided residual has the growing off-diagonal term \(ig_\epsilon X A_{\rm amp}\phi_1\) from (5), plus a remainder \(O(X^{-3/2})\). The latter includes \(\epsilon^2 E_\epsilon A_{\rm amp}\phi\), which is now only bounded in the relative norms. Its scalar projection, including the original remainder in (7), is \(O(h X^{-3/2})\).

As in the fixed-index packet construction solve the inverse-radius correction
\[
 [\epsilon(K_\infty-\lambda_\infty)+ihg_\epsilon]\zeta
                       =-ihg_\epsilon\phi_1,
 \tag{8}
\]
where the subscript infinity denotes evaluation at \(Y=\rho_\epsilon,X^{-1}=0\). The right side is perpendicular to \(\phi_\infty\). The gap gives \(\zeta=O(\epsilon^{3/2})\) in all fixed relative norms, with uniform fixed-order time and label derivatives. On the outgoing tail set
\[
 b^{(0)}=A_{\rm amp}\big(\phi+X^{-1}\chi_{\rm tail}\zeta\big),
\]
with a fixed smooth radial cutoff vanishing on the finite initial support. The cutoff is one sufficiently far in the same strict outgoing chart. Applying (7) to the correction has leading divided terms
\[
 X A_{\rm amp}
   [(\epsilon/h)(K_\infty-\lambda_\infty)+ig_\epsilon]\zeta
                       =-ig_\epsilon X A_{\rm amp}\phi_1.
\]
The \(ihg_\epsilon\) in (8) retains the exact derivative of the inverse-radius factor along \(v\sim g_\epsilon X^3\). The difference \(K_\epsilon-K_\infty\) has coefficients \(O(\epsilon X^{-2}+\epsilon^{3/2}X^{-1})\). In relative operator norms this is \(O(X^{-2}+\sqrt\epsilon X^{-1})\). Its action on \(\zeta\), multiplied by \(\epsilon^{-1}X A_{\rm amp}\), gives an error \(O((\sqrt\epsilon X^{-1}+\epsilon)X^{-3/2})\). The remaining derivative terms, the transverse-only term of (7), and the higher Weyl terms give at most the same \(O(\sqrt\epsilon X^{-3/2})\) bound. On the compact cutoff transition the uncanceled part of the growing term is \(O(\sqrt\epsilon)\). These estimates hold with fixed-order label, time and position derivatives in the corresponding symbol orders. Thus the resulting exact divided residual \(r^{(0)}\) has
\[
 r^{(0)}=O(X^{-3/2}),\qquad
           |\langle\phi,r^{(0)}\rangle|=O(\sqrt\epsilon X^{-3/2}).
 \tag{9}
\]
For the scalar projection, the uncorrected leading bracket has zero projection by (6), and its higher remainder is \(O(h)\). The leading transport of the correction is proportional to \(X\zeta\), whose scalar projection gains from \(\zeta\perp\phi_\infty\) and \(\phi-\phi_\infty=O(\sqrt\epsilon X^{-1}+X^{-2})\). The principal term with \(K_\epsilon-\lambda_n\) has exactly zero projection since \(\phi\) is its eigenvector. The other correction errors are already \(O(\sqrt\epsilon X^{-3/2})\). This verifies both estimates in (9). Differentiation preserves the exact zero-projection identities and the uniform powers.

To cancel the remaining bounded off-diagonal divided residual, use the local additional amplitude
\[
 b^{(1)}
   =-\epsilon X^{-2}(K_\epsilon-\lambda_n)^{-1}_{\perp}
                           (1-\Pi_\phi) r^{(0)}, \tag{10}
\]
where \(\Pi_\phi\) is the instantaneous eigenline projection and the inverse acts only on its complement. No division by \(A_{\rm amp}\) is needed, so the correction is smooth even at its zeros. The relative resolvent and derivative bounds and (9) show
\[
 b^{(1)}=O(\epsilon X^{-7/2}),\qquad
         d_X^l b^{(1)}=O(\epsilon X^{-7/2-l})
\]
including fixed time and label derivatives. The principal term of (7) for (10) cancels \((1-\Pi_\phi) r^{(0)}\) exactly. Its remaining transport part has order \(O(\epsilon X^{-3/2})\): the leading velocity is \(O(X^3)\), the divergence \(O(X^2)\), and \(b^{(1)}\) gains two additional inverse-radius powers. The mixed velocity \(C_\epsilon=O(\epsilon X)\), the bounded relative transverse-only term and the higher Weyl terms in (7) have smaller orders. Therefore the final amplitude \(b=b^{(0)}+b^{(1)}\) satisfies
\[
 \boxed{\displaystyle
 \big\|\partial_\xi^k \left[
 h^{-1}e^{-iS_n/h}({\cal H}_\epsilon-ih\partial_r)
                 (e^{iS_n/h}b)\right]\big\|_{n,M}
       \le C_{k,M}\sqrt\epsilon\,X^{-3/2}. }\tag{11}
\]
All constants are uniform over \(n\le C/\epsilon\) in the chosen action window. The same finite differentiated symbol estimates give smooth compact-label extension of the amplitudes and their residuals across all finite-radius label endpoints. At \(r_1<1\) after all supported labels escape the packet is zero. At the initial slice (10) changes its eigenvector packet by \(O(\epsilon)\) as a relative amplitude. These two corrections are needed at the growing transverse level to make the divided residual small.

## Superposition over both longitudinal and transverse channels

We now superpose the packets for arbitrary scalar longitudinal inputs in all retained transverse indices. For a fixed finite-radius patch choose cutoffs \(a_0(A),b_0(\xi)\) equal to one on the smaller patch, with support in the extended noncaustic chart. For the phase \(S_0(X,\xi)=s_0(X)+X\xi\) use the unitary Fourier transform of \(e^{-is_0/h}f_n\) for each longitudinal channel input \(f_n\). The real amplitude transport starts with \(a_0(A)b_0(\xi)\) and the inverse of its initial parallel-gauge scalar factor, as described after (6). This produces a linear operator from the channel Hilbert space \(\ell^2_n L^2\) to the longitudinal-transverse Hilbert space at each time.

The longitudinal \(TT^*\) estimate is uniform for each matrix channel. In the coordinate \(\ell=X^{-2}\) the unitary half-density factor is \(X^{3/2}/\sqrt2\). Hence (11) bounds the transformed residual amplitude, and fixed-order \(\xi\) derivatives of its fixed-oscillator coefficient \(m\), by
\[
 C_{M,k}\sqrt\epsilon\,(1+|m-n|)^{-M}.
\]
For the scalar operator from channel \(n\) to fixed output coefficient \(m\), its phase is \(S_n\) and Fourier normalization \((2\pi h)^{-1/2}\). By (3) the \(\xi\)-derivative of the phase difference at \(\ell,\ell'\) has magnitude at least \(d_0|\ell-\ell'|\) on the common amplitude support. Its higher \(\xi\)-derivatives are \(O(|\ell-\ell'|)\) by the differentiated label estimates. Two integrations by parts, and the direct bound when \(|\ell-\ell'|\le h\), give its \(TT^*\)-kernel bound
\[
 C_M\epsilon(1+|m-n|)^{-2M}
                 h^{-1}(1+|\ell-\ell'|/h)^{-2}.
\]
The scalar Schur estimate proves that the norm of this matrix channel is at most \(C_M\sqrt\epsilon(1+|m-n|)^{-M}\). Apply the Schur estimate a second time to the matrix of these operator norms. Its row and column sums are bounded by \(C_M\sqrt\epsilon\sum_{k\in\mathbb Z}(1+|k|)^{-M}\) for any \(M>1\), independently of the number of channels. Thus the full divided-residual operator has norm \(O(\sqrt\epsilon)\) throughout the escaping interval. The same proof gives a uniform bound on the full packet operator, since its undifferentiated relative amplitudes after half-density change are bounded. It also gives the \(O(\epsilon)\) initial error from (10). This summation uses the relative oscillator estimates, since a separate bound for each high index alone would be insufficient for the growing input window.

The initial packet map without the \(O(\epsilon)\) corrections is the instantaneous metaplectic symbol \(U_\epsilon(r_0,X,s_0'(X)+\xi)\) in the left-quantized initial Fourier kernel, with cutoff factors \(a_0(X)b_0(\xi)\) and the fixed chirp. Conversion to longitudinal Weyl order and chirp conjugation use the uniform bounded symbol derivatives on the enlarged transverse windows. They change it by at most \(O(h)\) in operator norm on that window, by the ordinary finite Weyl product expansion and the uniform matrix estimates. The compact diagonal propagation construction in the normalized-action result uses the Weyl metaplectic column plus its order-\(h\) polar correction and order-\(\epsilon\) off-diagonal correction \(J_h\). Consequently the initial field of our outgoing packet agrees with \(J_h(r_0)\) applied to the product-cutoff scalar inputs, up to \(O(\epsilon)\) in operator norm. The action-window margins ensure arbitrary-power small leakage out of the larger safe index window. The product cutoff can be the identity microlocally on any smaller chosen finite outgoing patch.

The passage from the positive shift is valid for this superposition. The reversed lower shift produces the positive pure quartic time derivative in the transported damping equation, exactly as in the fixed-channel proof, since time reversal changes both the generator sign and time direction. For each fixed \(h\), multiply the complete packet by \(\exp(-\omega{\cal D}(r,X,\xi))\), where \({\cal D}\) solves the scalar transport equation with source \(X^4\partial_r f_\epsilon\). It is positive, comparable to \(X^2\) on the tail, with \(l\)-th position derivatives \(O(X^{2-l})\). The leading shifted imaginary term cancels the transported damping derivative. The remaining errors have at most two longitudinal powers times a factor \(\omega\), or four times \(\omega^2\); by the finite Weyl expansion their extra differentiated factors are polynomials in \(\omega X^2\) times the Gaussian damping. At each fixed \(h\) the shifted residual and undifferentiated packets therefore converge in the corresponding time-integrated squared-amplitude norms on the compact Fourier labels and \(X\) to their real versions, by the integrable \(X^{-3/2}\) amplitude majorant. The extra correction (10) has stronger inverse-radius decay and obeys the same estimates. At fixed \(h\) the input channel window is finite, so including the Fourier normalization gives Hilbert–Schmidt convergence of these operator kernels and hence operator-norm convergence. For every positive shift the Gaussian-damped fields give valid graph-regular variation-of-constants paths after superposition, by their finite spatial polynomial derivative bounds and rapid transverse decay at fixed \(h\). Thus we may take the shift limit at that fixed \(h\), then use the uniform real residual bound (11) and the two Schur estimates.

It follows by the shifted contractive Duhamel formula and its weak real boundary that the actual reversed contraction, from the compact patch at \(r_0\) to any fixed \(r_1<1\) after all supported escape times, maps the corresponding dressed scalar inputs to bulk norm at most \(C\sqrt\epsilon\) times their input Hilbert norm. The real packet vanishes at \(r_1\).

## Exclusion of the critical atom on compact earlier-escape action windows

Let \(\chi\) be a smooth compact longitudinal cutoff, and let \(I\) be a compact normalized-action interval. Assume the product support of \(\chi\) and a slightly larger action interval lies in the earlier-escaping region of the leading (2), with escape times uniformly before \(r=1\). The longitudinal support is separated from zero. Use the preceding compact diagonal propagation with its actual metaplectic and polar corrections to propagate the terminal state backwards on the finite segment to a finite outgoing chart at \(r_0\). This is the same compact proof on a reversed finite time interval, with positive definite transverse quadratic instead of negative and the sign of the gap consistently reversed. Its divided residual is \(O(\epsilon)\) uniformly on the bounded normalized-action windows, and its scalar propagation localizes the input channels at the outgoing patch. Inserting the local product cutoff there gives arbitrary-order small microlocal error by the uniform scalar localization. The initial match just proved and the escaping packet estimate then give \(O(\sqrt\epsilon)\) bulk norm after the escape. A finite cover in the longitudinal and action variables handles the general compact support. Use a finite smooth partition in the action variable represented by its fixed diagonal spectral values, with slightly larger safe margins, together with the longitudinal phase-space cutoffs. There are finitely many patch estimates, independent of \(h\). Choose one \(r_1<1\) after all the resulting escape times, and use strict composition and reversed contractivity to extend each estimate to that time. Thus
\[
 \|V(c+h,t_1)^*\mathcal D_h^{-1}
               (\chi^w\otimes\Pi_{I,\epsilon})\|
       \le C_{\chi,I}\sqrt\epsilon,\qquad t_1=c+h(1-r_1)>c.
\]
The critical atom propagation identity gives
\(Q_c(c+h)=V(c+h,t_1)Q_c(t_1)V(c+h,t_1)^*\), with \(0\le Q_c(t_1)\le1\). Hence
\[
 \boxed{\displaystyle
 \|Q_c(c+h)^{1/2}\mathcal D_h^{-1}
                 (\chi^w\otimes\Pi_{I,\sqrt h})\|
       \le C_{\chi,I}h^{1/4} . }\tag{12}
\]
This is uniform over action windows containing order \(h^{-1/2}\) physical transverse levels. Together with compact regular reachability in the same normalized-action scale, it excludes both open parts of the leading classification in compact longitudinal regions away from \(X=0\). In particular any residual entrance mass on these bounded joint scaled variables can only concentrate on the stable set of the augmented leading system \((q,v,J)\) with \(J'=-J/2\). The previous uncertainty estimate eliminates each fixed transverse window. Its extension to the growing normalized-action stable surface, the vanishing position line at this large transverse scale and unbounded scaled coordinates remain distinct requirements for deciding zero critical record complement.

## Replay

The companion replay checks the actual growing-index mixed quadratic and compensated residue powers, the exact inverse-radius and bounded-residual gap corrections, and the relative-index summation. With the pinned scalar eigenvalue producer it also verifies a finite set of actual reversed outgoing noncausticity samples in increasing normalized-action windows. The operator estimate (12) follows from the analytic amplitude and matrix Schur estimates above.
