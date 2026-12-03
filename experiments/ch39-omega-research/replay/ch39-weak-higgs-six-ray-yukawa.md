# Charged Yukawa matrices on the six weak Higgs rays

This calculation uses the smooth coordinate torus \(T_{13}\subset T^4\), the central weak connection with fixed \(\det W=A^3\), the specified three-section flavor vortex, and the three constant local Weyl Yukawa vertices. The explicit Gaussian matrices use the standard flat parts and periodic spin reference. The translation selection rules hold for the same translated theta construction with compatible flat twists. The flavor Bradlow parameter and weak bifurcation parameter are independent. Color is a spectator with identity contraction, and all ranks below count one color for quarks. The evidence consists of a written derivation and a finite Arb replay of the reference matrices.

## Vertices and the leading finite matrices

Write \(E_m\) for the positive-flavor probe with curvature \(2\pi(z+m e_{13})I\). In the rank-two cases use the weak transition factors \(P=i\sigma_1,\ Q=i\sigma_3\) of the fixed central branch. The left quark probe per color is \(E_{1/2}=BA^{-1}W\). The left lepton probe is \(E_{-3/2}=BA^{-3}W\) using \(W^\vee\simeq W\otimes(\det W)^\vee\) with the induced connection. Let the right probe mean the Hermitian and spin antiunitary image of the all-left singlet kernel. It is a line probe \(E_n=BA^n\). Denote the positive chirality projector by \(\Pi_m\) and the kernel by \(Z_m\). The fixed weak and flavor inputs give \(\dim Z_m=6\) in rank two and \(\dim Z_n=3\) in rank one, with a gap above the kernels.

| Channel \(f\) | \(m\) | \(n\) | Fiber multiplication \(\Gamma_f(H)\) |
| --- | ---: | ---: | --- |
| \(u\) | \(1/2\) | \(2\) | \(J_W H\), a section of \(W\otimes (\det W)^\vee\) |
| \(d\) | \(1/2\) | \(-1\) | \(H\) |
| \(e\) | \(-3/2\) | \(-3\) | \(H\) in the displayed identification of \(W^\vee\) |

Here \(J_W (h_1,h_2)=(-\bar h_2,\bar h_1)\) in the stated weak frame, with a unit phase absorbed into \(y_u\) or \(y_e\). The original pairings are the weak wedge for \(Q H u^c\), the weak evaluation for \(Q H^\dagger d^c\), and the covector wedge for \(L H^\dagger e^c\). These are the unique weak singlet contractions for these representations and the given hypercharges. The alternating product of two copies of the commuting Higgs field itself vanishes. The symmetric Higgs product has an allowed weak triplet and enters the traceless connection response through \(T=HH^\dagger-|H|^2I/2\). The pointwise scalar identity \((J_WH)^\dagger H=0\) has a projector inserted between its two factors in the product of the **projected** Yukawa matrices. The singlet kernels and the left doublet kernel need no parallel identification. The corresponding parallel identification in the old split branch was the source of its identity mass matrix.

Use the Euclidean positive-spin symplectic form paired with the quaternionic spin antiunitary, as in the fixed split-branch calculation. For \(H=t_H h+o(t_H)\), the resulting leading matrix up to transpose and unitary bases is
\[
 M_f=t_H y_f\,\Pi_m\,\Gamma_f(h)|_{Z_n}+o(t_H),\qquad M_f\in\mathbb C^{6\times3}.
\]
Take \(t_H\) real and nonnegative. At this order the gauge and scalar terms are the fixed direct sum and the fermions are probes. The smooth near-threshold weak connection responds at order \(|t_H|^2\) in a gauge slice, so it does not alter this leading coefficient. The three \(y_f\) are assumed nonzero when stating ranks. There is no right neutral lepton in the specified list.

## Higgs space and direction selected at the weak bifurcation

Let the fixed metric be \(\operatorname{diag}(s,s,t,t)\) with \(st=1\), where \(s=1\) or \(1/\sqrt3\). On \(T_{13}\) put \(\nu=3/2\). At the central connection the scalar Hessian bottom is \(3\pi-2\lambda_H v^2\). The lowest space \(\mathcal H=\ker(D_{\hat 1}+iD_{\hat 3})\), constant along \(x_2,x_4\), has the following orthonormal basis. Set \(k_j=1/4+j/2\) and let \(e_p\) denote the upper or lower weak vector according as \(p\) is even or odd.
\[
 h_j(x_1,x_3)=(2\nu s)^{1/4}\sum_{\ell\in\mathbb Z}
     i^\ell\, e_{j+\ell}\,
     e^{-\pi\nu s(x_1-(k_j+\nu\ell)/\nu)^2}e^{2\pi i(k_j+\nu\ell)x_3},
 \qquad j=0,1,2.
\]
Indeed the \(x_3\) boundary condition uses the two shifted Fourier lattices \(\mathbb Z\pm1/4\). The \(x_1\) boundary condition shifts frequency by \(\nu\), exchanges the two weak components and contributes \(i\). The first-order scalar equation fixes each frequency Gaussian. Orthogonality of distinct frequencies in each weak component and unfolding \(x_1\) show orthonormality and exhaust the solutions. This also proves dimension three without using a scalar line model for the projective bundle.

The bundle translations on \(\mathcal H\) are \(X_H=e^{-i\pi x_3}P\,T_{e_1/3}\) and \(Y_H=Q T_{e_3/3}\), where \(T_\tau f(x)=f(x+\tau)\). They cube to 1, and \(X_HY_H=\omega^2 Y_HX_H\), \(\omega=e^{2\pi i/3}\). The eigenvalues of \(Y_H\) on \(h_j\) are \(\omega^{1-j}\). In the rephased basis \(f_j=(1,-i,-1)_j h_j\), \(X_H f_j=f_{j-1}\) with indices modulo three. This is a single irreducible three-dimensional representation. In particular neither a one-dimensional effect of a neutral plane wave nor two independent weak line oscillators describe the bottom.

For \(\lambda_H>g^2/4\), write \(\delta=2\lambda_Hv^2-3\pi\). One can also determine the leading angular selection among the unstable directions for the weak action in the pin. Its completed square gives at order four the lower bound \((\lambda_H-g^2/4)\int |h|^4\) for a bottom mode \(h\). This bound is attained at that order. On \(T_{13}\), the adjoint weak connection is flat and the two holonomies have no common invariant in the traceless fiber. Consequently \(H^2(T_{13},\operatorname{ad}_0 W)=0\), by the twisted Hodge theorem, and there is a coexact adjoint one-form with linearized curvature \(K_{\hat 1\hat 3}=-g^2 T\). Pull it back to \(T^4\). For \(H=t_Hh\) use this one-form times \(t_H^2\), which cancels the leading square and leaves the covariant holomorphy error only at order \(t_H^3\). The quartic energy is therefore
\[
 -\delta t_H^2+(\lambda_H-g^2/4)t_H^4\int |h|^4,
 \qquad \|h\|_2=1 .
\]
In a Coulomb slice the nonconstant adjoint gauge Hessian has a gap and no flat harmonic directions, since the adjoint holonomies on \(T_{13}\) have no common invariant. The scalar Hessian on the complement of \(\mathcal H\) also has a gap. Eliminating the complement by the implicit function theorem gives this quartic as the first angular term of the local bifurcation. At equality \(\lambda_H=g^2/4\) this term vanishes and the calculation gives no angular or amplitude selection.

Here is the angular minimization. Compress the scalar character \(e^{2\pi i(kx_1+lx_3)}\) to \(\mathcal H\). Commuting it through the covariant momenta gives a unitary magnetic translation for displacement \(\left(\begin{smallmatrix}0&\nu\\-\nu&0\end{smallmatrix}\right)^{-1}(k,l)^{\mathsf T}\) times a scalar oscillator displacement. The expectation of the latter in the oscillator vacuum is \(\exp[-\pi(k^2/s+l^2/t)/(2\nu)]\), by normal ordering. The unitary restrictions, up to scalar phases, are the nine Weyl matrices indexed by \((k,l)\bmod3\). Parseval then gives a weighted sum of the squared expectations of these matrices for \(\int |h|^4\). Define
\[
 D_j=\sum_{k\equiv j\bmod3} e^{-\pi k^2/(\nu s)},\qquad
 E_j=\sum_{l\equiv j\bmod3} e^{-\pi l^2/(\nu t)}.
\]
The weights are \(D_jE_b\). There are strict inequalities \(D_0>D_1=D_2\) and \(E_0>E_1=E_2\); Poisson summation expresses each \(0\) versus \(1\) difference as a sum of positive Gaussian coefficients times \(1-\cos(2\pi n/3)\). Weyl matrices are Hilbert–Schmidt orthogonal with norm squared three. The squared expectations of the eight nonidentity matrices sum to two for a unit vector. Hence the minimum is \(D_0E_0+2D_1E_1\) when the four axis expectations vanish. In the basis \(f_j\) this is equivalent to
\[
 |v_0|=|v_1|=|v_2|=1/\sqrt3,\qquad \sum_{j\bmod3}\bar v_j v_{j+1}=0,\qquad h=\sum_j v_j f_j .
\]
The three equal-modulus products must be a rotated set of cube roots. Their product is \(1/27\), so precisely six projective states occur. They are the eigenlines of the two diagonal magnetic generators, with \(\bar v_jv_{j+1}=\omega^{a+bj}/3\), \(a=0,1,2\), \(b=\pm1\). They are strict angular minima. The modulus equations have rank two in the simplex coordinates and the real and imaginary parts of the triangle sum have rank two in the two phase differences there. Thus they persist as leading directions of local weak bifurcating minima under higher-order terms. On these branches \(t_H^2=\delta/[2(\lambda_H-g^2/4)(D_0E_0+2D_1E_1)]+o(\delta)\).

The published variational reduction identifies the same coefficient for the global energy asymptotic at fixed shape and determinant connection. Its axis weights are exactly \(D_j,E_b\), since \(\nu=3/2\), \(A=s\) and \(t=1/s\). In the basis \(f_j\) the six rays have phase exponents \((0,a,2a+b)\bmod3\), which agree with the published six sequences. The same unit \(L^2\) normalization gives quartic intervals \((1.0304426477,1.0304426479)\) on the square and \((1.0163243701,1.0163243703)\) on the \(1:3\) shape. The respective energies relative to the central branch have leading term \(-\delta^2/[4(\lambda_H-g^2/4)I_{\min}]\). [Published weak quartic and ray classification](https://github.com/the-omega-institute/trureturing-experiments/blob/4f26411ee64dd6cc647955e9f1d18a0c9eabb567/experiments/ch39-omega-research/replay/ch39-weak-quartic-selection.md)

## Closed reference matrices

Use the constant-curvature flavor reference, \(a_m=2\pi(x_1dx_2+m x_1dx_3+3x_3dx_4)\), with the specified flat convention. The \(x_2,x_4\) Fourier lattice can be unfolded with representatives \((0,r)\), \(r=0,1,2\). Here \(E_m\) has deck factors \(e^{2\pi i(x_2+m x_3)}P\) along \(x_1\) and \(e^{6\pi i x_4}Q\) along \(x_3\). The line uses the same factors with \(m\) replaced by \(n\) and the matrices omitted. The \(x_1\) deck shift shifts the first frequency by one, and the \(x_3\) deck shift shifts the second by three. Any matrix element with distinct \(r\) on the two sides vanishes since \(h\) is independent of \(x_4\). For equal residue, unfolding by those deck rules gives an integral on \(\mathbb R^2\). The factors in the integrand obey the same deck rules by the multiplications in the table. For each \(r\) the line probe has one normalized zero mode, and the weak probe has two with a freely chosen constant weak vector in the unfolded Gaussian.

To verify the scalar and spin factors let
\[
 x=x_1,\quad y=x_3-r/3,\quad X=\sqrt{s}\,x,\quad Y=\sqrt{t}\,y,\quad
 a=1/s,\quad b=3/t,\quad L_m=\sqrt{1+m^2/(a+b)^2}.
\]
The unfolded scalar Gaussian and parameters are
\[
 G_m=(4U_m V_m)^{1/4}
  e^{-\pi(U_m X^2+V_m Y^2)+2\pi i W_m X Y},\qquad
 U_m=aL_m,\quad V_m=bL_m,\quad W_m=mb/(a+b).
\]
In fact the scalar squared operator is \(-\partial_X^2+(-i\partial_Y-2\pi mX)^2+(2\pi aX)^2+(2\pi bY)^2\). Substituting the Gaussian cancels its three quadratic monomials and leaves \(2\pi(U_m+V_m)\), the sum of the two positive oscillator frequencies of the reference curvature. The zero mode spin line has direction proportional to \((a+b,m)\) in the self-dual curvature plane acting on positive spinors. Using the rank-one spin projectors gives the squared spin overlap
\[
 S_{mn}^2=\frac12\left(1+\frac{(a+b)^2+mn}{(a+b)^2 L_m L_n}\right)>0.
\]
Weak and line modes have the same chosen spin convention after the antiunitary identification of the singlets. One may choose their constant spin phases so this inner product is \(S_{mn}>0\).

Write \(\epsilon=+1\) for \(d,e\) and \(-1\) for \(u\), so that \(m=n+\epsilon\nu\). Define
\[
 A_0=s(U_m+U_n),\quad B_0=t(V_m+V_n),\quad C_0=W_n-W_m,\quad
 D=A_0+\nu s+C_0^2/B_0,\quad
 R=\frac{s}{\nu}+\frac1{B_0}-\frac{(s-\epsilon C_0/B_0)^2}{D}.
\]
The \(x,y\) integral of a frequency \(k\) from \(h_j\) is a common positive factor times
\[
 e^{2\pi i\epsilon k r/3}e^{-\pi R k^2}.
\]
Integrate \(y\) first to obtain \(B_0^{-1/2}e^{-\pi(C_0 x+\epsilon k)^2/B_0}\), and then complete the \(x\) square. Positivity of \(R\) follows by minimizing the sum of nonnegative quadratics \(A_0 x^2+\nu s(x-k/\nu)^2+(C_0 x+\epsilon k)^2/B_0\) at \(k=1\). Including wavefunction normalization, the common factor is
\[
 K_f=\frac{S_{mn}(4U_m V_m)^{1/4}(4U_n V_n)^{1/4}(2\nu s)^{1/4}}
                {\sqrt{B_0 D}} .
\]
The coordinate change has determinant one.

For \(h=\sum_j H_j h_j\) define
\[
 T_R(z)=\sum_{\ell\in\mathbb Z}(-1)^\ell e^{-\pi R(z+3\ell)^2},\qquad
 F=T_R(1/4),\quad G=T_R(3/4),\quad I=T_R(5/4)
\]
and the \(2\times3\) matrix
\[
 B_{f,r}=e^{i\pi r/6}
 \begin{pmatrix}1&0\\0&(-1)^r\end{pmatrix}
 \begin{pmatrix}F&-iG&I\\-iI&G&-iF\end{pmatrix}
 \operatorname{diag}(1,\omega^{2r},\omega^{4r}).
\]
Grouping the Higgs theta sum into even and odd \(\ell\) gives exactly this matrix. The odd frequencies carry \(i(-1)^r\); their theta argument is shifted by \(3/2\). The identities \(T_R(-z)=T_R(z)\) and \(T_R(z+3)=-T_R(z)\) give the signs displayed. For the up channel the weak vector is \(J_W(B_{u,r}H)\) since the integrals for \(\epsilon=-1\) are conjugates of the corresponding phases and theta coefficients. For \(d,e\) it is \(B_{f,r}H\). The \(r\)th column in the \(r\)th weak two-space is \(t_H y_f K_f\) times that vector. Color or basis changes give equivalent masses.

### Ranks and singular values on the reference

Poisson summation followed by the Jacobi product for \(\theta_2(\pi z/3,e^{-\pi/(9R)})\) gives \(F>G>I>0\). In fact each positive \(z\)-dependent factor of that product, including \(\cos(\pi z/3)\), decreases on \(0<z<3/2\). Thus each \(B_{f,r}\) has rank two. In the rephased coordinates \(v_j=H_j/(1,-i,-1)_j\) its null line is the inverse diagonal rotation of \((1,(F-I)/G,1)\). All its coordinates are nonzero, and the three rotations give three distinct lines. Every nonzero Higgs direction gives rank three except on those three projective lines, where one mass vanishes and the rank is two. A single \(Y_H\) character gives three equal positive masses.

For arbitrary \(H\), define
\[
 L=(F^2+I^2)(|H_0|^2+|H_2|^2)+2G^2|H_1|^2,\qquad
 N=-iG(F-I)(\bar H_0H_1+\bar H_1H_2)+2FI\bar H_2H_0 .
\]
The squared normalized masses are \(L+2\operatorname{Re}(\omega^{2r}N)\). Triple degeneracy is equivalent to \(N=0\). With \(N\ne0\), there is a repeated pair exactly when \(\arg N\in(\pi/3)\mathbb Z\). All three are positive and distinct, for example, when \(H\) is proportional to \((1,0,i)\). This follows from \(N\) purely imaginary and nonzero and the rank calculation.

For the six leading weak quartic minima, \(N=[G(F-I)-2FI]\bar v_2v_0\). The replay encloses the bracket in \((0.19351,0.19715)\) for the square and in \((0.16914,0.16919)\) for the \(1:3\) shape, across the three channels. Therefore every channel has one larger mass and a positive doublet, with largest to doublet ratio in \((1.10,1.15)\). These states avoid all rank-drop lines. At \(s=1/\sqrt3\), \(a=b=\sqrt3\). Put \(w=L_m+L_n\). Then \(A_0=w,\ B_0=3w,\ C_0=-\epsilon\,3/4\) and \(D=3w(s+1/(4w))^2\), so the last two terms in \(R\) cancel. This gives \(R=2/(3\sqrt3)\) in all three channels, making their ratios identical. In that shape the two projected quark columns in each \(r\) are orthogonal because the \(B\) matrices agree. On the square the replay shows \(\|B_{u,r}-B_{d,r}\|_{\rm F}<1/50\) and \(\|B_{d,r}H\|>1/2\) for the unit minimizing directions. The determinant of the two weak columns is, up to phase and scalars, \(-(B_{u,r}H)^\dagger(B_{d,r}H)\), which cannot vanish by these bounds and Cauchy–Schwarz. The joined quark matrix at those directions thus has rank six per color on either reference shape for nonzero \(y_u,y_d\). The direct-frequency replay independently bounds each normalized determinant in modulus by \(>0.24\). For nonzero \(y_e\) the lepton map has rank three, leaving three left combinations unpaired in this field list at leading order.

## The actual theta flavor vortex

Use \(g_\theta=(1,1,1,2)\), a three-dimensional eigenspace of its order-nine magnetic translation, and the norm density and flavor connection from the fixed theta source. The subscript distinguishes this translation from the weak coupling \(g\). The \(C>0\) vortex changes the flavor connection by a multiple of \(d^c u\) but leaves the weak scalar calculation unchanged in the direct sum. By the density Fourier calculation, all harmonics belong to \(k\bmod(3,3,9,9)\in\langle g_\theta\rangle\). Each basis vector of the modulus lattice has a nonzero coefficient, since its magnetic matrix is a scalar and the projection has trace three. The coefficient at \(g_\theta\) is nonzero since \(W(g_\theta)\) acts by its eigenvalue on the chosen three-space. Hence the density translation group consists exactly of the annihilator of the modulus lattice and of \(g_\theta\). Translations of this group preserve \(u\) by uniqueness of the scalar vortex equation. Conversely if a translation preserves the actual flavor curvature, the difference of translated \(u\) and \(u\) has \(dd^c=0\) and hence is constant on the compact complex torus. Its mean is zero, so the equation forces density invariance. Thus a translation symmetry of the connections still needs to lift to their reference bundles.

For each channel the maximal translation group of the reference triple \(E_n,E_m,H\) is generated by \(X=T_{e_4/3}\) and a lift of \((0,b_2,1/3,0)\), with \(b_2=1/3\) for \(u,d\), \(b_2=0\) for \(e\). For the line \(E_n\), the condition is \((z+n e_{13})\tau\) integral. In thirds this requires \(\tau=(0,b,c,d)/3\) and \(b+nc=0\bmod3\). The conditions for the Higgs and left probe follow from the explicit lifts and the tensor identity. In the displayed gauge the second generator acts as \(Y=e^{-2\pi i x_4}T_{(0,b_2,1/3,0)}\) on the right and includes \(Q\) on the left. It acts as \(Y_H\) on the Higgs. On each fermion these generators have order three and \(XY=\omega^{-1}YX\). On the reference kernels the right is irreducible of dimension three and the left consists of two copies of that irrep, by unitarity, the commutator, and the kernel counts. The central phase cancels in the vertex. In particular Schur's lemma gives equal norms for a single \(Y_H\) character **on the reference**.

Intersecting with the density symmetry imposes \(b+c+2d=0\bmod3\). The residual groups are cyclic, with generators
\[
 \tau_{u,d}=(0,1,1,2)/3,\qquad \tau_e=(0,0,1,1)/3 .
\]
Their intersection is trivial on base translations. The compatible lifts are \(e^{-2\pi i x_4}T_\tau\) on the line and \(e^{-2\pi i x_4}Q T_\tau\) on the left. On the Higgs the generator remains \(Y_H\). The right character multiplicities are \(1,1,1\) and the left \(2,2,2\) on the full vortex interval. At \(C=0\) this follows by the reference Weyl commutator. For \(C>0\) the gap and continuity of the Dirac spectral projections preserve the multiplicities.

Let \(\psi_{n,k}\) be a normalized actual right mode of residual character \(\omega^k\), and \(\psi_{m,\ell,a}\) the two left modes of character \(\omega^\ell\). The leading local coefficients above can be written in finite form using
\[
 C_{f,j,k,a}
 =\left\langle\psi_{m,k+\epsilon(1-j),a},\,
       \Gamma_f(h_j)\psi_{n,k}\right\rangle_{L^2}.
\]
The only allowed entries of \(M_f\) are the corresponding \(t_H y_f C_{f,j,k,a}\) times \(H_j\) for \(d,e\) or \(\bar H_j\) for \(u\). Indeed covariance multiplies the right character by \(\omega^{\epsilon(1-j)}\). For pure \(h_j\) the three columns land in distinct left spaces, so the masses are the three two-vector norms times \(|t_H y_f H_j|\). The cyclic group allows these three norms independently and supplies no equality or nonvanishing condition. For mixed \(h\) the displayed entries give the \(6\times3\) matrix. Its \(3\times3\) Hermitian Gram matrix determines rank and degeneracy. The two noncommuting reference translations cannot both be used after the flavor connection changes. In particular the reference doublet at the six quartic minima is not a consequence of the residual unitary group.

Full rank near the flavor Bradlow endpoint does follow. To see continuity through \(C=0\), set \(u=\frac12\log C+w\) and normalize by \(\int e^2 h_{\rm den}e^{2w}=1\), where \(h_{\rm den}\) is the reference flavor density. Separate the mean-zero part of \(w\) from the constant determined by the normalization. The derivative of the normalized mean-zero vortex equation at \(C=0\) is the invertible mean-zero Laplacian. At \(C>0\) the derivative in the original variable is \(-\Delta+2e^2 h_{\rm den}e^{2u}\), positive and elliptic. The analytic implicit function theorem gives analytic connection dependence through \(C=0\) and across the open interval. Gap-separated kernel projections are analytic by the Dirac resolvent. For small \(C>0\), positivity of the second singular value uniformly over unit Higgs directions follows by compactness from the rank at the reference. The full ranks of each selected six-state direction and of the joined quark matrix persist for small \(C>0\). The two distinct reference squared-mass groups stay separated there. Whether the lower group remains a pair is a separate overlap calculation. With the reference flat and spin conventions above, and for fixed shape, flavor eigenspace, one of the six leading weak directions and nonzero Yukawa coefficients, rank failures of the individual or joined full-rank matrices can occur only at a discrete set of positive \(C\), if any. The Gram determinants are real-analytic across the interval and nonzero near its endpoint. A generic unstable direction likewise gives full and simple individual spectra for any fixed \(C\) outside a discrete set: the determinant times the discriminant of the Gram matrix as a real polynomial in the Higgs coefficients is nonzero at \(C=0\) on the explicit two-component example, and its evaluation on that example continues analytically.

The first variation gives a direct test of the doublet near the flavor endpoint. With the notation of the normalized vortex equation, \(w_1=\partial_Cw|_0\) obeys \(-\Delta w_1=1-h_{\rm den}/3\), with the constant fixed by the normalization. The connection derivative of the unit flavor line is \(-d^c w_1/3\). For \(p=m,n\), let \(D_p^+\) be the reference positive-chirality Dirac operator and let \(\dot D_p^+\) be its variation from that one-form in the stated convention. In a basis with zero first-order rotation inside the kernel,
\[
 \dot\psi_p=-(D_p^+)^\dagger\bigl[D_p^+(D_p^+)^\dagger\bigr]^{-1}\dot D_p^+\psi_p.
\]
The inverse exists by the opposite-chirality gap. Differentiate each overlap by replacing first the left and then the right zero mode with this derivative. If \(M_0\) is the reference coefficient and \(\dot M\) that variation with the same normalization, the splitting at order \(C\) is the difference between the eigenvalues of the restriction of \(\dot M^\dagger M_0+M_0^\dagger\dot M\) to the repeated eigenspace of \(M_0^\dagger M_0\). This specifies the missing readout in terms of the fixed density Fourier coefficients and the two reference resolvents. Neither the reference interval certificate nor the residual characters evaluate that restriction.

## Scope and replay

This is a calculation in a fixed smooth continuum sector of Chapter 39. It derives the weak magnetic bifurcation amplitude for part of question 1 and the leading charged matrices for part of question 3. On the positive flavor-vortex interval it gives an exact overlap formula and the rank conclusions above. Computing those overlaps at a specified \(C>0\) would determine the mass ratios there and whether the reference doublet splits. At \(\lambda_H=g^2/4\) the weak angular selection requires higher-order terms. The absolute Higgs and Yukawa coefficients and units, the charged-current projection and the neutrino operator require microscopic matching. The baryon and gravitational questions retain their prior status. The common-action count remains \(0/4\).

Run `python3 -B ch39-weak-higgs-six-ray-yukawa.py` in the replay directory with python-flint 0.9.0. The output matches [the interval certificate](ch39-weak-higgs-six-ray-yukawa.json). The program replays the pinned quartic certificate, checks the residue groups and characters, and evaluates the reference columns in two ways using the grouped theta sums and the individual Higgs Fourier frequencies. It checks all six rays, both shapes and all three charged channels, including the joined quark determinants. The analytic rank and overlap statements at positive condensation use the written derivation.

- [Central weak action and five kernel counts](https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md)
- [Split-branch Weyl pairing and mass degeneracy](https://github.com/the-omega-institute/trureturing-experiments/blob/506bb234ef97b38d7e58aefc3809ac65da8b72d5/experiments/ch39-omega-research/replay/ch39-matched-neutral-yukawa.md)
- [Theta flavor data, Fourier support and gaps](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md)
