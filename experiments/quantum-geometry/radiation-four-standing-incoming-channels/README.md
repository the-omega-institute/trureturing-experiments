# Excited incoming channels at both four-standing critical rays

The critical weak endpoint for the actual four-standing radiation Hamiltonian has independent incoming channels at both mixed null rays. Each carries all fixed longitudinal oscillator levels and all three-oscillator transverse levels. This includes repeated transverse energies. The construction gives an isometric embedding of the two oscillator Hilbert spaces into the kernel of the endpoint, and fixes the effective finite matrix that splits a resonant transverse energy. Completeness of this embedding remains open.

## The two fixed ray charts

Use the two certified mixed rays at the first critical reading \(c\). In each fixed real symplectic chart orient the longitudinal coordinate \(x\) so that the critical \(x^3\) coefficient \(C\) is positive. Write \(h=c-t\), \(\epsilon=h^{1/4}\), and \(K=3C/(4\kappa)>0\), where \(\kappa\) is the opening derivative of the quartic. The moving center \(x=K/h\), width \(h^{-1/4}\) and constant momentum boost are those of the incoming loss proof. Its co-moving Weyl generator is
\[
 \widetilde H_t
  =\epsilon^{-12}F(K)
   +\epsilon^{-8}L+\epsilon^{-6}A+\epsilon^{-5}M\otimes X
   +\epsilon^{-4}(P\otimes 1+d_0\,1\otimes D)+R_\epsilon .      \tag{1}
\]
Tensor factors are listed transverse first. The transverse \(L\) is a negative positive-frequency oscillator up to a real additive constant and a fixed affine metaplectic conjugation. The other transverse operators \(M,P\) are self-adjoint Weyl polynomials of degrees at most two and three. The longitudinal row is \(A=-\alpha D_X^2-\beta X^2\) with \(\alpha=aK^2>0\), \(\beta=3CK/2>0\), and \(D=(XD_X+D_XX)/2\). The scalar \(d_0\) is real. For each fixed finite product span of the corresponding Hermite states, \(R_\epsilon\) maps that span to the Hilbert space with bound \(C\epsilon^{-3}\). These coefficients are those of the full physical expression, including the cubic, the Weyl ordering corrections, and the time derivative of the moving coordinates.

## Effective matrix at a repeated transverse energy

Let \(\lambda\) be any eigenvalue of \(L\), \(E_\lambda=\ker(L-\lambda)\), and let \(\mathsf P_\lambda\) be its orthogonal projection. This space is finite dimensional by strict positivity of all oscillator frequencies. Use the finite Hermitian matrices
\[
 M_\lambda=\mathsf P_\lambda M\mathsf P_\lambda|_{E_\lambda},
 \qquad P_\lambda=\mathsf P_\lambda P\mathsf P_\lambda|_{E_\lambda},
 \qquad S_\lambda=P_\lambda+\frac1{4\beta} M_\lambda^2 .        \tag{2}
\]
The matrices \(M_\lambda,P_\lambda\) can fail to commute. The same \(S_\lambda\) works for every longitudinal oscillator level.

Indeed let \(\chi\) be any normalized real eigenvector of \(A\) with eigenvalue \(\mu\), \(Q_\chi=1-|\chi\rangle\langle\chi|\), and define
\[
             Y_\chi=-(A-\mu)^{-1}Q_\chi X\chi .
\]
Parity gives \(X\chi\perp\chi\), and \(\langle\chi,D\chi\rangle=0\) by integration by parts on its real Schwartz profile. The exact commutator \([A,D_X]=-2i\beta X\) gives \(Y_\chi=(2i\beta)^{-1}D_X\chi\). Also \(\langle\chi,XD_X\chi\rangle=i/2\), so \(\langle\chi,XY_\chi\rangle=(4\beta)^{-1}\). This identity is independent of \(\mu\) and explains the coefficient in (2).

Choose a normalized eigenvector \(\phi\in E_\lambda\) of \(S_\lambda\) with eigenvalue \(\delta_\lambda\), taking orthonormal bases inside repeated eigenspaces. Define \(v_0=\phi\otimes\chi\) and
\[
 \begin{split}
 v_1={}&M_\lambda\phi\otimes Y_\chi,\\
 v_3={}&-(L-\lambda)^{-1}(1-\mathsf P_\lambda)M\phi
                                                     \otimes X\chi .
 \end{split}
\]
Here \(v_1\) lies in \(E_\lambda\otimes Q_\chi H_\parallel\). Set
\[
 \mathcal W=(M\otimes X)v_1+
                    (P\otimes1+d_0\,1\otimes D-\delta_\lambda\,1)v_0,
\]
and define
\[
 v_2=-\big(1\otimes(A-\mu)^{-1}\big)
                          (\mathsf P_\lambda\otimes Q_\chi)\mathcal W,
 \qquad
 v_4=-\big((L-\lambda)^{-1}\otimes1\big)
                          ((1-\mathsf P_\lambda)\otimes1)\mathcal W .
\]
Each inverse acts on the displayed orthogonal complement. Every vector has finite product Hermite support. This follows from the polynomial degrees of \(M,P\) and the fixed eigenbasis for \(L\), including its complete finite resonant blocks. The longitudinal \(A,X,D\) are banded in the oscillator basis. The diagonal part of \(\mathcal W\) in \(E_\lambda\otimes\mathrm{span}(\chi)\) is zero by (2). Indeed its transverse readout there is
\[
 \left(\langle\chi,XY_\chi\rangle M_\lambda^2
             +P_\lambda +d_0\langle\chi,D\chi\rangle-\delta_\lambda\right)\phi=0 .
\]

Set
\[
 f_t=v_0+\epsilon v_1+\epsilon^2v_2+\epsilon^3v_3+\epsilon^4v_4,\qquad
 E(t)=\epsilon^{-12}F(K)+\epsilon^{-8}\lambda
                       +\epsilon^{-6}\mu+\epsilon^{-4}\delta_\lambda .
\]
The term of order \(\epsilon^{-5}\) in \((\widetilde H_t-E(t))f_t\) is
\[
 ((L-\lambda)\otimes1)v_3+(1\otimes(A-\mu))v_1+(M\otimes X)v_0=0.
\]
The first sum preserves the intended projections. The order \(\epsilon^{-4}\) term is
\(((L-\lambda)\otimes1)v_4+(1\otimes(A-\mu))v_2+\mathcal W=0\).
All remaining powers are at least \(-3\) in \(\epsilon\), as are the time derivatives of the \(\epsilon^j v_j\). Thus the physical wavepacket \(v(t)\) obtained by the moving unitary and the scalar phase of \(E(t)\) obeys
\[
            \|(H(t)-i\partial_t)v(t)\|\le C h^{-3/4}.
\]
The constant may depend on the chosen fixed oscillator modes. Neither the construction nor the norm bound sums these constants over all modes.

## Orthogonality and the two channel embeddings

Fix a strict initial time \(t_0<c\). On every compact strict interval the actual regular negative-elliptic family acts unitarily on its common oscillator graph. The preceding residual is integrable as \(t\uparrow c\), so the strong limit of \(U(t_0,t)v(t)\) exists and is a fixed initial state. Its unitary trajectory at time \(t<c\) differs from \(v(t)\) by \(O(h^{1/4})\), by variation of constants. It tends weakly to zero because the physical packet center moves as \(h^{-1}\) and its longitudinal width is \(h^{-1/4}\). On one ray, the limiting states have the scalar products of their leading product Hermite bases, since the four corrections tend to zero in norm and all moving coordinate maps and scalar phases are unitary.

For the two distinct oriented rays write \(r_1,r_2\) for their physical position vectors in fixed quadratures, including their fixed chart normalization. The leading full phase centers are \(K_1r_1/h\) and \(K_2r_2/h\). Fix a real linear function on phase space whose two center values differ and let \(B\) be its self-adjoint linear Weyl quantization. Such a function exists because the two vectors are not proportional. Conjugating \(B\) by the fixed symplectic map and moving unitary of ray \(j\) gives a leading scalar \(b_j/h\) with \(b_1\ne b_2\) and fluctuation on the constructed packets of norm \(O(h^{-1/4})\). Indeed the longitudinal position, momentum, and transverse fluctuation factors have widths \(h^{-1/4},h^{1/4},1\), respectively, and all their norms on each fixed product span are finite. Constant boost factors have size \(O(1)\). Hence the spectral projection of \(B\) onto the complement of
\[
 I_{j,h}=\{u: |u-b_j/h|\le |b_1-b_2|/(4h)\}
\]
has norm \(O(h^{3/4})\) on the packet for ray \(j\), by the spectral theorem. The intervals are disjoint, so the overlap of the two packets tends to zero regardless of their scalar phases. Unitarity transfers their asymptotic orthogonality to their initial Cook states.

Consequently finite superpositions of the two complete product oscillator bases embed isometrically into the physical initial Hilbert space. Extend by Hilbert completion to an isometry
\[
 \bigoplus_{j=1}^2\bigl(H_{\perp,j}\otimes H_{\parallel,j}\bigr)
                   \ \longrightarrow\ \ker T^* ,
 \qquad T=\operatorname{s\!-\!lim}_{t\uparrow c}U(t_0,t).
\]
Here \(T\) exists by the fixed Hermite input estimate in the incoming loss theorem, and \(T^*\) is the endpoint weak operator limit. Its kernel is closed. This proves the extension without needing uniform error constants in the individual Cook estimates. The two summands encode mutually orthogonal families of exact escape states even in the presence of transverse resonances.

## Replay

The companion verifier checks the longitudinal gap identity in several exact oscillator levels, reconstructs a noncommuting resonant effective matrix, and verifies the vanishing coefficient rows for both resonant eigenvectors. It also checks disjoint spectral windows on a rational phase-space separation fixture. The relation to the actual polynomial uses (1), whose pinned physical coefficient replay is the incoming-loss experiment. [Moving-well expansion for the actual polynomial](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md)
