# The charged weak line and its Yang–Mills spectrum on the seven-weight vortex

On the specified unit-volume product torus, the matched weak connection gives the charged root line $L_+=A^3$. For ordinary local trace Yang–Mills its external four-dimensional vectors have a magnetic mass gap. At trivial root holonomies on the two curvature-null cycles, the same Yang–Mills background has a physical negative mode in its internal connection components. This is a conditional continuum calculation with a written derivation and exact arithmetic replay.

## The charged line

Let $e_{ij}=[dx_i\wedge dx_j]$ on $T^4=(\mathbb R/\mathbb Z)^4$. Take $c_1(A)=e_{13}$, $c_1(B)=e_{12}+3e_{34}$, color $V=A^{-1}\otimes\mathbb C^3$ and weak weights $W_+=AR$, $W_-=A^2R^{-1}$. Use $D=d-ia$, so $D^2=-iF$. The raising and lowering lines are
$$
L_+=\operatorname{Hom}(W_-,W_+)=A^{-1}R^2,\qquad L_-=L_+^\vee.
$$
The quark weights per color are $BR$ and $BAR^{-1}$. The lepton weak covector weights ordered by the same root are $BW_-^\vee$ and $BW_+^\vee$. Both ratios give the same $L_+$, and $2F_R-F_A$ is its curvature. The full flavor connection on $B$, including its vortex correction and any flat part, cancels in these ratios. The bosonic root line has no spin-structure twist. [Bundle and neutral Higgs conventions][bundles] · [Flavor-vortex holonomy][zeta]

For $R=A^2$ with matched connections $a_R=2a_A$, $W_-$ is trivial with its trivial connection, whereas $W_+=L_+=A^3$. With $F_A=2\pi\,dx_1\wedge dx_3$, $F_+=6\pi\,dx_1\wedge dx_3$. More generally, for any connection on this charged line a nonzero parallel section would have constant positive norm and trivialize $L_+$. Here $c_1(L_+)=3e_{13}$. The same Chern class obstructs an everywhere nonvanishing scalar identification between the two quark weight lines. In comparison, trivial $A,R$ with their trivial connections and the same $B$ preserve all seven Dirac **indices** and give a parallel weak raising root. Each index is $\int (q c_1(B)+k c_1(A))^2/2=3$, $q=\pm1$, in the original witness as well. Thus the integer indices alone leave the charged line undetermined. [Seven periods and index hypotheses][bundles]

## Scalar spectrum of the internal line

Use the metric $g_{\mathrm{int}}=\operatorname{diag}(s,s,t,t)$, $s,t>0$, $st=1$. The square shape is $s=t=1$, and the vortex energy at fixed volume in the source selects $s=1/\sqrt3,\ t=\sqrt3$. Write $b=F_{+,\hat1\hat3}=6\pi/\sqrt{st}=6\pi$, where hats denote orthonormal directions. Choose $a_+=2\pi(3x_1\,dx_3+\sum_j\alpha_j dx_j)$, with flat angles $\alpha_j$ in turns relative to the displayed magnetic connection. The cycles $2,4$ have full root holonomies $e^{2\pi i\alpha_2}, e^{2\pi i\alpha_4}$, with $\alpha_j=3\alpha_{A,j}\pmod1$ for matched connections. The only nontrivial deck multiplier for a section is $e^{2\pi i3x_3}$ under $x_1\mapsto x_1+1$. [Energy and unit-volume metric][shape]

Fourier transform in $x_2,x_3,x_4$. For $x_3$-mode $m$, the deck rule reads $f_m(x_1+1)=f_{m-3}(x_1)$. Within each of the three residue classes $m=r+3k$, unfold $f_m(x_1)=h_r(x_1-k)$. The unit intervals for $y=x_1-k$ tile $\mathbb R$, giving one $L^2(\mathbb R)$ per residue. Its magnetic operator is
$$
s^{-1}(-i\partial_y-2\pi\alpha_1)^2
+t^{-1}(2\pi)^2(r-3y-\alpha_3)^2 .
$$
A phase removes $\alpha_1$, translation removes the center $(r-\alpha_3)/3$, and dilation gives $b(-\partial_Y^2+Y^2)$. The Hermite basis exhausts each copy. Therefore for $\ell\ge0$ and $n=(n_2,n_4)\in\mathbb Z^2$ the spectrum of $H_0=D^\dagger D$ is
$$
q(n)=4\pi^2\!\left(\frac{(n_2-\alpha_2)^2}{s}+\frac{(n_4-\alpha_4)^2}{t}\right),\qquad
E_{\ell,n}=b(2\ell+1)+q(n).
$$
Each label has complex multiplicity three per charged line, with multiplicities added at coincidences. The reverse root has the conjugate spectrum, with $n$ reversed when the angles are negated. For $q_{\min}=\min_n q(n)$, the sharp scalar bottom is $b+q_{\min}$. To evaluate $q_{\min}$, replace each difference $|n_j-\alpha_j|$ by $\operatorname{dist}(\alpha_j,\mathbb Z)$. The magnetic-plane angles affect the eigenfunctions but leave the spectrum invariant.

## Local Yang–Mills operator and physical polarizations

Take an unwarped product with four flat external dimensions and an ordinary local gauge action $\tfrac14\int\sum_{M,N}\operatorname{tr}(F_{MN}F_{MN})$ in Euclidean signature for the quadratic calculation. Here $F_{MN}=\partial_M a_N-\partial_N a_M-i[a_M,a_N]$ in an orthonormal frame, and the weak background has constant diagonal curvature and solves its source-free Yang–Mills equation. Let $w_M$ be the upper off-diagonal entry of a Hermitian variation, with the lower entry fixed by conjugacy. The linearized curvature has entry $D_M w_N-D_N w_M$. Adding the background Feynman gauge term gives the quadratic expression
$$
\frac12\sum_{M,N}\|D_M w_N-D_N w_M\|^2+\left\|\sum_M D_M w_M\right\|^2.
$$
Integration by parts combines its cross terms into $\sum_{M,N}\langle w_M,iF_{+,MN}w_N\rangle$ by $[D_M,D_N]=-iF_{+,MN}$. The contraction of the background curvature with $-i[a_M,a_N]$ from the second-order curvature adds the same term. After separating the external kinetic operator, the resulting operator is $H_0 I+2iF_+$, with the matrix acting on connection indices. The coefficient of $iF_+$ is the gyromagnetic factor $g=2$ for this Yang–Mills field. [Local Yang–Mills and ghost calculation in a different magnetic witness][yangmills] · [Nielsen–Olesen instability][nielsen]

All four external components have internal operator $H_0$ in this gauge, as does the Faddeev–Popov operator. The external transverse vectors thus have smallest squared mass $b+q_{\min}$ before Higgs effects. In the internal connection block the shifts from $H_0$ are $0$ on $\vartheta^2,\vartheta^4$, $-2b$ on $\vartheta^1+i\vartheta^3$, and $+2b$ on $\vartheta^1-i\vartheta^3$. In particular, the lowest internal branch is an external scalar. Here $\vartheta^j$ denotes the orthonormal internal coframe.

In pure Yang–Mills the physical counting at a fixed Fourier label follows from $H_{\mathrm{int}}D=DH_0$. This identity follows by commuting $H_0$ past $D$ using the constant curvature. Its adjoint implies $D^\dagger H_{\mathrm{int}}=H_0D^\dagger$. For every eigenspace of $H_0$ at $E_{\ell,n}>0$, $D^\dagger D=H_0$ implies that $D^\dagger$ from the internal vector eigenspace onto that scalar eigenspace is surjective. Its orthogonal complement to $\operatorname{im}D$ gives the physical internal scalars. The gradient component combines with the external gauge field in the massive vector description. The table counts external massive spin-one fields and internal scalar fields per magnetic residue, with three polarizations per external massive spin-one field.

| Squared mass at fixed $n$ | External massive vectors | Internal scalars |
| --- | ---: | ---: |
| $q(n)-b$ | 0 | 1 |
| $E_{0,n}$ | 1 | 2 |
| $E_{\ell,n},\ \ell\ge1$ | 1 | 3 |

At $E_{0,n}$ the internal gauge-fixed count is three, coming from two unshifted branches and the negative-shift branch at oscillator level one. At $E_{\ell,n}$ for $\ell\ge1$, the positive-shift branch at level $\ell-1$ adds one. The divergence removes one internal mode at each of these levels. The unmatched $q(n)-b$ branch is $f(\vartheta^1+i\vartheta^3)$ with $f$ a magnetic ground state. The lowering equation $(D_{\hat1}+iD_{\hat3})f=0$ makes it divergence-free. It is orthogonal to all gradients, and the strict gap of $H_0$ excludes a nonzero divergence-free pure gauge fluctuation. Count $L_+$ and its conjugate together as one complex charged field per profile. If squared masses at different $n$ coincide, the corresponding Fourier spaces remain orthogonal.

The reference Yang–Mills charged block thus has a negative mode exactly when $q_{\min}<b$, a zero mode at equality, and a strictly positive bottom when $q_{\min}>b$. At the standard trivial root null holonomies, the external and physical internal minima are $+6\pi$ and $-6\pi$, respectively. The negative branch contributes three complex modes per $n$ with $q(n)<b$. At $(\alpha_2,\alpha_4)=(1/2,1/2)$, $q_{\min}=\pi^2(s^{-1}+t^{-1})\ge2\pi^2>6\pi$. Both shapes therefore admit an open set of stabilizing angles for this block. A constant nonnegative Higgs mass term $\mu_W^2 I$, when it acts as a uniform shift on the divergence-free block, gives the threshold $q_{\min}+\mu_W^2<b$. This use of the Higgs term concerns that block. A coupled Hessian with additional charged fields or Wilson-weighted kinetic terms requires its own calculation. [Example of an additional Wilson Hessian][yangmills]

## Consequences for the four questions

On the square vortex with $0<e^2\tau-24\pi\le1/10240$, the fixed seven-weight calculation supplies three positive-chirality modes per weight and color and excludes opposite-chirality modes. For the explicitly constructed theta triplet a separate source extends those chiral multiplicities across the entire existence interval on both shapes. On any of these backgrounds, in orthonormal up and down bases, a charged external vector profile $w\in\Gamma(L_+)$ gives
$$
(K_w)_{ij}=\int u_i^\dagger w\,d_j\,dV=(P_u M_w|_{\ker D_d^+})_{ij}.
$$
Here $P_u$ is the orthogonal projection onto the up kernel. Under basis changes $K_w\mapsto U_u^\dagger K_w U_d$. A single selected external vector with a nonzero universal CKM-form current would require $K_w^\dagger K_w=c^2 I_3$, $c>0$, in the kinetic-normalized bases. Degenerate vector profiles require a reduction that accounts for all profiles that couple. Equal kernel dimensions alone leave the projected singular values undetermined, and the charged line supplies no parallel raising mode to identify the kernels. [Square probe calculation][kernels] · [Both shapes for the theta triplet][theta]

1. **Q1, gauge thresholds and Higgs calibration.** The local vector spectrum and stability criterion constrain a possible continuum threshold calculation. The same microscopic action still has to select the scale and holonomies, match the lattice to the continuum, give the full threshold and gravitational gauge-running terms, and derive the Higgs parameters.
2. **Q2, lattice chirality and three families.** The spectrum constrains whether the proposed smooth, charged weak sector can coexist with the continuum chiral witness at a stable background. The nonperturbative lattice chiral operator and unique three-family selection still need proofs.
3. **Q3, flavor, neutrinos and baryon number.** The calculation identifies the current’s line and projection. The microscopic action still has to select and normalize the charged vector profiles, compute their overlaps and the Yukawa and neutrino operators, and establish the quantum $\Delta B$ criterion or rate.
4. **Q4, gravity.** The calculation fixes a product geometry for the weak spectral problem. Lorentzian massless spin-two propagation, $G_N$ and the signed cosmological scale still need derivations from the same microscopic action.

The proof covers any flat angles of $A$ in the reference family. A phase obtained from actual zeta zeros for $B$ cancels from the root connection and can still affect the fermion wavefunctions in $K_w$. Assigning actual-zero phases directly to $A$, or selecting them from the nineteen-point shell, would require a map from that microscopic action. [Flavor-vortex phase construction][zeta] · [Original four questions][questions]

## Replay

Run `python3 -B ch39-vortex-charged-weak-vector.py` and compare its stdout to [the exact JSON certificate](ch39-vortex-charged-weak-vector.json). The replay uses the Python standard library. It checks tensor exponents, Chern periods, residues in the unfolding, Hermite polynomial identities at finite levels, the two circular shifts, polarization counts and the two holonomy examples. The written argument supplies the infinite-dimensional spectral decomposition and the divergence-free proof.

[bundles]: https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md
[shape]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[kernels]: https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md
[yangmills]: https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-rank-five-dynamical-wilson-boson.md#局域磁矢量和鬼场
[theta]: https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md
[zeta]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[nielsen]: https://doi.org/10.1016/0550-3213(78)90377-2
