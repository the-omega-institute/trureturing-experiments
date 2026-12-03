# Absolute weak matching excludes every common monic cubic in a local clock box

On the grounded nineteen-site Behrend shell, use the fixed six-dimensional \(R=\omega\) character, the signed transport and the split physical Dirac charges \((-4,1,6)\). Fix the published equal-high-coupling three-copy cubic benchmark with its scalar and vector thresholds and the coupled light SM flow. For each reference response phase in \([0,1]\), the two gauge differences have a full-rank solution in the clock box below. At every full-rank solution of those differences in the box, the absolute weak equation and the perturbative cap \(m\le\sqrt{4\pi}\,v\) are incompatible for **every** common real monic cubic. Here \(v\) is the locking scale. The evidence is a written algebraic proof and directed interval checks at 256-bit precision. [Matrix convention][matrix] · [Fixed benchmark][benchmark] · [Coupled light flow][flow] · [Certificate](certificate.json)

\[
 c=(0.3829148918222601554463827330,\;-0.3414544857978294058408432059),\qquad
 X=c+[-1.001\times10^{-9},1.001\times10^{-9}]^2 .
\]

## Fermion mass products and absolute normalization

Use the destination-row convention and the \(R=\omega\) character of the matrix source. Write \(A_q=H_q-15I\), \(B_q=TA_qT^{-1}\) with the fixed antiunitary involution \(T\), and \(D_{j,q}=A_q^j-B_q^j\). The constant term drops out of \(p(H_q)-p(TH_qT^{-1})\), and shifting the argument gives \(D_{3,q}+uD_{2,q}+wD_{1,q}\) with \((u,w)\) free in \(\mathbb R^2\). The difference is Hermitian and \(T\)-odd. Use its three positive eigenvalues \(\lambda_{q,j}\) wherever it is invertible, with physical masses \(m_{q,j}=M\lambda_{q,j}\) for a common \(M>0\). [Torus matrix and antiunitary][matrix] · [Split mass prescription][identity]

The clock edges meet one common orbit. If \(e\) is its coordinate vector, set \(U=[e,(A_q-B_q)e]\), \(S=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), and \(C_A=[U,A_qU,A_q^2U]\). Then \(A_q-B_q=USU^\dagger\). Telescoping the differences gives \(D_{p,q}=C_A L C_B^\dagger\), with \(C_B=[U,B_qU,B_q^2U]\) and
\[
 L=\begin{pmatrix}wS&uS&S\\uS&S&0\\S&0&0\end{pmatrix}.
\]
Reversing the three blocks of two columns gives \(\det L=-1\). Changing from \(C_A\) to \(C_B\) uses a unit block triangular matrix since \(A_q-B_q\) has image in \(\operatorname{im}U\). Thus \(\det D_{p,q}=-|\det C_A|^2\). The fixed shell phase makes \(F_q=(\sqrt3-i)\det C_A/2\) real. The paired eigenvalues have product \(\prod_j\lambda_{q,j}=|F_q|=:P_q\). The shift by 15 preserves \(\det C_A\) by the same triangular column argument. [Determinant factorization and its gauge consequence][identity] · [Reality, phase and shift][matrix]

Work in units of \(2\pi\alpha^{-1}=8\pi^2/g^2\) and match all nine Dirac multiplets at \(v\). The integrated fermion contribution on the low side is
\[
 F^{\mathrm{ferm}}_i=\frac43\sum_q I_{q,i}\sum_{j=1}^3\log\frac{v}{m_{q,j}},
 \qquad (I_{-4},I_1,I_6)=
 \left((4/5,0,1/2),(1/10,3/2,1),(3/5,0,0)\right).
\]
The positive sign is the Dirac contribution to \(b_i\) in \(d(8\pi^2/g_i^2)/d\log\mu=-b_i\) above its mass. Evolving the low theory up from the mass to \(v\) after matching incurs \(+(4/3)I_{q,i}\log(v/m_{q,j})\) relative to the high theory. Only the charge-one sector contributes to \(SU(2)\). Its coefficient is \(2\) per eigenvalue, already including the colour multiplicity. Consequently
\[
 F^{\mathrm{ferm}}_2=6\log(v/M)-2\log P_1.
\]
With \(x_2=g_2^{-2}\) evaluated at \(v\) by the coupled light flow, the fermion budget is \(B_2=8\pi^2 x_2-8\pi^2/g_{\rm low}^2-S_2-V_2\). The one-loop scalar term \(S_i\) comes from the locking scalar spectrum and the colour partner. With \(h=(0,2,3)\), \(z=\log(\sqrt2 g_{\rm low})\), and \(g_{\rm H}=g_5g_{10}/g_{\rm low}\), the vector term including its finite subtraction is
\[
 V_i=\tfrac72[5\log g_{\rm H}+(5-h_i)z+25\log g_{10}]-(35-h_i)/6.
\]
The sign of the light correction in \(B_2\) is positive times the upward displacement in inverse coupling. Specifically, with the source reference \(m_X^{(0)}/v=x_{\rm ref}\) and \(m_C^{(0)}/m_X^{(0)}=m_E^{(0)}/m_X^{(0)}=\epsilon\), \(B_2=-6\log(x_{\rm ref}\epsilon)+\Delta_2\). The replay evaluates \(B_2\) directly and checks this reference expression. It uses the source's \(b=(41/10,-19/6,-7)\), the two-loop gauge and Yukawa matrices in GUT normalization in the light gauge equations, and the coupled one-loop third-family Yukawa equations. The validated integration accounts for the light displacement once. The unique unit is
\[
 M/v=\exp(-B_2/6)\,P_1^{-1/3},
\]
with \(P_1\) independent of every lower coefficient of the cubic. This tests the absolute weak coupling that a heat-kernel or gradient-flow gauge readout must reproduce after matching to this convention. A first-principles derivation of that gauge readout and its scheme conversion remains part of Q1. [Scalar and vector terms and sign][split] · [Absolute benchmark implementation][absolute] · [Light loop orders and signs][flow]

## Independent certificate for the angular box

For the upward displacement \(\Delta_i=8\pi^2(x_i-x_i^{(1)})\), put \(L_g=(115,-333,218)\) and \(W_g=(5,3,-8)\). They both annihilate the universal term and common mass unit. The fermion thresholds satisfy \(L_g\cdot F^{\mathrm{ferm}}=-804\log R\) and \(W_g\cdot F^{\mathrm{ferm}}=12\log(m_C/m_E)\) for geometric means \(m_X,m_C,m_E\) and \(R=m_Xm_E^{23/67}/m_C^{90/67}\). At the published reference scale for the given phase, the target values are
\[
 r=\log R=-\log\epsilon-L_g\cdot\Delta/804,\qquad
 d=\log(m_C/m_E)=W_g\cdot\Delta/12 .
\]
Equivalently \(P_1=k_C P_{-4}\) and \(P_6=k_E P_{-4}\), where \(k_C=\exp(-3r-69d/67)\) and \(k_E=\exp(-3r-270d/67)\). The replay bounds the reference phase uniformly from the rational monotone cubic response, recomputes \(g_{\rm low}\) and \(v\), and encloses the light flow using 512 validated Taylor steps. [One-loop projection and indices][split] · [Rational cubic reference and phase range][benchmark] · [Taylor enclosure][flow]

Let \(f=(F_1-k_CF_{-4},F_6-k_EF_{-4})\). The replay encloses \(f(c)\) and \(Df(X)\) by the pinned determinant and column derivatives, exchanging the clock labels for the second derivative. For a point invertible matrix \(N\) taken from the midpoint inverse Jacobian, it verifies \(\|I-NDf(X)\|_\infty<0.002331\). The two image radii for \(x\mapsto x-Nf(x)\) about \(c\) are bounded by \(2.855358\times10^{-12}\) and \(4.873295\times10^{-12}\) radians. Each uses the center offset bound plus the corresponding row sum of the derivative bound times \(1.001\times10^{-9}\). The contraction mapping theorem gives a unique zero of this signed system in \(X\), at distance less than \(5\times10^{-12}\) from \(c\) in the maximum norm. The determinant at charge \(-4\) is strictly negative throughout \(X\). Hence the constructed root has all three \(F_q<0\) and satisfies the modulus equations at full rank. The mass-unit bound uses the full-box enclosure of \(P_{-4}\) and \(P_1=k_C P_{-4}\), so it also applies to any other sign branch of the modulus equations within \(X\). [Interval proof](replay.py) · [Outward endpoints](certificate.json)

## Uniform bound over the polynomial coefficients

For \(i,j=1,2,3\), take \(G_{ij}=\frac12\sum_{q=1,6}\operatorname{Re}\operatorname{tr}(D_{i,q}^\dagger D_{j,q})\). The squared Frobenius average for \(D_{3,q}+uD_{2,q}+wD_{1,q}\) is a quadratic in \((w,u)\). Its minimum is \(s=G_{33}-G_{3,1:2}G_{1:2,1:2}^{-1}G_{1:2,3}\), since the leading block is positive definite. The replay covers \(X\) by \(4\times4\) closed subrectangles and encloses its leading principal minor and Schur complement:
\[
 953.908197\le\det G_{1:2,1:2}\le953.908243,\qquad
 1621.150462\le s\le1621.152917 .
\]
On each six-dimensional Hermitian block the Frobenius square is at most six times the square of its operator norm. The maximum of the two operator norms is therefore at least \(\sqrt{s/6}>16.4\) for all coefficients. The involution pairs opposite eigenvalues, so one sector has a positive mode of at least this size. Together with \(0.226160462\le M/v\le0.226342446\) from absolute weak matching, the directed bounds give \(m_{\max}/v>3.717514>\sqrt{4\pi}\). [Certificate](certificate.json)

The published 49-point selector supplies a separate relative-window check at the certified signed root. Schur inertia estimates for that cubic give an upper bound for each middle positive eigenvalue. Together with the invariant product and the Frobenius bound for the largest eigenvalue, they yield \(\lambda_{\min}>10^{-10}\) and \(\lambda_{\max}<50\) in all three charges. The free choice \(M=10^{13}\,\mathrm{GeV}\) then places every mass between \(1\,\mathrm{TeV}\) and \(\sqrt{4\pi}\,v\). This choice satisfies the mass spread requirement with a free unit. Absolute weak matching instead fixes \(M/v\) by the equation above and rules out the cap for that selector as well. [Published relative selector][selector] · [Relative-window bounds](certificate.json)

## Scope for the four questions

- **Q1.** This excludes simultaneous gauge matching and the stipulated perturbative cap locally for the given common mass rule and matching inputs. Derivations of the heavy mass rule, absolute lattice gauge normalization, higher-loop heavy and mixed matching, Higgs parameters and electroweak scale remain open. The roots are continuous torus phases. The cited ordinate distribution gives visits to open neighborhoods, while exact equality at an actual zero would require a separate certificate. [Torus and ordinate transfer][matrix]
- **Q2.** Full rank ensures three positive directions per charge for every monic cubic on the joint locus. The interacting four-dimensional Weyl measure, mirror exclusion and a topological or cohomological family count remain open.
- **Q3.** The result concerns positive heavy Dirac eigenvalues. Light Yukawa matrices, CKM and PMNS mixing, the neutrino operator and baryon selection still require derivations.
- **Q4.** The finite shell bounds supply no Lorentzian continuum equation. Helicity-two propagation, Newton normalization and the positive absolute cosmological term remain open. [Original four questions][questions]

## Replay

Use Python 3, python-flint 0.9.0 and SymPy 1.14.0. The checker downloads the exact public input revisions listed in the certificate and verifies their SHA-256 digests before running any source. For offline replay, extract those exact versions into a directory with the same relative paths and pass it as `--inputs`. From the root of a checkout containing this experiment, run

~~~sh
proof=experiments/ch39-omega-research/standalone/ch39-all-monic-cubic-absolute-cap
python3 -B "$proof/replay.py" | diff -u "$proof/certificate.json" -
~~~

[matrix]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[benchmark]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[identity]: https://github.com/the-omega-institute/trureturing-experiments/blob/7cb795661184ba56eb5705266562611005e06bea/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-gravity-identifiability/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[absolute]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py#L9-L35
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
