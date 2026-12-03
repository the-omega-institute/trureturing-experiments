# Hermitian QQQL contact and the absolute finite Gibbs trace

**Written finite-dimensional proof with an exact signed Fock-space certificate and numerical trace cross-checks.** The result narrows the temporal scope of the two-slot nonidentifiability witness at [732944d](https://github.com/the-omega-institute/trureturing-experiments/blob/732944d5ec3068d4f0bb752b648ceb1aff7b1d17/experiments/ch39-omega-research/replay/ch39-af-gut-finite-qqql.md). An absolute interacting Gibbs trace, when the reference Hamiltonian and its energy zero are fixed and the zero-contact state has the stated charge symmetry, distinguishes absence from presence of a nonzero Hermitian contact at every positive finite inverse temperature. The four first-principles questions of chapter 39 remain open.

## 1. Positivity and the equality case

Let the same nonempty finite Hilbert space (full Fock space or a fixed physical sector) carry finite Hermitian matrices \(H_0,V\). Take real \(c\), \(H(c)=H_0+cV\), \(\beta\in(0,\infty)\), and the unnormalized trace

\[
Z_\beta(c)=\operatorname{Tr} e^{-\beta H(c)}.
\]

The real-time evolution \(e^{-itH(c)}\), in units \(\hbar=1\), is unitary. Its imaginary-time Gibbs operator is positive definite. The trace here uses the same Hilbert-space dimension, energy zero, temperature and trace normalization for every \(c\). All restrictions to a physical sector are assumed to preserve the Hamiltonians; \(V\) below denotes the operator on the traced sector.

Duhamel differentiation for finite matrices and cyclicity of trace give

\[
\begin{aligned}
Z_\beta'(c)&=-\beta\operatorname{Tr}(Ve^{-\beta H(c)}),\\
Z_\beta''(c)&=\beta^2\int_0^1
\operatorname{Tr}\left(e^{-(1-s)\beta H(c)}V e^{-s\beta H(c)}V\right)\,ds.\\
\end{aligned}
\]

In an orthonormal eigenbasis of \(H(c)\), with energies \(E_i\),

\[
Z_\beta''(c)=\beta^2\sum_{ij}|V_{ij}|^2\int_0^1
 e^{-\beta[(1-s)E_i+sE_j]}\,ds
\ \ge\ \beta^2 e^{-\beta\max_i E_i}\operatorname{Tr}V^2.
\]

Every weight is strictly positive at all finite \(\beta>0\), so \(Z_\beta''(c)>0\) for all real \(c\) exactly when \(V\ne0\). Equality \(Z_\beta''(c)=0\) at any such \((\beta,c)\) holds exactly when the restricted operator \(V=0\). The strict Jensen inequality for distinct couplings at interpolation weights strictly between zero and one has the same condition. The related canonical-correlation formula for \((\log Z_\beta)''\) replaces \(V\) in the positive quadratic form by \(V-\langle V\rangle_c I\) and divides by \(Z_\beta(c)\). Its zero case is precisely a scalar \(V\).

Let \(O=QQQL\) lower baryon number by one in an annihilation-operator convention, and set \(V=O+O^\dagger\). Suppose a unitary \(R\) acting in the same sector satisfies

\[
R\rho_0 R^\dagger=\rho_0,\qquad
ROR^\dagger=\omega O,\qquad
\rho_0=e^{-\beta H_0}/Z_\beta(0),\quad |\omega|=1,\quad \omega\ne1.
\]

For baryon triality one can take \(R=\exp(2\pi i B/3)\) with \(\omega=\exp(-2\pi i/3)\). On the color-singlet sector \(B\) is integral. A continuous baryon-charge symmetry also supplies such an \(R\). Full-rank Gibbs invariance implies \(RH_0R^\dagger=H_0\) by applying the matrix logarithm. Trace invariance implies \(\langle O\rangle_0=\omega\langle O\rangle_0=0\), hence \(Z_\beta'(0)=0\). Strict convexity then gives

\[
V\ne0\ \Longrightarrow\quad Z_\beta(c)>Z_\beta(0)\quad(c\ne0).
\]

Under the stated symmetry, \(Z_\beta(c)=Z_\beta(0)\) holds precisely when \(c=0\) or \(V=0\). Without the symmetry the conclusion still follows if \(\operatorname{Tr}(Ve^{-\beta H_0})=0\). The general strict-convexity assertion needs only Hermiticity, and does not by itself fix the minimum. At \(\beta=0\) every trace equals the dimension. A zero-temperature limit or an infinite-volume/free-energy-density limit requires a separate argument.

This is the finite-matrix Duhamel/canonical-correlation positivity argument and the conclusion is also a strict case of the Peierls–Bogoliubov inequality \(\log Z(c)\ge\log Z(0)-\beta c\langle V\rangle_0\). These trace inequalities and the differentiation identity are established statistical mechanics. References include W. R. Wilcox, *Exponential Operators and Parameter Differentiation in Quantum Physics*, J. Math. Phys. 8 (1967), 962–982, [DOI](https://doi.org/10.1063/1.1705306), and R. Kubo, *Statistical-Mechanical Theory of Irreversible Processes. I*, J. Phys. Soc. Japan 12 (1957), 570–586, [DOI](https://doi.org/10.1143/JPSJ.12.570). The application to the specified chapter-39 temporal completion and the signed finite example below are the scope of this experiment.

## 2. Sign and the information in one scalar

If a unitary \(S\) commutes with \(H_0\) and sends \(V\) to \(-V\), then \(H(-c)=SH(c)S^\dagger\) and \(Z_\beta(c)=Z_\beta(-c)\). Continuous baryon-charge invariance supplies \(S=e^{i\pi B}\), as does baryon parity on the singlet sector. In this case the trace determines exactly \(|c|\), because \(Z_\beta\) is strictly increasing on \([0,\infty)\). In fact \(Z_\beta(c)=Z_\beta(d)\) iff \(|c|=|d|\) when \(V\ne0\).

Triality alone ensures stationarity at zero. It does not require the sign-reversing symmetry. Its three phases include no phase \(-1\) acting on the charge-one operator. For any such stationary nonzero \(V\), \(Z_\beta\) increases strictly on the positive ray and decreases strictly on the negative ray. Moreover \(\operatorname{Tr}V=0\) by conjugation with \(R\), so \(V\) has eigenvalues of each sign. The variational bound on the lowest eigenvalue of \(H_0+cV\) using a fixed negative (positive) eigenvector of \(V\) proves \(Z_\beta(c)\to\infty\) as \(c\to+\infty\) (respectively \(-\infty\)). Each exact trace above \(Z_\beta(0)\) therefore has one positive and one negative solution, whose magnitudes need not coincide. The explicit triality-only example in §4 proves that evenness is not a consequence of triality. Extra symmetries or accidental evenness may hold for particular Hamiltonians.

The additional scalar required to distinguish absence from presence is the absolute interacting \(Z_\beta(c)\) with its reference \(Z_\beta(0)\) fixed or computable. A fixed common multiplicative normalization (including division by the fixed dimension) is harmless. Normalizing the Gibbs density matrix to trace one removes this information. If the Hamiltonian can acquire a different additive constant for each \(c\), the trace can always be adjusted to the original value by adding \(\beta^{-1}\log[Z_\beta(c)/Z_\beta(0)]I\) at the measured temperature. The fixed \(H_0\) assumption excludes that freedom. The result is exact and does not assert finite-precision discrimination of arbitrarily small \(c\).

## 3. A genuine invariant singlet sector of a finite Fock Hamiltonian

Use the same local tensor as the pinned witness, with \(Q\) in \((3,2)_{1/6}\) and \(L\) in \((1,2)_{-1/2}\), each with two spin components. There are twelve quark modes and four lepton modes, giving ordinary CAR Fock dimension \(2^{16}=65536\). With \(\epsilon_{123}=\epsilon_{01}=1\) and four fermionic annihilators in the displayed order, set

\[
O=\epsilon_{abc}\epsilon_{ij}\epsilon_{kl}\epsilon_{\alpha\beta}\epsilon_{\gamma\delta}
Q^{ai\alpha}Q^{bj\beta}Q^{ck\gamma}L^{l\delta}.
\]

The determinant tensors make this invariant under color and weak unitary special groups and spin rotations, and the hypercharge sum is \(3/6-1/2=0\). Second quantization of these transformations acts unitarily on Fock space. The physical gauge-singlet subspace is invariant under \(O,O^\dagger\) and the number operator \(N\), since these commute with the transformations. The vacuum is a singlet. In increasing mode order \((\text{color or }L,\text{weak},\text{spin})\), apply annihilation or creation at mode \(j\) with sign \((-1)^{\#\{i<j:i\text{ occupied}\}}\). This is the usual fermionic anticommutation convention. The coefficient of the mode set \(Q^{1,0,0}Q^{2,1,1}Q^{3,0,0}L^{1,1}\) is 4. The complete contraction has 36 nonzero ordered coefficients and \(\|O^\dagger|0\rangle\|^2=288\). In particular the restriction to gauge singlets is nonzero. All 36 coefficients agree with an independent replay of the pinned exterior-algebra code. The full Fock trace \(\operatorname{Tr}V^2=2\cdot2^{12}\cdot288=2359296\) follows also by counting each monomial's disjoint-complement occupation masks and its adjoint transition.

A small invariant subspace is obtained by starting at vacuum and taking the span generated by all words in \(O,O^\dagger\). The certificate computes it with exact rational Gram–Schmidt, using nonzero integer primitive vectors \(v_0,\ldots,v_4\) of occupations \(4k\) (baryon and lepton numbers \(k\)). It checks closure separately under \(O\) and \(O^\dagger\) and checks the color, weak, spin and hypercharge generators on each vector. In this orthogonal basis the norms squared and matrix elements are

\[
\begin{aligned}
G&=\operatorname{diag}(1,72,2160,72,1),\\
(\langle v_i,Vv_j\rangle)_{ij}&=
\begin{pmatrix}0&144&0&0&0\\144&0&8640&0&0\\0&8640&0&8640&0\\0&0&8640&0&144\\0&0&0&144&0\end{pmatrix}.
\end{aligned}
\]

Thus in the orthonormal basis \(e_k=v_k/\|v_k\|\), the genuine restriction has adjacent positive entries \(\sqrt{288},\sqrt{480},\sqrt{480},\sqrt{288}\). For the fixed charge-conserving Hamiltonian \(H_0=N/4\) (one chosen dimensionless unit of energy), the diagonal entries are \(0,1,2,3,4\). This sector reduces both full Hermitian operators. No truncation of intermediate contact transitions is needed. The Hamiltonian is noncommuting, since \([H_0,V]\ne0\). The positive Gibbs trace at \(\beta=1\) is about \(1.5713174317\) at zero contact and \(2.6096702227\) at either \(c=\pm0.05\). These are numerical cross-checks. The exact strict inequality at every positive \(\beta\) follows from §1.

As a finite shell realization, use the nonnegative integer stations of \(x^2+y^2+z^2=867\), with squared chord length at most 804 defining the original 135 edges. The coordinate-permutation representatives and counts are \((1,5,29):6\), \((7,17,23):6\), \((11,11,25):3\), \((13,13,23):3\), \((17,17,17):1\). For example, put the same independent local five-dimensional singlet sector at each of these 19 stations, with fixed \(H_0=\sum_s N_s/4\) and contact at the permutation-fixed station \((17,17,17)\). Operators at different sites here are even in their fermion modes and commute. The exact shell trace is \(z_\beta(c)z_\beta(0)^{18}\), where \(z_\beta\) is the local trace. Contacts at all 19 sites would give \(z_\beta(c)^{19}\). The replay enumerates the actual site and chord-length multiplicities. Independent sites are a chosen demonstration, with no hopping or edge energy in this Hamiltonian. More general gauge-invariant fixed shell Hamiltonians, including edge transport, obey §1 whenever the charge condition holds and the contact acts nontrivially. The pinned actual zero label \(n=2852211511\) and its background phases may be kept fixed as in the earlier fixture. The theorem does not use any zeta-height estimate or derive this local energy unit from that arithmetic background.

## 4. A triality-only sign counterexample in the same invariant sector

Write \(A\) for the five-dimensional orthonormal contact matrix above. Replace the reference by the fixed Hermitian matrix \(H_0=-D\), where

\[
D=|v_0\rangle\langle v_3|+|v_3\rangle\langle v_0|.
\]

This is a gauge-singlet operator connecting baryon levels 0 and 3. Its only nonzero orthonormal entries are \(D_{03}=D_{30}=\sqrt{72}\). It commutes with triality and breaks continuous baryon charge and baryon parity. The same expression defines a finite gauge-invariant rank-two operator on the full Fock space, preserving the five-dimensional sector.

For \(a>0\), \(-H(-a)=D+aA\) is entrywise nonnegative and \(-H(a)=D-aA\) has the same entrywise absolute values. Expanding the traces of each matrix power as sums over closed walks shows that the coefficient of every \(\beta^m/m!\) in \(Z_\beta(-a)-Z_\beta(a)\) is nonnegative. The walk \(0\to1\to2\to3\to0\) uses three contact edges and the bridge, so its sign changes. Including the four starting vertices and both orientations, the fourth-power trace difference is exactly

\[
16a^3\sqrt{72}\sqrt{288}\sqrt{480}\sqrt{480}=1105920a^3>0.
\]

This proves \(Z_\beta(-a)>Z_\beta(a)\) for all \(a,\beta>0\). The replay computes trace powers in the unnormalized orthogonal basis using exact rational entries, corroborating the first difference at order four. Triality still gives the strict minimum at zero in this example.

## 5. What changes for the original four questions

The pinned two-slot construction uses an oscillatory Berezin integral with off-diagonal time pairing and zero second-slot diagonal. Source-free saturation consumes all first-slot Grassmann variables before either contact or the first-slot quadratic form can contribute. Its source-free weight is exactly 1 at every fixed background and its singlet insertion is \(288ic\). Replaying the pinned 16-generator example reproduces the exact equality and the selected insertion \(4ic\). If its weights for zero and nonzero contact were the same absolute positive Gibbs traces of fixed Hermitian \(H_0+cV\) with the above symmetry and nonzero \(V\), this equality would contradict §1. The two-slot temporal boundary rule therefore cannot furnish that Gibbs realization under those assumptions. In particular this result does not invalidate its algebraic nonidentifiability in its specified oscillatory completion.

The fixed book master connection defines a phase partition function in clause 3 and a generator-quadratic Weyl trace in clause 4. The pinned shared-background four-sector readout uses two-loop gauge running with specified thresholds, chiral zero-mode counts on a specified bundle, thirteen calibrated quark flavor readouts and a chosen reflected potential/radial Hessian. The pinned nonidentifiability experiment preserves those readouts by keeping the prescribed background operators and its source-free integral fixed. None supplies a measured or independently computed absolute interacting positive Hamiltonian Gibbs trace at a fixed \(\beta\), with the energy zero and \(H_0\) fixed independently of \(c\). Some scalar observables could become contact-sensitive in a new Hamiltonian completion. Their dependence would have to be derived from that completion. [Original four questions and master connection](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [Fixed four-sector readout](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shared-zero-four-sector-readout.md)

- Question 1 still needs a common microscopic derivation of renormalization thresholds and Higgs scale and coupling.
- Question 2 still needs a nonperturbative chiral regulator and a uniquely derived three-generation count.
- Within question 3, the scalar trace can test the presence of a fixed nonzero baryon-violating contact in the stated Hamiltonian family. The physical Hamiltonian, the actual value of the additional trace, the restriction of the microscopic operator to physical states, flavor and neutrino data, and continuum matching to the proton-decay amplitude remain undetermined.
- Question 4 still needs the Lorentzian helicity-two continuum limit, Newton normalization and the absolute cosmological vacuum scale. An energy-zero convention must come from the common physical theory for an absolute thermal trace to be meaningful there.

A single common-action solution of the four questions has not been obtained. The proof above is hand-derived mathematics with exact integer/rational finite checks. It makes no new Lean-kernel certification claim.

## Replay

Run `python3 -B replay.py` in this standalone experiment directory with Python 3.10+ and NumPy (checked with NumPy 2.5.4). The program prints JSON including exact shell counts, full CAR trace moment, invariant-sector integer Gram/matrix data, triality-only exact moments and numerical positive trace checks. Compare the exact fields against `replay-output.json`. Floating eigenvalue and exponential evaluations may vary in the last printed digits across platforms. All exact finite assertions must pass.

To independently compare with the original experiment, retrieve its single source file `ch39-af-gut-finite-qqql.py` from the pinned commit and execute `python3 -B ch39-af-gut-finite-qqql.py`. In the new replay, `creation_coefficients()` returns the ordered coefficients keyed by occupation mask, with `FIELDS` defining the ordering. Converting the pinned `qqql_coefficients()` keys to the corresponding masks gives exact equality on all 36 nonzero coefficients. [Pinned source](https://github.com/the-omega-institute/trureturing-experiments/blob/732944d5ec3068d4f0bb752b648ceb1aff7b1d17/experiments/ch39-omega-research/replay/ch39-af-gut-finite-qqql.py)
