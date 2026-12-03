# Coordinate Gauss constraints on the three grounded prime bands

On the nine spinless fermion modes in the \(11,17,19\) bands, the global coordinate Gauss projection leaves 176 states for \(C_3\) and 88 for \(S_3\). Taking the exterior Fock space of the fixed one-particle modes gives 8 and 2 states, respectively. At particle number two the differences are \(12\) versus \(3\) and \(4\) versus \(0\). The coordinate Gauss constraint alone therefore does not derive the three-species Wilson truncation. This is a finite-dimensional written proof with an exact integer replay. [Checker](ch39-coordinate-gauss-fock.py) · [Certificate](ch39-coordinate-gauss-fock.json)

## Shell representation and the chosen Wilson projection

Let \(B\) be the neutral graph Laplacian of the 19-point Behrend shell grounded at \((17,17,17)\), retaining the original vertex degrees. The three windows \(11/1,17/1,19/1\) retained by the corrected finite zero readout, at height \(2^{23}\) and with the specified smoothing and threshold, give \(U=E_{11}\oplus E_{17}\oplus E_{19}\) for \(E_p=\ker(B-pI)\). Each band has rank three. The neutral \(B\) admits \(S_3\), with characters \((3,-1,0)\), \((3,-1,0)\), \((3,1,0)\) in the identity, transposition, three-cycle order. The original directed Berry and clock data admit \(C_3\) as their pure coordinate permutation symmetry. The \(S_3\) calculation below is for the neutral representation. [Finite zero certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md) · [Exact characters and directed symmetry](https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md)

Write \(r\) for the three-cycle and \(s\) for a transposition. As an \(S_3\)-representation, \(E_p\) is unitarily equivalent to the signed permutation model \(r e_{p,j}=e_{p,j+1}\), \(s e_{p,j}=\epsilon_p e_{p,-j}\) for \(j\) modulo three and \((\epsilon_{11},\epsilon_{17},\epsilon_{19})=(-1,-1,+1)\). The characters agree by inspecting the three conjugacy classes. With \(\omega=e^{2\pi i/3}\), define
\[
u_{p,q}=3^{-1/2}\sum_{j=0}^{2}\omega^{-qj}e_{p,j},\qquad
r u_{p,q}=\omega^q u_{p,q},\qquad s u_{p,q}=\epsilon_p u_{p,-q}.
\]
Each band contributes one of each \(C_3\) charge. Under \(S_3\), the first two bands each give a sign line and a standard plane, and \(E_{19}\) gives a trivial line and a standard plane. On \(U\), the rank-three \(P=(I+r+r^2)/3\) from the free overlap construction selects the three \(u_{p,0}\). That construction assigns \(M=2P-I\) as its Wilson mass on the grounded one-particle space, extending \(P\) by zero away from \(U\). Its choice of mass operator is an input. The full \(S_3\)-fixed one-particle space is just \(\mathbb C u_{19,0}\). [Fixed-line Wilson–overlap construction](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md)

## Gauss projectors and charge counts

On \(\mathcal F(U)=\bigoplus_n\Lambda^n U\), let \(\Gamma(r)=R\), \(\Gamma(s)=S\) act by applying the group element to every factor of a wedge. The \(C_3\) charge-\(q\) projector is
\[
\Pi_q=\frac{I+\omega^{-q}R+\omega^{-2q}R^2}{3}.
\]
The \(S_3\) projectors onto the trivial, sign and standard isotypic spaces are
\[
A_{\mathrm{triv}}=\frac{(I+R+R^2)(I+S)}6,\quad
A_{\mathrm{sgn}}=\frac{(I+R+R^2)(I-S)}6,\quad
A_{\mathrm{std}}=\frac{2I-R-R^2}3.
\]
These follow from the character idempotents, or from \(SRS=R^{-1}\), which makes \(S\) an involution on \(\Pi_0\mathcal F(U)\) and exchanges the other two charges. The Gauss projectors are \(\Pi_0\) and \(A_{\mathrm{triv}}\). The different operator \(\Gamma(P)=\bigoplus_n\Lambda^n P\) requires each occupied one-particle mode to lie in the range of \(P\). In the Fourier basis, \(\Pi_0\) requires only that the sum of the occupied charges be \(0\) modulo three.

For a finite one-particle operator \(T\), the coefficient of \(t^n\) in \(\det(I+tT)\) is \(\operatorname{Tr}(\Lambda^n T)\), by expanding in principal minors. The three class trace polynomials for the Fock action are thus
\[
D(t)=(1+t)^9,\qquad J(t)=(1+t)^4(1-t)^5,\qquad K(t)=(1+t^3)^3 .
\]
In the transposition class, the nine-mode space has four \(+1\) and five \(-1\) eigenvalues. For the three-cycle, every band gives the factor \((1+t)(1+\omega t)(1+\omega^2t)=1+t^3\). The \(C_3\) charge-\(0,1,2\) count polynomials are \((D+2K)/3,(D-K)/3,(D-K)/3\). The \(S_3\) trivial, sign and standard multiplicity polynomials are \((D+3J+2K)/6,(D-3J+2K)/6,(D-K)/3\). Multiply the last polynomial by two for the dimension of the standard isotypic space.

| Sector | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(C_3\) charge \(0\) | 1 | 3 | 12 | 30 | 42 | 42 | 30 | 12 | 3 | 1 | 176 |
| \(C_3\) charge \(1\) or \(2\), each | 0 | 3 | 12 | 27 | 42 | 42 | 27 | 12 | 3 | 0 | 168 |
| \(S_3\) trivial | 1 | 1 | 4 | 17 | 24 | 18 | 13 | 8 | 2 | 0 | 88 |
| \(S_3\) sign | 0 | 2 | 8 | 13 | 18 | 24 | 17 | 4 | 1 | 1 | 88 |
| \(S_3\) standard multiplicity | 0 | 3 | 12 | 27 | 42 | 42 | 27 | 12 | 3 | 0 | 168 |
| \(\mathcal F(U^{C_3})\) | 1 | 3 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 8 |
| \(\mathcal F(U^{S_3})\) | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |

For a direct pair, \(u_{11,1}\wedge u_{11,2}\) has charge zero and has both factors outside the fixed one-particle space. The swap acts on it by \(-1\). An \(S_3\)-singlet example is
\[
u_{11,1}\wedge u_{17,2}+u_{11,2}\wedge u_{17,1}.
\]
The cycle fixes each term and the swap interchanges the terms with coefficient \(\epsilon_{11}\epsilon_{17}=1\). The two wedges are independent and each occupies two nonfixed modes. In the signed permutation basis, three times this singlet has coefficient matrix \(3I_3-\mathbf1\mathbf1^{\mathsf T}\) between the 11 and 17 bands. Its row and column sums are zero, so it lies in the wedge product of the two standard planes.

## Finite Hamiltonian and thermal partition functions

Take the diagnostic finite Hamiltonian \(H=d\Gamma(B|_U)\), which assigns energy \(p\) per occupied mode in \(E_p\). This is a number-conserving Hamiltonian chosen from the grounded shell spectrum. It commutes with both group actions. For \(N\) the number operator, write \(x_p=zq^p\) with \(z\) a fugacity and \(q=e^{-\beta}\). In \(\operatorname{Tr}(z^N q^H\Gamma(g))\), the class polynomials are now
\[
D=\prod_p(1+x_p)^3,\qquad
J=\prod_p(1+\epsilon_p x_p)^2(1-\epsilon_p x_p),\qquad
K=\prod_p(1+x_p^3).
\]
The same integer combinations give all Gauss-projected partition coefficients. For the one-particle truncations the polynomials are \(\prod_p(1+x_p)\) for \(P\) and \(1+x_{19}\) for the \(S_3\)-fixed line. The coefficient of \(z^2q^{28}\) is \(3\) after \(C_3\) Gauss projection, \(2\) after \(S_3\) Gauss projection, \(1\) on \(\mathcal F(PU)\), and \(0\) on \(\mathcal F(U^{S_3})\). At energy \(28=11+17\), the two \(S_3\)-singlets are the wedge of the two sign lines and the displayed pair from the standard planes. The same coefficient on the \(S_3\)-invariant part of \(\mathcal F(PU)\) is \(1\). At \(n=2,E=22\), the \(C_3\) Gauss space contains the same-band neutral pair, whereas the \(P\) truncation leaves just one orbital in \(E_{11}\) and cannot occupy it twice.

The partition coefficients count finite gauge-invariant composites and singlet occupations. A gauge-invariant composite count is not a count of elementary generations. The nine-mode certificate concerns an internal, spinless exterior algebra. Counting chiral elementary species requires the propagator and its light spectrum for a specified action.

## Local links and twists

With dynamical link variables in \(\mathbb C[G]\) on a finite graph, local Gauss projection averages an independent group element at each vertex, acting on matter at that vertex and by left or right multiplication on incident links. The Hilbert space and projected thermal trace then depend on the link dynamics and boundary conditions. In the unconstrained regular link space, the constant wavefunction on each link is invariant under both endpoint actions. A same-site singlet pair can be tensored with these wavefunctions and matter vacua elsewhere to give a locally invariant state. Its energy depends on the Hamiltonian. Local Gauss invariance alone does not impose an energy gap for this state.

For a concrete dressing on a single \(C_3\) link, the regular link modes carry endpoint charges \((k,-k)\), one for each \(k\in\mathbb Z/3\mathbb Z\). With one particle at each endpoint, the two local constraints are \(q_A+k=q_B-k=0\) modulo three. The three modes per matter charge give \(3\cdot 3\cdot 3=27\) physical states in this sector, including \(18\) with charged matter at both ends. With only the three fixed modes at each end, the matter count gives \(9\) states and forces the link charge to zero. Whether charged dressings are heavy requires specifying the link electric energy and interactions.

Inserting a temporal twist \(g\) gives a trace with \(\Gamma(g)\). The untwisted Gauss-projected trace is the group average of these insertions. A spatial holonomy is a separate choice. For example, put a single loop at one matter site and restrict its regular link Hilbert space to the conjugacy class \([h]\), with the gauge group acting by conjugation on the loop. Invariant matter-valued wavefunctions satisfy \(f(ghg^{-1})=\Gamma(g)f(h)\). Evaluation at \(h\) identifies this space with \(\mathcal F(U)^{Z_G(h)}\), where \(Z_G(h)\) is the centralizer. In this finite model the three \(S_3\) class choices have centralizers \(S_3,\langle s\rangle,\langle r\rangle\), giving particle-two counts \(4,16,12\) from the class traces. For \(C_3\) the centralizer is always \(C_3\). Additional spatial boundary conditions, topological phases or a flux Hamiltonian require their own input and calculation. Adding links or choosing a twist gives different projections or energy weights and supplies no general equivalence to the one-particle truncation.

## Scope and replay

The result rules out deriving the rank-three Wilson truncation of this nine-mode system solely from the coordinate Gauss law. An action-level derivation would need to identify the physical gauge symmetry and representations and produce the Wilson mass or an effective light-field reduction, with dynamical control of the gauge-invariant charged dressings and composites in the range where the reduction is claimed. This addresses the proposed species-selection step of the common-action program, most directly the chiral spectrum in Q2 and the family interpretation in Q3. It establishes neither dynamical topology and mirror exclusion nor Yukawa hierarchies and proton selection rules. The gauge intersection and Higgs mass in Q1 and the gravity propagator and scales in Q4 are outside the calculation. All four common-action questions remain open. [Original question map](../../README.md#统一问题研究图谱)

With Python 3.10 or later, save the checker, certificate and five pinned inputs in one directory. The input files are available individually at the links below. The checker verifies the five input hashes, reruns the pinned integer shell-character calculation, checks the supplied finite zero interval decisions and fixed lines, and enumerates the signed wedge actions on all 512 subsets. At each particle number and shell energy, it compares the traces with the determinant formulas and compares the \(C_3\) multiplicities with direct Fourier-charge enumeration. The finite zero intervals are source certificates for this replay.

~~~sh
python3 -B ch39-coordinate-gauss-fock.py | diff - ch39-coordinate-gauss-fock.json
~~~

- [Finite zero intervals](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.json)
- [Shell character script](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.py)
- [Shell character certificate](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.json)
- [Fixed lines and Wilson projection](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)
- [Shell geometry and Berry transport](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py)
