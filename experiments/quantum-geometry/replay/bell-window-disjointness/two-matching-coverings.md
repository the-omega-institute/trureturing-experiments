# Two Bell coverings of a marked qubit register

Compare two preparations that pair the same qubits in different ways. Prepare an independent maximally entangled state on each edge of one matching, then test a finite collection of edges of the other matching with joint Bell projectors. The all-pass probability factors over the alternating paths and cycles of the two matchings. On a countable register, probes whose support moves beyond every fixed finite set give a criterion for when the two preparations belong to disjoint GNS representations.

## Common algebra and sector criterion

Fix a countably infinite set \(V\) of marked qubit sites, with a fixed computational basis at each site. For finite \(K\subset V\) let \(A_K=\bigotimes_{v\in K}M_2(\mathbb C)\). Embed smaller algebras by identities on added sites and set \(A=\overline{\bigcup_K A_K}^{\|\cdot\|}\). Both preparations and every effect below use these same site embeddings. The Bell-window experiment uses this algebra to compare a Bell covering with site-product preparations. [Bell-window experiment #3428](https://github.com/the-omega-institute/trureturing-experiments/pull/3428)

Let \(M,N\) be perfect matchings of \(V\). Choose a unit maximally entangled vector \(\psi_e\) on each \(M\)-edge and \(\phi_e\) on each \(N\)-edge. A label denotes the vector ray on its two marked sites. Finite unions of complete edges of each matching are cofinal among finite site sets. The corresponding compatible product vector states extend by norm continuity to \(\omega_M,\omega_N\) on \(A\). A convex decomposition would have to agree with the pure vector state on every complete-edge union, so each covering state is pure and each GNS representation irreducible.

For a shared edge \(e\in M\cap N\), put \(f_e=|\langle\psi_e,\phi_e\rangle|^2\), using the same marked sites on both sides.

- The GNS representations are unitarily equivalent exactly when \(|M\triangle N|<\infty\) and \(\sum_{e\in M\cap N}(1-f_e)<\infty\). In every other case they are disjoint, meaning every bounded intertwiner is zero.
- A unitary \(U\) on a finite set of sites with \(\omega_N(a)=\omega_M(U^*aU)\) for all \(a\in A\) exists exactly when \(|M\triangle N|<\infty\) and \(\{e\in M\cap N:f_e<1\}\) is finite.

In one fixed orthonormal Bell basis the shared fidelities are zero or one. Equivalence and finite-support conjugacy then coincide and require finitely many changed partners and finitely many changed labels on shared edges. When every edge carries \(\Phi_+=(|00\rangle+|11\rangle)/\sqrt2\), the criterion reduces to finite matching difference. Partners are compared on the same register throughout.

Here equivalence means a unitary \(T\) with \(T\pi_M(a)=\pi_N(a)T\) for every \(a\) of the same marked algebra. Equivalence preserving the cyclic vectors also requires equality of the states. State equality holds precisely when the partners and rays agree at every edge, as seen from the two-site marginals. All comparisons keep the site embeddings fixed.

## Preparation and measurement

Choose a finite set \(F\subset M\) of tested edges and write \(K\) for their endpoints. To run the reference preparation, prepare \(\psi_e\) on each tested edge. To run the comparator, prepare \(\phi_e\) on every \(N\)-edge meeting \(K\), including each exterior partner, and read out only \(K\). On each tested edge measure the projector onto \(\psi_e\) and accept when every edge passes. The joint pass effect is the projection \(S_F=\prod_{e\in F}|\psi_e\rangle\langle\psi_e|\), with identities on other sites. Its reference probability is one.

With the order \(a,b\) fixed for an edge, write its vector as
\[
 |U\rangle=\frac{1}{\sqrt2}\sum_{i,j=0}^1 U_{ij}|i\rangle_a|j\rangle_b
          =(U\otimes I)|\Phi_+\rangle .
\]
The first marginal is \(UU^*/2\), so maximal entanglement gives a unitary \(U\). To prepare \(|U\rangle\), start in \(00\), apply Hadamard on \(a\), apply CNOT with \(a\) as control, then apply \(U\) on \(a\). For the pass effect apply \(U^*\) on \(a\), CNOT, and Hadamard on \(a\), and accept outcome \(00\) in the computational basis. For each run record the marked pairs, their labels, the pair pass bits and the all-pass bit.

## Exact finite probability

On \(K\), the comparator density \(\rho_N\) is a tensor product of the internal \(N\)-edge densities and \(I_2/2\) on each exposed vertex. Exposed vertices have distinct exterior partners, so those one-site factors are independent. Overlay \(F\) with the internal \(N\)-edges and keep both copies of any shared edge. A component is either a cycle with \(k\) tested and \(k\) prepared edges, or a path with \(k\) tested and \(k-1\) prepared edges. Each path has an exposed vertex at each end. A shared edge gives a cycle of two parallel edges.

Traverse each component in order. Use the coefficient matrix \(U\) in the traversal orientation, replacing it by \(U^{\mathsf T}\) if the orientation reverses its marked order. In the expansion
\[
 \operatorname{Tr}(\rho_N S_F)
 =\sum_{x,y}(\rho_N)_{x,y}(S_F)_{y,x},
\]
the pair \((x_v,y_v)\) supplies a doubled index at site \(v\). Each prepared edge contributes \((B\otimes\overline B)/2\) with \(B=U\). On a tested edge the reversed density indices give \(B=\overline U\), where the bar is entrywise conjugation. At each exposed endpoint the factor is \(b/2\) with \(b_{xy}=\delta_{xy}\).

Let \(W\) be the ordered product of the matrices \(B\) along the traversal. The cycle contraction is \(2^{-2k}\operatorname{Tr}(W\otimes\overline W)=4^{-k}|\operatorname{Tr}W|^2\). Cyclic shifts preserve the trace, and coherently reversing the traversal transposes the word. On a shared edge, the two orientations are opposite. In the tested orientation, \(\operatorname{Tr}W=\operatorname{Tr}(\overline U_\psi U_\phi^{\mathsf T})=2\langle\psi_e,\phi_e\rangle\), so the factor is \(f_e\). For an open path, \((W\otimes\overline W)b=b\) by unitarity and \(b^{\mathsf T}b=2\). The path contraction is \(2^{-(2k+1)}\cdot2=4^{-k}\), independent of the labels. Multiply the component factors to obtain \(\omega_N(S_F)\).

With \(d=|F\setminus N|\), each cycle other than a shared edge consumes at least two of the \(d\) tested edges. The trace of a \(2\times2\) unitary has modulus at most \(2\). The nonshared components therefore contribute at most \(4^{\lfloor d/2\rfloor-d}\), giving the sharp bound
\[
 \omega_N(S_F)\le 4^{-\lceil d/2\rceil}\prod_{e\in F\cap N} f_e .
\]
Keep the shared-edge fidelities fixed, use canonical four-site alternating cycles on disjoint sites, and add one isolated tested-edge path for odd \(d\) to attain the bound. With \(\Phi_+\) on every edge, every \(W=I_2\), so the exact probability is \(4^{c-|F|}\) for \(c\) cycles including the shared edges. The sharp canonical lower bound at fixed \(d\) is \(4^{-d}\), attained with only open paths among the nonshared components. With arbitrary labels a cycle can have zero probability, for instance when its word is traceless. The related finite overlap for closed bipartite singlet coverings is the loop count in Eq. (3) of Sandvik and Evertz. [Sandvik and Evertz, *Loop updates for variational and projector quantum Monte Carlo simulations in the valence-bond basis*, §II](https://arxiv.org/pdf/0807.0682#page=2)

| Comparator control | Alternating components | All-pass probability |
| --- | --- | ---: |
| Adjacent matchings of opposite offsets on \(\mathbb Z\), with \(L\) consecutive tested pairs | One open path | \(4^{-L}\) |
| Canonical tested pairs \((0,1),(2,3)\) and prepared pairs \((0,3),(1,2)\) | One four-site cycle | \(1/4\) |
| The same four-site cycle with a single Pauli \(X\) coefficient and identity coefficients on the other three edges | One cycle with traceless word | \(0\) |
| The complex-labelled mixed control in the replay | One cycle, one path, one shared edge | \((1/9)(1/4)(9/50)=1/200\) |

For the adjacent-offset control, use tested pairs \((2j,2j+1)\) and prepared pairs \((2j-1,2j)\) on \(\mathbb Z\). Test \(j=r,\ldots,r+L-1\). The \(L-1\) internal prepared edges join the tested pairs, and two unmeasured partners give the exposed endpoints. The choice \(r=L=m\) yields a sequence of windows that eventually avoid every fixed finite set of sites.

### Reversing preparation and test roles

Take two four-site blocks. Use the following coefficient matrices in the endpoint order displayed:
\[
\begin{aligned}
M:\ &(0,1): \frac{1}{\sqrt3}\begin{pmatrix}1&1+i\\-1+i&1\end{pmatrix},
&&(3,2):\begin{pmatrix}1&0\\0&i\end{pmatrix},\\
N:\ &(1,2): \frac{1}{\sqrt3}\begin{pmatrix}1+i&1\\-1&1-i\end{pmatrix},
&&(0,3): \frac{1}{\sqrt5}\begin{pmatrix}2&-i\\-i&2\end{pmatrix}.
\end{aligned}
\]
On the second block \(M\) pairs \((4,5),(6,7)\) and \(N\) pairs \((4,7),(5,6)\), all with coefficient \(I_2\). The closed-cycle factors are \(49/360\) on the first block and \(1/4\) on the second. For the first factor the walk \(0,1,2,3,0\) gives \(\operatorname{Tr}W=(-7+7i)/(3\sqrt5)\).

In both directions test the three edges of the tested matching incident to at least one site of \(\{0,3,4,5\}\). Testing \(M\) closes the first cycle and gives one open pair on the second block, so the \(N\) preparation passes with probability \(49/1440\). Testing \(N\) gives one open pair on the first block and closes the second cycle, so the \(M\) preparation passes with probability \(1/16\). Testing every pair of the respective covering on all eight sites gives the squared overlap \(49/1440\) in either direction.

## Proof of the sector criterion

Let \(K_m\) be an increasing finite exhaustion of \(V\). If the matching difference is infinite, \(M\setminus N\) is infinite because its endpoints are exactly the sites with different partners, as for \(N\setminus M\). Choose \(m\) edges of \(M\setminus N\) entirely outside \(K_m\). Their pass projection \(S_m\) has comparator probability at most \(4^{-\lceil m/2\rceil}\). If the shared-edge infidelity sum diverges, choose finitely many shared edges outside \(K_m\) with total infidelity at least \(m\). Their acceptance is \(\prod_e f_e\le e^{-m}\). Removing the edges meeting \(K_m\) removes only finitely many terms.

In either construction \(\omega_M(S_m)=1\), so \(\pi_M(S_m)\) fixes the GNS vector \(\Omega_M\). Eventually \(S_m\) commutes with each fixed local \(a\), hence fixes \(\pi_M(a)\Omega_M\) there, while
\[
 \|\pi_N(S_m)\pi_N(a)\Omega_N\|^2\le \|a\|^2\,\omega_N(S_m).
\]
The inequality uses commutation and \(0\le a^*a\le\|a\|^2 I\). The local cyclic orbits are dense and the projections are contractions, giving strong limits \(I\) and \(0\) in the respective representations. A bounded intertwiner satisfies \(T\pi_M(S_m)=\pi_N(S_m)T\), so taking the strong limits gives \(T=0\). [Project definition of GNS disjointness](https://github.com/the-omega-institute/trureturing/blob/78e7aa03a4c5a8a24a24a6b8bd604b1851336731/D5/S3/Quantum/Analysis/NullConeGravity/PureGNSExtensionSectors.lean#L344)

For a finite matching difference, let \(D\) be the sites with different partners. Each matching preserves \(D\), since if the \(M\)-partner of \(v\in D\) had the same partner in \(N\), that partner would be \(v\). A joint unitary \(U_D\in A_D\) maps the two finite covering vectors in the required direction. When finitely many shared rays differ, multiply \(U_D\) by their edge unitaries. Conversely a unitary on finite \(K\) preserves every marginal outside \(K\). On any \(M\)-edge outside \(K\) the initial marginal has rank one. The target marginal is \(I_4/4\) if the two vertices have distinct \(N\)-partners. On a shared edge equality of the marginals forces \(f_e=1\). Only finitely many edges meet \(K\), proving the finite-support criterion.

For summable shared infidelity, enumerate the shared edges as \(e_j\) and phase-align their target vectors so the overlaps are \(a_j=\sqrt{f_{e_j}}\). Use an edge unitary \(U_j\) to perform each replacement. In the \(M\)-GNS space set \(\xi_n=\pi_M(U_D U_1\cdots U_n)\Omega_M\). The supports are disjoint, so for \(m>n\),
\[
 \|\xi_m-\xi_n\|^2
 =2\left(1-\prod_{j=n+1}^{m}a_j\right)
 \le 2\sum_{j=n+1}^{m}(1-a_j)
 \le 2\sum_{j=n+1}^{m}(1-f_{e_j}).
\]
The first inequality follows by telescoping the product on \([0,1]\). The vectors converge in norm, and every local expectation agrees with \(\omega_N\) once all shared edges meeting its support have been replaced. The limit induces \(\omega_N\) by continuity and is cyclic by irreducibility. GNS uniqueness gives equivalence. This is the phase-aligned tail estimate of the infinite tensor product criterion. [Von Neumann, *On infinite direct products*, Definition 3.3.2](https://www.numdam.org/article/CM_1939__6__1_0.pdf#page=23)

For a fixed matching, compare the identity coefficient with
\[
 R_n=\frac1{n^2+1}\begin{pmatrix} n^2-1&-2n\\2n&n^2-1\end{pmatrix}.
\]
Taking \(R_j\) on edge \(j\) changes infinitely many rays, including an orthogonal first ray. Its infidelity is \(4j^2/(j^2+1)^2\le 4/j^2\), so the representations are equivalent without a finite-support conjugacy. Taking \(R_{\lceil\sqrt j\rceil}\) gives infidelity at least \(1/(4j)\), so the representations are disjoint even as \(f_{e_j}\to1\).

## Replay and scope

Run from the directory containing this article with Bash and Python 3.10 or later. [Exact checker](replay_complex_bell_coverings.py) · [Expected output](complex-bell-coverings-exact.json)

~~~bash
set -o pipefail
python3 -IB replay_complex_bell_coverings.py | cmp complex-bell-coverings-exact.json -
~~~

The checker contracts site-coordinate density matrix entries using Gaussian integers and rational arithmetic and compares the result to the transfer rule. It checks 1,296 complex-labelled four-site cycles across eight traversals each, 36 shared-edge cases, 24 open paths, the mixed probability \(1/200\), and canonical extrema through seven mismatched edges. It also checks a finite swap on 64 basis coefficients and finite controls for both rotation families. For example, one cycle has probability zero when oriented coefficients use the transpose and would yield \(1/4\) under an adjoint substitution. The analytic argument proves the general finite formula and the countable classification.

The same checker verifies the role-reversal example by restricting both preparations to the measured sites.

This experiment uses ideal independent pure pair preparations and joint rank-one tests. Applying it to the Chapter 39 folded or spacelike model requires compatible marked qubit embeddings and preparation marginals in a common algebra, plus finite causal readouts whose pulled-back effects equal the stated \(S_F\). The sector classification is for the representations of \(A\). To use the strong-limit argument for states of a larger algebra, it suffices to realize effects with the same limiting expectations that asymptotically commute in norm with its local observables. This gives the limits on the full GNS cyclic orbits and hence on their closures. The finite replay checks Born probabilities in the ideal qubit model. [Chapter 39 research roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Marked composition question #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)
