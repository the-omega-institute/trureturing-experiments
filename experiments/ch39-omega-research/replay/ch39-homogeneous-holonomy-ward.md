# Ward identities for the homogeneous flavor-holonomy spectrum

**Evidence.** The result is a written operator derivation, with exact integer replay of the finite hop and source identities. Consider the unit flavor line \(B_N\) on the oriented product \(T^2_{12}\times T^2_{34}\) with \(c_1(B_N)=e_{12}+Ne_{34}\). The coordinate periods are one, the metric is constant, and the spin structure is periodic in all four directions. The background curvature is constant, and \(\theta\bmod 2\pi\) is the unit-charge flat angle along \(x_4=Y\), with \(X=x_3\). At \(N\ge1\), fixed unit volume and \(0<\kappa=e^2\tau/(2\pi)\le6\), this is the zero-condensate branch of the three charge-\(3\) complex scalar model. At its relaxed shape the classical energy in units \(4\pi^2/e^2\) is \(9N+\kappa^2/2\), with the two square factors of area \(1/\sqrt N,\sqrt N\). The other fields in any compared fluctuation operator must be homogeneous under the stated translations, or transported together by the same unitary. [Flavor action and shape][shape] · [Classical flux comparison][flux]

The homogeneous continuum blocks include the neutral Abelian Maxwell and ghost blocks in translation-invariant gauge fixing, the three charge-\(3\) scalar Laplacians with the same constant quadratic mass shift, and any integer-charge spin Dirac block with a constant Clifford frame. For a Weyl block the assertion concerns its positive singular-value operator with covariant domain and target. The split seven-weight witness has flavor charges \(q=+1\) for \(Q,L\) and \(q=-1\) for \(u^c,d^c,e^c\), with the original color multiplicities. The proof below covers the separate weight lines, including their constant cross-flux, and parallel mass matrices between equal-connection summands. In the five-step Gaussian extension the species are a Dirac copy of each of \(Q,u^c,d^c,L,e^c\), with color multiplicities \(3,3,3,1,1\). The weak dimensions are \(2,1,1,2,1\), and the archived hypercharges \(6Y\) are \(1,-4,2,-3,6\). The lattice flavor result uses the same covariant hop rule with an additional Abelian flavor line and the indicated \(X\) charges. The original hypercharge source and its Dirac current are separate inputs. The lattice flavor embedding and the physical interacting chiral measure are open. [Seven split weights][weights] · [Five-step Dirac Gaussian][wilson] · [Weyl phase][weyl]

## Continuum Ward identities

On the second factor use \(D_\theta=d-iqA_\theta\), \(A_\theta=(2\pi NX+\theta)dY\). A lifted charge-\(q\) spin section obeys
\[
 \psi(X+1,Y)=e^{2\pi iqNY}\psi(X,Y),\qquad
 \psi(X,Y+1)=\psi(X,Y).
\]
On the first factor the corresponding deck rules have flux \(1\). Define \(U_\delta\psi(X,Y)=\psi(X+\delta,Y)\) on the cover, extending by the displayed deck rules. It preserves those rules, has inverse \(U_{-\delta}\), and is unitary because the norm density is periodic. Substitution into the \(Y\) derivative gives
\[
 D_{\theta+2\pi N\delta}U_\delta=U_\delta D_\theta .
\]
The other derivatives and the constant Clifford matrices obey the same intertwining. Adjoints, squares and covariant Weyl blocks follow because the maps on the relevant domains and targets are unitary. The identical statement for the spinless magnetic Laplacian covers the charged scalars. The zeroth-order scalar mass term and allowed parallel spin masses commute with the intertwiner, and the neutral blocks are independent of \(\theta\).

For the split lines write \(C_{ij}\) for the integer components of \(c=q(e_{12}+Ne_{34})+a e_{13}\). In gauge \(A=2\pi\sum_{i<j}C_{ij}x_i\,dx_j+\beta\), a unit-charge section has deck multiplier \(\exp(2\pi i\sum_{j>i} C_{ij}x_j)\) in direction \(i\). The map
\[
 S_t\psi(x)=\exp\!\left(-2\pi i\sum_{i<j}x_i C_{ij}t_j\right)\psi(x+t)
\]
preserves the multipliers. Differentiating its phase shows that the new connection is \(A+\iota_t F\) with \(F=dA\). The Pfaffian is \(q^2N\), so for \(q=\pm1\) and \(N\ne0\) the map \(t\mapsto\iota_t F\) is invertible. Each split weight can therefore absorb its flavor angle with the other flat angles fixed. This is a direct-sum argument, including multiplicities. Arbitrary off-diagonal masses or a fixed inhomogeneous Higgs field require an intertwiner for the joint operator.

The Ward identity for ordinary gauge transformations follows from a different family of unitaries. For any smooth periodic gauge parameter \(\lambda\), \(D_{A+d\lambda}=gD_Ag^{-1}\) with \(g=e^{iq\lambda}\). At neutral mass source \(J\), its multiplication operator commutes with \(g\). Thus any differentiable, gauge-covariantly regulated real spectral functional \(\Gamma(A,J)\) obeys
\[
 D_{d\lambda}\Gamma(A,J)=0,\qquad D_{d\lambda}D_b\Gamma(A,J)=0
\]
for Abelian connection variations \(b\). With distributional currents the first equality is \(\partial_\mu(\delta\Gamma/\delta A_\mu)=0\) by integration by parts on the torus. The differentiated form includes all contact terms of the chosen operator and regulator. It follows from covariance of the regulated functional and does not require cyclic manipulation of divergent traces.

For the magnetic Ward identity, let \(M_k\) multiply by \(e^{2\pi ikX}\), \(k\in\mathbb Z\), and give it a neutral source \(JM_k+\bar J M_k^\dagger\). Pulling the new operator back by \(U_\delta^{-1}\) gives \(U_\delta^{-1}M_kU_\delta=e^{-2\pi ik\delta}M_k\). For the product line and any jointly translated blocks this gives the finite identity
\[
 \Gamma_N(\theta+2\pi N\delta,J,\bar J)
 =\Gamma_N(\theta,J e^{-2\pi ik\delta},\bar J e^{2\pi ik\delta}).
\]
Its differentiable form is \(N\partial_\theta\Gamma_N=-ik(J\partial_J-\bar J\partial_{\bar J})\Gamma_N\). A term \(e^{ih\theta}J^r\bar J^s\) requires \(hN+k(r-s)=0\). Here \(h\) is the holonomy Fourier index and \(k\) is the spatial Fourier index. The condition uses \(h\in\mathbb Z\) from large gauge invariance. The split cross-flux argument above establishes independence at \(J=0\) for separate weight lines. For any additional marked weight the corresponding phase must be derived from its own translation.

At \(J=0\) and nonzero \(N\), every \(\theta\) has exactly the same real-spectrum data as \(\theta=0\). A common heat cutoff, positive mass regulator, or common prescription for excluding zero modes thus yields constant real spectral energy, including when exact zero modes occur. The unregulated massless determinant with a nontrivial kernel vanishes, so a finite logarithm then needs a prescription. The modulus of a Weyl determinant follows from its singular values wherever defined. The Weyl determinant-line phase requires its own measure. At \(N=0\), the connection on the second factor can retain a spectrally detectable flat twist.

## Discrete Ward identities

On the period-\(L\) torus lift the second factor to integer coordinates with
\[
 \psi(x+L,y)=e^{2\pi iqNy/L}\psi(x,y),\qquad
 \psi(x,y+L)=\psi(x,y).
\]
Let \(F_3\psi(x,y)=\psi(x+1,y)\) and \(F_4^\theta\psi(x,y)=e^{-iq(2\pi Nx/L^2+\theta/L)}\psi(x,y+1)\) denote their Abelian parts. The first factor has the same construction with flux \(1\). With \(S\) the pure \(x\)-shift extended across its magnetic seam,
\[
 F_4^{\theta+2\pi N/L}S=SF_4^\theta .
\]
This holds on the cover, hence on the finite section space. The other coordinate hops commute with \(S\). Fixed site-independent weak or color matrices also commute with it. The ordered Abelian fifth hop is \((F_1F_2F_3F_4)^{-1}\) on the Abelian factors, with the prescribed fixed weak or color ordered inverse matrix. Conjugation respects every ordered product, adjoint and inverse. It therefore intertwines the whole five-step kernel \(X=(5-m)I+\sum_{j=1}^5[(\gamma_j-I)F_j+(-\gamma_j-I)F_j^\dagger]/2\), \(m=139/40\), and \(H=\Gamma_5 X\). The same holds for the gapped overlap sign wherever its defining gap exists. No magnetic-background gap assumption is needed for the spectral equivalence of \(H\) itself or positive regulated spectral factors. A large gauge transformation \(e^{2\pi iq y/L}\) establishes period \(2\pi\).

For the local gauge Ward identity use independent forward link angles \(a_i\) in the \(D=d-iqA\) convention, so the added link multiplier is \(e^{-iq a_i}\). With \(T_i\) the site shift and \(T_5=(T_1T_2T_3T_4)^{-1}\), the fifth angle is
\[
 a_5=-T_5(a_1+T_1a_2+T_1T_2a_3+T_1T_2T_3a_4).
\]
For \(a_i=(T_i-1)\lambda\) this telescopes to \(a_5=(T_5-1)\lambda\). With \(C=iq\,\operatorname{diag}\lambda\), the kernel under addition of \(t\,d\lambda\) is \(e^{tC}H e^{-tC}\). The archived source convention uses \(e^{+iq a_i}\) and reverses the two commutators below. With \(G=H^{-1}\) in an invertible region, the connected Hessian of the real Gaussian spectral action \(-\log|\det H|\) for one species is
\[
 D_aD_b\Gamma=\operatorname{Re}\operatorname{Tr}(G H_a G H_b-G H_{ab}).
\]
For \(a=d\lambda\), \(H_a=[C,H]\) and \(H_{ab}=[C,H_b]\). The trace cancellation is \(\operatorname{Tr}(G[C,H]G H_b)=\operatorname{Tr}([G,C]H_b)=\operatorname{Tr}(G[C,H_b])\). This proves the identity species by species with the contact from the same exponential link rule. In a translation-invariant representation of the response the longitudinal Fourier column has entries \(e^{ip_i}-1\), \(1\le i\le4\). The site-gradient identity also holds in the magnetic representation without an ordinary momentum decomposition. Spectral regularizations preserve the finite covariance even at singular \(H\).

With the site multiplier \(M_k=e^{2\pi ikx/L}\), the magnetic identity is
\[
 \Gamma_{N,L}(\theta+2\pi N/L,J,\bar J)
 =\Gamma_{N,L}(\theta,J e^{-2\pi ik/L},\bar J e^{2\pi ik/L}).
\]
Thus \(e^{ih\theta}J^r\bar J^s\) requires \(L\mid hN+k(r-s)\). At \(J=0\) the only possible Fourier indices are multiples of \(L/\gcd(L,N)\). For the cubic probe the two candidate sectors are \((N,|h|)=(1,3),(3,1)\) so \(|hN|=3\). Their unperturbed real spectral coefficient vanishes at every \(L\nmid3\), including periods \(13\) and \(16\). Harmonics satisfying the divisibility condition are allowed by this symmetry and may still vanish dynamically. The finite result concerns this homogeneous magnetic discretization and preserves its seam. The nineteen-site shell requires a separate derivation of its coupling to the torus.

## Coordinate-marked sources and three-family selection

The pinned probe uses the unit positive flavor charge and the rank-\(N\) positive-chirality zero-mode projector \(P_N(\theta)\), with \(N>0\). Set \(D_N=P_N M_1 P_N\) on its range. This gauge-invariant trace observable has \((k,r,s)=(1,3,0)\). The continuum Ward identity forces its Fourier index \(h=-3/N\), so it vanishes unless \(N\mid3\). The explicit theta-basis calculation at the square factor gives eigenvalues \(a_N e^{2\pi ij/N-i\theta/N}\) with \(a_N=e^{-\pi/(2N)}\), \(j=0,\ldots,N-1\). Summing their cubes yields
\[
 \frac1N\operatorname{tr}D_N^3
 ={\bf 1}_{N\mid3}\,e^{-3\pi/(2N)}e^{-3i\theta/N}.
\]
One obtains a separate marked Wilson observable by taking \(W(X)=e^{i(2\pi NX+\theta)}\). For spatial index \(j\) and winding \(w\), \(\int_0^1 e^{-2\pi ijX}W(X)^w\,dX\) equals \({\bf 1}_{j=wN}e^{iw\theta}\). Averaging over the spatial origin of either marked observable removes its nonzero spatial harmonic. [Prime-19 probe][probe] · [Shared phase averaging and free energy][origin]

A conditional Gaussian example inserts the neutral modulation into a massive projected block \(m_0 I\), \(m_0>0\). The coefficient of \(J^3\) in the analytic \(-\log\det(I+(J/m_0)D_N)\) is \(-\operatorname{tr}D_N^3/(3m_0^3)\). Adding the conjugate vertex gives both pure cubic coefficients and mixed ones. For real \(J=\epsilon\) the full cubic term is
\[
 -\frac{2\epsilon^3}{3m_0^3}\Re\operatorname{tr}D_N^3
 -\frac{2\epsilon^3 a_N^2}{m_0^3}\Re\operatorname{tr}D_N .
\]
The second term can be nonzero for \(N=1\). A real source also has lower-order terms. For an invertible unprojected \(K\) the analytic cubic coefficient is \(-\operatorname{Tr}[(K^{-1}M_1)^3]/3\), with a convergent trace or a specified regularization. Projection to the zero modes, division by \(N\), and selection of the pure cubic term require their own prescriptions. A scalar mass density is gauge invariant for a vectorlike pair or with an appropriate Higgs-dressed vertex in a chiral theory.

For the fixed \(T=2048\) and the \(1561\) positive ordinates used in the probe, the source takes \(\theta_\gamma=\gamma\log19\). The earlier interval certificate yields \(405.466550<18/(R_1-R_3)<405.466551\) for the marked scoring convention \(9N+\kappa^2/2+\eta R_N\). The homogeneous real spectral coefficient of the required harmonic is zero before any sampling, regardless of the precision or number of ordinates. Holonomy-independent loop constants may vary with flux. Selecting the physical vacuum in Q2 still requires the full flux comparison, including zero and negative sectors, the microscopic flavor coupling, the chiral measure and a source or joint background that supplies a calculated physical response. This obstruction leaves Q1's gauge thresholds and Higgs hierarchy, Q3's flavor and proton selection, and Q4's gravitational normalization and cosmological ratio open. [Finite probe enclosure][probe] · [Original four questions][four]

## Replay

Run the following command in the archive's replay directory with Python 3. It checks pinned input digests, magnetic seam and large gauge phases, the fifth link and its site-gradient telescoping, the transformation of marked multiplication and the Fourier restrictions. It uses exact integers modulo \(L^2\) for phases and reads the earlier prime-19 certificate as fixed input. The arbitrary-angle and continuum statements follow from the displayed unitaries. [Replay program](ch39-homogeneous-holonomy-ward.py) · [Recorded output](ch39-homogeneous-holonomy-ward.json)

~~~sh
python3 -B ch39-homogeneous-holonomy-ward.py
~~~

[shape]: https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md
[flux]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md
[wilson]: https://github.com/the-omega-institute/trureturing-experiments/blob/db57d859295da66e267e0b32afa5c9bf29a801ad/experiments/ch39-omega-research/replay/ch39-five-step-wilson-current.md
[weyl]: https://github.com/the-omega-institute/trureturing-experiments/blob/7854d20df0e4e1c382dc7c28fecf857b9d9fea50/experiments/ch39-omega-research/replay/ch39-five-step-weyl-phase.md
[probe]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[origin]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-flux-origin-integral.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
