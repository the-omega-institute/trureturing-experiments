# Magnetic shell hopping from the sextic locking vacuum

The sextic locking minima fix the primitive hypercharge weights of all four Weyl representations. Lifting the supplied signed Berry–clock phases through that one cocharacter gives the native magnetic Dirichlet operator. There is an everywhere-defined equivariant polynomial matter hopping with this vacuum restriction. There is a winding obstruction to a continuous scalar-only \(SU(5)\) Wilson link on the full field space and phase circle. The results below are written proofs with a pinned Arb replay of the shell comparison. [Locking potential][locking] · [Signed shell and first zero][shell] · [Replay](replay.py) · [Certificate](certificate.json)

## One cocharacter for all the Weyl fields

Let \(V=\mathbb C^5\), \(E=\wedge^2V\), and \(E_{\mathrm t}=\mathbb C^{10}\) be the target space. Write \(\rho=\wedge^2\). The source scalar pair \(X,Y:E\to E_{\mathrm t}\) transforms under \((a,b,z^k)\) by
\[
(X,Y)\longmapsto(\omega^k bX\rho(a)^\dagger,\ bY\rho(a)^\dagger).
\]
Use \(\mathcal T_X\) for the positive contraction called \(T\) in the sextic potential, to distinguish it from the heavy Weyl field \(T_b\).
\[
\langle v_1,\mathcal T_X v_2\rangle =
 \sum_{k=1}^5\langle X(v_1\wedge e_k),X(v_2\wedge e_k)\rangle .
\]
At every fixed sextic minimum, \(\mathcal T_X=2v^2\Pi_C\) with \(\dim C=3\). For \(W=C^\perp\), \(R=\wedge^2\Pi_C\), and \(U=(X+Y)/v\),
\[
 X=vUR,\qquad Y=vU(I-R),\qquad U^\dagger U=I.
\]
The connected stabilizer consists of \((a,U\rho(a)U^\dagger)\) with \(a\in H=S(U(C)\times U(W))\). Indeed the two stabilizer equations add to \(b U=U\rho(a)\), and then force \(\rho(a)R=R\rho(a)\). Contracting the bivectors in \(\operatorname{im}R\) recovers \(C\). Every \(a\) preserving \(C\) and \(W\) satisfies both equations. [All minima and source transformation law][locking]

A continuous central cocharacter is scalar on each irreducible defining block, so it has the form \(u^\ell\Pi_C+u^m(I-\Pi_C)\), with \(\ell,m\in\mathbb Z\) and \(3\ell+2m=0\). Primitivity gives \((\ell,m)=\pm(-2,3)\). In the orientation \((-2,3)\), set
\[
 g_C(u)=u^{-2}\Pi_C+u^3(I-\Pi_C),\qquad
 \widetilde g(u)=U\rho(g_C(u))U^\dagger .
\]
The choice of orientation agrees with \(q=6Y_{\rm SM}\) in the pinned destination-row hopping. Reversing the circle orientation reverses all the exponents at once. The defining dual conjugates each eigenvalue. Exterior multiplication adds the two defining weights, so \(CC,CW,WW\) have weights \(-4,1,6\) with multiplicities \(3,6,1\). The target fundamental transports this exterior square through \(U\). The source all-left field table therefore gives

| Weyl field | Representation of \(SU(5)\times SU(10)\) | Weight by block |
| --- | --- | --- |
| \(\psi\) | \((\bar5,1)\) | \(C^*:2,\ W^*:-3\) |
| \(S_a\) | \((E,1)\) | \(CC:-4,\ CW:1,\ WW:6\) |
| \(\chi\) | \((1,10_{\mathrm t})\) | \(U(CC):-4,\ U(CW):1,\ U(WW):6\) |
| \(T_b\) | \((1,\overline{10}_{\mathrm t})\) | \(U(CC)^*:4,\ U(CW)^*:-1,\ U(WW)^*:-6\) |

Thus \(\psi\) has \(d^c,L\) and \(\chi\) has \(u^c,Q,e^c\) in the locked theory. Each left-handed \(T_b\) has the dual weights to its \(S_a\) partners. The physical \(6Y_{\rm SM}\) identification is for the given representations and embedding. [Field table and locked charges][fields]

Multiplying \(U\) by a common phase leaves \(\widetilde g\) unchanged. This covers the determinant label of the minima since target \(SU(10)\) acts on the remaining part of \(U\). Under the external \(z\), \(U\) is replaced by \(U(\omega R+I-R)\). The right multiplier commutes with \(\rho(g_C(u))\). For the geometric realization, the shell profiles \(x=f_{19,1}\), \(y=f_{19,0}\) have rotation characters \(\omega,1\). The vacuum generator of the residual symmetry has source part \(A=\omega\Pi_C+I-\Pi_C\), target part \(U B U^\dagger\) with \(B=\operatorname{diag}(I_3,\omega I_6,1)\) in the \(CC,CW,WW\) split, and geometric part \(\mathcal R^{-1}\). Both internal parts commute with the corresponding circle action. The fixed signed transport data are preserved by \(\mathcal R\) on directed edges. [Geometric twist and coordinate rotation][triality]

## Polynomial extension and bond action

For arbitrary complex \(X,Y\), put \(P=\mathcal T_X/(2v^2)\), \(h=\operatorname{tr}(X^\dagger X)/(3v^2)\), and
\[
 L(u)=I+(u^{-2}-1)P+(u^3-1)(hI-P),\qquad D(u)=\wedge^2L(u)-I .
\]
The \(SU(5)\) action on \(\mathcal T_X\) is conjugation, using a change of orthonormal basis in the contraction. The target and the phase of \(X\) drop out. Hence \(L\) conjugates under \(a\), and \(D\) conjugates under \(\rho(a)\). The four matter endomorphisms in a common shell frame are
\[
 K_\psi=\overline{L},\qquad K_S=\wedge^2L,\qquad
 K_\chi=I+\frac{XD X^\dagger+YD Y^\dagger}{v^2},\qquad K_T=\overline{K_\chi}.
\]
The two terms of the target dressing each conjugate under \(b\). Each is invariant under its own scalar phase, including the geometric \(C_3\) twist. Complex conjugation implements covariance on the unitary dual representation even when the endomorphism is singular. These expressions are polynomials in the scalar entries and their conjugates, with fixed coefficients for \(v>0\), and Laurent polynomials in \(u\). They equal the identity at \(u=1\) and at the symmetric scalar origin. At a minimum \(P=\Pi_C\), \(h=1\), and \(D\) commutes with \(R\). The target formula then gives \(K_\chi=\widetilde g\), while \(L=g_C\). Hermitian \(P,hI-P\), the adjoint identity for exterior powers, and the adjoints in the target dressing give \(K(u^{-1})=K(u)^\dagger\) in every representation on \(|u|=1\).

Here \(X,Y\) are the locking amplitudes at a spacetime point, as in the fixed shell profile truncation. A version on arbitrary shell arrays \(X_s,Y_s\) with the common internal gauge action uses \(\sum_s\mathcal T_{X_s}/3\) and \(\sum_s\operatorname{tr}(X_s^\dagger X_s)/3\) in the two definitions of \(P,h\), respectively. In the target dressing use \(\sum_s X_s D X_s^\dagger/3+\sum_s Y_s D Y_s^\dagger/90\) as numerator. The constants are \(\sum |x_s|^2=3\) and \(\sum |y_s|^2=90\). The sums are rotation invariant and avoid division by individual profile values at their zero sites. Substituting \(X_s=x_sX\), \(Y_s=y_sY\) recovers the amplitude formulas exactly. These sums are a polynomial extension in the common internal frame. [Profile norms and truncation][triality]

For a directed shell edge \(i\to j\), let \(u_{ji}\) be the full signed Berry–clock phase and set \(u_{ij}=\overline{u_{ji}}\). The phase includes the chord-200 sign inside the power. With \(w_{ij}\ge0\) and destination rows, the hopping block is \(-w_{ij} K(u_{ji})\). In a common vacuum frame the quadratic form is
\[
 \sum_{\{i,j\}} w_{ij}\|\phi_j-K(u_{ji})\phi_i\|^2 .
\]
It splits into the native graph Laplacians with off-diagonal entries \(-w_{ij}u_{ji}^{q}\). The pinned graph uses unit weights, the nineteen nonnegative lattice points of norm squared \(867\), and squared chords at most \(804\). Grounding \((17,17,17)\) sets its field to zero while keeping the full degrees. Its edge to each other vertex gives the grounded bound \(H_q\ge I\). At \(d=724,804\) the clock steps use \(\gamma[\arccos(1-d/1734)-\arccos(1-244/1734)]\) with the pinned traversal signs. The algebra holds for every \(\gamma\) and uses exactly that phase at the actual first positive zero. [Graph, degree, sign, and clock conventions][shell]

If the same link is expressed in independent frames \(G_i,G_j\) in the given matter representation, the block from \(i\) to \(j\) is \(B_{ji}=G_j K G_i^\dagger\). Equivalently use the endomorphism computed in the destination frame and compose with the reference identification \(J_{ji}=G_jG_i^\dagger\). Any supplied covariant reference transporter can be used in that composition, with its holonomy included in the result. The native operator uses the common reference or its changes of frame. A change of Berry frame \(u_{ji}\mapsto c_j u_{ji}c_i^{-1}\) on the locked graph gives the same conjugation, with \(G_i\) the representation of \(g_C(c_i)\) and its target partner. At arbitrary scalar values \(K\) need only be equivariant as an endomorphism. The reverse block is \(B_{ji}^\dagger\), and an unoriented positive hopping form valid everywhere is
\[
 \sum_{\{i,j\}}\frac{w_{ij}}2
 \left(\|\phi_j-B_{ji}\phi_i\|^2+\|\phi_i-B_{ji}^\dagger\phi_j\|^2\right).
\]
Its cross term gives the stated Hermitian hopping. The two squared norms agree in the unitary vacuum and restore the exact native degrees there. Off vacuum the diagonals include \(B^\dagger B\) and \(BB^\dagger\). This proves positivity of the shell quadratic form. The endpoint identification expresses a choice of common frame, or an externally supplied link. Independent endpoint gauge actions require a bi-equivariant identification. For example, at aligned vacua with only separate endpoint scalars, one endpoint's locked center fixes its scalar data while acting on the corresponding charged matter, so it forces any scalar-only bi-equivariant hopping in these representations to vanish. [Source common shell frame and four-dimensional transport][triality]

## Obstruction at the symmetric origin

Suppose \(F(X,Y,u)\in SU(5)\) is continuous everywhere, is equivariant by source conjugation under the full product group, and equals \(g_C(u)\) for all \(u\in S^1\) at a fixed minimum \((X_0,Y_0)\). The only field arguments here are the locking scalars, with a gauge-inert phase parameter. The locked \(H\) fixes every point \((tX_0,tY_0)\), \(0\le t\le1\). Equivariance forces \(F\) on that ray into
\[
 Z_{SU(5)}(H)=\{\,a\Pi_C+b(I-\Pi_C):a,b\in U(1),\ a^3b^2=1\,\}=g_C(S^1).
\]
The first equality follows from the two inequivalent irreducible defining blocks. The second follows because \(a^3b^2=1\) implies \(g_C(ab)=(a,b)\). At the origin all source \(SU(5)\) fixes the scalars, so \(F(0,0,u)\in Z(SU(5))\) is constant in \(u\). Applying the inverse character \((a,b)\mapsto ab\) to \(F(tX_0,tY_0,u)\) gives a homotopy in \(S^1\) from a constant loop to the identity loop. The degrees \(0\) and \(1\) are different. This uses joint continuity even when the intermediate phase maps are arbitrary loops.

In fact a continuous \(GL(5,\mathbb C)\) extension with these same hypotheses is impossible. The ray centralizer has two nonzero complex scalar coordinates with endpoint degrees \((-2,3)\), whereas at the origin the degrees must be equal by scalarity. In the displayed polynomial the singularity can be seen at \(u=-1,\ t^2=1/2\), where \(L=\Pi_C\). The obstruction uses a full circle and a scalar-only ray, with no extra link or directional field that changes its stabilizer. A discrete set of phases alone carries no loop degree.

For \(\mu_N\subset S^1\), choosing any real lift \(\theta_u\) for each phase gives continuous equivariant \(SU(5)\) values \(\exp(i\theta_u[-5P+(\operatorname{tr}P)I])\), agreeing with the vacuum and regular at the origin. If the extension must also be a group homomorphism at every scalar point, its values on a generator along the ray must lie in the finite \(N\)-torsion subgroup of the ray centralizer. Continuity forces the generator value to be fixed and central at the origin. This is possible precisely when \(N\mid 5\), since \(u^{-2}=u^3\) then and a constant-in-fields cocharacter on \(\mu_N\) supplies the extension. For the weaker condition \(F(u^{-1})=F(u)^\dagger\), an odd \(N\) permits paired opposite lifts, with lift zero at \(1\). Even \(N\) requires the value at \(-1\) to square to \(I\) along the ray. Its vacuum value is the nonidentity order-two element, whereas the center at the origin has order five. Continuity inside the ray centralizer precludes this condition for even \(N\). This last restriction concerns reversing by evaluating the same map on the inverse phase. A chosen oriented bond with a separately defined adjoint reverse has no such finite-set requirement.

## Scope of the microscopic claim

The fixed sextic potential determines the lock and hence the primitive weights. The pinned action gives continuous gauge covariant derivatives, the specified Yukawa bridge, and a free Wilson construction with its shell carrier and mass projector supplied. The later magnetic calculations take the signed Berry–clock phase and its hypercharge powers as inputs. The locking potential and gauge covariance alone leave both the unit phase lift and higher scalar insertions open. For example \(K(u)=I\) and substitution \(u\mapsto u^k\) are equivariant prescriptions too. The coupling here chooses the primitive identification with the supplied phase and a positive quadratic extension. It does not fix its strength relative to the other terms. [Locking action][locking] · [Free Wilson input and shell leakage][triality] · [Charged cubic prescription][shell]

The pinned OmegaMath results establish injectivity of the rational Cayley nodes, even up to the specified rational equivalence, and the normalized rational Laurent kernel's pointwise range \([0,1]\) under the two unit-node hypotheses. Those statements concern their own rational carrier and kernel. The Berry–clock phases here use the pinned graph and actual zeta zero. No map from the rational nodes to that physical phase input, or action principle selecting the above coupling, enters the proof. The locking and winding arguments are written mathematics. [Cayley node injectivity][cayley] · [Laurent kernel bounds][laurent]

| Original question | What this result fixes and what is still required |
| --- | --- |
| Q1 — gauge unification, Higgs mass, electroweak scale | Fixes the relative weights in charged shell hopping. The heavy spectrum and the two-loop thresholds, Higgs pole mass and \(v/M_P\) still require a common action and physical matching. |
| Q2 — three interacting chiral generations | Supplies equivariant matter transport in the chosen field representations. The carrier, chirality, interacting measure, mirror exclusion and index forcing three remain to be derived. The full-shell nine-left-family obstruction at fixed heavy multiplicity remains relevant. |
| Q3 — flavor, CKM and proton stability | The hopping is compatible with the residual \(C_3\). The source exhibits leakage from the selected three arithmetic lines under the uncompressed magnetic hopping. Deriving physical flavor and a measure supporting the proton selection rule remains open. |
| Q4 — spin two, Newton constant and cosmological constant | Supplies the charge dependence of a possible matter quadratic form. The absolute normalization, metric action and graviton pole, \(G_N\) and the absolute cosmological term remain open. |

The count for deriving all four from the original common action without post hoc fitting is **0/4**. [Original four questions][questions] · [First-zero comparison and open inputs][shell] · [Product-group anomaly][fields]

## Replay

From an experiment-repository checkout containing the pinned commits, run with Python 3.12 and `python-flint==0.9.0`.
~~~sh
lab=experiments/ch39-omega-research/standalone/ch39-locking-magnetic-cocharacter
python3 -B "$lab/replay.py" --repo . | diff -u "$lab/certificate.json" -
python3 -B "$lab/replay.py" --repo . --precision 320 | diff -u "$lab/certificate.json" -
~~~

The program uses the pinned first-zero routine with Hardy signs and full-strip counts. In units \(v=1\) it checks the target polynomial and the three other representation blocks against the native operators in both row directions on every bond at both height signs. The 2,160 matrix comparisons use Arb enclosures and include the dual heavy representation. It also checks sample changes of independent frames and both scalar phases, the symmetric origin and the singular ray value. The analytic identities supply the claims for arbitrary fields and circle parameters.

[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E4%BF%9D%E7%95%99%E5%A3%B3%E4%B8%89%E9%87%8D%E7%9B%B8%E4%BD%8D%E7%9A%84%E8%89%B2%E5%BC%B1%E7%9C%9F%E7%A9%BA%E4%B8%8E%E5%85%AD%E6%AC%A1%E5%8A%BF
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/18afa155fb8aef53b445b94477bfd0c53e9a4007/experiments/ch39-omega-research/standalone/ch39-product-cubic-anomaly/README.md
[cayley]: https://github.com/the-omega-institute/omegamath/blob/035faf8f04ce4f6efb71e38065192ae08d526681/src/OmegaMath/Matrix/LagrangeSchur/RationalCayleyNodeInjective.lean
[laurent]: https://github.com/the-omega-institute/omegamath/blob/035faf8f04ce4f6efb71e38065192ae08d526681/src/OmegaMath/Matrix/LagrangeSchur/RationalLaurentKernelRange.lean
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
