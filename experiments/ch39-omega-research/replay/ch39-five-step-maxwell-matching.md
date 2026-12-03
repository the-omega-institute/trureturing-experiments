# Which original plaquette families determine the Maxwell curvature?

Five families suffice on the original reduced-link lattice \((\mathbb Z/L)^4\) for every common period \(L\ge2\). Exactly twelve five-family sets suffice, the twelve spanning five-cycles on the direction labels \(1,\ldots,5\). The two containing both \(12\) and \(15\) are
\[
\{12,15,23,34,45\},\qquad \{12,15,24,34,35\}.
\]
For a subset of any size, the criterion is that the **omitted** families contain neither a triangle nor a four-cycle. At \(L=16\) a passing set has all \(196{,}605\) real curvature directions. The \(\gamma_{35}\) Maxwell quadratic form itself requires all ten families as separately weighted local squares. Every passing set recovers the form by reconstructing the ten phase fields and applying the original weights. These are written algebraic results, with an exact complex Fourier replay at \(L=16\). [Fixed original model and positivity certificate][prior]

## The reduced-link symbol

Keep the four independent real lifted hypercharge links, the original background \((U,V,U^{-1},V^{-1},[U,V]^{-1})\), and the ordered fifth link. The fifth direction is \(e_5=-e_1-e_2-e_3-e_4\). Write \(T_j\) for the corresponding shifts. The inverse ordered path from \(x+e_5\) to \(x\) gives
\[
A_5=-T_5(A_1+T_1 A_2+T_1T_2 A_3+T_1T_2T_3 A_4).
\]
The only rows considered are all translates of the ten squares \(\Phi_{ij}=(T_i-1)A_j-(T_j-1)A_i\) for \(i<j\). At \(\gamma_{35}\) the original unit stiffness and the normalized charge-one \(Q\) character at trivial color give the Hessian quadratic form
\[
\mathcal Q(A)=\sum_x\sum_{i<j} w_{ij}|\Phi_{ij}(x)|^2,\qquad
w_{ij}=\tfrac12\operatorname{Tr} P_{ij}^{\rm weak}(\gamma_{35})>0.178 .
\]
Here \(\mathcal Q\) is the second variation, so the quadratic term in the Taylor expansion is \(\mathcal Q/2\). The cited replay evaluates the actual \(\gamma_{35}\) and each weight with Arb. [Original square paths][wiring] · [Pinned local phase model][prior] · [Pinned interval data][weights]

Let \(r_i\) be the complex shift eigenvalue, \(r_5=(r_1r_2r_3r_4)^{-1}\), \(d_i=r_i-1\), and \(c_i=r_1\cdots r_{i-1}\) with \(c_1=1\). The link amplitudes \(a_i\) satisfy \(\sum_i c_i a_i=0\). This closure is the equation from the ordered path, including \(c_5=r_5^{-1}\). Telescoping gives \(\sum_i c_i d_i=0\). The phase amplitudes are \(f_{ij}=d_i a_j-d_j a_i\), with \(f_{ji}=-f_{ij}\). At each nonzero frequency the full kernel is exactly the line \(a\in\mathbb C d\). The zero-frequency kernel consists of all four independent constants. Complexification of the real map preserves rank, so the real full rank is \(3(L^4-1)\) and the kernel consists of real site gradients and four constants. At \(L=1\) all phase fields vanish for every subset.

## All separating subsets and explicit failures

Let \(G\) be the graph of retained families and \(H=K_5\setminus G\) the graph of omitted ones. For a nonzero frequency put \(S=\{i:d_i\ne0\}\). It has at least two elements because \(\prod_i r_i=1\). In the kernel of the retained rows, each component \(C\) of \(G[S]\) has its own constant \(b_C=a_i/d_i\). Outside \(S\), a vertex with a \(G\)-neighbor in \(S\) has \(a_j=0\). Let \(Z\) be the other vertices outside \(S\). Before imposing the fifth-link equation, these give independent variables \(b_C\) and \(a_j\) for \(j\in Z\). Closure imposes the one equation
\[
\sum_C \Big(\sum_{i\in C}c_i d_i\Big)b_C+\sum_{j\in Z}c_j a_j=0.
\]

Suppose \(H\) has neither a triangle nor a four-cycle. If \(Z\) is nonempty, each of its vertices is joined in \(H\) to all of \(S\). Two such vertices would give a four-cycle using two vertices of \(S\). A triangle would occur if any two vertices of \(S\) were joined in \(H\). Thus \(|Z|=1\), \(G[S]\) is complete, and closure eliminates the one extra variable since \(c_j\ne0\). If \(Z\) is empty and \(G[S]\) is connected, only the gauge variable remains. If \(Z\) is empty and \(G[S]\) is disconnected, every cross-component edge is in \(H\). Three components would give a triangle. Two components each of size at least two would give a four-cycle. There are therefore two components and one is a singleton \(i\). Its closure coefficient \(c_i d_i\) is nonzero, and closure identifies the two component ratios by \(\sum_i c_i d_i=0\). In all cases the retained kernel is the gauge line.

For the converse take any \(L\ge2\), \(z=e^{2\pi i/L}\), \(r_i=z\), \(r_j=z^{-1}\), with all other \(r\)'s equal to one. These five values always define an original four-dimensional character, including when \(i\) or \(j\) is 5. Use \(x_a=c_a a_a\) for the amplitudes. For an omitted triangle \((i,j,k)\) set \(x_i=-1,\ x_k=1\), with all others zero. Closure holds and the only possibly nonzero phases lie on the triangle. In particular \(f_{ik}=d_i/c_k\) in the indicated orientation. For an omitted four-cycle \((i,k,j,l)\), set \(x_k=1,\ x_l=-1\), with all others zero. The only nonzero phases are on the four-cycle, and again \(f_{ik}=d_i/c_k\). For \(L=2\) both tests are real. For \(L>2\) take real parts of the field times its character. It has nonzero curvature because the character and its conjugate are distinct. These constructions give a field killed by every retained row whenever the omitted graph contains a short cycle. By scaling it one obtains arbitrarily small deformations with identical retained readings and strictly positive full quadratic action.

A graph on five vertices without a triangle or four-cycle is a forest or a spanning five-cycle. A forest has at most four edges. The complement of a spanning five-cycle is another spanning five-cycle, which proves the minimum and lists all minimizers by their cycle edges. Removing any retained edge from such a minimizer creates a triangle in the omitted graph and admits the explicit triangle witness above. The two prescribed edges force the two neighbors of vertex 1 to be 2 and 5, leaving the two orders of 3 and 4 along the connecting path.

| Retained families | Passing subsets | Passing with \(12,15\) |
| --- | ---: | ---: |
| 0–4 | 0 | 0 |
| 5 | 12 | 2 |
| 6 | 125 | 40 |
| 7 | 110 | 51 |
| 8 | 45 | 28 |
| 9 | 10 | 8 |
| 10 | 1 | 1 |

## Local weights and reconstruction of the full action

Allow any real weight on each retained local square and set the weight of a missing family to zero. Even site-dependent weights cannot give the full quadratic form on a proper subset. If such an identity held, averaging its translates would give the same identity with constant weights. For constant weights let \(\delta_{ij}\) be the proposed weight minus the original weight. An equality of global real quadratic forms implies equality of their Hermitian Fourier forms by polarization and complexification.

Fix \(i<j\) and use the two-direction frequency from the failure test. The \(x_k\) on the three off-support directions are free. The other two satisfy \(x_i+x_j=-\sum_{k\notin\{i,j\}}x_k\). Since \(c_i d_i=-c_j d_j\) and \(|c_i|=|c_j|=1\), the difference of the two forms at this frequency, divided by \(|d_i|^2\), is
\[
\delta_{ij}\left|\sum_{k\notin\{i,j\}} x_k\right|^2
+\sum_{k\notin\{i,j\}}(\delta_{ik}+\delta_{jk})|x_k|^2,
\]
where the coefficients on unordered edges are read symmetrically. On distinct off-support directions \(k,l\), compare \((x_k,x_l)=(1,1)\) with \((1,-1)\), with the third entry zero. All row squares except \(ij\) agree. The difference is \(4|d_i|^2\delta_{ij}\). Each \(\delta_{ij}\) is therefore zero, including the coefficient of any omitted row. This isolates every positive original weight even if the proposed weights may have either sign.

For a separating set \(G\), let \(R_G(r)\) be its row matrix acting on the four independent amplitudes, and \(R_{\rm all}(r)\) the matrix of all ten rows after the same closure. If \(m(r)=R_G(r)a\), the entire phase vector is
\[
f(r)=R_{\rm all}(r)R_G(r)^\dagger m(r),
\]
with \({}^\dagger\) denoting the Moore–Penrose inverse. At the zero character put \(f=0\). The discarded component is in the common kernel. With a unitary Fourier transform, substituting into \(\sum_r f(r)^* \operatorname{diag}(w) f(r)\) gives exactly \(\mathcal Q\). This is a positive quadratic form on the retained phase measurements and uses the known weights without fitting. The input is the lifted signed phase field, which the normalized charged complex trace reads to first order at zero phase. A sitewise real-trace deficit by itself loses the sign.

Some such reconstructions use only a bounded number of shifts. The identities \(\sum_j c_j f_{ij}=0\) hold for each \(i\) by closure. If \(H\) is a forest, solve them at successive leaves for the omitted edges. Each coefficient \(c_j\) is a single invertible shift. The result is a local formula mixing retained channels, followed by the original weighted squares.

For a five-family minimum the omitted graph is a cycle. In this case even a mixed quadratic on the retained phase fields cannot have bounded stencil radius uniformly in \(L\). To see this, average over translations and observe that the equality after substituting the incidence matrices is an equality of matrix Laurent polynomials for a period larger than the stencil's degree width. Indeed the distinct monomials of bounded width are independent on the four-dimensional frequency grid once the period exceeds that width in each variable. This argument also permits coefficients that depend on \(L\). Taking the limit along \(r_i=\exp(i\epsilon u_i)\), with \(u_5=-\sum_{i=1}^4 u_i\), the leading curvatures \(f/(i\epsilon)\) run through all \(u\wedge v\) in \(\bigwedge^2 W\) for \(W=\{v\in\mathbb R^5:\sum_i v_i=0\}\). A bounded stencil gives a constant symmetric form on the five measured amplitudes at this order.

The coordinates \(f_{ij}\) for \(i,j\le4\) determine a tensor in \(\bigwedge^2 W\) since \(f_{i5}=-\sum_{j\le4}f_{ij}\). A quadratic vanishing on all simple tensors is a multiple of
\[
P(f)= f_{12}f_{34}-f_{13}f_{24}+f_{14}f_{23}.
\]
One sees this by testing a single basis bivector and the sum of two sharing an index, leaving only the three displayed products. Testing \((e_1+e_3)\wedge(e_2+e_4)\) and \((e_1+e_2)\wedge(e_3+e_4)\) in the projected four coordinates fixes their ratios. Relabel the directions so the omitted cycle is \(1,2,3,4,5,1\). Take the oriented unit circulation \(h\) on that cycle and \(g\) on the retained cycle \(1,3,5,2,4,1\). They belong to \(\bigwedge^2 W\). The measured form and the full weighted diagonal form both have zero cross term on \(h,g\), by disjoint supports and the vanishing measured vector of \(h\). But \(P(h+g)-P(h)-P(g)=-1\) with the specified orientations. Thus the difference of the forms must be the zero multiple of \(P\). On \(h\) alone the difference is strictly positive. This contradiction rules out a uniformly bounded stencil for the five-family quadratic. Fourier reconstruction remains exact on each finite torus.

## What an additional physical source would measure

Keeping \(12,15\) requires three more spatially resolved **loop phase measurements**. In the first minimum these are the charge-one Wilson loops on \(23,34,45\) at every translation. In the second they are those on \(24,34,35\). In the given charged Wilson extension an independently prescribed external hypercharge link background provides the source for each of these path integrals. For a separate test source \(\eta_{ij}(x)\) coupled to a specified loop, the normalized complex trace responds as \(c_{ij}(t)\exp(i(\Phi_{ij}(x)+\eta_{ij}(x)))\), with \(c_{ij}(t)=\tfrac12\operatorname{Tr}P_{ij}^{\rm weak}(t)\). Its imaginary first derivative, or the second derivative of its real deficit at zero source, measures \(c_{ij}(t)\). The original weak transport on the shell supplies the independently defined function \(c_{ij}(t)\). The path occurrence and external charge-one source supply the phase measurement. To make a prime-resolved coefficient for that measurement one must apply the original corrected zero readout with its specified carriers and window to that function. [Charge normalization and sourced Hessian][prior] · [Weak transport][wiring] · [Corrected arithmetic readout][band]

Distinct local measurements can share the same ordinate dependence. For unit quaternions \(u,v\) the scalar part of their commutator is \(1-2|\operatorname{Im}u\times\operatorname{Im}v|^2\). Inverting either leaves that value fixed. Thus \(12,14,23,34\) have the same half-trace, \(15,35\) have the same half-trace, \(25,45\) have the same half-trace, and \(13,24\) have constant half-trace one. With common carrier and window, identical functions give identical corrected arithmetic coefficient rows. In the second minimum the only additional type is the constant half-trace on \(24\), whose corrected coefficients are \(\Lambda(m)\) in the pinned narrow band. The local curvature separation comes from the different signed phase occurrences. Above the prescribed two-source contact, the rank of the original arithmetic readout and the ranks of the phase maps refer to these different operations. [Pinned constant-row and contact convention][prior]

This resolves Q1's bare local hypercharge matching test conditional on the original fixed background, charged Wilson extension, and positive stiffness. A physical inverse-coupling threshold requires the transverse connected gauge-current two-point function of the same microscopic action with an independently fixed spectrum, external momentum, physical scale, regulator, and subtraction. The existing Dirac threshold calculations use separate specified spectra and vertices. Deriving those inputs and the Higgs potential from the same action remains open. The result imposes no chiral measure or family selection for Q2, gives no Yukawa or baryon coefficients for Q3, and supplies no Lorentzian spin-two or cosmological dynamics for Q4. [Example of an independently specified polarization measurement][polarization] · [Original four questions][four]

## Exact replay

Run **python3 -B ch39-five-step-maxwell-matching.py** in the replay directory. The Python standard-library program checks the pinned positivity data digest and rebuilds the integer incidence rows by walking the original squares, including ordered fifth-edge expansion. For \(L=16\) it tests minors in \(\mathbb Z[\zeta_{16}]\) using \(\zeta_{16}^8=-1\). The polynomial \(X^8+1\) is the cyclotomic minimal polynomial, so a reduced integer coefficient vector vanishes exactly when the complex minor does. The program classifies all 1,024 subsets first using the 15 nonzero binary characters. It then tests each passing inclusion-minimal subset at every nonzero Galois orbit of sixteenth-root characters. Supersets retain those nonzero minors. It verifies that the cycle criterion agrees with the independent minor calculation, and outputs explicit real binary witnesses for every omitted triangle or four-cycle and contrasts isolating each original weight. [Replay](ch39-five-step-maxwell-matching.py) · [Reference output](ch39-five-step-maxwell-matching.json)

[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/cbee7c1dca55196ca0df07180ae6517696f3058a/experiments/ch39-omega-research/replay/ch39-two-wilson-local-hypercharge.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/cbee7c1dca55196ca0df07180ae6517696f3058a/experiments/ch39-omega-research/replay/ch39-two-wilson-local-hypercharge.json
[wiring]: 五步弱联络的方环读数与零模球面分类.md
[band]: ch39-two-wilson-prime-bandwidth.md
[polarization]: ch39-spacelike-vacuum-polarization-dirac-thresholds.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
