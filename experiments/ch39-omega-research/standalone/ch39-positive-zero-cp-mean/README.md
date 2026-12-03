# Positive-zero CP mean on the directed cubic shell

The first two positive zeta ordinates give opposite signs for the directed cubic quark invariant on the positive spectral spaces of the grounded nineteen-site Behrend shell. The unweighted mean of the invariant tends to zero over actual positive ordinates with analytic multiplicity. Finite prefixes have either sign. The strict positive preparation with the pinned prime‑19 window gives a negative mean at both of its published cutoffs and for the full fixed-window law. The arithmetic flavor frame instead gives zero pointwise on its simple-spectrum domain. The results use a written proof and outward Arb/ACB enclosures. [Directed cubic Higgs source][higgs] · [Prime‑19 window][window] · [Certificate](certificate.json) · [Replay](replay.py)

## Operator and domain

Use destination rows, \(R(x,y,z)=(y,z,x)\), its \(\omega=e^{2\pi i/3}\) character, and the locked source \(B=-5ee^{\mathsf T}\) on the orbit of \((13,13,23)\). The grounded character block \(H_q(z)\) is Hermitian. It uses the signed Berry links raised to the integer charge \(q\) along with their clock monomials. For \(z=(U,V)\) the clock ray is
\[
 z(t)=(e^{it\alpha},e^{it\beta}),\qquad
 (\alpha,\beta)=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244}),\qquad
 \theta_d=\arccos(1-d/1734).
\]
An overbar on \(z\) acts by inversion. Let \(T\) exchange the first two coordinates and conjugate the site coefficients. The exact edge identities imply \(TH_q(z)T^{-1}=H_q(\bar z)\) on this character. Set \(D_q(z)=H_q(z)^3-H_q(\bar z)^3\), so \(D_q(\bar z)=-D_q(z)=TD_q(z)T^{-1}\). Its inertia is \((3,3,0)\) wherever \(\det D_q\ne0\). In the singular case its positive and negative ranks are equal and both at most two. The projector onto the strict positive spectrum is real analytic locally wherever \(\det D_q\ne0\), by a contour separating positive from negative eigenvalues. Internal repetitions within either sign are allowed. [Common cubic and orientation][common] · [Exact shell symmetries][density]

For each \(r\in\{-4,2\}\), use \(L=H_1^{\mathsf T}\), \(N=H_r\), and the reflection-odd cubic derivative
\[
 W_r(z)=\big(L^2 B+LBN+BN^2\big)(z)
        -\big(L^2 B+LBN+BN^2\big)(\bar z).
\]
Here \(W_r\) is a matrix vertex. The scalar preparation weight is written \(W(t)\) below. For orthonormal positive frames \(E_q\) define \(Y_r=E_1^{\mathsf T}W_r E_r\), with both left sectors using the same frame. The left mass operator is \(K_r=\bar Y_rY_r^{\mathsf T}\). With the mass-squared eigenvalues ordered increasingly, the CKM Jarlskog invariant is
\[
 J_{\mathbf q}(z)=\Im\operatorname{Tr}(P_uP_dP_cP_s),\qquad
 \mathbf q=(1,-4,2).
\]
The projectors are the two lightest rank-one projectors of each \(K_r\). Changes of frame act by common left unitary conjugation on these operators. The domain consists of the torus points where the three \(D_q\) are invertible and both \(K_r\) have simple spectra. An isolated zero mass is compatible with the definition. A repeated mass makes the affected ordered flavor projectors ambiguous. Their interpolation denominators are products of eigenvalue gaps. The unnormalized determinant of the mass commutator remains defined there and vanishes at a repeated mass. In a basis diagonalizing one mass operator, each commutator entry has the corresponding eigenvalue difference as a factor. Its determinant has the three pairwise differences as factors. Diagonalizing the other operator gives the other three. The invariant stays bounded on its domain. The unitary three-flavor parametrization gives \(|J|\le 1/(6\sqrt3)<1/10\), since \(s_{12}c_{12},s_{23}c_{23}\le1/2\) and \(s_{13}c_{13}^2\le2/(3\sqrt3)\). Any poles introduced by the interpolation formula have bounded readouts from within the domain. The definition here fixes the cited cubic, charges, current and orientation. The density argument for another charge tuple needs its own nonvanishing witnesses. For example, charge zero makes the cubic difference identically zero. [Higgs and CKM conventions][higgs]

Write \(T=S\mathsf K\) in the reduced coordinates, where \(\mathsf K\) conjugates coefficients. The source satisfies \(B=\bar S\bar B S^\dagger\). Thus \(W_r(\bar z)=\bar S\overline{W_r(z)}S^\dagger\). The frames \(S\bar E_q(z)\) are valid positive frames at \(\bar z\) because \(D_q(\bar z)=TD_q(z)T^{-1}\). In these frames \(Y_r(\bar z)=\overline{Y_r(z)}\), so \(J_{\mathbf q}(\bar z)=-J_{\mathbf q}(z)\). The physical domain is inversion-invariant. At fixed points of inversion every \(D_q\) vanishes. On the separate arithmetic flavor frame the two directed mass operators are real in \(T\)-real coordinates, which gives the exact zero there. [Arithmetic frame and antiunitary][common] · [Directed Higgs source][higgs]

## Exceptional set

Write \(G=\overline{\{z(t):t\in\mathbb R\}}\). It is a connected torus, and all the entries of \(D_q,W_r\) are Laurent polynomials on it. For each charge, the characteristic discriminant of \(D_q\) and its determinant are Laurent polynomials. Both are nonzero at the first actual zero by disjoint spectral balls with three eigenvalues of each sign. The discriminant for \(D_q\) is used here to bound an exceptional set. Invertibility suffices for a well-defined sign projector.

To control mass collisions on every component, take all 20 triples of eigenline projectors for each simple six-dimensional block. For a left choice \(P\) and a right choice \(Q\) form
\[
 A=P\overline{W_r}\,\overline Q\, W_r^{\mathsf T}P.
\]
This is the embedding of \(K_r\) into the left six-dimensional space for those choices. Its characteristic polynomial on \(\operatorname{im}P\) is \(x^3-e_1x^2+e_2x-e_3\), with \(e_i\) given by the first three trace powers of \(A\) via Newton's identities. For each \(r\) multiply the 400 cubic discriminants, one per pair of triples. The eigenline formula \(\prod_{j\ne i}(D_q-\lambda_j I)/(\lambda_i-\lambda_j)\) makes this product rational in the eigenvalues. Multiplication by a sufficiently large power of each \(D_q\) discriminant clears the denominators. The resulting polynomial is separately symmetric in the two sets of eigenvalues. This remains true with conjugated projectors because the eigenvalues are real. Expressing the polynomial in elementary symmetric functions gives a Laurent polynomial in the clocks. The replay certifies all 400 factors strictly positive at the first actual zero for each sector. The Laurent polynomial is therefore nonzero on \(G\). Testing every choice supplies a witness beyond the physically selected triples at one point. [All-choice witness](certificate.json)

The zero loci of these finitely many nonzero restricted Laurent polynomials form a closed Haar-null set \(Z\) containing the physical degeneracies. One proof parametrizes \(G\) as a torus and applies Fubini by treating a nonzero Laurent polynomial as a polynomial in one circle variable, then inducting on its nonzero coefficients. Along the real clock ray the corresponding analytic functions are nonzero at the first ordinate, so their zero sets are discrete on bounded real intervals. The proof allows an actual zero ordinate to lie on one of them. Use the inversion-symmetric extension \(J_{\mathbf q}=0\) at undefined points. Any bounded assignment there has the same natural-density mean. The full physical domain is open, and the invariant is continuous there. Near \(z=(1,1)\) all the \(D_q\) and \(W_r\) tend to zero. A density-one domain therefore gives no uniform positive gap, since every neighborhood of the identity in \(G\) has positive Haar measure. [Cubic density and small gaps][density]

## Positive-ordinate limit and orientation

For fixed \(\nu\ne0\), Landau's formula with the fixed-frequency ordinate transfer gives
\[
 \sum_{0<\gamma\le X}e^{i\nu\gamma}
 =-\frac{\Lambda(e^\nu)}{2\pi e^{\nu/2}}X+O_\nu(X/\log X)
 \quad(\nu>0).
\]
Conjugation supplies negative \(\nu\). The counted ordinates are the imaginary parts of all nontrivial zeta zeros with analytic multiplicity. Dividing by \(N(X)\sim X\log X/(2\pi)\) sends every nonconstant character \(U^kV^\ell\) restricted to \(G\) to zero. Characters of frequency zero equal one on \(G\). Weyl's criterion therefore gives Haar measure \(m_G\) using positive heights alone and permits relations between \(\alpha,\beta\). The closed-set bound implies that \(Z\) is sampled with density zero. The conclusion for cutoff means also holds for first-\(N\) means, since the count jump at any one height is \(o(N(X))\) by the zero-count asymptotic. [Ordinate transfer and Haar proof][density]

A bounded function continuous \(m_G\)-almost everywhere has convergent empirical mean by weak convergence. An odd function of this kind has integral zero by inversion invariance of Haar measure. This includes \(J_{\mathbf q}\) and gives the same conclusion on every multiplicity-weighted density-one subsequence. For a single periodic clock, apply the same character proof with frequencies \(2\pi k/\text{period}\). Bounded odd periodic functions need a regularity assumption. For a period avoiding \((\gamma_n+\gamma_m)/k\) for all positive integers \(n,m,k\), the countable set of positive ordinate phases and its inverse are disjoint. Taking their indicators with opposite signs gives an odd bounded periodic function with Haar integral zero and empirical mean one.

For pair-even bare masses \(b_n\) and nonnegative preparation coefficients \(p_n^\pm\) at the two signs of height, the CP numerator is \(\sum_n b_n(p_n^+-p_n^-)J_{\mathbf q}(z(\gamma_n))\). Equal signed preparation cancels every pair exactly. Strictly positive-height preparation retains only \(p_n^+\) and can give a nonzero finite mean with pair-even bare weights. Natural-density cancellation uses the unweighted law or a bounded regular inversion-even density on \(G\) with positive integral. Arbitrary pair-even index weights need their own limiting distribution.

An oriented clock cut can also give a nonzero limiting conditional mean. Choose a neighborhood of the second-zero phase on which \(J_{\mathbf q}\) has a positive lower bound. A sufficiently small metric ball inside this neighborhood can be chosen with Haar-null boundary, since at most countably many radii have a positive-measure sphere. Its positive measure gives a positive conditional Haar mean. The inverted ball gives the opposite mean. In general the Haar integral of a clock weight \(a\) times \(J\) depends on \((a(z)-a(\bar z))/2\). The finite mixed statistic \(W(t)\sin(t\log19)J_{\mathbf q}(z(t))\) is pair-even and has nonzero certified sums at the published cutoffs. The unweighted natural-density mean of the product \(\sin(t\log19)J_{\mathbf q}(z(t))\) is zero. To see the distinction, \(\exp(i\alpha)\) and \(\exp(i\beta)\) are algebraic, whereas \(19^{ik}\) is transcendental for any nonzero integer \(k\) by Gelfond–Schneider. No joint clock relation has a nonzero \(\log19\) coefficient. The enlarged clock has Haar law \(m_G\) times circle Haar, and the sine has circle integral zero.

## Signs and the fixed prime‑19 window

The scalar weight is
\[
 W(t)=\operatorname{sinc}^4((t-1024)/128)
      +\operatorname{sinc}^4((t+1024)/128).
\]
The two sets of real zeros of its summands are disjoint, as a simultaneous zero would require \(16\) to be an integer multiple of \(\pi\). Thus \(W>0\) on the real axis. The replay uses actual positive ordinates and a full-strip count at each cutoff. It compares the original and precompressed hopping evaluations for both signed heights at zeros 1 and 2. There, \(J_{\mathbf q}(\gamma_1)\simeq-5.7639280\,10^{-11}\) and \(J_{\mathbf q}(\gamma_2)\simeq+4.9542024\,10^{-11}\). Direct evaluation on the reflected positive spaces encloses the opposite values. The certificate gives every individual and cumulative sign for \(1\le N\le17905\). The first two cumulative signs are negative for both laws, and the third is positive for both. A universal finite first-\(N\) sign would fail even at \(N=3\). [Outward enclosures and all prefix signs](certificate.json)

| Cutoff | First \(N\) | Unweighted mean | \(W\)-weighted mean | \(W\)-weighted mean of \(J\sin(t\log19)\) |
| ---: | ---: | ---: | ---: | ---: |
| — | 1 | -5.7639280E-11 | -5.7639280E-11 | +4.0459871E-11 |
| — | 2 | -4.0486283E-12 | -4.6149021E-12 | +7.4191763E-13 |
| — | 3 | +8.6856262E-8 | +8.5315238E-8 | -8.3870088E-8 |
| 2048 | 1561 | -1.4140224E-8 | -2.1764616E-8 | +2.3497967E-8 |
| 8192 | 8049 | -8.9580432E-9 | -2.1762139E-8 | +2.3493589E-8 |
| 16384 | 17905 | -5.8380172E-9 | -2.1762123E-8 | +2.3493574E-8 |

Since \(W(t)=O(t^{-4})\) and \(N(t)=O(t\log t)\), fixed-\(W\) normalization has finite mass and retains weight on low heights as the cutoff increases. The pinned Guinand–Weil computation bounds the full even window mass \(D_*=\sum_\rho W((\rho-1/2)/i)\) on complex zero parameters. Published finite line verification through \(V=2^{40}\) and the pinned real and strip bounds beyond \(V\) give \(2\sum_{\gamma>0}W(\gamma)\le D_*+3E(V)\), using the source's paired real tail bound \(E(V)\). Subtract the directly certified paired mass through \(T=16384\). This gives a positive upper bound on the remaining one-sided real mass, which bounds the absolute omitted CP and mixed numerators by one tenth that mass. These bounds also cover deleting undefined ordinates in that tail or assigning them any values within the stated bound. The even explicit formula supplies the tail mass. The sign information comes from evaluating the directed cubic, independently of the negative prime term for the neutral site's cosine return. [Window identity and tail estimates][window]

The one-sided omitted mass is at most \(0.000020663692\). The full fixed-window mean lies in \([-3.1281364E-8,-1.2242882E-8]\). The full fixed-window mean of \(J\sin(t\log19)\) lies in \([1.3974332E-8,3.3012815E-8]\). [Finite and tail enclosures](certificate.json)

## Replay and the four questions

Use Python 3.12.13 and `python-flint==0.9.0` with FLINT 3.6.0. The inputs are the cited immutable Git objects. The script verifies the Higgs and window source digests and the pinned Higgs loader verifies the shell data. The finite certificate uses integer interval endpoints scaled by \(10^{-25}\), with separate units for the fixed-\(W\) tail and means. It records individual and cumulative signs from independent interval calculations on the consecutive actual zeros.

```sh
lab=experiments/ch39-omega-research/standalone/ch39-positive-zero-cp-mean
python3 -B "$lab/replay.py" --repo . | diff -u "$lab/certificate.json" -
```

For a shallow partial checkout, fetch the publication commit and each of `44565c709255232978daa86b7b553019b312918c`, `31a3360bbac4e72767b4f10b344f66482c8b2904`, `7badc8183762647835a77b384e02cd71df8c2822` and `fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8`. The last two provide independent copies of the graph under the pinned Higgs loader.

- **Q1.** The calculation fixes a shell background and addresses a flavor statistic. Gauge and Higgs matching, the weak scale and the Higgs pole mass still require the common action.
- **Q2.** The rank-three positive carrier and its density-one domain are finite-shell statements. The interacting chiral index, measure, mirror exclusion and dynamics selecting the carrier remain open.
- **Q3.** A one-sided prescribed clock law and the positive carrier can yield a CP-odd mean. The common action still has to select the clock preparation and orientation, derive the kinetic current and physical flavor parameters including the lepton sector, and protect baryon triality on its interacting quantum domain. The classical charge rule and restricted measure construction give separate conditional evidence. [Character selection][baryon] · [Geometric triality and measure][triality]
- **Q4.** The calculation uses a fixed shell. The Lorentzian helicity-two pole, absolute Newton coefficient and vacuum term still require a common dynamical derivation. [Original four questions][questions]

[common]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1e9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
