# Finite conjugation control for the cubic shell Higgs pencil

This control uses the fixed nineteen-site charged shell, the original rank-one Hamiltonian vertex and the same relative generator orientation at every ordinate. It pairs zero indices \(1,2,35,48067,16802803\) with their negative ordinates, then classifies the complete positive prefixes through heights \(2048\) and \(8192\). The original 1 TeV CKM comparison uses the individual model \(J\), angles and mass ratios. The averaged \(J\) below is a signed statistic of a specified finite clock law. CKM mixing for a physical vacuum requires deriving its mass operators, weak current and matching. [Pinned Higgs pencil and ordinal roles][yukawa] · [Replay](replay.py) · [Directed interval certificate](certificate.json)

## The conjugate construction

Let \(r(x,y,z)=(y,z,x)\), \(j(x,y,z)=(y,x,z)\) and let \(R,P\) be their actions on sites. Fix \(R=\omega=e^{2\pi i/3}\) and \(T=PK\), with \(K\) coordinate conjugation. In both hopping conventions use the same degrees, signed Berry phase, charges \(q=(1,-4,2)\), chord-200 sign, and two native clock phases
\[
z(t)=(e^{i\alpha t},e^{i\beta t}),\qquad
(\alpha,\beta)=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244}),\qquad
\theta_d=\arccos(1-d/1734).
\]
Destination-row hopping puts the transport of \(i\to j\) in \(H_q[j,i]\). Ascending-row hopping transposes the full site matrix before restriction to the same character. Transposing exchanges the two rotation characters at the level of their spectra. The source stays at \((13,13,23)\) and is \(-5ee^{\mathsf T}\) in both reduced pencils. Its site form is \(-5\operatorname{diag}(3C_\omega e_6)\), with \(C_\omega\) the rotation projector in the fixed site order. The first-zero unit-charge determinants reproduce the separate intervals \((-1.094595,-1.094594)10^{-6}\) and \((-4.074227,-4.074226)10^{-6}\). [Two hopping conventions and first-zero determinants][cubic] · [Original shell and geometric rotation][triality]

The exact labels on all 270 directed edges are invariant under \(r\). The reflection \(j\) conjugates the Berry factor and preserves the ordered clock addresses. Consequently \(T\) preserves the fixed complex character and \(H_q(-t)=TH_q(t)T^{-1}\) in either convention. The transposed convention has the same identity because \(P\) is real. The arithmetic carrier spanned by the \(11,17,19\) lines of the unsigned neutral grounded Laplacian is \(T\)-invariant. For the other carrier, \(D(t)=H_q(t)^3-H_q(-t)^3\) gives the positive spectral space. Since \(D(-t)=-D(t)=TD(t)T^{-1}\), the positive space at \(-t\) is the \(T\)-image of the positive space at \(t\). Its positive eigenvalues, rank and ownership by charge follow from this conjugation on each certified pair. This step holds for the reduced six-dimensional matrices. [Cubic difference and antiunitarity][density]

Write \(S\) for the matrix in the reduced antiunitary \(T=SK\) and \(B=-5ee^{\mathsf T}\). The exact source relation is \(\bar S\bar B S^\dagger=B\), as follows from the site bilinear and the reflection-fixed seed. Put \(L=H_{q_L}^{\mathsf T}\), \(N=H_{q_R}\) and \(W_t=L^2B+LBN+BN^2\). This is the upper off-diagonal derivative of the cube of the Hermitian pencil with source \(hB\). Substituting the conjugated \(L,N,B\) gives \(W_{-t}=\bar S\bar W_tS^\dagger\). The same covariance holds for the directed word \(W_t-W_{-t}\). Pair frames by \(E_{L,R}(-t)=S\overline{E_{L,R}(t)}\). Then
\[
Y(-t)=E_L(-t)^{\mathsf T} W_{-t} E_R(-t)=\overline{Y(t)}
\]
for the forward word, and the same relation follows for the directed word. Other orthonormal frames make common left and independent right changes of coordinates. They preserve the projective observables under the identity weak current. With \(K_q=\bar Y_q Y_q^{\mathsf T}\) in all-left notation, write \(P_u,P_c,P_d,P_s\) for its ordered mass projectors in the respective sectors. The conjugated projectors preserve each \(|V_{ij}|^2\), mass, mixing angle and \(\cos\delta\). They reverse \(J=\Im\operatorname{Tr}(P_uP_dP_cP_s)\) and \(\sin\delta\). On the fixed arithmetic carrier the directed word also reverses sign in the same frame, so its two mass-square matrices are identical at the paired ordinates. Its \(J\) vanishes exactly where the mass-projector readout is defined. The subtraction cancels the linear local source if \(s^3+s\) is used in place of \(s^3\) in the directed vertex. The positive carrier in this experiment always comes from \(D(t)\) for \(s^3\). [Pencil and all-left conventions][yukawa]

Thus any finite nonnegative weights on the positive ordinates give an exactly zero signed \(J\) average when each weight is split equally between \(t\) and \(-t\). The paired law preserves the positive-only values of the active fraction, \(\mathbb E|J|\), \(\mathbb E J^2\) and every CP-even observable. The matching is pointwise and requires neither uniform clock phases nor an infinite-zero limit. The replay recomputes the two sides independently at each of the five named indices, using consecutive full-strip counts and opposite Hardy \(Z\) signs at enclosing dyadic endpoints. The high-index checks are fixed published controls applied after reveal. [Ordinal designations][yukawa]

## Finite weights and bounds

The two positive laws on \(0<\gamma\le T\) use weight \(w=1\) or
\[
w=W(\gamma)=\operatorname{sinc}^4((\gamma-1024)/128)+
            \operatorname{sinc}^4((\gamma+1024)/128).
\]
The weight is even and every included weight is interval-certified positive. We use the complete prefixes of \(1\,561\) and \(8\,049\) zeros. The ordered, disjoint critical-line boxes extend one zero past the larger cutoff. The total strip count at each cutoff agrees with the number of included distinct boxes, giving the full finite sample with multiplicities and requiring no global RH assumption. The window was prescribed in the neutral site experiment and is used here on the charged pencil as an externally chosen law. The separate \(\log19\) moment tracks that window's carrier. The charged hopping uses the two chord differences above. [Window and zero-prefix source][window]

For each model row the replay isolates the relevant simple spectra and uses polynomial spectral projectors to enclose \(J\). The active event is \(|J|>0\) with the specified mass-projector readout. Let \(A\) be the indices with a certified active interval and \(U\) the undecided indices. The exact arithmetic-directed identity supplies the inactive class. For either weight the deterministic fraction obeys
\[
\frac{\sum_{k\in A}w_k}{\sum_k w_k}\ \le\ f_{\rm active}\ \le\
\frac{\sum_{k\in A\cup U}w_k}{\sum_k w_k}.
\]
The same construction bounds the fraction above \(|J|=3.15\times10^{-5}\), the lower magnitude of the pinned 1 TeV reference box. Each endpoint is evaluated outward. This compares magnitudes only. The certificate also gives the fraction of each sign, maximum magnitude, signed and absolute means, mean square and the mean of all nine squared moduli. The five named comparisons separately record both signs' mass ratios, all nine moduli squared, three angles, \(J\), \(\sin\delta\) and \(\cos\delta\).

For the clock law we record every harmonic \(\mathbb E[e^{i(k\alpha+\ell\beta)t}]\) with \(0<\max(|k|,|\ell|)\le4\) up to complex conjugation, the independent \(\log19\) moment and the total variation on a \(16\times16\) partition relative to uniform cell masses. Each phase box belongs to a unique grid cell. Inversion sends cell \((i,j)\) to \((-i-1,-j-1)\) modulo 16, so the pooled grid masses can be computed exactly from the positive grid. Every harmonic of the inversion-symmetric control is the real part of the corresponding positive harmonic. The grid and nonzero harmonic diagnostics compare each finite law with uniform torus sampling. A finite atomic law and continuous Haar measure have total variation one, so the grid statistic reports the stated coarse partition.

The complete prefixes give exact active fractions of \(0\) on the directed arithmetic carrier and \(1\) for the other three variants, in both row conventions and with either weight. Both signs occur in each of the six active models. At height 8192 the directed positive carrier has the following signed and unsigned means. These are rounded interval midpoints.

| Row convention | Weight | Positive-only \(\mathbb E[J]\) | \(\mathbb E[|J|]\) | Paired \(\mathbb E[J]\) |
| --- | --- | ---: | ---: | ---: |
| Destination row | unit | -8.958043e-9 | 6.181870e-8 | \(0\) |
| Destination row | \(W\) | -2.176214e-8 | 1.061121e-7 | \(0\) |
| Ascending row | unit | 3.459405e-9 | 6.483570e-8 | \(0\) |
| Ascending row | \(W\) | -3.596930e-8 | 9.776763e-8 | \(0\) |

At the named ordinals the two conventions give the following directed positive-carrier \(J\) on the positive ordinate. Each conjugate has the opposite sign. The certificate gives the full paired matrix and phase-factor comparisons for all four variants.

| Ordinal | Destination row | Ascending row |
| ---: | ---: | ---: |
| 1 | -5.763928e-11 | 9.172026e-12 |
| 2 | 4.954202e-11 | 2.694756e-10 |
| 35 | -5.196367e-10 | 2.308173e-9 |
| 48,067 | 1.887248e-11 | -6.072304e-10 |
| 16,802,803 | -3.913988e-10 | -3.342872e-10 |

The coarse-grid total variation has the following values. Pairing reduces the observed departure from uniform cell masses and leaves a finite, nonzero departure under both weights.

| Cutoff | Weight | Positive-only | Inversion-paired |
| ---: | --- | ---: | ---: |
| 2048 | unit | 0.1020705 | 0.0698821 |
| 2048 | \(W\) | 0.2900456 | 0.1958308 |
| 8192 | unit | 0.0467357 | 0.0369388 |
| 8192 | \(W\) | 0.2900057 | 0.1957989 |

At height 2048 every tested model row has \(|J|<3.15\times10^{-5}\). At height 8192 there are two exceedances, both on the ascending-row directed positive carrier. Their unweighted fraction is \(2/8049\) and their \(W\)-weighted mass is about \(2.42582699e-9\). Each misses all three pinned 1 TeV mixing-angle intervals.

| Ordinal | Signed \(J\) | \(\theta_{12},\theta_{23},\theta_{13}\) in radians |
| ---: | ---: | ---: |
| 5,671 | -3.25904523e-5 | 0.165609, 0.143630, 0.0223903 |
| 6,857 | 3.16428178e-5 | 0.237595, 0.134445, 0.0307861 |

## Scope within Chapter 39

- **Q1.** This control fixes the background and Higgs source. The common action still has to derive the charged threshold spectrum and matching, electroweak scale and Higgs pole mass.
- **Q2.** The finite positive spectral carrier is a model assignment. An interacting four-dimensional chiral operator, three-family index, mirror exclusion and measure remain to be derived.
- **Q3.** The calculation fixes how the specified cubic responds to clock inversion. A microscopic derivation still has to select the clock law or a vacuum breaking the pair symmetry, determine the Higgs vertices and kinetic normalization, match quark and lepton flavor, and establish the quantum baryon selection rule. The pinned baryon character has separate action, domain and measure conditions. Its selection does not fix a Yukawa matrix or a clock orientation. [Geometric triality and measure domain][triality] · [Baryon character enumeration][baryon]
- **Q4.** The construction uses a fixed shell. A stable helicity-two Lorentzian pole, physical Newton normalization and vacuum term still require the common action. [Original four questions][questions]

## Replay

Run with Python 3.12 and `python-flint==0.9.0` (FLINT 3.6.0). The replay fetches three immutable public input files and verifies their SHA-256 before execution. It also accepts those same bytes in an offline directory under `<commit>/<path>`. Interval triples mean \([L,H]10^{-p}\) for `[L,H,p]`.

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[yukawa]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[triality]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
