# Down-quark and charged-lepton mass products from the common cubic

The single Higgs insertion in the fixed locking vertex gives a product of three down-quark Yukawa singular values divided by the product of three charged-lepton Yukawa singular values. In the fixed arithmetic family space this ratio is independent of every lower coefficient of the cubic and of its common leading coefficient. The three specified Riemann zeros give ratios near \(0.06389820824034\), \(0.01176683949162\) and \(0.01177750286730\). The evidence is a written algebraic proof and an outward interval certificate for the specified shell. Identifying the ratio with the canonically normalized low-side Yukawa ratio at the locking scale requires a matching calculation. [Locking vertex and arithmetic family space][locking] · [Cubic family-count construction][cubic] · [Certificate](certificate.json)

## Locking vertex and colour

Take \(V=C_{\rm col}\oplus W\), where \(C_{\rm col}\) has the three colour directions and \(W\) has weak directions \(4,5\). Use the orthonormal exterior basis \(e_i\wedge e_j\) for \(i<j\), with \(\chi^{ji}=-\chi^{ij}\). The vacuum \(Y=v(I-P_{\wedge^2 C_{\rm col}})\) is \(v\) times the identity on the \(C_{\rm col}\wedge W\) and \(\wedge^2 W\) blocks. In \(\psi_i(Y^\dagger\chi)^{ij}\bar h_j\), the neutral Higgs component \(j=5\) gives, up to the common Higgs, vacuum and coupling factors,
\[
 \sum_{\alpha=1}^3\psi_\alpha\chi^{\alpha5}+\psi_4\chi^{45}.
\]
These are the \(d^c d\) and \(e e^c\) contractions in the all-left convention. Each has a unit coefficient per component. The first uses the colour invariant \(\delta\), so its mass matrix per colour is \(M_d\), and the full down matrix is equivalent by permutations to \(I_3\otimes M_d\). The colour determinant is \((\det M_d)^3\). The observable below counts the three down flavours once each. Weak components \(j=4,5\) belong to one doublet, and the neutral vev selects \(j=5\). An overall convention for the antisymmetric basis or the Higgs normalization enters both vertices equally. With fundamental integer hypercharges \((-2,-2,-2,3,3)\), the left and right shell blocks carry \((q_l,q_r)=(1,2)\) and \((-3,6)\), respectively. Reordering the two all-left Weyl fields transposes the family matrix and preserves its determinant modulus. [Locking and charge conventions][locking]

Use the grounded 18-site shell and take the magnetic matrix to act on columns, with
\[
 H_q[j,i]=-U_{i\to j}^{\,q},\qquad H_q[i,j]=\overline{H_q[j,i]}
\]
for edges with ascending source addresses \(i<j\). The diagonal retains the full 19-site degrees. The transport \(U_{i\to j}\) is the unit Berry factor of the ordered edge, including the minus sign at squared chord \(200\), times \(\exp(i\gamma(\theta_d-\theta_{244}))\) on chords \(d=724,804\), with \(\theta_d=\arccos(1-d/1734)\). All other clock factors are one. The certificate uses these scalar transports in every colour component. This matrix indexing specifies the convention for the reported numerical values. [Directed shell source][graph] · [Arc clocks][arc]

Write \(R e_x=e_{Rx}\) with \(R(x,y,z)=(y,z,x)\), \(\omega=\exp(2\pi i/3)\), and \(C=(I+\omega^{-1}R+\omega^{-2}R^2)/3\). The columns of \(F\) are the individually normalized \(3C(e_0-e_2),3C(e_9-e_{10}),3Ce_6\), from the \(11,17,19\) bands of the neutral Laplacian. Grounded addresses start at zero. The fixed insertion is \(B=-15\,\mathrm{diag}(Ce_6)\). On the orbit of \(6\), the scalar profiles of the original vertex give \(Y=-5\) and \(\bar h\) proportional to \(3Ce_6\). The constant factors from scalar normalization and the vev may be absorbed into the one common coupling. The insertion, the normalized \(F\), and their relative phases are fixed for both sectors. [Arithmetic profiles and pointwise contraction][locking]

## Determinant identity

Let \(L=H_{q_l}\), \(H=H_{q_r}\) and \(f(z)=\lambda z^3+a z^2+b z+c\) with \(\lambda\ne0\). The upper-right block of \(f\bigl(\begin{smallmatrix}L^T&tB\\0&H\end{smallmatrix}\bigr)\) at first order in \(t\) is
\[
 \lambda\big[(L^T)^2B+L^TBH+BH^2\big]+a(L^TB+BH)+bB.
\]
Multiplication on the left by \(F^T\) and on the right by \(F\) gives \(M_{lr}\). The transpose follows from the all-left bilinear. The same argument uses complex coefficients or real coefficients.

The directed edge and degree tables are invariant under \(R\). Each \(H_q^k F\) therefore has rotation character \(\omega\). A column in that character has entries \(u_{R^j6}=\omega^{-j}u_6\). For any two columns \(u,v\) in that character, \(u^TBv=-5\sum_{j=0}^2\omega^{-3j}u_6v_6=-15u_6v_6\). Define \(K_q\) to have rows \(e_6^T H_q^k F\) for \(k=0,1,2\). Then
\[
 M_{lr}=-15 K_{q_l}^{T}
 \begin{pmatrix} b&a&\lambda\\a&\lambda&0\\\lambda&0&0\end{pmatrix}
 K_{q_r},\qquad
 \det M_{lr}=(-15)^3(-\lambda^3)\det K_{q_l}\det K_{q_r}.
\]
The determinant of the middle matrix is \(-\lambda^3\), by expansion along its last row. This factorization uses the restriction of the site insertion as a bilinear form and remains valid if a Krylov matrix is singular. Degree at most two gives a determinant of zero in both sectors. When the charged-lepton determinant is nonzero and the common overall coupling is nonzero,
\[
 r(\gamma)=\frac{|\det M_{1,2}|}{|\det M_{-3,6}|}
           =\frac{|\det K_1\,\det K_2|}{|\det K_{-3}\,\det K_6|}.
\]
The equality between the determinant modulus and the product of singular values follows from \(\det(M^\dagger M)=|\det M|^2\). A common Higgs vev or other overall mass factor cancels in that ratio. The identity assumes a fixed family space, one insertion and the stated left and right operators. The sign-dependent spectral projections of the magnetic-cubic family-count construction lead to a different family-space calculation. Changing \(F\) with the cubic can introduce coefficient dependence through the two Krylov matrices. [Magnetic-cubic family-count construction][cubic]

## Finite zero certificate

The first bracket comes from the cubic family-count source. The two high brackets come from the fixed zero-alias census, which supplies only the starting dyadics here. The replay uses FLINT to recalculate the full critical-strip endpoint counts \((n-1,n)\) and opposite signs of Hardy \(Z\). The sign change gives a critical-line zero and the counts give its uniqueness, multiplicity one, and ordinal. Twelve sign bisections narrow each dyadic interval before evaluating the shell for the whole interval. The replay also checks the exact neutral eigenvectors over the integer basis \(1,\omega\), the directed transport symmetry, and the agreement of the determinant enclosures with direct \(18\)-site insertion calculations for \(z^3\) and \(z^3+7z^2-4z\). The polynomial proof covers the entire coefficient class. [First zero bracket][cubic] · [Two high brackets][high] · [Replay](replay.py)

| Positive-zero ordinal | Lower tick | Upper tick |
| ---: | ---: | ---: |
| 1 | 63898208240340 | 63898208240341 |
| 2,852,211,511 | 11766839491618 | 11766839491619 |
| 766,838,725,799 | 11777502867297 | 11777502867298 |

Each tick has denominator \(10^{15}\). Both determinant moduli for \(f(z)=z^3\) are bounded away from zero at all three zeros. The intervals apply to these three specific zeros and the given convention.

## Canonical fields and matching

Let \(Z_Q,Z_{d^c},Z_L,Z_{e^c}\) be positive Hermitian family kinetic matrices in the locked phase before canonical normalization. For an all-left mass term use \(M_{lr}^{\rm can}=Z_l^{-T/2} M_{lr} Z_r^{-1/2}\), up to the common projected Higgs normalization. For the common vertex coefficient, the canonically normalized product ratio is
\[
 R_{\rm tree}(\mu)=K(\mu)r(\gamma),\qquad
 K(\mu)=\left(\frac{\det Z_L\,\det Z_{e^c}}{\det Z_Q\,\det Z_{d^c}}\right)^{1/2}.
\]
A gauge-invariant kinetic term acting identically on the components of each original multiplet gives \(Z_Q=Z_{e^c}\) and \(Z_{d^c}=Z_L\), hence \(K=1\), even for different matrices in the two multiplets. This applies if the kinetic term contains no locking-induced split and the same \(F\) compresses the corresponding component metrics. In the locked group the four metrics can differ. For example, a gauge-invariant kinetic term for \(\psi\) using the colour partial trace of \(X^\dagger X\) as a spurion splits the \(\bar5\) metrics at the vacuum \(X=vP_{\wedge^2 C_{\rm col}}\). That partial trace is proportional to the colour projector. Independently specified metrics can give any positive \(K\). For instance \(Z_{d^c}=s^2 I_3\), with the other three identities, gives \(K=s^{-3}\).

Write \(\mathcal T(\mu)\) for the ratio of the matched low-side determinant ratio to \(R_{\rm tree}(\mu)\). It is a positive scalar diagnostic even when matching acts by additive matrices and when heavy-light mixing changes the light mass map. At a scale with a light one-doublet SM below the thresholds, consistency requires
\[
 K(\mu)\mathcal T(\mu)=\frac{R_{\rm SM}(\mu)}{r(\gamma)}.
\]
Finite vertex corrections, canonical heavy-field elimination and any running across intermediate EFTs have to follow the chosen matching prescription. With thresholds resolved at separate masses, the equality uses the SM at the low end of the composed matching and running map. The original single invariant establishes the common bare coefficient and the tree Clebsch. Actual equality of the effective normalizations requires the kinetic determinants and the net matching correction. The microscopic action must supply their values to turn this constraint into a prediction. [Fixed locking vacuum][locking] · [Gauge and heavy-mass benchmark][window]

## Comparison at a common scale

Use \(R_{\rm SM}(\mu)=y_dy_sy_b/(y_ey_\mu y_\tau)\) with all six \(\overline{\mathrm{MS}}\) Yukawas at the same \(\mu\) in the one-doublet SM. Antusch, Hinze and Saad, Table 2, evolve the 2024 PDG inputs in this scheme. In particular the original light down and strange inputs are running masses at \(2\,\mathrm{GeV}\), the bottom input is \(m_b(m_b)\), and the charged-lepton inputs are pole masses. The authors convert and evolve the inputs using SMDR. Products made directly from those low inputs combine scales and schemes. The following arithmetic uses the table's central values and the Cartesian product of the six individually reported \(1\sigma\) intervals. The coordinate boxes are sensitivity ranges, with joint posterior coverage unspecified. [Low inputs and evolution][inputs] · [Table 2][data]

| \(\mu\) in GeV | Central product ratio | Enclosure of Cartesian product |
| ---: | ---: | ---: |
| \(10^3\) | 2.989621 | [2.88984, 3.08953] |
| \(10^{12}\) | 0.489938 | [0.46894, 0.51127] |
| \(10^{16}\) | 0.344905 | [0.32730, 0.36288] |

The separate cubic gauge-bridge study supplies a conditional locking window \(v\in[7.59,7.63]\times10^{14}\,\mathrm{GeV}\). Evaluate the light SM running at \(\mu=v\) if that benchmark is adopted as a common matching scale with the SM below it. Using the Table 2 boxes at \(1\,\mathrm{TeV}\) and the full one-loop SM Yukawa and gauge equations, the replay bounds the extrapolated low-side ratio across that window by \([0.29834,0.55806]\). The one-loop interval is a bound for the stated evolution, with higher-loop and actual heavy matching effects outside its error budget. The \(10^{16}\,\mathrm{GeV}\) entry gives a separate check using the published multi-loop SM evolution at that tabulated scale. The benchmark supplies an energy scale in GeV. The dimensionless zero height enters the transport and supplies no conversion to an RG scale in this calculation. [Gauge-bridge window][window] · [SM beta functions][beta] · [Table 2][data]

| Positive-zero ordinal | Necessary \(K\mathcal T\) in the one-loop locking benchmark |
| ---: | ---: |
| 1 | [4.6691, 8.7336] |
| 2,852,211,511 | [25.3551, 47.4264] |
| 766,838,725,799 | [25.3321, 47.3834] |

The one-loop benchmark excludes unit net correction for each of the three certified zeros throughout its matching window. In particular a change of the cubic coefficients or the common vertex coefficient cannot supply this correction in the fixed family space. A completion with independently determined non-unit matching factors can satisfy the product test.

### Bound on the one-loop evolution

Use \(t=\log(\mu/(1\,\mathrm{TeV}))\) and \(g_1^2=(5/3)g_Y^2\). Let \(U,D\) be the positive Yukawa squares on the common quark-doublet family space and \(E\) the charged-lepton square. Set \(S=\mathrm{tr}(U+D)\) and \(e=\mathrm{tr}E\). The one-loop Yukawa beta function has the shared trace term \(3S+e\). Taking the logarithmic determinant in each sector cancels it and gives
\[
 16\pi^2\frac{d\log R_{\rm SM}}{dt}
 =6g_1^2-24g_3^2+\frac32\mathrm{tr}(D-U-E).
\]
This trace equation requires no approximation to quark mixing. With \(G_d=g_1^2/4+9g_2^2/4+8g_3^2\), the same beta functions give
\[
 8\pi^2 S'\le S\big[(9/2)S+e-G_d\big],\qquad
 8\pi^2 e'\le e[3S+(5/2)e].
\]
For the first inequality, \(G_u\ge G_d\) and the nonuniversal Yukawa contribution to the quark trace is \(\tfrac32\mathrm{tr}(U-D)^2\le\tfrac32 S^2\). The lepton inequality uses \(\mathrm{tr}(E^2)\le e^2\) and drops the nonpositive gauge term.

The replay verifies \(S(0)<0.75\), \(G_d>3.376\) on \([0,20]\), and \(G_d>3\) on \([0,28]\) using the monotone one-loop gauge squares. As long as \(S\le1\) and \(e\le10^{-3}\), integrating the second differential inequality through \(t=28\) yields a strict bound \(e<10^{-3}\). At the boundary \(S=0.75\) up to \(t=20\), the quark inequality gives an inward derivative. From \(t=20\) up to \(28\), integrating the first inequality inside \(S\le1\) yields \(S\le 0.75\exp(1.501\times8/(8\pi^2))<1\). A first-exit argument thus establishes both caps through \(t=28\). The flavour trace in the log-determinant equation lies between \(-1.5015\) and \(1.5\) after multiplication by \(3/2\). The gauge integrals use the exact one-loop solution \(g_j^2(t)=g_j^2(0)/(1-b_jg_j^2(0)t/(8\pi^2))\) with \(b=(41/10,-19/6,-7)\). The replay encloses the gauge integrals and the remaining flavour integral over the whole window before exponentiating. [SM beta functions][beta] · [Interval arithmetic](replay.py)

## Relation to the four questions

This gives a mass-product constraint for Question 3 for a specified single cubic insertion and fixed light basis. Individual masses, CKM mixing, the CP phase and quantum baryon selection still require dynamical derivations. Question 2 supplies the family-space assumption used here. Its interacting chiral index, family selection and relation to the sign-dependent magnetic spaces remain to be derived. Question 1 still requires the common action to set the heavy spectrum, normalization, matching scale and Higgs sector. Question 4 still requires a gravitational continuum limit, Newton normalization and vacuum energy. [Original four questions][questions]

## Replay

Run with Python 3 and python-flint 0.9.0 with FLINT 3.6.0. The JSON records the strip counts, endpoint signs, refined dyadics, nonzero determinant bounds and observational and matching intervals. All determinant and ratio ticks share denominator \(10^{15}\).

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-magnetic-cubic-family-index.md
[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[arc]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[high]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/c40e36226e4f2e0722976b8e8a91f5f5522f6d93/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[inputs]: https://arxiv.org/html/2510.01312v2#S2
[data]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[beta]: https://arxiv.org/abs/hep-ph/0207271
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
