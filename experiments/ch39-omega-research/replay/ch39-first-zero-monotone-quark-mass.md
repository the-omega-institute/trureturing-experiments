# Positive monotone quark mass readouts at the first zeta zero

At the first positive ordinate of a nontrivial Riemann zeta zero, consider the magnetic Laplacian of the 19-point Behrend shell with the published spoke weights. Take the up and down sectors from charges $-4$ and $2$. For each of three specified three-dimensional projections, the up-sector interval between its two lowest eigenvalues lies strictly inside the corresponding down-sector interval. This ordering excludes every shared positive nondecreasing or nonincreasing scalar mass law applied to the projected operators, even with an independent positive normalization in each sector.

## Operators and spectral certificate

Let $\gamma_1$ be the first positive ordinate. The replay uses the exact dyadic endpoints
$$
a=\frac{315214903837090054196991144341761833617343424}{2^{144}},
\qquad b=a+2^{-144}.
$$
Arb certifies the full-strip counts $N(a)=0$ and $N(b)=1$. The Hardy $Z$ signs are negative at $a$ and positive at $b$, so the zero counted in this interval lies on the critical line. The matrix evaluation uses the entire enclosure $[a,b]$ for $\gamma_1$. [Pinned first-zero check](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.py#L32-L71)

Let $H_q=H_q(\gamma_1)$ be the pinned, Hermitian magnetic Laplacian on the positive integer points of $x_1^2+x_2^2+x_3^2=867$. The undirected edges contribute $w_{ij}$ to each endpoint diagonal and conjugate off-diagonal entries $-w_{ij}U_{ij}(q)$ and $-w_{ij}\overline{U_{ij}(q)}$. The pinned model fixes the edge set, phases $U_{ij}(q)$ and weights $w_{ij}$, including the softening of selected spokes. The charge labels use $q=6Y$ for the conjugate right-handed quarks $u^c,d^c$. [Pinned shell and ray definitions](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py#L7-L43)

Use one of the following projection rules for both charges.

1. **Three Gram sources.** In zero-based site order $(14,8,7,6)$, use the site vectors $e_0,e_1,e_2,e_3$ for the pole and the first site on each ray. Let $G=LL^{\mathsf T}$ be the pinned four-source Gram matrix with positive Cholesky diagonal. Set $g_j=\sum_{i=0}^j L_{ji}e_i$. If $E$ is an isometry onto $\operatorname{span}_{\mathbb C}(g_1,g_2,g_3)$, use $A_q=E^*H_qE$. The spectrum is independent of the choice of orthonormal basis. The certificate encloses the six off-diagonal Gram readings using the published 96-bit dyadic input intervals. [Gram inputs](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-finite-rh-pivot-mass.py#L1-L16) · [Cholesky calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-native-rh-ray-pvm.py#L10-L23) · [Isometry construction](https://github.com/the-omega-institute/trureturing-experiments/blob/8c1583b9c91997da00c37f48b1fbe24f702a925c/experiments/ch39-omega-research/replay/ch39-three-gram-source-flavor.py#L17-L30)
2. **Principal rays.** Use the principal submatrix on sites $(8,7,6)$.
3. **Cut below $9$.** Restrict $H_q$ to its spectral subspace for eigenvalues less than $9$. The replay encloses the full spectrum and certifies $\lambda_3(H_q)<9<\lambda_4(H_q)$ for each charge.

Write $u_1<u_2<u_3$ for the eigenvalues of $A_{-4}$ and $d_1<d_2<d_3$ for those of $A_2$. The symbols $u_i,d_i$ label energy levels. The 256-bit Arb calculation checks positivity, pairwise disjoint eigenvalue enclosures and the following merged orders.

| Projection | Ascending spectral order |
| --- | --- |
| Three Gram sources | $d_1<u_1<u_2<d_2<d_3<u_3$ |
| Principal rays | $d_1<u_1<u_2<d_2<d_3<u_3$ |
| Cut below $9$ | $d_1<u_1<u_2<d_2<u_3<d_3$ |

## Exact physical inputs

The targets are the positive Standard Model running Yukawa eigenvalues at $\mu=1\,\mathrm{TeV}$ in the $\overline{\mathrm{MS}}$ scheme. The intervals below use the printed central values and $1\sigma$ highest posterior density errors in the 2024 PDG analysis. Each endpoint is interpreted as an exact decimal rational. The test covers the entire Cartesian product of these six marginal intervals, so it needs no assumption about error correlations. The intervals serve as the specified comparison windows. A positive common conversion between Yukawa and mass units cancels in each ratio. [Antusch, Hinze and Saad, *Updated Running Quark and Lepton Parameters at Various Scales*, arXiv:2510.01312v2, Table 2](https://arxiv.org/html/2510.01312v2#Sx1.T2)

| Flavor | Central value ± printed error | Closed comparison interval |
| --- | ---: | ---: |
| $u$ | $0.00000615\pm0.00000014$ | $[0.00000601,\,0.00000629]$ |
| $c$ | $0.00311\pm0.00005$ | $[0.00306,\,0.00316]$ |
| $t$ | $0.8616\pm0.0043$ | $[0.8573,\,0.8659]$ |
| $d$ | $0.0000135\pm0.0000002$ | $[0.0000133,\,0.0000137]$ |
| $s$ | $0.000268\pm0.000003$ | $[0.000265,\,0.000271]$ |
| $b$ | $0.01401\pm0.00009$ | $[0.01392,\,0.01410]$ |

## Order obstruction

Suppose the two ordered target triples are the sorted spectra of $C_u f(A_{-4})$ and $C_d f(A_2)$, where $C_u,C_d>0$ are arbitrary and the same scalar function $f$ is positive and monotone on the six spectral nodes. Functional calculus assigns an eigenvalue $f(x)$ to each eigenvector with eigenvalue $x$. Put $h=\log f$. The two normalization factors add constants within their own log spectra and cancel in the differences below.

For **nondecreasing** $f$, the sorted flavors $(u,c,t)$ use $(u_1,u_2,u_3)$ and $(d,s,b)$ use $(d_1,d_2,d_3)$. From $d_1<u_1<u_2<d_2$,
$$
\log\frac{y_c}{y_u}
=h(u_2)-h(u_1)
\le h(d_2)-h(d_1)
=\log\frac{y_s}{y_d}.
$$
The exact target bounds give
$$
\frac{y_c}{y_u}\ge\frac{306000}{629}>486>21>
\frac{2710}{133}\ge\frac{y_s}{y_d}.
$$

For **nonincreasing** $f$, the sorted flavors $(u,c,t)$ use $(u_3,u_2,u_1)$ and $(d,s,b)$ use $(d_3,d_2,d_1)$. Applying the reverse order to the same nested intervals gives
$$
\log\frac{y_t}{y_c}
=h(u_1)-h(u_2)
\le h(d_1)-h(d_2)
=\log\frac{y_b}{y_s}.
$$
The exact target bounds now give
$$
\frac{y_t}{y_c}\ge\frac{42865}{158}>271>54>
\frac{2820}{53}\ge\frac{y_b}{y_s}.
$$

The inequalities allow plateaux. A tie within either sector already conflicts with the disjoint target windows for that sector. The proof needs only the order on the six nodes and applies equally to positive monotone squared-mass laws because the square root preserves both orientations.

## Evidence and scope

This is a written proof with a finite Arb interval certificate for the spectral hypotheses and exact rational comparisons for the data. The physical identification of the projected spectra, the choice of projection and the comparison at $1\,\mathrm{TeV}$ are model inputs. The tested prescription is $f(E^*H_qE)$ for the specified compressions. Compression after functional calculus, $E^*f(H_q)E$, and signed readouts whose absolute values give the masses are outside the claim.

The obstruction addresses the six quark masses in Question 3. CKM mixing, CP violation and proton stability require separate derivations. The calculation takes its three-dimensional sectors as inputs, leaving the interacting four-dimensional chiral count in Question 2 open. Gauge, Higgs and electroweak matching in Question 1 and the gravitational and cosmological readouts in Question 4 remain open. Deriving all four from one target-independent microscopic action remains open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/README.md)

## Replay

Save the Python file beside this note or download it on its own. Use Python 3.10 or later and `python-flint 0.9.0`. From the directory containing the script, run

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B ch39-first-zero-monotone-quark-mass.py
~~~

The script fetches 39 small source files from the pinned GitHub raw URLs into a temporary directory and checks each SHA-256 before executing it. The inputs total about 168 kB. Supply `--cache /path/to/inputs` to populate or reuse a persistent copy. A complete verified cache can be replayed offline. The script prints the two flavor assignments for each projection, tests all 32 patterns of flat and strict steps for each orientation using sorted exact outputs and unequal positive sector units, and prints the exact target bounds. It exits zero with a final `PASS` line after all checks succeed. The universal claim follows from the inequalities above. [Replay script](ch39-first-zero-monotone-quark-mass.py)
