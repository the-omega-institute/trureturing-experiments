# Absolute gauge matching with nine bridge masses in the physical window

The independent 49-point monic cubic gives a locally unique root of the two gauge differences on the physical two-clock torus at \(u=1\). One positive mass unit solves the absolute common component. All nine Dirac masses satisfy \(1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v\). This is a written proof using directed Arb enclosures within one-loop heavy matching with coupled light SM running. The actual zero heights meeting the fixed \(10^{-6}\) tolerances have lower natural density greater than \(1.6\times10^{-38}\), counted with multiplicity. [Certificate](certificate.json) · [Replay](replay.py)

## Fixed shell, chosen root and matched unit

Use the 19-site grounded Behrend shell, full six-dimensional \(R=\omega\) character, and charges \((q_X,q_E,q_C)=(-4,6,1)\), for \((\bar 3,1)_{-2/3},(1,1)_1,(3,2)_{1/6}\). Write \(H[\mathrm{end},\mathrm{start}]=-g^q e^{iq(n_{724}a+n_{804}b)}\) for the oriented hop and retain the degrees, including the link to the pole. The Berry sign at chord 200 and both clocks are inside the charge power. The overall Laplacian minus sign is outside it. Let \(A_q(a,b)\) be the compression and \(B_q=A_q(-a,-b)=TA_qT^{-1}\) for the fixed reflection and conjugation \(T\). The replay compares the exact directed edge tables, including the primitive integer Berry numerators, and checks the numerical compressions at the first actual zero. The count changes from zero to one across that zero's certified height cell, with reversed Hardy signs. Its \(R_{\rm eff}\) is in \([42.7231737,42.7231738]\). [Physical shell][shell] · [First-zero conventions][first]

Use \(p(t)=t^3+c_2t^2+c_1t\) with \(c_2\simeq-40.2404526977040,\ c_1\simeq515.231725327827\). The replay recomputes the independent 49-point variational selector before using the gauge target. Put \(D_q=p(A_q)-p(B_q)\). The clock support implies \(A_q-B_q=USU^\dagger\), with \(U=[e,(A_q-B_q)e]\) and \(S\) exchanging the two columns. Telescoping the monic cubic and using the unit-triangular change from \([U,A_qU,A_q^2U]\) to \([U,B_qU,B_q^2U]\) gives \(\det D_q=-F_q^2\), where \(F_q=(\sqrt3-i)\det[U,A_qU,A_q^2U]/2\) is real. The two lower coefficients drop out of the determinant. Since \(TD_qT^{-1}=-D_q\), nonzero \(F_q\) gives three strictly positive eigenvalues and their negatives. The product of the positive eigenvalues is \(|F_q|\). At the certified root all three \(F_q<0\). The Pfaffian of \(-iD_q\) in the pinned \(T\)-real frame has positive sign in every sector. [49-point rule and product proof][selector] · [Frame and normalization][shell]

The scalar Hessian, equal high-side couplings, vector thresholds including finite parts, and unsplit reference \(m_E=m_C=\epsilon m_X\) come from the pinned benchmark at \(\epsilon=E_3(1)\). Use its reference scale \(t_\star=\log(v/1000\,\mathrm{GeV})\) for the split calculation. The light EFT is the three-generation, one-doublet \(\overline{\mathrm{MS}}\) SM at the given 1 TeV boundary. The gauge equations use the two-loop gauge and Yukawa terms, with coupled one-loop running of \(y_t,y_b,y_\tau\). Other Yukawas and light flavor mixing are omitted in the benchmark. The replay uses 2048 Taylor steps with a first-exit tube and a sixth-order remainder to enclose the three displacements. [High-side inputs and reference scale][joint] · [Light flow and boundary data][flow] · [Benchmark][annealed]

## Three-component matching and the interval proof

Use \(Y_i=2\pi\alpha_i^{-1}\), in GUT-normalized \(U(1),SU(2),SU(3)\) order, and \(\delta=Y^{\rm coupled}(v)-Y^{\rm one\,loop}(v)\) for upward running from the same initial vector. Let \(k_j=\log(v/m_j)\) for geometric mean masses in \(X,E,C\) order. The Dirac indices are
\[
 I=\begin{pmatrix}4/5&3/5&1/10\\0&0&3/2\\1/2&0&1\end{pmatrix}.
\]
Each heavy Dirac copy contributes \(\tfrac43 I_{ij}\log(v/m_{j,a})\). Summing the three copies gives \(+4Ik\) in the residual high side plus thresholds minus evolved low side. Thus if \(k^{(0)}\) is the unsplit one-loop reference, the residual is \(4I(k-k^{(0)})-\delta\), with a minus sign in front of the upward light displacement. A mass above \(v\) has a negative logarithm in this common-scale prescription. The enclosed displacement and threshold increment agree componentwise at approximately \((-1.045144046234,-1.399741509460,2.240234223709)\) in \(Y_i\) units. [Physical index calculation][joint] · [Signed light insertion][flow] · [Interval components](certificate.json)

For \(L=(115,-333,218)\) and \(w=(5,3,-8)\), set \(r=-\log\epsilon-L\cdot\delta/804\), \(\sigma=w\cdot\delta/12\). The two conditions are
\[
 \log R_{\rm eff}=r,\qquad \log(m_C/m_E)=\sigma,\qquad
 R_{\rm eff}=m_Xm_E^{23/67}/m_C^{90/67}.
\]
Take \(K_C=e^{3(-r-23\sigma/67)}\) and \(K_E=K_C e^{-3\sigma}\). On the negative \(F\) branch these equations are exactly \(P=(F_E-K_EF_X,F_C-K_CF_X)=0\). The derivative is evaluated by column multilinearity. For the printed center \(x_0\), an exact dyadic approximation to the midpoint inverse \(M\), and the square of half-width \(\rho=10^{-21}\) radians, the replay bounds \(|(MP(x_0))_i|+\rho\sum_j |(I_2-MDP)_{ij}|<\rho\) on both rows. Banach's theorem gives existence and uniqueness in that square. The projected logarithmic Jacobian determinant is \(1072\det(DP)/(F_EF_C)>7.32\times10^{20}\) at the root. The initial numerical seed locates a candidate. The interval proof encloses the root near \((2.45184315645915346,-0.25942912575946915)\), with outward endpoints in the certificate. [Signed equations and differentiation][joint] · [Root enclosure](certificate.json)

The row sums of \(I\) equal \(3/2\). With \(\ell_j=\log|F_j|/3\), the common unit \(s\) makes \(k_j=\log(v/s)-\ell_j\). The weak component gives the unique
\[
 \log(s/v)=-k^{(0)}_C-\delta_2/6-\ell_C .
\]
The two independent projections now force the entire residual to vanish, since a vector in their common kernel is proportional to \((1,1,1)\). The scale is \(v\in[760578745021003.05,760578745021003.06]\) GeV and the unit is \(s\in[74360441291581.58,74360441291581.59]\) GeV. No additional common gauge counterterm enters the matching. The phase point and unit are solved from matching inputs. The cubic coefficients, orientation, benchmark couplings, high-side prescription and light initial data are upstream inputs. Selection of the phase, the dimensionful unit and the heavy mass map from a common microscopic action remains an open derivation. [Certificate](certificate.json)

Shifted Hermitian Schur pivots enclose the two larger positive eigenvalues in each charge sector uniformly over the root square. The determinant product then encloses the smallest eigenvalue. All entries here are outward GeV intervals in increasing order. The maximum \(m/v\) lies in \([3.412474,3.412475]\), below \(\sqrt{4\pi}\), and the minimum is in \([1546.222,1546.227]\) GeV. [Individual eigenvalue and mass bounds](certificate.json)

| Sector | Lightest | Middle | Heaviest |
| --- | ---: | ---: | ---: |
| \(X\) | \([5257538576656,5257539421245]\) | \([944302500357381,944302574717824]\) | \([1816009578857677,1816009727578563]\) |
| \(E\) | \([747075,747078]\) | \([99659871150891,99660019871777]\) | \([2595455278313387,2595455501394715]\) |
| \(C\) | \([1546,1547]\) | \([104466381355096,104466604436423]\) | \([1284418384293000,1284418681734771]\) |

At this same root and unit, \(p(t)=t^3\) has exactly the same logarithmic threshold. Its lightest \(C\) mass is 16–17 GeV and the largest mass of every sector exceeds the ceiling. The root near \((0.382914891822704,-0.341454485798628)\) in the earlier joint benchmark also fails the mass window for its raw monomial spectrum. [Monomial at this root](certificate.json) · [Earlier root][joint]

## Positive lower density on actual zero heights

At height \(\gamma\) let \(a=(\theta_{724}-\theta_{244})\gamma\), \(b=(\theta_{804}-\theta_{244})\gamma\) modulo \(2\pi\), with \(\theta_d=\arccos(1-d/1734)\). For every \(\gamma\ge100000\) in the square of half-width \(4\times10^{-19}\) radians about \(x_0\), use \(u(\gamma)=1-2/(4\gamma^2+1)\), the corresponding inherited high-side inputs and \(v(u)\), and the **fixed** unit \(s_{\rm test}=74360441291582\) GeV. The replay encloses the entire tail range of \(\epsilon=E_3(u)\) by its monotonicity and uses an interval light-flow tube for the variation of \(v\). Each mass remains in the strict window. The absolute upper bounds in \(2\pi\alpha^{-1}\) units are \(8.13354\times10^{-7}\) for \(L\cdot H\), \(1.4950\times10^{-8}\) for \(w\cdot H\), and \(9.97\times10^{-10}\) for \(\tfrac13\sum_i H_i\), with \(H=4I(k-k^{(0)})-\delta\). Each individual residual is at most \(1.638\times10^{-9}\). All these bounds are below the fixed tolerance \(10^{-6}\). [Actual-tail mass and residual certificate](certificate.json) · [Response and matching convention][joint]

The three \(e^{i\theta_d}\) lie in distinct imaginary quadratic fields and have infinite order, since their rational traces are nonintegers. The three distinct sign characters of the compositum are orthogonal. Applying the Galois automorphisms to an integer product relation and taking the signed product isolates a power of each \(e^{i\theta_d}\). Therefore the two clock frequencies have no nontrivial integer relation. For each nonzero integer character, the fixed-frequency Landau ordinate average and the unconditional transfer from \(x^{\rho-1/2}\) to \(x^{i\gamma}\) give a zero normalized limit. Weyl's criterion gives Haar equidistribution for positive ordinates of all nontrivial zeros, counted with multiplicity. The square has boundary of Haar measure zero and natural hit density \((4\times10^{-19})^2/\pi^2>1.6\times10^{-38}\). Removing the bounded height interval preserves that density, which gives the lower bound for the full tolerance event. The argument locates arbitrarily high tolerance hits. Exact equality is certified on the limiting torus and the first tolerance hit has no certified ordinal here. [Frequency proof][frequency] · [Unconditional ordinate transfer][ordinate]

## Scope for the four original questions

| Question | Result and open derivation |
| --- | --- |
| Q1. Gauge thresholds and Higgs scale | This supplies simultaneous gauge and absolute mass matching in the specified one-loop heavy plus coupled light truncation. A single action still needs to select the background, clocks, operator and unit, derive heavy and mixed decoupling in the same scheme, and predict the Higgs sector and electroweak scale. |
| Q2. Interacting chiral operator and generations | Each heavy block has inertia \((3,3,0)\). A four-dimensional interacting Weyl operator and measure, mirror exclusion and a mechanism forcing exactly three light generations remain open. |
| Q3. Light Yukawas and proton decay | The nine masses are heavy bridge masses. A microscopic derivation of light flavor and neutrino observables and the baryon-violating coefficient or exact selection rule is still required. |
| Q4. Gravity and vacuum term | The matching imposes gauge-sector scales. The Lorentzian helicity-two limit, Newton normalization and positive vacuum term still require derivation from the same action. |

The number of complete joint first-principles solutions is **0/4**. The positive mass window applies to the stipulated one-loop Dirac thresholds. A full heavy calculation would require scheme-consistent heavy and mixed higher-order matching and any intermediate EFTs needed to resolve individual thresholds. [Original questions][questions] · [Scope of light running][flow] · [Separate vacuum analysis][vacuum]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The program fetches eight inputs from immutable GitHub commits, verifies their SHA-256 digests, and reconstructs the shell, selector, light flow, interval root, masses and actual-height bounds. The optional offline argument is `--pins DIRECTORY` with the same files under their commit IDs and paths relative to the research directory. The certificate gives outward integer endpoints in the units indicated by its keys.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[annealed]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[frequency]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md
[ordinate]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/6be7e2c2b92400e8076ec07e8982b434d77cad57/experiments/ch39-omega-research/standalone/ch39-averaged-charged-resolution/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
