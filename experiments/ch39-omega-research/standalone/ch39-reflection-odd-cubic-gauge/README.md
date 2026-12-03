# Gauge threshold of the reflection-odd shell cubic

The positive spectrum of the reflection-odd magnetic cubic gives an effective heavy mass ratio of about **42.7232** at the first positive zeta zero and **2.04914** and **2.03615** at the published reference and holdout. The original split-bridge matching needs about **21698.48** at all three. After the coupled light correction, the projected inverse-coupling mismatch exceeds **3.3056** at each tested zero. This excludes the assigned mass rule for the gauge part of Question 1 at the original benchmark scales. [Replay](replay.py) · [Directed intervals](certificate.json) · [Original questions][questions]

## Oriented shell and positive spectrum

Use the nineteen sites, 135 unit edges and full degree diagonal. For an oriented edge $i\to j$, set $H_q[j,i]=-U_{i\to j}^q$, where $U_{i\to j}$ is the product of its unit Berry factor and its clock factors with their native traversal signs. The clock angle for chord $d$ is $\gamma(\theta_d-\theta_{244})$ for $d=724,804$, with $\theta_d=\arccos(1-d/1734)$. Reverse edges use the conjugate. Write $R(x,y,z)=(y,z,x)$, $J(x,y,z)=(y,x,z)$, $\omega=(-1+i\sqrt{3})/2$, and $C_\omega$ for the orthogonal projection onto the full $R=\omega$ subspace. Each of the six free rotation orbits provides one orthonormal character vector, with components $(1,\omega^{-1},\omega^{-2})/\sqrt{3}$ in the orbit order. These vectors vanish at the pole, which is fixed by $R$. The replay counts unit-edge degrees on the full graph before the compression. [Oriented character and fixed shell][oriented] · [Directed edge data][magnetic]

The integer edge labels give $RH_q=H_qR$ and $J\overline{H_q(\gamma)}J=H_q(-\gamma)$. The coordinate swap conjugates the Berry phase and preserves the signed clock traversal. Complex conjugation reverses both phases. The tested cubic is

$$
 D_{3,q}= C_\omega\bigl(H_q^3-J\overline{H_q^3}J\bigr)C_\omega\big|_{\operatorname{im} C_\omega}.
$$

The antiunitary involution $T=JK$, with $K$ complex conjugation, preserves the $\omega$ subspace because $JRJ=R^{-1}$. It sends $D_{3,q}$ to $-D_{3,q}$. The restriction is Hermitian, so every nonzero eigenvalue occurs with its negative, with the same multiplicity. The directed determinant enclosures exclude zero at each tested charge and height, proving that each block has exactly three positive modes. Reversing the sign of the cubic exchanges its positive and negative subspaces and preserves the three positive mass values. The eigenvectors used in bilinear flavor projections can change.

The replay compares the cubic before and after isometric restriction. It encloses the six eigenvalues and compares the product of the three positive eigenvalues with the direct determinant. The first-zero charge-one determinant is in $[-0.0000010945946113,-0.0000010945946112]$. All heights are dyadic boxes with consecutive full-strip counts and opposite Hardy $Z$ signs at their endpoints. The two large ordinals come from the four-sector comparison. [Zero witnesses][ordinals] · [Certificate](certificate.json)

## Split bridge at the original matching scale

Keep the original three-copy bridge and the fixed benchmark's high-side coupling, scalar and vector thresholds, vector finite terms and matching window $v\in[7.59,7.63]\times 10^{14}\,\mathrm{GeV}$. The physical $6Y_{\rm SM}$ charges are $(-4,1,6)$ for $X=(\bar 3,1)_{-2/3}$, $C=(3,2)_{1/6}$ and $E=(1,1)_1$, respectively. Assign the three Dirac masses per block to $s$ times the three positive eigenvalues, with one common mass unit $s>0$. Evaluate the sharp one-loop heavy thresholds with every trial mass between $1\,\mathrm{TeV}$ and $v$, and the published coupled SM light flow to the original window. The certified spectra permit a common $s$ in that interval condition, for instance $10^9\,\mathrm{GeV}$. [Physical split matching and light-flow bound][split]

By the paired spectrum, the geometric mean for each block is $m_B=s(-\det D_{3,q_B})^{1/6}$. With $A=\alpha^{-1}$, the projection $L\cdot A/201$, $L=(115,-333,218)$, eliminates the common inverse coupling and the one-loop SM running logarithm. The three Dynkin-index vectors have projections $201,-270,69$. The heavy contribution is

$$
 -\frac{2}{\pi}\log R_{\rm eff},\qquad R_{\rm eff}=\frac{m_Xm_E^{23/67}}{m_C^{90/67}}.
$$

The powers sum to zero. A common dimensionful conversion, any common positive factor multiplying the cubic, and the common threshold log numerator $v$ all cancel. Separate conversions would multiply the ratio by $s_X s_E^{23/67}/s_C^{90/67}$. The other coupling equation retains its dependence on $m_C/m_E$. [Index and scale elimination][split]

At each height, the fixed-branch target is $R_\star=1/E_3(1-[2(\gamma^2+1/4)]^{-1})$. The low-side prediction minus the measured projection is $2\log(R_\star/R_{\rm eff})/\pi$ at one loop. The light-flow source certifies a displacement in $(0.66057874,0.66064915)$, subtracted in the low-side comparison. The intervals below are rounded outward. The separate square-root mass comparator in the certificate gives $\sqrt{R_{\rm eff}}$. [Fixed response][response] · [Source flow and matching window][split]

| Multiplicity ordinal | $R_{\rm eff}$ | $R_\star$ | One-loop excess | Excess with coupled light flow |
| --- | ---: | ---: | ---: | ---: |
| 1 | [42.723173784, 42.723173785] | [21698.475848937, 21698.475848938] | [3.966304038, 3.966304039] | [3.305654888, 3.305725299] |
| 2,852,211,511 | [2.049144279, 2.049144948] | [21698.475822890, 21698.475822891] | [5.899921290, 5.899921498] | [5.239272140, 5.239342758] |
| 766,838,725,799 | [2.036154533, 2.036155203] | [21698.475822890, 21698.475822891] | [5.903969735, 5.903969945] | [5.243320585, 5.243391205] |

Closure at these heights requires an additional negative projected term or a changed matching prescription. The three-point bound applies to the stated fixed branch and its original window. Heavy and mixed higher-loop terms would require separate calculations from the microscopic action. [Earlier four-sector setup][ordinals]

## Relation to the other questions

Question 1 still needs the microscopic mass rule and unit, higher-order and lattice matching, and electroweak and Higgs calibration. For Question 2 the positive-mode count is internal to the specified character and the tested charges and heights. A four-dimensional chiral index, an interacting Weyl measure and uniqueness of the family count require additional derivations. For Question 3 the forward all-left Higgs insertion is the block-cube derivative $(H_L^{\mathsf T})^2B+H_L^{\mathsf T}BH_R+BH_R^2$. A full test needs the induced action of reflection on the insertion, the charged positive spaces on both external legs, and the charged-lepton, neutrino and baryon-violation terms. The three neutral arithmetic lines and the positive modes of the charge-dependent cubic represent different subspace choices. For Question 4 the Lorentzian helicity-two limit, Newton normalization and the sign and magnitude of the vacuum scale still need a derivation from the same sourced action. [Original four questions][questions] · [Oriented Higgs insertion source][oriented]

## Replay

From a checkout of the experiments research branch containing the pinned commits, use Python 3.12.13, python-flint 0.9.0 with FLINT 3.6.0, and SymPy 1.14.0. Read-only Git commands retrieve the pinned blobs and the replay checks their SHA-256. It recomputes the shell spectrum, zero-box witnesses and gauge ratios, imports the published split light-flow enclosure and evaluates the fixed cubic target at the three boxes. The default 256-bit and a 320-bit replay produced the same JSON.

~~~sh
proof=experiments/ch39-omega-research/standalone/ch39-reflection-odd-cubic-gauge
python3 -B "$proof/replay.py" --repo . | diff - "$proof/certificate.json"
~~~

[oriented]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[magnetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[ordinals]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-four-sector-alias-holdout/README.md
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[response]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
