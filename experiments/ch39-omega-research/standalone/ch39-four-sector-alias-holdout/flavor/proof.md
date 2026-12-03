# Six-edge quark observables at two certified zero ordinals

**Result.** With the original 11661 real Yukawa dictionary, the positive singlet branch passes each of the thirteen relative 0.1% reference windows at both 2852211511 and 766838725799. The new zero lies outside the prior sufficient angle box. Its actual observables have a certified maximum relative error below 0.00088465. The conjugate singlet branch has the same nine CKM probabilities and three singular values but reverses the signed Jarlskog invariant, failing its positive-reference window at each ordinal.

## Inputs and scope

- The model and old gamma certificate are from experiment commit `fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8`, specifically the files `ch39-arc-relative-determinant.py`, `ch39-shell-clock-ckm-blocks.py`, `ch39-chiral-neutral-flavor-phase.py`, `ch39-six-edge-algebraic-quark-observables.py` and `ch39-difference-clock-event-fft-certify.stdout.json`. The [manifest](../inputs.json) pins the last file. The [package replay](../replay.py) supplies it as `old-zero-certificate.json`.
- The assigned prior certificate `hybrid-capacity-handoff/results/28/part-0825.json` is copied unchanged as `part-0825.json`. Its canonical record digest is `db935faa662cd9f0cef68079368b66c1d1ec48b3441cd801091a74c0351145fd`. The new height is in [934484258580389246494100978, 934484258580389246494100979] times 2^(-52), with certified total endpoint counts [766838725798, 766838725799].
- The existing certified zero-height intervals are premises. This checker verifies their identities, digests, endpoint count records, dyadic brackets, clock lifts and numerical agreement with the recorded difference clocks. It uses the supplied counts and zero isolation, without repeating the expensive full zero-count computations. The 11661 calibration height is evaluated directly with Arb's zeta-zero routine. The 0.1% criteria are relative windows around the pre-fixed model's six-face reference readings at 11661.
- Q4 is the tested flavor sector. The test retains the existing specified shell, transport, loop average, phase prescription, target masses and CKM centers. Common-action selection of those inputs and of the physical CP orientation remains open. No gauge, gravity, or chirality derivation is established here. All four common-action problems remain open.

## Certificate method

The 19 integer sphere points have 135 allowed edges. The six neutral triangular faces, with the difference clocks oriented consistently, give the primitive pairs (816, ±23) in the ring Z[sqrt(-3)], three of each sign. The six ordered closed walks of the unmasked word (724,804,296,504,224,296) and the original six-loop orbit of (0,7,2,9,12,13,0) each give (9782883, ±851122), three of each sign, with clock exponents (1,-1). The checker independently enumerates these paths and obtains the exact squared product of their two real amplitudes,

\[
\kappa^2=\frac{7080623907788318976}{7258667016988758007}.
\]

With \(\theta_q=\arccos(1-q/1734)\), \(d=k-(\theta_{804}-\theta_{724})\gamma/(2\pi)\) and the nearest lift \(k\), the model coordinate is \(c=\kappa\cos(2\pi d)\). The positive and negative branches use \(S_\pm=\exp(\pm i\arccos(c)/3)\). At calibration, the six-face coordinate instead uses the triangle amplitude alone, as specified in the source. The real coefficient pairs are determined once by the original 11661 phase and the original column-rephased target matrix. Every subsequent matrix evaluation uses that same dictionary and real diagonal entries. The actual two clock differences are approximately +9.34152326e-8 and -6.48538108e-6 turns. Real parts of the loop average depend on the cosine, so the sign of the difference clock does not select the CP branch.

For every point of each supplied gamma interval, define \(H=YY^\dagger\). The independent 320-bit Arb checker certifies a strictly positive and simple spectrum by strict opposite signs of the real cubic characteristic polynomial at each of three disjoint positive brackets. Continuity gives a root in each, and a monic cubic has exactly three roots counted with multiplicity. Numerical eigenvalue candidates only seed these brackets. For eigenvalues \(\lambda_j\) ordered increasingly, use

\[
P_j=\prod_{k\ne j}\frac{H-\lambda_k I}{\lambda_j-\lambda_k},\qquad
J=\frac{\operatorname{Im}(H_{01}H_{12}H_{20})}
{(\lambda_1-\lambda_0)(\lambda_2-\lambda_0)(\lambda_2-\lambda_1)}.
\]

The nine diagonal projector entries, the three positive square roots of the eigenvalues, and the signed J are evaluated by real interval arithmetic and compared individually to their positive reference values. The two branch matrices are complex conjugates because every coefficient is real. Conjugation keeps the spectrum and diagonal projector entries and changes the sign of J exactly. The signed ± choice also exhausts the inequivalent orientations under multiplication of S by a cube root of unity: such multiplication is diagonal unitary conjugation by diag(1,ω,ω²), preserving all thirteen quantities.

## Results

Each number in the following table is a strict upper bound on the absolute relative error for the positive branch. The bounds are intentionally rounded upward from the interval output. All 26 comparisons pass.

| Observable | 2852211511 | 766838725799 |
|---|---:|---:|
| abs(V_ud)^2 | 2.923e-7 | 2.923e-7 |
| abs(V_cd)^2 | 5.738e-6 | 5.738e-6 |
| abs(V_td)^2 | 1.721e-4 | 1.721e-4 |
| abs(V_us)^2 | 5.724e-6 | 5.724e-6 |
| abs(V_cs)^2 | 3.174e-7 | 3.174e-7 |
| abs(V_ts)^2 | 6.461e-6 | 6.460e-6 |
| abs(V_ub)^2 | 8.84703e-4 | 8.84650e-4 |
| abs(V_cb)^2 | 6.039e-6 | 6.039e-6 |
| abs(V_tb)^2 | 1.760e-9 | 1.760e-9 |
| y_d | 1.452e-7 | 1.452e-7 |
| y_s | 1.568e-7 | 1.568e-7 |
| y_b | 8.807e-10 | 8.807e-10 |
| J | 5.40355e-4 | 5.40322e-4 |

The positive J values are approximately 3.11530924784e-5 and 3.11530935015e-5. Negative J has absolute relative error greater than 1.99945 at both ordinals. The old zero belongs to the sufficient 1e-7-turn interval. The new zero lies outside it by a factor exceeding 64.85, while the actual thirteen positive-branch errors all satisfy their prescribed windows. Both first-clock fractional parts are strictly above 0.66081 and below 0.66083, with distance greater than 0.16081 from the nearest half-integer wall.

## Replay

Use the [package replay](../README.md#replay) to fetch the old-zero certificate and run `check.py` with the included strip receipt. `observables.json` contains the reference dictionary, all interval values and all individual status decisions for each branch. The normal and optimized runs produced byte-identical JSON. The original direct check against the three source files at the pinned commit agreed with the independent reference coordinate, matrix entries, three mixing-angle readouts and signed J at both held-out ordinals and both orientations.

The reference fit was fixed before the two held-out comparisons. The calculation gives finite interval evidence of flavor compatibility conditional on the prescribed model and supplied zero certificates. It provides no mechanism for selecting either the Yukawa dictionary or the CP branch from the same microphysical action.
