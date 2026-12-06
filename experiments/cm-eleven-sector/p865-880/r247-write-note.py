"""Render the requested research note from the actual accepted receipts."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent;L=B.parent
read=lambda name:json.loads((B/name).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read('r247-acceptance.json');run=read('r247-computation-result.json');c=read('r247-final-book-check-result.json');anchor=read('frozen-SOTA-anchor.json');archive=read('archive-content-landing.json');direct=read('r247-direct-residue.json')
assert a['status']=='pass' and c['exit_code']==0 and c['inputs_unchanged']
w=a['weakest'];rows='\n'.join(f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" for v in a['accepted'])
summary=[x for x in (B/'r247-final-book-check.log').read_text().splitlines() if x.startswith('check:')];assert len(summary)==1
steps=[round(x['seconds'],3) for x in run['steps']]
gain=F(w['chord_norm_upper'])-F(w['norm_upper']);band_gain=F(a['band_mixed_floor'])-F(a['chord_band_mixed_floor'])
text=f'''# Round 247: least integer Euclidean residue ceilings on complete CM blocks p=865,...,880

All sixteen complete eleven-sector blocks beat the unchanged original p=3 endpoint. The weakest new certificate is p={w['carrier']}. After one complete crossing debit the new band floor is {a['band_mixed_floor']}>{a['display_floor']}, with strict margin {a['display_floor_margin']}. The full original signed prefix through 880 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, a shorter compact GRH proof or a continuous CM-gap proof.

Scope was claimed on books issue5917 before research. All 863 predecessor pairs p=2,...,864 and all 58 prior subband/prefix conclusions were reconciled against exact existing #8156 head 115b5b619d41f22d391b8a2525f78ced2019a282, including the corrected historical 721..736 interval. Each historical floor was checked on its own exact interval. The originals remain unchanged. No competing book PR is introduced; the authorized research note and compact evidence are outside the repository.

## One hypothesis and the retained source

Replace the retained piecewise chord allowance for each complex rounding remainder by its least integer Euclidean ceiling. This removes the three branch inequalities from the new residue-modulus supplier; the complete rounded R^2 computation still uses the retained chord bound. Keep its original certificate and both older uniform/conservative suppliers as same-source comparisons. The general finite Toeplitz square, residue decomposition, row/column norm estimate and full Gamma construction are reused from the existing appendix and R245 sources. The new result is the complete next band with a sharper, independently reconstructed residue budget. Neither the known Schur norm inequality nor the arithmetic square-root API is claimed as new mathematics.

Keep N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h, sectors -5,...,5, D=2^20, E=4096 and phase/weight denominator 2^25. Retain the length-ten zero-extended interval, all 322 signed arithmetic terms and their adjoints, primitive corrections at 25,625,15625, both fractional-shift contributions combined before rounding, and the actual no-carry guard. Two envelope lags, eleven target sectors and both Hermitian orientations give exactly

    delta = 44*322*(200/2^25+2/2^20) = 58443/524288.

All matrix norms here are complex Euclidean operator norms. Every weighted compression entry has modulus below 49. Each phase and weight complex error is below 3/2^25. No Gamma or arithmetic sector is omitted.

## Finite products and a shorter exact modulus ceiling

Write q(-d)=q(d)* and Q_ij=q(j-i)/D, preserving the order of all sector matrix products. For S_ij=sum_(k=0)^(N-1) q(k-i)q(j-k),

    S_(i+1,j+1)-S_ij = q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

Both finite endpoint terms remain; there is no periodic completion. For N=2, q(0)=0 and q(1)=[[0,1],[0,0]], the two endpoint diagonal products are BB* and B*B, which differ.

Put W=D^2/E=2^28 and truncate each real and imaginary component of S/W toward zero to obtain R. Define U=S-WR. Odd truncation preserves Hermitian symmetry, U has real diagonal, every component has absolute value below W, and exactly

    Q^2 = R/E + U/D^2.

For a Gaussian integer z=u+iv let A=4(u^2+v^2), and define

    h(z)=0                       if A=0,
    h(z)=Nat.sqrt(A-1)+1          if A>0.

The floor-square-root laws give (h-1)^2<A<=h^2 for A>0. Since all quantities are nonnegative, h>=2*sqrt(u^2+v^2)=2|z|. Conversely, every nonnegative integer b with b>=2|z| has b^2>=A and hence h<=b. Thus h is the least integer ceiling of twice the FULL complex modulus. Also h(conj z)=h(z), h(-z)=h(z), and h(u)=2|u| on the real diagonal. For example h(1+i)=3: using the floor 2 would be unsound because 2^2<8. The Pythagorean case h(3+4i)=10 is exact.

Let chi(z) be the retained three-branch integer chord ceiling. Its proved bound chi>=2|z| and the leastness above imply h<=chi entry by entry, without changing the old chord proof or any historical receipt. On the new band every accepted radical row maximum is strictly below the matching chord maximum. This does not assert that the resulting operator norm estimate is optimal.

Set H=max_i sum_j h(U_ij), and Hc=max_i sum_j chi(U_ij). Hermitian symmetry supplies the identical column bound. For unit x,y, absolute values and 2ab<=a^2+b^2 give

    2 |<Ux,y>| <= sum_ij |U_ij| (|x_j|^2+|y_i|^2) <= H.

Taking the supremum gives ||U||<=H/2 and hence ||U/D^2||<=H/(2D^2). A row-only bound for a general matrix does not suffice: [[1,0],[1,0]] has row maximum 1 but squared Euclidean norm 2.

The complete rounded fourth-power receipt supplies B,r with 2(r-1)^2<B<=2r^2. Since R is Hermitian, ||R||^2=||R^2||<=B/2<=r^2, so ||R||<=r. The same identity for Q and the exact decomposition yield

    ||Q||^2 <= r/E + H/(2D^2).

Choose the least nonnegative integer k with

    2(k-1)^2 < 2Wr+H <= 2k^2,

and use C=k/D+delta. This comparison uses integers only and is the final upward root certificate. The chord, uniform real-diagonal Hermitian and conservative alternatives replace H/(2D^2) by Hc/(2D^2), (99n-29)/(70E)=557539/286720, and 2n/E=11/4, respectively. All four consumers use identical matrices, full Gamma endpoints and fourth-power rows. Every accepted k is strictly smaller than its chord, uniform and conservative counterparts.

At the new weakest carrier p={w['carrier']}, B={w['B']}, r={w['r']}, H={w['H']} at zero-based scalar row {w['maximizing_row']}, while Hc={w['chord_H']} at row {w['chord_maximizing_row']}. The four roots are k={w['k']}, chord k={w['chord_k']}, uniform k={w['uniform_k']} and conservative k={w['conservative_k']}. The exact matching gain over the old chord at THIS same carrier is {gain}. The separately minimized chord band floor is {a['chord_band_mixed_floor']}; the gain between the two separately minimized band certificates is {band_gain}. The uniform band floor is {a['uniform_band_mixed_floor']}. These are bounds on the same sixteen new matrices; they are not comparisons with a preceding band's Gamma values. A weaker sufficient certificate is not a counterexample to a stronger true form bound.

The native square-root routine uses floating sqrt only to propose an integer. It corrects the proposal and accepts only exact signed-128 adjacent-square comparisons. Mathematical acceptance never relies on the floating result. Since |u|,|v|<2^28, A<2^59 and h<3W; row sums are below 3nW<2^63. The separate direct-row reconstruction uses Python arbitrary-precision math.isqrt(A-1)+1.

The original multiplication guards remain: 512^2*11*M_q^2<2^62 and 99*6*512*11*M_q^2<2^63 for the actual generated coefficient bound; first-square row sums use signed 128 bits. The complete R^2 guard is 8*n^2*M_R^2<2^61. Before treating RR* as R^2 the native producer checks the entire rounded matrix for Hermitian symmetry. The guarded W*trunc(S/W) products stay below 2^58. These are bounded generated scientific inputs; no adversarial INT64_MIN input handling is claimed.

## Exact upstream Lean blueprint, uncompiled

The current book repository contains no Lean code. Source inspection confirms Mathlib/Data/Nat/Sqrt.lean supplies Nat.sqrt_le', Nat.lt_succ_sqrt', Nat.le_sqrt', Nat.sqrt_lt' and Nat.eq_sqrt'. For natural a>0 the arithmetic subgoal is

    (Nat.sqrt(a-1))^2 < a AND a <= (Nat.sqrt(a-1)+1)^2.

Use sqrt_le' at a-1 for the first inequality and lt_succ_sqrt' plus natural successor arithmetic for the second. At a=0 handle the zero branch separately. Cast this pair to the nonnegative real squares, using source-inspected Complex.sq_norm and normSq_apply for the real/imaginary expansion, to derive the complex-modulus ceiling. Leastness against chi follows from h-1<b when b^2>=a, or directly from the sqrt comparison. Prove invariance under conjugation and real-diagonal exactness from squared components. Retain the existing Gaussian-integer truncation identity and Hermitian lemmas, then feed every complete H row into the already source-inspected ContinuousLinearMap.opNorm_le_of_re_inner_le, Matrix.l2_opNorm_toEuclideanCLM and Matrix.l2_opNorm_conjTranspose_mul_self route. Finish with the adjacent-square inequality for 2Wr+H, nonnegative casts and the original coefficient error. This is a complete list of intended subgoals, not a compiled proof or a claim that a new frozen declaration exists.

## Complete Gamma, one crossing debit and the weighted domain

For t_p=327680p<pT retain the first 64 positive Gamma terms and the FULL omitted tail:

    L_p < sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
          + log(1+4t_p^2/129^2) < tau_0(pT).

The positive decreasing tail strictly exceeds its integral from 129/2 to infinity, which equals the logarithm. Twelve positive atanh terms with downward rounding at denominator 10^9 give L_p. A separate rearranged exact head and fifty-term logarithm enclosure with its positive geometric tail verify all sixteen values. The retained rational pi enclosure gives pi>25/8 and hence t_p<pT.

The unchanged target is TARGET=2057305236341/409600000000=L_3/2-C_3. The complete epsilon=45056021/172032000 and eta=97/24 supply LOSS=epsilon/2+eta=1435648021/344064000. Minimize matching L_p/2-C_p FIRST, then subtract LOSS ONCE for the carrier union. Do not add separately debited subband floors. The full prefix minimum remains p=3, with TARGET-LOSS=7312209438161/8601600000000>17/20.

For the Gamma diagonal and complete error form use exactly the same finite index set J. Extend their bounded difference first; Gamma monotonicity, positivity and Tonelli then identify exactly

    D_P = {{c : sum_(p in P) tau_0(|p|T)*||c_p||^2 < infinity}}.

The full form is this closed weighted diagonal plus a bounded Hermitian form. Adding the Hilbert norm gives equivalent form norms, and finite carrier sums form a core. Bare Hilbert convergence is insufficient. For nonzero c, fix c_p0!=0: the strict surplus (tau_0(|p0|T)-L_p0)*||c_p0||^2/2 remains in all finite truncations containing p0, so strictness survives without assuming a uniform surplus across all carriers.

## Accepted endpoint pairs

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
{rows}

Through 880 there are 879 positive matching blocks, 1758 signed carriers and prefix dimension {a['prefix_dimension']}. Adding the two unit carriers gives dimension {a['prefix_dimension']+11264} and retains -6620796675503/43008000000000>-4/25. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149119 unresolved positive blocks p=881,...,149999. The other 1013 phase sectors, full continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Actual verification, recovery and delivery limits

Scientific stages exited [0,0,0] in {steps} seconds. Complete squared rows were inconclusive for every new block; complete fourth powers beat the original target. The new complete computation covered 90112 scalar fourth-power rows and 253800448 upper-triangle fourth-power entries, with 9680 arbitrary-precision first-square and 80 direct fourth-power checks covering both finite endpoints. It separately retained all 90112 radical residue rows AND all 90112 old chord residue rows. A distinct direct-convolution algorithm reproduced {a['direct_complete_residue_rows']} complete selected rows, including both maximizing rows and both endpoint rows for every carrier, totaling {a['direct_residue_entries']} entries. Separate exact mathematical diagnostics passed 110269 assertions over 17066 ceiling points and 56 small matrices with 560 complete rows and 8400 arbitrary-precision direct entries. This is not a complete independent numerical audit or Lean compilation. Darwin child maximum RSS was {run['max_child_rss_bytes']} bytes, not aggregate host memory usage.

The initial native square stage exited 2 because the copied carrier-admission upper bound still read 864 after its lower bound moved to 865. Its input producer had already succeeded. Original failed source, stderr and exit records are preserved; the upper bound was corrected to 880 and only affected stages were rerun, reusing the unchanged coefficient arrays. The inherited old-lock assertion also failed; it was replaced by exact frozen metadata readback at the current book lock {anchor['commit']}, preserving the original source. Neither technical failure changed the mathematical target.

The sole book validation ./tbook check --book omega-unification exited 0 in {c['seconds']:.3f} seconds. Actual summary: {summary[0]}. All {len(c['input_sha256'])} captured book inputs stayed unchanged during that invocation. It checks the materialized through-864 manuscript: the four exact #8156 book files were projected onto fixed current baseline {c['base']}, using the actual current lock. All initial local bytes were saved and restored exactly after the check. It does not check a through-880 publication or establish remote CI/Pages acceptance. Original HTTP/request warnings remain locally unverified. No PDF, browser, film, Lean build or new formalization was run.

Archive #893 completed all observed premerge checks, was CLEAN and MERGEABLE at its exact original head, and normally squash-merged at {archive['landed_commit']}. All 97 original candidate blob identities match the landed tree. One auxiliary guard JSON no longer existed at its old local pathname; the immutable candidate-versus-landing tree comparison preserved its original identity without recreating evidence. Book #8156 remains a separate publication/acceptance obligation. The recorded old branch Push/macOS setup failure is precisely an unregistered base arc-body reflection appendix, with forward registration denied because the tracked path set changed. Canonical recovery remains with issue8167 / PR8181; no failing-check merge, direct main push, duplicate repair or gate bypass was attempted. The current raw observation has all checks terminal: PR Check, selected inputs, HTML, current PR conventions, native check and CodeQL succeeded; the old push setup failures remain and one superseded PR conventions run is CANCELLED. These are not all-success merge acceptance. Current observations are saved separately. The registered pr-status entry exited 2 with No such file or directory and unknown; authenticated gh supplied raw observations. The available pr-reminders entry returned no reminders, which does not override the known open PR.

SOTA remains grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207, 25 November 2026, supplied 76149 code LOC and 794 modules, with Brox fixed-modulus and Rubinstein v1.5 simplifications already sourced in the guide. Physical/nonblank counts 112827/95030 are not conflated with code LOC. All fifteen retained source files still match their hashes; the additional Nat.sqrt API file is separately hashed. At the actual lock {anchor['commit']}, the cited classical RH and Dirichlet-GRH GIDs remain frozen theorems with only propext, Classical.choice and Quot.sound. This is metadata inspection, not kernel replay. These manual certificates do not prove general Dedekind/Hecke/Artin GRH, zero simplicity or an independent complete human proof, and accepted compact-proof compression remains zero.

Owned rounded matrices were removed by the producer after checks. The coefficient archive and native binaries are removed after complete scientific acceptance; compact sources, receipts and this note remain protected for archive/publication and acceptance. The four temporary manuscript projections were restored exactly, leaving the assigned core worktree clean with no unpushed commits. No extra worktree was created. The continuing lane retains this one assigned core tree. Actual disk pressure, the existing safe reaper wakeup and its terminal sweep are preserved; active/protected material was not removed.

Next atomic delivery: finish normal acceptance/recovery of existing #8156, synchronize the exact main baseline, archive the original R247 sources/receipts and publish these sixteen endpoint pairs with the least-integer-ceiling argument bilingually in the existing unnumbered appendix. Preserve p={w['carrier']}, band >{a['display_floor']}, the original p=3 prefix >17/20, all 863 predecessor pairs and 58 conclusions, all four same-source norm estimates, full Gamma bounds, ordered products, both finite endpoints, integer widths, weighted domain, one crossing debit, 149119 unresolved positive blocks and the 1000-line page limit. Reuse the existing open delivery if still open; do not create a competing PR or research the following band before this increment is published.
'''
p=L/'notes-r247.md';p.write_text(text)
report=dict(status='pass',sha256=sha(p),scientific_acceptance_sha256=sha(B/'r247-acceptance.json'),book_result_sha256=sha(B/'r247-final-book-check-result.json'),lines=len(text.splitlines()),source_sha256=sha(Path(__file__)))
(B/'note-receipt.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
