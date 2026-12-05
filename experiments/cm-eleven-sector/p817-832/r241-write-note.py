"""Write the requested research deliverable from actual accepted terminal receipts."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re
B=Path(__file__).parent;L=B.parent
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'r241-acceptance.json');run=read(B/'r241-computation-result.json')
check=read(B/'r241-final-book-check-result.json');base=read(L/'r241-baseline-endpoints.json')
assert a['status']=='pass' and run['status']=='complete'
assert check['exit_code']==0 and check['inputs_unchanged']
assert a['positive_matching_blocks']==831 and base['all_prior_subbands_checked']==52
weak=a['weakest'];p=weak['carrier'];floor=F(a['band_mixed_floor']);display=F(a['display_floor'])
previous=base['original_endpoint_rows']['802']
gamma_change=F(weak['Gamma_lower'])-F(previous['Gamma_lower'])
norm_change=F(weak['norm_upper'])-F(previous['norm_upper'])
matching_change=F(weak['matching_lower'])-F(previous['matching_lower'])
assert matching_change==gamma_change/2-norm_change
old=(L/'notes-r239.md').read_text()
contract=old[old.index('## Complete finite contract and argument'):old.index('## Exact accepted endpoints')]
review=read(B/'r241-independent-source-review.json')
assert review['status']=='pass'
log=(B/'r241-final-book-check.log').read_text()
summary=re.findall(r'check: 1 book\(s\), 0 error\(s\), [0-9]+ warning\(s\)',log)[-1]
archive=read(B/'archive-content-landing.json');assert archive['matched_original_blobs']==113
anchor=read(B/'frozen-anchor.json')
note=f'''# Round 241: complete eleven-sector CM blocks p=817,...,832

All sixteen complete matching blocks beat the unchanged original p=3 endpoint. The minimum occurs at p={p}; after one complete crossing debit the band exceeds {display}, with exact floor {floor} and strict margin {floor-display}. The signed prefix through 832 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, proof compression or a proof of the continuous CM gap.

Scope: https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7440463109. Preserve all 815 earlier matching pairs p=2,...,816 and all 52 earlier subband/prefix conclusions. The fixed local manuscript is through 800; pending #8138 contains 801,...,816. This research round changes no book files and opens no new book PR. Publish the accepted endpoints before researching another band.

'''+contract+f'''## A shorter source-inspected operator-norm bridge

For a finite complex matrix A, suppose alpha>=0 and every absolute row and column sum is <=alpha. For unit vectors x,y, put u_j=|x_j| and v_i=|y_i|. Then

    Re<A x,y> <= sum_(i,j)|A_ij|u_j*v_i
               <= (1/2)sum_(i,j)|A_ij|(u_j^2+v_i^2)
               <= (alpha/2)(||x||^2+||y||^2)=alpha.

The middle inequality is 2uv<=u^2+v^2. The term containing u_j uses the column sum; the term containing v_i uses the row sum. Therefore ||A||_2<=alpha. In the Hermitian application the two sums agree after interchanging indices, and the real diagonal gives precisely (99n-29)/(70E), with no n-squared entrywise loss.

An exact counterexample prevents dropping the column hypothesis for arbitrary A: A=[[1,0],[1,0]] has every row sum 1, while ||A(1,0)||^2=2>1=||(1,0)||^2. Hermitian symmetry is still essential to the real-diagonal truncation allowance and to R*R=R^2; this general row/column lemma does not remove those hypotheses.

The upstream blueprint remains uncompiled: open Matrix.Norms.L2Operator; expand the Euclidean pairing; use the finite two-vector estimate above with ContinuousLinearMap.opNorm_le_of_re_inner_le (Analysis/InnerProductSpace/LinearMap.lean:409), then Matrix.l2_opNorm_toEuclideanCLM (Analysis/CStarAlgebra/Matrix.lean:240). Use Matrix.IsHermitian.coe_re_apply_self for the real diagonal, odd component truncation for Hermitian R, and Matrix.l2_opNorm_conjTranspose_mul_self for the fourth-power consumer. This avoids the Rayleigh-supremum and spectral transfer steps in the preceding blueprint. Empty index types are harmless in the general estimate; the concrete debit application has n=5632>=1.

A precise proposed upstream statement (uncompiled, with no proof placeholder accepted as evidence) is:

```lean
open scoped BigOperators Matrix.Norms.L2Operator

lemma cm_row_col_l2_bound
    {{i : Type*}} [Fintype i] [DecidableEq i]
    (A : Matrix i i ℂ) {{alpha : ℝ}} (hpos : 0 ≤ alpha)
    (hrow : ∀ k, ∑ j, ‖A k j‖ ≤ alpha)
    (hcol : ∀ j, ∑ k, ‖A k j‖ ≤ alpha) :
    ‖A‖ ≤ alpha
```

The proof starts by rewriting the goal with the reverse of Matrix.l2_opNorm_toEuclideanCLM, applies ContinuousLinearMap.opNorm_le_of_re_inner_le hpos, introduces arbitrary unit x,y and discharges the displayed finite pairing inequality. This is a proof obligation list, not compiled Lean.

The existing compact-source l2_opNorm_le_of_apply in Lib/General/Analysis/OstrowskiTaussky.lean bounds by (#rows)*(#columns)*M and would lose the required constant. New/Filling/SchurTest.lean treats weighted adelic integral amplitudes rather than this finite matrix consumer. These are local named/source searches, not a complete remote-dev no-match survey. No new Lean file or frozen GID is claimed.

## Exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
'''
for v in a['accepted']:
    note+=f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |\n"
note+=f'''
The weakest carrier p={p} has B={weak['B']}, r={weak['r']}, refined k={weak['k']} and conservative k={weak['conservative_k']}. Its refined arithmetic endpoint is {weak['norm_upper']}; its exact improvement over the conservative certificate is {weak['exact_matching_improvement']}. The floor after one crossing debit is {floor}>{display}, with exact strict margin {floor-display}.

Relative to the preceding band's minimum p=802, the Gamma endpoint changes by {gamma_change}, the arithmetic endpoint by {norm_change}, and the matching certificate by {matching_change}. This compares the same Gamma/arithmetic endpoints at each minimum. Gamma growth alone does not justify carrying forward any certificate floor; a weaker sufficient certificate is neither a negative vector nor a refutation of a stronger true bound. All earlier endpoints and individual subband floors are preserved without rewriting them.

The cumulative complete fourth-power enumeration through 832 covers {4590080+a['complete_rows']} scalar rows and {12927960320+a['complete_fourth_entries']} upper-triangle entries, supplemented by {493075+a['first_square_direct_entries']} direct first-square entry checks and {4075+a['fourth_power_direct_entries']} direct fourth-power entry checks. Inherited counts preserve prior evidence; this round computes only its sixteen new blocks.

The prefix contains 831 positive blocks, 1662 signed carriers and dimension {a['prefix_dimension']}. Adding the unit carriers gives dimension {2*832*5632}, retaining the earlier -6620796675503/43008000000000>-4/25 lower bound. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain {a['remaining_positive_blocks']} unresolved positive intermediate blocks p=833,...,149999. The other 1013 phase sectors, continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate open obligations.

## Execution, independent review and actual book validation

The three scientific stages exited {[v['exit_code'] for v in run['steps']]} in {', '.join(format(v['seconds'],'.3f') for v in run['steps'])} seconds. Complete square-row bounds were inconclusive for all sixteen blocks; complete rounded fourth powers passed the unchanged target. The producer covered {a['complete_rows']} scalar rows and {a['complete_fourth_entries']} upper-triangle fourth-power entries. Arbitrary-precision products checked {a['first_square_direct_entries']} first-square and {a['fourth_power_direct_entries']} fourth-power entries, including both finite endpoints. Independent exact full-Gamma enclosures and exact acceptance passed. Recorded Darwin RUSAGE_CHILDREN.ru_maxrss is {run['max_child_rss_bytes']} bytes, not aggregate host usage.

One separate mathematical/source reviewer checked the new ranges, ordered products, chord bounds, refined Hermitian allowance, integer-width logic and weighted-domain argument. Nine separate rational assertions passed. The reviewer did not inspect live norm results, replay every entry or compile Lean. Its simpler row/column proof is included above. No complete independent numerical audit or three-seat consensus is claimed.

The exact command ./tbook check --book omega-unification exited 0 in {check['seconds']:.3f} seconds on fixed head {check['base']}; all {len(check['input_sha256'])} captured inputs remained unchanged. Its actual summary is: {summary}. This checks the unchanged through-800 local manuscript. Separate scientific acceptance covers the new through-832 endpoints, and bytewise predecessor reconciliation covers the pending through-816 publication. It does not claim a through-832 publication check, Pages acceptance, PDF/browser/film build or Lean compilation. Any HTTP registration warnings in the original log remain locally unverified.

## Predecessor delivery and remaining technical boundary

Archive #872 is MERGED at {archive['landed_commit']} after all five completed checks passed. All 113 original blobs, including the manifest, match the actual landed tree. No duplicated archive was opened.

Book #8138 remains OPEN at 9e6d514c6e78563b143fdbadf08f332a764ab35e. Its content checks, selected-input validation and HTML build passed; registry checks failed because immutable base 2d4c92a3d32a085f925319b6d20a67ca21190e2f contains two unregistered arc-body reflection appendices, introduced by #5064. Existing repair #8141 adds both rows but encounters the same base-inventory rejection. The exact owner and failing boundary are recorded in r241-predecessor-ci-diagnosis.json. No identical CI rerun, duplicate repair, managed-tool patch, direct main push or failing-check merge was attempted. Recovery belongs to the managed registry judge/template owner, after which #8138 must pass normal checks. This technical boundary does not refute or suspend independent CM mathematics.

The current reference is grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207 (25 November 2026): the supplied 76149 code-LOC baseline and 794 project modules. A direct count of the same src/**/*.lean files gives 112827 physical lines and 95030 nonblank lines; upstream README explicitly distinguishes about 76000 code lines, 95000 nonblank lines including comments and 113000 total lines. This round does not claim a new exact lexical code-line recount. Keep the separately sourced Brox fixed-modulus endgame and Rubinstein v1.5 simplifications. At the actual local book lock {anchor['commit']}, the three cited RH/Dirichlet-GRH rows are frozen theorems with axioms {{propext,Classical.choice,Quot.sound}}. This is metadata/source inspection, not kernel replay. These finite certificates do not compress that proof, establish general Dedekind/Hecke/Artin GRH, prove zero simplicity or give an independent complete human proof.

Sources, compact receipts and this note are retained in the persistent lane workspace for the next archive/publication and acceptance. Generated rounded matrices are removed only after independent entry checks and hash reconciliation; coefficient arrays and native binaries are removed after exact acceptance. No extra worktree was created. The assigned clean core worktree remains for this continuing lane, with no unpushed commits.

Next atomic delivery: finish the already owned registry recovery and predecessor #8138, synchronize main through 816, archive the original R241 evidence, and publish all sixteen accepted endpoint pairs bilingually in the existing unnumbered proof/endpoint appendices. Preserve p={p}, band >{display}, original p=3 prefix >17/20, all 815 earlier pairs and 52 conclusions, the refined Hermitian debit, full Gamma, ordered products, both endpoints, integer widths, exact weighted domain, one crossing debit and {a['remaining_positive_blocks']} unresolved positive blocks. Keep the 1000-line page limit and certified/open SOTA boundary. Do not research another band before this publication.
'''
pnote=L/'notes-r241.md';pnote.write_text(note)
receipt=dict(status='pass',sha256=sha(pnote),band_minimum=p,band_floor=str(floor),display_floor=str(display),warnings_summary=summary,previous_Gamma_change=str(gamma_change),previous_norm_change=str(norm_change),previous_matching_change=str(matching_change),lean_verification=False)
(B/'note-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
