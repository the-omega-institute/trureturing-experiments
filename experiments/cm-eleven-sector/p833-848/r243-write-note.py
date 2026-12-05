"""Render accepted scientific results and their actual verification boundary."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json

B = Path(__file__).parent
L = B.parent
read = lambda p: json.loads(p.read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
a = read(B/'r243-acceptance.json')
c = read(B/'r243-final-book-check-result.json')
run = read(B/'r243-computation-result.json')
base = read(L/'r243-baseline-endpoints.json')
review = read(B/'r243-independent-source-review.json')
assert a['status'] == base['status'] == review['status'] == 'pass'
assert c['exit_code'] == 0 and c['inputs_unchanged']
assert run['status'] == 'complete'
w = a['weakest']
old = read(L/'r241-evidence/r241-acceptance.json')['weakest']
dg = F(w['Gamma_lower'])-F(old['Gamma_lower'])
dc = F(w['norm_upper'])-F(old['norm_upper'])
dm = F(w['matching_lower'])-F(old['matching_lower'])
assert dg/2-dc == dm
band = a['band_mixed_floor']
floor = a['display_floor']
table = '\n'.join(f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" for v in a['accepted'])
summary = next(s for s in (B/'r243-final-book-check.log').read_text().splitlines() if s.startswith('check: '))
anchor = read(B/'frozen-anchor.json')
note = f'''# Round 243: complete eleven-sector CM blocks p=833,...,848

All sixteen complete matching blocks beat the unchanged original p=3 endpoint. The minimum occurs at p={w['carrier']}. After one complete crossing debit the new band has exact floor {band}>{floor}, with strict margin {a['display_floor_margin']}. The signed prefix through 848 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, compact-proof compression or a proof of the continuous CM gap.

Scope: https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7441400412. Preserve all 831 predecessor matching pairs p=2,...,832 and all 54 subband/prefix conclusions. Fixed local book sources are through 800; predecessor #8156 contains all pending through-832 content. This round changes no book files and opens no replacement PR. The research note is the authorized deliverable, outside the repository.

## Fixed complete finite contract

N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h, sectors -5,...,5, D=2^20, W=2^25 and E=4096. The original zero-extended interval has length ten. Retain all 322 signed arithmetic terms, their adjoints and primitive corrections at 25,625,15625. Combine fractional shifts with the same sector pair and lag before rounding. Actual displacements satisfy the no-carry guard; two envelope lags, eleven target sectors and two Hermitian orientations give the full coefficient error

    delta=44*322*(200/2^25+2/2^20)=58443/524288.

Each phase/weight complex error is below 3/W, and each complete weighted coefficient has modulus below 49. Thus each product error is below 200/W+2/D. The displayed delta is a complete-row operator bound.

For q(-d)=q(d)* and Q_ij=q(j-i)/D, form S_ij=sum_(k=0)^(N-1) q(k-i)q(j-k). Reindexing the shifted square retains the interval -1,...,N-2 and yields

    S_(i+1,j+1)-S_ij=q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

Keep left addition, right subtraction and this exact product order. Noncommuting sector matrices forbid scalar convolution or periodic completion. For N=2, q(0)=0 and q(1)=[[0,1],[0,0]], the diagonal products BB* and B*B differ.

## A shorter exact proof of the same complex-modulus ceilings

Put x=max(|Re z|,|Im z|), y=min(|Re z|,|Im z|), so 0<=y<=x. The native upper ceilings are unchanged. Their homogeneous squared differences factor as

    (10x+2y)^2-100(x^2+y^2)=8y(5x-12y),
    (7x+4y)^2-64(x^2+y^2)=(12y-5x)(3x-4y),
    (53x+46y)^2-4900(x^2+y^2)=(4y-3x)(697x-696y).

In the first branch 12y<=5x, both factors are nonnegative. In the second, 5x<=12y and 4y<=3x give the two signs. In the third, 3x<=4y and 697x-696y=x+696(x-y)>=0. The proof includes x=y=0 directly. It removes the ratio y/x, the division-by-zero branch and the concavity/endpoints step from the older justification without changing any computational constant or source.

For integer x,y, the exact upward ceilings are 2x+(2y+4)//5, (7x+4y+3)//4 and (53x+46y+34)//35. The first equals ceil((10x+2y)/5), and the other two are the corresponding positive-denominator ceilings. Each is at least twice |z|. All three polynomial identities were checked coefficientwise, followed by 527370 exact supporting assertions over every integer 0<=y<=x<=512 and selected knot/large-integer cases. The finite grid supports the displayed universal algebraic proof; it does not replace it. A separate reviewer accepted the identities, signs and exact ceiling correspondence without reading live carrier norm receipts.

Exact proposed upstream subgoals (uncompiled; no Lean file or proof acceptance is claimed):

```lean
lemma cm_chord_one (x y : ℤ) (hy : 0 ≤ y) (h : 12*y ≤ 5*x) :
    100*(x*x+y*y) ≤ (10*x+2*y)^2

lemma cm_chord_two (x y : ℤ) (h₁ : 5*x ≤ 12*y) (h₂ : 4*y ≤ 3*x) :
    64*(x*x+y*y) ≤ (7*x+4*y)^2

lemma cm_chord_three (x y : ℤ) (hy : 0 ≤ y) (hxy : y ≤ x)
    (h : 3*x ≤ 4*y) :
    4900*(x*x+y*y) ≤ (53*x+46*y)^2
```

For each subgoal obtain nonnegativity of the displayed two factors with linear arithmetic, apply mul_nonneg, and expand by ring/nlinarith. Cast the inequalities to reals only at the final complex norm comparison. Retain the explicit full complex norm; a real-part-only estimate is inadmissible.

## Hermitian rounding and complete fourth powers

Truncate both components of EQ^2 toward zero, obtaining R. Odd truncation preserves conjugation and Hermitian symmetry, and F=Q^2-R/E has real diagonal. Hence |F_ii|<1/E and |F_ij|<99/(70E) for i!=j, since (99/70)^2-2=1/4900>0. Every absolute row sum is at most

    alpha=(1+(n-1)*99/70)/E=(99n-29)/(70E)=557539/286720.

For any matrix A with absolute row and column sums <=alpha, and unit vectors x,y, expand Re<A x,y>, majorize it by sum_(i,j)|A_ij||x_j||y_i| and use 2uv<=u^2+v^2. The column sum bounds the x-square term; the row sum bounds the y-square term, giving ||A||_2<=alpha. Hermitian symmetry makes the two budgets equal here. A=[[1,0],[1,0]] disproves a row-only bound for arbitrary A.

The source-inspected upstream route remains ContinuousLinearMap.opNorm_le_of_re_inner_le (Mathlib/Analysis/InnerProductSpace/LinearMap.lean:409), Matrix.l2_opNorm_toEuclideanCLM (Mathlib/Analysis/CStarAlgebra/Matrix.lean:240), and Matrix.l2_opNorm_conjTranspose_mul_self (line 210). This route and the new integer chord subgoals remain uncompiled. The compact library's l2_opNorm_le_of_apply uses a row-count times column-count loss and is unsuitable for this consumer; its adelic SchurTest is a different interface.

If the complete absolute row sum of R^2 is <=r^2, then Hermitian symmetry and the C*-identity give ||R||<=r and ||Q||^2<=r/E+alpha. R need not be positive semidefinite. Preserve each B,r and check 2(r-1)^2<B<=2r^2. Take the least nonnegative integer k satisfying

    D^2*(70r+99n-29)<=70E*k^2,

and check failure at k-1; C_p=k/D+delta. Preserve the conservative consumer based on (r+2n)/E separately. The refined contract and the original target were fixed before observing this band's norm results. No earlier published endpoint is rewritten.

Before products, enforce 512^2*11*M_q^2<2^62 and 99*6*512*11*M_q^2<2^63, with actual maximum coefficient component M_q. First-square row sums use signed 128 bits. Before squaring R, enforce 8*n^2*M_R^2<2^61, also covering chord numerators and signed-64 complete row accumulation. The native producer checks the entire rounded matrix for Hermitian symmetry before interpreting RR* as R^2. The parsers are bounded scientific-input consumers, not hardened for arbitrary int64 payloads such as INT64_MIN; the generated interval arrays and hash reconciliation enforce the actual input contract.

## Full Gamma, crossing and weighted closure

For t_p=327680p<pT, keep the full lower comparison

    H_p=sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
        +log(1+4t_p^2/129^2).

The omitted positive decreasing Gamma tail strictly exceeds its integral from 129/2 to infinity, equal to the displayed logarithm. Twelve positive atanh terms, rounded down at denominator 10^9, give L_p. A separately rearranged exact head and fifty-term logarithm enclosure with explicit positive geometric remainder verify all sixteen endpoints. The rational pi enclosure gives pi>25/8, hence t_p<pT. No Gamma tail is discarded.

The unchanged original target is TARGET=2057305236341/409600000000=L_3/2-C_3. Complete crossing suppliers are epsilon=45056021/172032000 and eta=97/24; LOSS=epsilon/2+eta=1435648021/344064000. Take the minimum of the matching differences L_p/2-C_p on a carrier union and subtract LOSS once. Separately debited band floors cannot be added. All new blocks exceed TARGET, so the original prefix minimum is still p=3 and TARGET-LOSS=7312209438161/8601600000000>17/20.

Use the same finite positive Gamma index set J in |G_J-D_J|<=epsilon*||c||^2. Extend each finite bounded form to the Hilbert space, then use monotone Gamma suprema, positivity and Tonelli to identify exactly

    D_P={{c:sum_(p in P)tau_0(|p|T)*||c_p||^2<infinity}}.

The uniformly bounded difference polarizes to a bounded Hermitian form. The full Gamma form is the closed weighted diagonal form plus this bounded form; after adding the Hilbert norm, the form norms are equivalent and finite carrier sums form a core. Bare Hilbert convergence is insufficient. For a nonzero family, fix c_p0!=0. Its actual surplus g0=(tau_0(|p0|T)-L_p0)*||c_p0||^2/2>0 remains in every truncation containing p0, so strictness survives form convergence even if the crossing estimate is attained. No uniform positive surplus over all carriers is assumed.

## All exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
{table}

The weakest carrier p={w['carrier']} has B={w['B']}, r={w['r']}, refined k={w['k']} and conservative k={w['conservative_k']}. Its exact improvement over the conservative matching certificate is {w['exact_matching_improvement']}. The floor after one crossing debit is {band}>{floor}, with exact strict margin {a['display_floor_margin']}.

This sufficient band certificate lies below 25/4 by 2731417992049/21504000000000. It does not refute a stronger true bound or provide a negative vector.

Compared with the preceding minimum p={old['carrier']}, the Gamma endpoint changes by {dg}, arithmetic endpoint by {dc}, and matching difference by {dm}. These compare paired endpoints at each actual minimum. Gamma growth alone does not preserve a preceding floor; a weaker sufficient certificate is not a negative vector or a refutation of a stronger true bound.

The inherited plus new complete fourth-power enumeration through 848 covers 4770304 scalar rows and 13435561216 upper-triangle entries, supplemented by 512435 direct first-square entry checks and 4235 direct fourth-power entry checks. This round computes only its new sixteen blocks; inherited counts refer to preserved original receipts.

The prefix has 847 positive blocks, 1694 signed carriers and dimension 9540608. Adding the unit carriers gives dimension 9551872 and retains -6620796675503/43008000000000>-4/25. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149151 unresolved intermediate positive blocks p=849,...,149999. The other 1013 phase sectors, full continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Actual execution and consumer verification

Scientific stage exits are {[v['exit_code'] for v in run['steps']]}, in {[round(v['seconds'], 3) for v in run['steps']]} seconds. Complete squared rows were inconclusive for all sixteen blocks; full rounded fourth powers passed the unchanged target. The new producers covered {a['complete_rows']} scalar rows and {a['complete_fourth_entries']} upper-triangle entries. Arbitrary-precision products independently checked {a['first_square_direct_entries']} first-square and {a['fourth_power_direct_entries']} fourth-power entries, including both finite endpoints. Independent full-Gamma enclosures and exact acceptance passed. Darwin RUSAGE_CHILDREN.ru_maxrss was {run['max_child_rss_bytes']} bytes; it is not aggregate host memory usage.

One independent source/math reviewer checked ordered endpoint products, complete complex chords, Hermitian allowance, integer-width logic, full Gamma contract and weighted closure; 225 separate exact assertions passed. The reviewer also independently accepted the new homogeneous chord factorizations and ceiling correspondence. It did not read the live carrier norm results, replay all matrix entries, compile Lean or rederive every original continuous CM kernel supplier. No complete independent numerical audit or three-seat consensus is claimed.

The command ./tbook check --book omega-unification exited 0 in {c['seconds']:.3f} seconds on fixed head {c['base']}; all {len(c['input_sha256'])} captured book inputs stayed unchanged. Actual summary: {summary}. It validates the unchanged through-800 local book. Separate numerical acceptance covers the new through-848 endpoints, while bytewise predecessor reconciliation covers all 831 pending/landed endpoint pairs and all 54 conclusions through 832. This is not a through-848 publication check, Pages acceptance, heavy PDF/browser/film build or Lean compilation. Original HTTP warnings remain locally unverified.

## Predecessor recovery, SOTA boundary and cleanup

At the recorded predecessor observation, #8156 remains OPEN at 6275e2b45c84b337205c3b8bbee56af9c0243312. Its registry checks exited 1 on the unrelated arc-body English appendix in the immutable base, before CM candidate validation; selected-input and HTML jobs were still running. At the later recorded observation, selected-input validation, the HTML build and the Check summary all succeeded; the registry checks still failed. Existing repairs #8141 and #8154 encounter the same base rejection. The managed local adapter validates the base before the repaired candidate, and the canonical inventory judge separately rejects its comparison snapshot. Exact original logs and states are preserved in this evidence directory. Recovery was handed back on the existing #8141 discussion with the actual run links: https://github.com/the-omega-institute/trureturing-books/pull/8141#issuecomment-7441449290. No duplicate repair, unchanged rerun, managed-tool patch, direct main push or failing-check merge was attempted. These technical failures do not refute the independent CM mathematics. Registry recovery and terminal acceptance remain required before publication.

The reference remains grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207 (25 November 2026), the supplied 76149 code-LOC baseline and 794 project modules, with the separately sourced Brox fixed-modulus and Rubinstein v1.5 simplifications. Existing source counts distinguish 112827 physical and 95030 nonblank project lines from code LOC. Fifteen previously inspected source files still match their exact recorded hashes. At actual local book lock {anchor['commit']}, the three cited RH/Dirichlet-GRH rows are frozen theorems with only propext, Classical.choice and Quot.sound. This is frozen metadata inspection, not kernel replay. These manual certificates do not prove general Dedekind/Hecke/Artin GRH, zero simplicity or an independent complete human proof, and they do not shorten the compact proof.

Compact original sources, receipts and this note are retained in the persistent lane workspace for the next archive/publication and acceptance. Owned rounded matrices are removed after hash reconciliation and direct entry checks; coefficient arrays and native binaries are removed after exact acceptance. No extra worktree was created. The assigned clean core worktree is retained for this continuing lane, with no unpushed commits. Evidence retention ends after the original blobs are archived and the dependent publication/acceptance obligations are met; reusable scratch is not retained under an indefinite possible-future-use rationale.

Next atomic delivery: finish the already owned registry recovery and predecessor #8156 without bypassing CI, synchronize main through 832, archive the original R243 sources/receipts, and publish the sixteen accepted endpoint pairs plus the shorter chord proof bilingually. Preserve p={w['carrier']}, band >{floor}, original p=3 prefix >17/20, all 831 earlier pairs and 54 conclusions, the refined Hermitian debit, full Gamma, ordered products, both endpoints, integer widths, exact weighted domain, one crossing debit and 149151 unresolved positive blocks. Keep the 1000-line page limit and certified/open SOTA boundary. Do not research another band before this publication.
'''
path = L/'notes-r243.md'
path.write_text(note)
receipt = dict(status='pass', sha256=sha(path), band_minimum=w['carrier'],
               endpoints=16, band_floor=band, display_floor=floor,
               universal_chord_proof='three homogeneous exact factorizations',
               scientific_acceptance_sha256=sha(B/'r243-acceptance.json'),
               book_result_sha256=sha(B/'r243-final-book-check-result.json'))
(B/'note-receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
print(json.dumps(receipt, indent=2))
