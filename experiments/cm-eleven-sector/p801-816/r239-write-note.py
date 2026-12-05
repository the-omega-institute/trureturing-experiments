"""Render the requested external research note from accepted original receipts."""
from pathlib import Path
from fractions import Fraction as F
import json
B=Path(__file__).parent;L=B.parent
read=lambda n:json.loads((B/n).read_text())
a=read('r239-acceptance.json');c=read('r239-final-book-check-result.json');run=read('r239-computation-result.json')
assert a['status']=='pass' and c['exit_code']==0 and c['inputs_unchanged']
w=a['weakest'];p=w['carrier'];floor=F(a['band_mixed_floor']);display=F(a['display_floor'])
prev=json.loads((L/'r237-evidence/r237-acceptance.json').read_text())['weakest']
comparison=dict(previous_carrier=prev['carrier'],current_carrier=p,
 Gamma_change=str(F(w['Gamma_lower'])-F(prev['Gamma_lower'])),
 arithmetic_change=str(F(w['norm_upper'])-F(prev['norm_upper'])),
 matching_change=str(F(w['matching_lower'])-F(prev['matching_lower'])))
(B/'band-comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
log=(B/'r239-final-book-check.log').read_text();summary=next(v for v in reversed(log.splitlines()) if v.startswith('check:'))
landing=read('book-landed-state.json');arch=read('archive-terminal-state.json')
s=f'''# Round 239: complete eleven-sector CM blocks p=801,...,816

All sixteen complete matching blocks beat the unchanged original p=3 endpoint. The new minimum occurs at p={p}; after one complete crossing debit the new band exceeds {display}, with exact floor {floor} and strict margin {floor-display}. The cumulative signed prefix through 816 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, proof compression or a proof of the continuous CM gap.

Scope: https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7439671535. Preserve all 799 earlier matching pairs p=2,...,800 and all 50 earlier subband/prefix conclusions. The fixed local manuscript contains p=2,...,784; predecessor #8110 publishes the sixteen through 800. There is no new book edit, commit or PR in this research round. This note is the explicitly requested external deliverable; the next atomic round must publish these accepted results before researching another band.

## Complete finite contract and argument

N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h, sectors -5,...,5, D=2^20, W=2^25 and E=4096. Keep the zero-extended original length-ten interval, all 322 signed arithmetic terms, their adjoints and primitive corrections at 25,625,15625. Combine fractional shifts for the same sector pair and lag before rounding. Actual displacements satisfy the no-carry guard, leaving two envelope lags; eleven target sectors and two Hermitian orientations give the complete error

    delta=44*322*(200/2^25+2/2^20)=58443/524288.

The phase/weight complex errors are each below 3/W, and each complete weighted compression coefficient has modulus below 49; their product error is below 200/W+2/D. This is a whole-row operator bound, not an entrywise error without its sector and lag factors.

For q(-d)=q(d)* and Q_ij=q(j-i)/D, form the unscaled square

    S_ij=sum_(k=0)^(N-1) q(k-i)q(j-k).

Reindex the shifted square by k-1, obtaining the finite interval -1,...,N-2. Consequently

    S_(i+1,j+1)-S_ij
       =q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

Retain left addition, right subtraction and the displayed product order. Both endpoints are present. Noncommuting sector matrices cannot be replaced by scalar convolution or periodic completion: for N=2, q(0)=0 and q(1)=[[0,1],[0,0]], the diagonal products BB* and B*B differ.

For x=max(|Re z|,|Im z|), y=min(|Re z|,|Im z|), upward integer ceilings of 2x+2y/5, (7x+4y)/4 and (53x+46y)/35 bound twice the full complex modulus on y/x in [0,5/12], [5/12,3/4], [3/4,1], respectively. The squared surplus over 4(1+r^2) is concave and nonnegative at both endpoints; its last endpoint gap is 1/1225. If x=0 then z=0. No imaginary component is discarded.

Truncate real and imaginary components of EQ^2 toward zero to obtain R. Odd truncation preserves conjugation and Hermitian symmetry; the diagonal of F=Q^2-R/E is real. Thus |F_ii|<1/E and |F_ij|<99/(70E) for i!=j, since (99/70)^2-2=1/4900>0. Every absolute row sum of F is at most

    alpha=(1+(n-1)*99/70)/E=(99n-29)/(70E)=557539/286720.

For w_ij=|F_ij|=w_ji and u_i=|z_i|, use 2u_i*u_j<=u_i^2+u_j^2 to obtain

    |<Fz,z>|<=sum_(i,j)w_ij*u_i*u_j
              <=sum_i(sum_j w_ij)*u_i^2<=alpha*||z||^2.

The Hermitian Rayleigh norm identity gives ||F||<=alpha. If the complete absolute row sum of R^2 is at most r^2, then Hermitian symmetry and the C*-identity give ||R||<=r and ||Q||^2<=r/E+alpha. R need not be positive semidefinite. The real diagonal refinement is essential; an arbitrary complex one-by-one truncation error can have modulus above 1/E.

Keep each original integer B,r and verify 2(r-1)^2<B<=2r^2. Choose the smallest nonnegative integer k with

    D^2*(70r+99n-29)<=70E*k^2,

and check failure for k-1. Then C_p=k/D+delta bounds the complete arithmetic norm. Retain the conservative consumer based on (r+2n)/E for comparison. Neither the refined truncation debit nor coefficient error was selected after reading this band's norm results; the exact contract was fixed first. Earlier published endpoints are not silently rewritten.

Integer checks precede products and endpoint updates. For the actual largest coefficient component M_q, retain 512^2*11*M_q^2<2^62 and 99*6*512*11*M_q^2<2^63. First-square row sums use signed 128 bits. Before squaring R, check 8*n^2*M_R^2<2^61; this also bounds chord numerators and signed-64 complete row accumulation. The native producer checks the entire Hermitian rounded matrix before interpreting RR* as R^2.

## Full Gamma, crossings and weighted closure

For t_p=327680p<pT, retain the complete lower comparison

    H_p=sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
          +log(1+4t_p^2/129^2).

The omitted positive decreasing Gamma tail strictly exceeds its integral from 129/2 to infinity, which equals the logarithm displayed. Twelve positive atanh terms, rounded down at denominator 10^9, give L_p. An independently rearranged exact head and fifty-term logarithm enclosure with explicit positive geometric remainder verify all sixteen lower endpoints. No Gamma tail is dropped. The rational pi enclosure proves pi>25/8, so the chosen t_p is below pT.

Fix TARGET=2057305236341/409600000000=L_3/2-C_3 before new norm results. The complete crossing suppliers remain epsilon=45056021/172032000 and eta=97/24, hence LOSS=epsilon/2+eta=1435648021/344064000. Take the minimum matching endpoint L_p/2-C_p over a carrier union and subtract LOSS once; never add separately debited band floors. Every new block beats TARGET, so the original prefix minimum remains p=3 and

    TARGET-LOSS=7312209438161/8601600000000>17/20.

Use the same finite positive Gamma index set J on both sides of |G_J-D_J|<=epsilon*||c||^2. Each finite form is bounded; extend to the Hilbert space before taking increasing Gamma suprema. Positivity and Tonelli identify the exact domain

    D_P={{c:sum_(p in P)tau_0(|p|T)*||c_p||^2<infinity}}.

The uniform difference polarizes to a bounded Hermitian form. Thus the full Gamma form is the closed weighted diagonal form plus a bounded form, with equivalent form norms after adding the Hilbert norm; finite carrier sums form a core. Bare Hilbert convergence is insufficient. For any nonzero family fix c_p0!=0. Its actual positive surplus g0=(tau_0(|p0|T)-L_p0)*||c_p0||^2/2 remains in every truncation containing p0, so strictness survives form convergence even if the crossing estimate is attained. No uniform surplus over all carriers is required.

## Exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
'''
for v in a['accepted']:
 s+=f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |\n"
s+=f'''
The weakest carrier p={p} has B={w['B']}, r={w['r']}, refined k={w['k']} and conservative k={w['conservative_k']}. Its refined arithmetic endpoint is {w['norm_upper']}. The exact gain over the conservative certificate is {w['exact_matching_improvement']}. The band floor is {floor}; its margin above {display} is {floor-display}.

Relative to the preceding band's minimum p={prev['carrier']}, the Gamma endpoint changes by {comparison['Gamma_change']}, the arithmetic endpoint by {comparison['arithmetic_change']}, and the matching certificate by {comparison['matching_change']}. Compare matching endpoints rather than inheriting a previous floor from Gamma growth. Every earlier endpoint and subband floor remains intact.

The cumulative complete fourth-power enumeration through 816 covers 4590080 scalar rows and 12927960320 upper-triangle entries, supplemented by 493075 direct first-square entry checks and 4075 direct fourth-power entry checks. These cumulative counts preserve the inherited evidence; this round recomputes only its sixteen new blocks.

The prefix has 815 positive blocks, 1630 signed carriers and dimension {a['prefix_dimension']}. Including the unit carriers gives dimension {2*816*5632}, retaining the earlier -6620796675503/43008000000000 > -4/25 lower bound. The union with inherited high carriers retains -16013478709693/5376000000000 > -3 on the exact weighted domain. There remain 149183 unresolved positive intermediate blocks p=817,...,149999. The other 1013 sectors, continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate open obligations.

## Exact uncompiled upstream blueprint and SOTA boundary

No Lean is written in the book repository. Source-inspected interfaces support the following upstream blueprint; it remains uncompiled and has no new frozen GID.

1. Work under Matrix.Norms.L2Operator, not the default entrywise matrix norm. Use Matrix.IsHermitian.pow, odd truncation commuting with conjugation and Matrix.IsHermitian.ext to obtain Hermitian R and F.
2. Matrix.IsHermitian.coe_re_apply_self supplies real diagonals. Combine component errors using Complex.sq_norm and Complex.normSq_apply; split each row with Finset.sum_erase_add to count n-1 off-diagonal entries. Handle an empty index type separately from n>=1.
3. Prove the displayed symmetric weighted quadratic estimate, then transfer using Matrix.isSymmetric_toEuclideanLin_iff, ContinuousLinearMap.norm_eq_iSup_rayleighQuotient and Matrix.l2_opNorm_toEuclideanCLM.
4. Matrix.l2_opNorm_conjTranspose_mul_self and norm_add_le yield the fourth-power/truncation consumer. Exact neighboring integer squares and the unchanged delta give C_p.

This finite norm lemma does not establish source/basis identification, transcendental interval soundness, complete enumeration correctness, Gamma/crossing suppliers or weighted form closure. These remain distinct upstream obligations; local named reuse searches are not a complete remote-dev no-match survey.

The reference SOTA is grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207, 25 November 2026: 76149 source lines and 794 project Lean modules, with the guide's separately sourced Brox fixed-modulus endgame and Rubinstein v1.5 simplifications. At the actual local book lock 8328fd29e2edebce9bc638597aeada9b7d484694, all three cited RH/Dirichlet-GRH frozen rows are theorems with axioms {{propext,Classical.choice,Quot.sound}}. This is source/metadata inspection, not kernel replay. The finite certificates do not compress the compact proof, extend to general Dedekind/Hecke/Artin GRH, prove zero simplicity or supply an independent complete human proof.

## Original execution, review and delivery state

A genuine first attempt was rejected before matrix computation because the copied first-square native admission guard still accepted only 785..800. The actual native exit was 2 and the scientific wrapper exit was 1. The complete first-attempt source, compile records, stdout/stderr and exit record are preserved under first-attempt/. Only that carrier guard was corrected to 801..816. The successful original coefficient array and correctly compiled fourth-power binary were reused; the affected square/fourth stages resumed without regenerating coefficients. This was a technical input-admission error, not a mathematical counterexample.

The three successful scientific stages exited 0 in {', '.join(format(v['seconds'],'.3f') for v in run['steps'])} seconds. All sixteen complete squared-row bounds were inconclusive against TARGET; all sixteen fourth-power refinements passed it. Complete enumeration covers {a['complete_rows']} scalar rows and {a['complete_fourth_entries']} upper-triangle fourth-power entries. Arbitrary-precision direct products check {a['first_square_direct_entries']} first-square entries and {a['fourth_power_direct_entries']} fourth-power entries, including both finite endpoints. The recorded Darwin RUSAGE_CHILDREN.ru_maxrss is {run['max_child_rss_bytes']} bytes; it is not aggregate host usage. Exact acceptance and all sixteen independent full-Gamma enclosures passed.

One separate agent independently reviewed the mathematical argument and native sources, identified the stale carrier guard, and found no further defect after correction. It did not inspect live numerical results, replay every matrix entry or compile Lean. No complete independent numerical audit or three-seat review is claimed.

Predecessor book #8110 is MERGED at {landing['mergeCommit']['oid']}, after all applicable checks terminated successfully/skipped. Its four original publication blobs match the landing. Archive #858 is MERGED at {arch['mergeCommit']['oid']} after all five checks succeeded; all 106 original blobs, including the manifest, match the landing. The earlier archive readback count assumption was corrected: its files mapping has 105 payloads plus the separate manifest. Preserve that initial failed readback assertion. No Pages or Release acceptance is claimed.

The original ./tbook check --book omega-unification exited 0 in {c['seconds']:.3f} seconds on fixed head {c['base']}. All {len(c['input_sha256'])} captured inputs remained unchanged. Its exact summary is: {summary}. This validates the unchanged through-784 manuscript, while separate exact scientific acceptance covers through 816 and predecessor landing/source checks cover publication through 800. No through-816 publication check is claimed. No local PDF, browser or film build ran.

All successful producers remove their rounded matrices after direct checks and hash reconciliation. After successful exact acceptance, coefficient arrays and native binaries are hash-checked and removed; no extra worktree is created. Original sources, first-failure evidence and compact receipts remain protected for the next archive/publication and acceptance. The provided clean core worktree remains assigned to the continuing lane, without unpushed commits.

Next atomic delivery: synchronize main containing merged #8110, archive original R239 sources/receipts and publish all sixteen endpoint pairs bilingually in the existing unnumbered proof/endpoint appendices. Preserve p={p}, band >{display}, original p=3 prefix >17/20, refined Hermitian debit, all 799 earlier pairs and 50 subband/prefix conclusions, full Gamma bounds, ordered products, both finite endpoints, integer widths, exact weighted form domain and one crossing debit. Keep 149183 unresolved positive blocks and the 1000-line page limit. Preserve the compact/Brox/Rubinstein, frozen Dirichlet and open-frontier boundaries. Do not move on to another band before publication.
'''
(L/'notes-r239.md').write_text(s)
print('Saved requested external research note with sixteen accepted endpoints and complete evidence boundaries.')
