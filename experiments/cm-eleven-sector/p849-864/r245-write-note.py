"""Render the authorized persistent mathematical note from actual accepted receipts."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent;L=B.parent
read=lambda name:json.loads((B/name).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read('r245-acceptance.json');c=read('r245-final-book-check-result.json');run=read('r245-computation-result.json');res=read('r245-residue-certificates.json');anchor=read('frozen-SOTA-anchor.json');base=read('r245-baseline-endpoints.json')
assert a['status']=='pass' and c['exit_code']==0 and c['inputs_unchanged'] and run['status']=='complete'
w=a['weakest'];p=w['carrier'];floor=a['display_floor'];uniform=a['uniform_band_mixed_floor']
rows='\n'.join(f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" for v in a['accepted'])
summary=[v for v in (B/'r245-final-book-check.log').read_text().splitlines() if v.startswith('check: ')]
assert len(summary)==1
text=f'''# Round 245: complete eleven-sector CM blocks p=849,...,864 with actual residue rows

All sixteen complete blocks beat the unchanged original p=3 endpoint. The minimum occurs at p={p}. After one complete crossing debit the new band has exact floor {a['band_mixed_floor']}>{floor}, with strict margin {a['display_floor_margin']}. The original signed prefix through 864 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, a compact-proof compression or a continuous CM-gap proof.

Scope: the R245 claim on books issue5917, recorded in claim-result.json. All 847 predecessor pairs p=2,...,848 and all 56 prior subband/prefix conclusions were reconciled against the exact original #8156 bytes at dd71e350d19e512155e1609f4c6b0b3bfaba0b48. No book file changes or replacement PR are introduced in this research round. The authorized research note is outside the repository. The local book remains through 800; the existing pending publication contains through 848.

## One hypothesis, with explicit reuse and unchanged contract

Reuse the complete original rounding-residue row method already published for p=2,3 (notes-r178.md and the existing bilingual appendix). Apply it to the new band and compare it against both the uniform real-diagonal Hermitian allowance and the older conservative allowance using exactly the same matrices, Gamma endpoints and fourth-power rows. Neither the general residue theorem nor its integer-square formula is new in this round. The new deliverable is the complete same-source numerical band, with a directly convolved check of each maximizing residue row and both finite endpoint rows; this differs from the last bands that used the uniform allowance.

N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h, sectors -5,...,5, D=2^20, E=4096 and phase/weight denominator 2^25. Keep the original zero-extended interval of length ten, all 322 signed arithmetic terms and their adjoints, primitive corrections at 25,625,15625, both fractional-shift contributions combined before rounding, and the actual no-carry guard. Two envelope lags, eleven target sectors and both Hermitian orientations give the unchanged complete coefficient error

    delta=44*322*(200/2^25+2/2^20)=58443/524288.

Each weighted compression entry has modulus below 49. Phase and weight errors are below 3/2^25 in complex modulus. No arithmetic or Gamma sector is discarded.

## Exact finite products, actual remainders and the three norm consumers

Write q(-d)=q(d)* and Q_ij=q(j-i)/D, with sector matrices in the indicated order. For S_ij=sum_(k=0)^(N-1)q(k-i)q(j-k),

    S_(i+1,j+1)-S_ij=q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

Keep the left endpoint addition and right endpoint subtraction. The product order is essential for noncommuting sector matrices. There is no periodic completion. The N=2 example with q(0)=0 and q(1)=[[0,1],[0,0]] separates BB* from B*B.

Put W=D^2/E=2^28 and truncate both components of S/W toward zero to obtain R. Then U=S-WR is a Gaussian-integer Hermitian matrix, its diagonal is real, each component has absolute value below W, and exactly

    Q^2=R/E+U/D^2.

For x=max(|Re z|,|Im z|), y=min(|Re z|,|Im z|), the integer chord ceilings bounding twice the FULL complex modulus are

    chi(x,y)=2x+(2y+4)//5                   if 12y<=5x,
             (7x+4y+3)//4                 if 12y>5x and 4y<=3x,
             (53x+46y+34)//35             otherwise.

Their universal proof is the retained homogeneous factorization:

    (10x+2y)^2-100(x^2+y^2)=8y(5x-12y),
    (7x+4y)^2-64(x^2+y^2)=(12y-5x)(3x-4y),
    (53x+46y)^2-4900(x^2+y^2)=(4y-3x)(697x-696y).

The factors have the required signs in their branches, including x=y=0. Integer ceiling divisions preserve the upper direction.

Enumerate all scalar rows and let H=max_i sum_j chi(U_ij). Hermitian symmetry gives the same column bound. For a matrix A whose absolute row and column sums are at most alpha, expand Re<Ax,y> for unit x,y and use 2uv<=u^2+v^2; row and column sums give ||A||<=alpha. Thus ||U/D^2||<=H/(2D^2). A row-only bound is insufficient for a general non-Hermitian matrix; [[1,0],[1,0]] has row maximum 1 and norm sqrt(2).

The complete R^2 certificate supplies B,r with 2(r-1)^2<B<=2r^2. The Euclidean C*-identity for Hermitian R gives ||R||<=r, without positive semidefiniteness of R. Consequently

    ||Q||^2 <= r/E + H/(2D^2).

Choose the least nonnegative integer k satisfying

    2(k-1)^2 < 2Wr+H <= 2k^2,

and take C=k/D+delta. This exact integer test eliminates fractions in the final root comparison. The source-inspected, uncompiled Mathlib route uses ContinuousLinearMap.opNorm_le_of_re_inner_le, Matrix.l2_opNorm_toEuclideanCLM and Matrix.l2_opNorm_conjTranspose_mul_self. The original entrywise row-count times column-count bound would lose the required constants.

Exact proposed upstream subgoals (uncompiled; no Lean file is written in this book repository): prove odd truncation and S=WR+U over Gaussian integers; preserve IsHermitian for R,U; prove the three chord inequalities; transfer the complete H row bound via the row/column inequality; combine the two C*-identities with Q^2=R/E+U/D^2. The remaining arithmetic subgoal for natural W,r,H,k is the exact adjacent-square comparison 2(k-1)^2<2Wr+H<=2k^2, followed by the cast to the nonnegative real square root. No independently useful new frozen declaration is claimed without a live upstream consumer.

The older exact allowances remain separately recorded:

    uniform=(99n-29)/(70E)=557539/286720,
    conservative=2n/E=11/4.

Every new complete row allowance lies strictly between 1 and 107/100, below the uniform allowance; this is an exact finite-band statement, not a universal rounding theorem. Every resulting k is checked against its matching original uniform and conservative roots. No earlier endpoint is overwritten. The residue-aware band floor is {a['band_mixed_floor']}; the separately minimized uniform band floor is {uniform}. These compare the same new sixteen matrices, not a preceding band's Gamma values. The new display floor is the largest strict twentieth-grid value below the exact completed certificate. The uniform certificate is below that display floor by {a['uniform_display_deficit']}; this is a limitation of that sufficient bound, not a refutation of the true form inequality.

Before products, retain 512^2*11*M_q^2<2^62 and 99*6*512*11*M_q^2<2^63; first-square row accumulators use signed 128 bits. Before the complete R^2 accumulation, retain 8*n^2*M_R^2<2^61. The native producer checks the entire rounded matrix for Hermitian symmetry before interpreting RR* as R^2. For the new remainder path, |component|<W, chi<3W and each residue row<3nW<2^63. Multiplication W*trunc(S/W) is bounded by 2^58 after its component guard. These are generated bounded scientific inputs; no hardened handling of adversarial INT64_MIN payloads is claimed.

## Complete Gamma and one crossing debit

For t_p=327680p<pT retain

    L_p < sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
          +log(1+4t_p^2/129^2) < tau_0(pT).

The omitted positive decreasing Gamma tail strictly exceeds its integral from 129/2 to infinity, equal to the displayed logarithm. Twelve positive atanh terms and downward rounding at denominator 10^9 produce L_p. An independent rearranged exact head and fifty-term logarithm enclosure, with its positive geometric remainder, verify all sixteen endpoints. The rational pi enclosure gives pi>25/8, hence t_p<pT. No positive Gamma tail is discarded.

The unchanged original target is TARGET=2057305236341/409600000000=L_3/2-C_3. The complete suppliers epsilon=45056021/172032000 and eta=97/24 give LOSS=epsilon/2+eta=1435648021/344064000. Minimize matching L_p/2-C_p first, then subtract LOSS once for the carrier union. Separately debited subband floors cannot be added. The full prefix minimum remains p=3 and TARGET-LOSS=7312209438161/8601600000000>17/20.

The Gamma diagonal must use the same finite index set J as the complete error form. Its bounded difference extends first; monotone Gamma suprema, positivity and Tonelli then identify exactly the weighted form domain

    D_P={{c:sum_(p in P)tau_0(|p|T)*||c_p||^2<infinity}}.

The full Gamma form is the closed weighted diagonal form plus a bounded Hermitian form; adding the Hilbert norm gives equivalent form norms and finite carrier sums form a core. Bare Hilbert convergence is insufficient. For nonzero c, fix c_p0!=0. The strict surplus (tau_0(|p0|T)-L_p0)*||c_p0||^2/2 persists in every truncation containing p0, so strictness survives convergence without a uniform positive surplus over all carriers.

## All exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
{rows}

At the new weakest carrier p={p}, B={w['B']}, r={w['r']}, H={w['H']}, maximizing scalar row={w['maximizing_row']}, k={w['k']}, uniform k={w['uniform_k']} and conservative k={w['conservative_k']}. The exact matching gain over the uniform consumer at this same carrier is {w['exact_matching_gain_over_uniform']}. Gamma growth alone does not preserve a preceding certificate floor; a weaker sufficient certificate is not a negative vector or a refutation of a stronger true lower bound.

Through 864 there are 863 positive matching blocks, 1726 signed carriers and prefix dimension {a['prefix_dimension']}. Adding the two unit carriers gives dimension {a['prefix_dimension']+2*5632} and retains -6620796675503/43008000000000>-4/25. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149135 unresolved positive blocks p=865,...,149999. The other 1013 phase sectors, full continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Actual execution and verification limits

Scientific stage exits are {[v['exit_code'] for v in run['steps']]} in {[round(v['seconds'],3) for v in run['steps']]} seconds. Complete squared rows were inconclusive for every new block; complete fourth powers beat the original target. The producers covered 90112 scalar fourth-power rows and 253800448 upper-triangle fourth-power entries, with 9680 arbitrary-precision first-square and 80 direct fourth-power entry checks including both finite endpoints. The residue-only producer separately enumerated every one of 90112 residue rows. For each carrier, a distinct direct q-convolution algorithm reproduced its full maximizing row and both endpoint rows, totaling 48 complete rows and 270336 scalar entries. Its signed-int64 bound is checked before convolution; 84 small matrices and 840 complete rows were compared to arbitrary-precision direct products, passing 14288 assertions. The independent source/math review passed 34974 assertions on 80 separate small matrices and did not read live carrier norm receipts. This is not a complete independent numerical audit or Lean compilation. Darwin child maximum RSS was {run['max_child_rss_bytes']} bytes, not aggregate host memory usage.

The sole book validation ./tbook check --book omega-unification exited 0 in {c['seconds']:.3f} seconds on fixed head {c['base']}. All {len(c['input_sha256'])} captured book inputs stayed unchanged. Actual summary: {summary[0]}. It checks the unchanged local through-800 publication; independent scientific acceptance covers the new through-864 endpoints, and bytewise predecessor reconciliation covers all pending through-848 content. This is not a through-864 publication check, Pages acceptance, heavy PDF/browser/film build or Lean compilation. Original HTTP warnings remain locally unverified.

## Predecessor delivery, SOTA and cleanup

Archive #892 completed all observed checks, was CLEAN and MERGEABLE at its fixed original head, and was normally squash-merged at {read('archive-landed-state.json')['mergeCommit']['oid']}. All 105 original archived blob identities match the landed tree. Book #8156 retains its complete pending through-848 increment; latest failure/recovery observations are preserved in the evidence directory. Its older branch push setup fails on an unrelated unregistered base arc-body appendix; registry recovery #8172 and required native file check #8174 are merged. No failing-check merge, check bypass, duplicate repair or direct main push was attempted. Book acceptance and Pages remain separate from the archive's verified landing. The local registered pr-status entry returned exit 2 and unknown with No such file or directory; authenticated gh supplied the actual raw PR/run observations. No successful status is inferred from that tool failure.

The baseline remains grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207 (25 November 2026), 76149 supplied code LOC and 794 project modules, with Brox fixed-modulus and Rubinstein v1.5 simplifications already sourced in the guide. Physical/nonblank counts remain 112827/95030 and are not conflated with code LOC. All fifteen previously source-inspected SOTA/Mathlib files still match their recorded hashes. At the actual local lock {anchor['commit']}, the three cited classical RH/Dirichlet-GRH declarations are frozen theorems with only propext, Classical.choice and Quot.sound. This is metadata inspection, not kernel replay. The manual finite certificates do not prove general Dedekind/Hecke/Artin GRH, simplicity of zeros or an independent complete human proof, and do not shorten the compact proof.

Original sources and receipts remain in this persistent lane workspace for archive/publication and acceptance. Owned rounded matrices are removed after reconciliation and direct checks; arrays and native binaries are removed after exact acceptance. No extra worktree was created. The assigned clean core tree remains for this continuing lane with no unpushed commits. Disk pressure was checked at the actual volume and the existing safe reaper was awakened; active or protected material was not removed. Compact evidence remains protected until its archive and dependent publication/acceptance obligations are met.

Next atomic delivery: finish normal acceptance of #8156 through the existing registry recovery, synchronize the exact main baseline, archive the original R245 sources/receipts and publish all sixteen through-864 endpoint pairs bilingually using the existing residue method. Preserve p={p}, band >{floor}, original p=3 prefix >17/20, all 847 earlier pairs and 56 earlier conclusions, both older norm consumers, full Gamma, ordered products, both endpoints, integer widths, weighted domain, one crossing debit, 149135 unresolved positive blocks and the 1000-line limit. Reuse the existing open delivery while it remains open; do not create a competing PR or research another band before this increment is published.
'''
pth=L/'notes-r245.md';pth.write_text(text)
report=dict(status='pass',sha256=sha(pth),scientific_acceptance_sha256=sha(B/'r245-acceptance.json'),book_result_sha256=sha(B/'r245-final-book-check-result.json'),band_minimum=p)
(B/'note-receipt.json').write_text(json.dumps(report,indent=2)+'\n');print('Wrote authorized note',pth)
