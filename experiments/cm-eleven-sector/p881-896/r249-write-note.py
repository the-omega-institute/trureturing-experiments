"""Write the authorized research note from accepted original receipts, never provisional values."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent;L=B.parent
read=lambda n:json.loads((B/n).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read('r249-acceptance.json');base=read('r249-baseline-endpoints.json');c=read('r249-final-book-check-result.json');run=read('r249-computation-result.json');review=read('review-quartic-proof.json')
assert a['status']==base['status']==review['status']=='pass' and c['exit_code']==0 and c['inputs_unchanged'] and run['status']=='complete'
w=a['weakest'];rows='\n'.join(f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" for v in a['accepted'])
roots='\n'.join(f"| {v['carrier']} | {v['B']} | {v['H']} | {v['k']} | {v['staged_k']} | {v['chord_k']} | {v['uniform_k']} | {v['conservative_k']} |" for v in a['accepted'])
booklog=(B/'r249-final-book-check.log').read_text();summary=[v for v in booklog.splitlines() if 'check: 1 book' in v];assert len(summary)==1
s=f'''# Round 249: one sign-guarded quartic gate for complete CM blocks p=881,...,896

All sixteen new complete eleven-sector blocks beat the unchanged original p=3 target. The weakest new carrier is p={w['carrier']}; after one complete crossing debit the new band gives {a['band_mixed_floor']}>{a['display_floor']}, with strict margin {a['display_floor_margin']}. The signed original prefix through 896 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, a shorter compact GRH proof, an independent human proof of RH or a continuous CM-gap proof.

Scope was claimed on books issue5917 before the scientific run. All 879 predecessor pairs p=2,...,880 and 60 prior interval-specific conclusions were reconciled against fixed #8156 head eec0f25e524f2bbd7e266602bb969f4bd36024c7. This includes the corrected historical 721..736 interval; each floor was checked only on its own exact interval. No predecessor bytes or green references change. No competing book PR is introduced; this authorized note and compact evidence live outside the repository.

## One hypothesis: remove intermediate upward rounding

Keep the exact finite Hermitian matrices and full residue rows from the previous construction. Replace only the scalar norm admission by a single sign-guarded quartic predicate. The four retained same-source estimates remain as comparisons. This reduction removes one artificial upward rounding; neither the Hermitian norm identity nor the existing finite Toeplitz construction is claimed as new mathematics. The source baseline remains lsernau/grh-lean grh-compact at 72fead102f663d5c7a407964a13dc0cf9d977207 (76,149 code lines, 794 project modules), with the sourced Brox/Rubinstein simplifications and the boundary between certified Dirichlet GRH and open general Dedekind/Hecke/Artin GRH, zero simplicity and independent proof routes unchanged.

Use N=512, M=1024, n=5632, sectors -5,...,5, D=2^20, E=4096, W=D^2/E=2^28, h=10/(NM) and T=2*pi/h. Retain all 322 signed arithmetic terms with adjoints and primitive corrections at 25,625,15625. Both fractional shifts are combined before rounding. Phase and weight denominator is 2^25; the full coefficient error is

    delta = 44*322*(200/2^25+2/2^20) = 58443/524288.

The retained q(-d)=q(d)* and Q_ij=q(j-i)/D use the original ordered matrix products. For S_ij=sum_(k=0)^(N-1)q(k-i)q(j-k), keep BOTH finite endpoints:

    S_(i+1,j+1)-S_ij = q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

There is no periodic completion and no interchange of noncommuting sector products. Truncate real and imaginary components of S/W toward zero to form Hermitian R. With U=S-WR, exactly

    Q^2=R/E+U/D^2.

Odd truncation preserves Hermitian symmetry and the real diagonal. The complete least-integer modulus rows use h(z)=0 at z=0 and h(z)=isqrt(4|z|^2-1)+1 otherwise. H=max_i sum_j h(U_ij) gives ||U||<=H/2 by equal Hermitian row and column bounds. The FULL rounded fourth-power rows give ||R||^2<=B/2; their scalar modulus supplier is still the retained chord ceiling, not a newly improved rounded-fourth-power calculation. All norms are Euclidean operator norms.

## A complete radical-free proof and exact leastness

Take a nonnegative integer k and the SIGNED quantity d=2k^2-H. Admit k precisely when

    d >= 0  AND  d^2 >= 2*B*W^2.

Since Q is Hermitian, ||Q||^2=||Q^2||. The exact decomposition, triangle inequality and complete residue row bound give

    2D^2 ||Q||^2 <= 2W ||R|| + H.

Also (2W||R||)^2<=2BW^2<=d^2. Both 2W||R|| and d are nonnegative, so comparing their squares gives 2W||R||<=d. Consequently D^2||Q||^2<=k^2. Positivity of D and nonnegativity of the norm and k give ||Q||<=k/D. This proof uses no square-root function, eigenvector bookkeeping or rounded intermediate r.

For k>0 leastness is certified by the adjacent rejection

    2(k-1)^2-H < 0  OR  (2(k-1)^2-H)^2 < 2BW^2.

The predicate is monotone: before the signed gap becomes nonnegative nothing admits, and afterwards both the gap and its square increase. At B=H=0 the least k is zero and the predecessor test is omitted. Binary search in arbitrary-precision Python accepts only the displayed exact integer predicates. An independent reconstruction sets J=ceil_sqrt(2BW^2) and computes k=ceil_sqrt(ceil((H+J)/2)); it agrees for every accepted carrier. The finite checks are diagnostics for this proved reduction, not substitutes for its quantifiers.

The sign condition cannot be dropped. In a genuine scalar truncation take D=2,E=1,W=4,Q=1/2,R=0,U=1,H=2,B=0,k=0. Then Q^2=R/E+U/D^2, |U|=H/2<W and ||R||^2=B/2, while d=-2 and d^2>=2BW^2. Yet ||Q||=1/2>0=k/D. In Lean the subtraction must be performed in the integers or reals after casting; natural subtraction would erase this branch.

Let r be the previous least integer with 2r^2>=B, and k_old its staged root with 2k_old^2>=2Wr+H. Then d_old>=2Wr>=0 and d_old^2>=4W^2r^2>=2BW^2. Therefore the new least k<=k_old for the identical matrix, H and B. This compares matching endpoints, not unrelated band minima. On this accepted band {a['strict_quartic_improvements']}/16 integer roots improve strictly; the gains in carrier order are {a['integer_gains']}, in units of 1/D. The four retained norm consumers use the staged radical H, the chord Hc, the uniform real-diagonal Hermitian debit (99n-29)/(70E)=557539/286720, and the conservative debit 2n/E=11/4. None is discarded or recalculated on another matrix.

| p | Complete B | Full radical H | Quartic k | Staged radical k | Chord k | Uniform k | Conservative k |
|---|---|---|---|---|---|---|---|
{roots}

All neighboring quartic sign/square guards, old adjacent squares and integer-width constraints are retained in r249-acceptance.json. The native multiplication guards remain 512^2*11*M_q^2<2^62 and 99*6*512*11*M_q^2<2^63. First-square row sums use signed 128 bits. The rounded R matrix is checked in full for Hermitian symmetry before RR* is treated as R^2, and 8n^2*M_R^2<2^61 covers fourth-power products and row sums. The new quartic comparison uses arbitrary-precision integers, with no change to native widths. Floating sqrt in the old modulus helper only proposes an integer; exact adjacent squares accept it.

## Exact upstream Lean blueprint, uncompiled

No Lean is written in trureturing-books. The scalar upstream target uses real variables a=||Q||, b=||R||, D,W,B,H,k, with a,b,W,k>=0, D>0 and

    2D^2*a^2 <= 2W*b+H,
    2b^2 <= B,
    0 <= 2k^2-H,
    2BW^2 <= (2k^2-H)^2.

Multiply the second inequality by nonnegative 2W^2, normalize by ring arithmetic, and apply source-inspected sq_le_sq₀ to nonnegative 2W*b and 2k^2-H. Combine with the first inequality, compare (D*a)^2 and k^2 using sq_le_sq₀ again, and finish via le_div_iff₀. Handle k=0 separately only for integer leastness; the scalar implication already includes it. Use integer or real casts before subtracting H.

For matrices open scoped Matrix.Norms.L2Operator. Source-inspected Matrix.l2_opNorm_conjTranspose_mul_self plus Matrix.IsHermitian.eq gives ||Q*Q||=||Q||^2; norm_add_le and norm_smul give the scalar input from the exact decomposition. The retained row/column supplier uses ContinuousLinearMap.opNorm_le_of_re_inner_le and Matrix.l2_opNorm_toEuclideanCLM; applying the same Hermitian norm identity to R supplies 2||R||^2<=B. Exact inspected paths and hashes, proof obligations, boundary counterexample and all casts are in review-quartic-proof.json and review-quartic-diagnostics.json. No compiled lemma, frozen declaration or kernel acceptance is claimed.

## Full Gamma and one crossing debit

For t_p=327680p<pT retain the first 64 positive Gamma terms AND the complete omitted tail:

    L_p < sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
          + log(1+4t_p^2/129^2) < tau_0(pT).

The positive decreasing tail strictly exceeds its integral from 129/2 to infinity, equal to the logarithm. Twelve positive atanh terms and downward rounding at denominator 10^9 produce L_p. A separate rearranged exact head and fifty-term logarithm enclosure with its positive geometric tail validate every new endpoint. The rational pi enclosure gives pi>25/8 and hence t_p<pT. No Gamma or arithmetic sector is omitted.

Keep TARGET=2057305236341/409600000000=L_3/2-C_3 and LOSS=1435648021/344064000=epsilon/2+eta, with epsilon=45056021/172032000 and eta=97/24. Set C_p=k_p/D+delta. Minimize the MATCHING L_p/2-C_p first, then subtract the complete LOSS ONCE for the carrier union. Do not add separately debited subband floors. The full prefix minimum remains original p=3 and TARGET-LOSS=7312209438161/8601600000000>17/20.

For the Gamma diagonal and error form use exactly the same finite carrier set J. Extend their bounded difference first, then Gamma positivity, monotonicity and Tonelli identify exactly the weighted domain

    D_P = {{c : sum_(p in P) tau_0(|p|T)*||c_p||^2 < infinity}}.

The full form is the closed weighted diagonal plus a bounded Hermitian form. Adding the Hilbert norm gives equivalent form norms, with finite carrier sums as a form core; bare Hilbert convergence is insufficient. For nonzero c fix c_p0!=0. Its strict surplus (tau_0(|p0|T)-L_p0)*||c_p0||^2/2 stays in every finite truncation containing p0, preserving strictness without a uniform surplus assumption.

## Accepted exact endpoint pairs

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
{rows}

Through 896 there are 895 positive matching blocks, 1790 signed carriers and prefix dimension {a['prefix_dimension']}. Adding two unit carriers gives dimension {a['prefix_dimension']+11264} and retains -6620796675503/43008000000000>-4/25. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149103 unresolved positive blocks p=897,...,149999. The other 1013 phase sectors, full continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Actual verification and delivery limits

Scientific stages exited {[v['exit_code'] for v in run['steps']]} in {[round(v['seconds'],3) for v in run['steps']]} seconds. Complete squared rows were inconclusive for all sixteen carriers; the complete fourth powers accept the unchanged target. The run covers 90112 scalar fourth-power rows and 253800448 upper-triangle fourth-power entries, with 9680 arbitrary-precision first-square and 80 direct fourth-power entry checks, including both finite endpoints. All 90112 radical and 90112 old chord residue rows are retained. A distinct direct-convolution algorithm reproduces {a['direct_complete_residue_rows']} selected COMPLETE rows ({a['direct_residue_entries']} scalar entries), including both endpoints and both norm maxima. These selected checks complement the full producer; they are not an independent complete numerical replay.

Primary radical diagnostics pass 110269 assertions; the new quartic diagnostics pass 4601 parameter cases. One independent read-only mathematical/source review found no error and passed 232613 assertions without reading any carrier receipt. The review source and inspected Mathlib files have recorded hashes. The scoped production command ./tbook check --book omega-unification exits {c['exit_code']} in {c['seconds']:.3f} s on the fixed pending THROUGH-880 manuscript: `{summary[0]}`. All {len(c['input_sha256'])} captured inputs are unchanged. The new p=881..896 endpoints are in this note, not in the checked manuscript. Any HTTP warnings do not establish remote URL acceptance. The current lock is 6ff53d5be1e4dc8d9ac72a2f8ca42909183609f4; its three cited frozen theorem rows and local SOTA sources match their recorded hashes. No new Lean build, heavy publication build, CI acceptance or Pages acceptance is claimed.

The four original local manuscript files are restored byte-for-byte after checking; pending through-880 snapshots are preserved. Owned regenerable matrices, coefficient arrays and native binaries are removed after exact acceptance; compact sources, original receipts, this note and the one continuing core worktree remain for next-round publication. No extra worktree or testing copy is created. The existing safe reaper was awakened and verified: protected/active caches remained protected and no reclaimable queue item existed. Physical disk availability is read from df, not inferred from apparent artifact sizes.

Existing #8156 has normally merged at 4c0ad5baf58bddb99ea9bb60d1e80cb88a9b9752 after its applicable checks passed; all four actual manuscript paths match their checked bytes. The obsolete cancelled naming run is superseded by the later successful naming run on the same head. Archive #896 has merged and all 97 cited files match the originals at the actual landing. Pages acceptance is not yet verified and is not awaited.

Next: synchronize main containing merged #8156 and verify a covering Pages deployment when available; preserve archive #896 landing 8e5fdcc8820e94ee53018b488941bcafa2811456, archive these original R249 sources and publish all sixteen endpoint pairs plus this shorter scalar proof bilingually in the existing unnumbered appendices. Preserve p={w['carrier']}, band >{a['display_floor']}, original p=3 prefix >17/20, all 879 predecessor pairs and 60 prior conclusions, the four retained estimates, full Gamma, ordered products, both endpoints, integer widths, exact weighted domain, one crossing debit, 149103 unresolved blocks and the 1000-line page limit.
'''
note=L/'notes-r249.md';note.write_text(s)
(B/'note-receipt.json').write_text(json.dumps(dict(status='pass',sha256=sha(note),scientific_acceptance_sha256=sha(B/'r249-acceptance.json'),book_result_sha256=sha(B/'r249-final-book-check-result.json')),indent=2)+'\n')
print('Wrote authorized note with all sixteen exact pairs and complete uncompiled scalar/matrix blueprint.')
