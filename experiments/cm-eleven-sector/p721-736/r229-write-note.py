"""Render the requested external mathematical deliverable from accepted receipts."""
from pathlib import Path
from fractions import Fraction as F
import json

B = Path(__file__).parent
L = B.parent
def read(name):
    return json.loads((B/name).read_text())
a = read('r229-acceptance.json')
c = read('r229-final-book-check-result.json')
actual = read('r229-computation-result.json')
assert a['status'] == 'pass' and c['exit_code'] == 0 and c['inputs_unchanged']
w = a['weakest']
old = json.loads((L/'r227-evidence/r227-acceptance.json').read_text())['weakest']
gamma_change = F(w['Gamma_lower'])-F(old['Gamma_lower'])
norm_change = F(w['norm_upper'])-F(old['norm_upper'])
certificate_change = gamma_change/2-norm_change
comparison = dict(old_carrier=old['carrier'], new_carrier=w['carrier'],
                  Gamma_change=str(gamma_change), norm_upper_change=str(norm_change),
                  certificate_change=str(certificate_change))
(B/'r229-band-comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
table = '\n'.join('| '+str(row['carrier'])+' | '+row['Gamma_lower']+' | '+row['norm_upper']+' | '+row['matching_lower']+' |' for row in a['accepted'])
template = r'''# Round 229: complete eleven-sector CM blocks p=721,...,736

Manual finite-certificate research (`ARGUED`), not Lean verification. All sixteen complete matching blocks pass the original p=3 comparison target fixed before any new norm result. The weakest new endpoint is p=@P@. One complete crossing debit gives @MIXED@ > @FLOOR@; the strict margin is @MARGIN@. The signed prefix 2<=|p|<=736 retains 7312209438161/8601600000000 > 17/20 on dimension @DIM@. No new book-source edit, commit or PR is claimed.

Scope was claimed at https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7435786844. All 719 earlier endpoint pairs p=2,...,720 are preserved: 703 current bilingual manuscript pairs agreed exactly with the prior accepted baseline, and sixteen R227 accepted pairs retain their original scientific-source hashes. Their matching minimum remains p=3. Earlier subbands retain their own stronger floors.

## Complete finite argument and exact endpoints

Fix N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h and sectors -5,...,5. Retain the original zero-extended length-ten basis, all fractional shifts, both finite endpoints, all 322 signed arithmetic terms and their adjoints, and primitive corrections at 25,625,15625. Put W=2^25 and D=2^20. The actual no-carry guards d mod M != M-1 justify two lags after combining both fractional shifts before rounding. A true combined fold coefficient has modulus <=1 and its signed half-weight has modulus <49. Each rounded complex weight and unit phase has error <3/W; their product error is <150/W+9/W^2<200/W. The exact W^2/D conversion adds <2/D. Two lags, two orientations and eleven sectors give the complete row/column allowance

    delta = 44*322*(200/2^25+2/2^20) = 58443/524288.

For Gaussian-integer 11-by-11 blocks q(-d)=q(d)*, the finite square uses

    S_ij = sum_(k=0)^(N-1) q(k-i)q(j-k),
    S_(i+1,j+1)-S_ij
      = q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

Reindexing k'=k-1 adds the first product at the lower endpoint and removes the second at the upper endpoint. The noncommuting factors retain their displayed order. Complete native enumeration covers every scalar row; it uses neither a periodic nor an infinite replacement.

For x=max(|Re z|,|Im z|), y=min(|Re z|,|Im z|), the upward integer ceilings of 2x+2y/5, (7x+4y)/4 and (53x+46y)/35 on y/x in [0,5/12], [5/12,3/4] and [3/4,1] bound 2|z|. Writing r=y/x, each difference g(r)^2-4(1+r^2) is concave and nonnegative at both endpoints; the last endpoint gap is 1/1225. Handle x=0 directly. Each integer chord is <=3x.

The pre-multiplication guard N^2*11*M_q^2<2^62 bounds every signed-64 product and recurrence intermediate; 6*N*11*M_q^2 bounds the latter, and 99*6*N*11*M_q^2+34 bounds chord numerators. Acceptance separately checks 99*6*512*11*M_q^2<2^63. First-square rows accumulate in signed 128 bits. The actual rounded-square component bound M_R satisfies 8*n^2*M_R^2<2^61 before its square is formed; this bounds dot-product partial sums, row sums, chord numerators and integer-root operations in signed 64 bits.

Weighted Cauchy-Schwarz proves ||A||^2 <= maxRow(|A|)*maxColumn(|A|): apply it rowwise to |sum_j A_ij x_j|^2, then exchange finite sums. Set E=4096 and R=tau(E Q^2), where Q_ij=q(j-i)/D and tau truncates each real/imaginary component toward zero. Odd truncation preserves Hermitian symmetry. Each complex entry of Q^2-R/E has modulus <2/E, hence ||Q^2-R/E||<=2n/E. R can be indefinite; no positivity of R is assumed. If B bounds twice every absolute row sum of R^2 and 2(r-1)^2<B<=2r^2, Hermitian symmetry gives ||R||<=r. Therefore

    ||Q||^2 <= (r+2n)/E.

Choose the least integer k with D^2*(r+2n)<=E*k^2, checking both neighboring squares. Then the complete arithmetic endpoint is C_p=k/D+delta. Arbitrary-precision sampled entry products include interior entries and both finite endpoints; they supplement the complete native row enumeration.

At t=327680p<pT, using pi>25/8, retain the complete Gamma lower expression

    sum_(j=0)^63 2t^2/((j+1/2)*((j+1/2)^2+t^2))
      + log(1+4t^2/129^2).

The positive summand decreases in j, so the omitted discrete tail strictly exceeds its integral from 129/2 to infinity, exactly the logarithmic term. Every term increases with t. Twelve positive atanh terms and downward rounding at denominator 10^9 define L_p. A separately rearranged 64-term head and 50-term positive atanh series with geometric remainder independently enclose all sixteen endpoints. No Gamma tail is dropped.

| p | Full Gamma lower L_p | Complete arithmetic norm upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
@TABLE@

The minimum p=@P@ has B=@B@, r=@R@ and k=@K@. Keep the complete crossing allowances epsilon=45056021/172032000 and eta=97/24. Subtract their combined loss once:

    LOSS = epsilon/2+eta = 1435648021/344064000,
    @MATCHING@ - LOSS = @MIXED@ > @FLOOR@.

Relative to the preceding band's minimum p=715, the Gamma endpoint changes by @GC@, the arithmetic upper endpoint by @NC@, and the certificate by @CC@. This compares matching endpoints and determines this band's own floor; it does not infer monotonicity from Gamma growth or add separate band floors.

For any nonempty finite certified positive set I, reflection (s,p)->(-s,-p) covers both signs. Its mixed quotient is strictly above min_(p in I)(L_p/2-C_p)-LOSS for every nonzero coefficient family. Joining all earlier bands still takes one minimum and one crossing debit. The original minimum is p=3 with L_3=6301657259/200000000 and C_3=11252715/1048576, so

    2057305236341/409600000000 - LOSS
      = 7312209438161/8601600000000 > 17/20,

with strict margin 849438161/8601600000000. There are 735 positive matching blocks, 1470 signed carriers and dimension @DIM@; the new signed band alone has dimension 180224. Adding unit carriers gives dimension @UNITDIM@ and retains the earlier sufficient floor -6620796675503/43008000000000>-4/25. The established low/high union retains -16013478709693/5376000000000>-3.

For P={p:1<=|p|<=736} union {p:|p|>=150000}, use the exact weighted form domain

    D_P = {(c_p): sum_(p in P) tau_0(|p|T)||c_p||^2 < infinity}.

Use the inherited uniform two-sided bound |G_J(c)-D_J(c)|<=epsilon*||c||^2 for every finite carrier support and the same finite positive Gamma index set J on both sides. Monotone convergence then identifies the full Gamma domain with the weighted diagonal domain; the equivalent form topology makes finite carrier sums a core. This identification does not follow from per-block floors alone. Fix a nonzero component c_p0 and its strict surrogate-diagonal margin g0>0. Every finite truncation containing p0 is bounded below by (m-LOSS)||c_F||^2+g0; form convergence retains g0 even if the crossing estimate reaches equality. No uniform positive margin across all p is needed. Bare L2 convergence is insufficient. The remaining 149263 positive blocks p=737,...,149999, 1013 other phase sectors, continuous/kernel suppliers and finite-rank-corrected 17/2 Schur gap remain unresolved.

## Evidence boundary, formalization blueprint and continuation

The fixed comparison baseline is lsernau/grh-lean grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207 (25 November 2026; 76,149 code lines, 794 project modules), with separately sourced Brox/Rubinstein simplifications as explained in the existing Appendix I. This finite result neither compresses that proof nor extends Dirichlet GRH to general Dedekind/Hecke/Artin GRH, proves simple zeros, or provides an independent complete human proof. The three actual frozen RH/Dirichlet-GRH records at the existing book lock @LOCK@ match theorem kind, statement identity and the standard axiom set {propext, Classical.choice, Quot.sound}. This was metadata verification, not kernel replay. A first parser lookup incorrectly assumed a dotted name; the saved response's ns(n0,length:name) keys and module-level statement_id were then used without a network retry.

An exact upstream blueprint uses Matrix (Fin 5632) (Fin 5632) complex and `open scoped Matrix.Norms.L2Operator`. The inspected existing APIs `Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul`, `Matrix.l2_opNorm_conjTranspose_mul_self` and `Finset.sum_Ico_add_eq_sum_Ico_add_one` support the finite weighted estimate, Hermitian square identity and finite endpoint reindexing. The source searches were scoped, not a complete remote-dev no-match survey. Still required: original-basis orthonormality, identification of folds with the compression, sound transcendental intervals and arithmetic-source interpretation, ordered recurrence, complete integer enumeration, full Gamma comparison, signed crossing supplier and weighted form closure. No Lean was written or compiled in this books repository.

All sixteen initial squared-row bounds @SQUARE@ against the original target; the complete fourth-power refinement @FOURTH@. Actual stage exit codes are @EXITS@, with durations @SECONDS@ seconds (@TOTAL@ seconds total). Maximum individual child high-water RSS was @RSS@ bytes, not aggregate simultaneous or host memory. At most two 242 MiB rounded matrices coexist. The complete fourth-power enumeration covers 90112 scalar rows and 253800448 upper-triangle entries. Separate arbitrary-precision checks cover 9680 first-square and 80 fourth-power entries. Both current native compilations, independent Gamma acceptance and exact receipt/source/hash reconciliation exited 0. A separately tasked worker statically rederived the endpoint, chord, width, norm, coefficient-error and Gamma-tail chains against source hashes; this is not a second complete numerical audit or human review.

@PREDECESSORS@

`./tbook check --book omega-unification` exited 0 on fixed existing head @HEAD@ in @CHECKSECONDS@ seconds, with @INPUTS@ captured inputs unchanged. Its actual summary and remaining warning limits are @WARNINGS@. This validates the existing fixed manuscript through p=704; the new numerical band has separate exact arithmetic acceptance. No heavy PDF, browser or film build ran locally.

Original scientific sources and compact receipts are preserved under `r229-evidence/` for the next atomic archive/publication. All owned numerical and manuscript jobs have ended. Rounded matrices, coefficient arrays, native binaries and resolved transfer bodies were removed; the sole provided core worktree is clean, has no new unpushed commit, and remains assigned to the continuing lane. Original current scientific evidence remains protected until archive/publication acceptance. @DISK@

Next atomic publication: synchronize main containing merged #7935 and its p<=720 text, archive original R229 sources and receipts, then publish the sixteen new endpoint pairs in the existing bilingual unnumbered CM appendices. Preserve minimum p=@P@, this band's >@FLOOR@, original p=3 prefix >17/20, all 719 earlier endpoints/subbands, full Gamma bounds, ordered products, both finite endpoints, integer widths, exact weighted domain, one crossing debit, 149263 unresolved positive blocks, the 1000-line page limit and all compact-proof/open-frontier boundaries.
'''
summary = (B/'r229-final-book-check.log').read_text().strip().splitlines()
summary = next(line for line in reversed(summary) if line.startswith('check:'))
other = read('r229-note-context.json')
subs = dict(P=str(w['carrier']),MIXED=a['band_mixed_floor'],FLOOR=a['display_floor'],MARGIN=a['display_floor_margin'],
            DIM=str(a['prefix_dimension']),UNITDIM=str(a['prefix_dimension']+2*5632),TABLE=table,
            B=str(w['B']),R=str(w['r']),K=str(w['k']),MATCHING=w['matching_lower'],
            GC=str(gamma_change),NC=str(norm_change),CC=str(certificate_change),LOCK=read('r229-frozen-anchor.json')['commit'],
            SQUARE='were insufficient' if len(read('r229-square-certificates.json')['unresolved'])==16 else 'are reported in the exact receipts',
            FOURTH='passed for every unresolved carrier' if not read('r229-fourth-certificates.json')['unresolved'] else 'left unresolved carriers',
            EXITS=', '.join(str(s['exit_code']) for s in actual['steps']),
            SECONDS=', '.join(f"{s['seconds']:.3f}" for s in actual['steps']),TOTAL=f"{actual['seconds']:.3f}",RSS=str(actual['max_child_rss_bytes']),
            HEAD=c['base'],CHECKSECONDS=f"{c['seconds']:.3f}",INPUTS=str(len(c['input_sha256'])),
            WARNINGS=summary+' '+other['warnings'],PREDECESSORS=other['predecessors'],DISK=other['disk'])
for key,value in subs.items():
    template=template.replace('@'+key+'@',value)
assert '@TABLE@' not in template
(L/'notes-r229.md').write_text(template)
print('Rendered requested note from accepted receipts.')
