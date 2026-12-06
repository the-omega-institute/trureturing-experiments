"""Compose the requested research deliverable from real scientific receipts."""
from pathlib import Path
from fractions import Fraction as F
import json,re
B=Path(__file__).parent
read=lambda n:json.loads((B/n).read_text())
a,p,h,run,c,check=map(read,['acceptance.json','paired-row.json',
 'relative-supplier-headroom.json','r276-computation-result.json',
 'context.json','r276-final-book-check-result.json'])
assert a['status']==p['status']==h['status']=='pass'
assert run['status']=='complete' and check['exit_code']==0
assert F(a['band_floor'])>F(659,100)
assert F(p['paired_band_floor'])>F(824,125)
check_summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',(B/'r276-final-book-check.log').read_text())
assert check_summary
table=['| p | Gamma lower L | original norm upper C | original k | paired k |',
       '| ---: | ---: | ---: | ---: | ---: |']
for v,w in zip(a['accepted'],p['receipts']):
 assert v['carrier']==w['carrier']
 table.append(f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['k']} | {w['paired_k']} |")
frozen=read('frozen-provenance.json')
archive=read('archive1257-landing.json') if (B/'archive1257-landing.json').exists() else read('archive1257-status.json')
pred=read('predecessor8456-landing.json') if (B/'predecessor8456-landing.json').exists() else read('predecessor8456-status.json')
text=f'''# R276: complete original CM blocks and exact paired-supplier headroom

The atomic hypothesis is to certify complete eleven-sector blocks
p=1057,...,1072 against the unchanged p=3 target, retaining the original
unweighted suppliers and separately testing the already reviewed paired-row
gate. Scope was claimed on books issue #5917 before computation. This is
manual analysis and exact scientific computation, not a new Lean theorem,
not an independent complete numerical replay, and not a complete independent
RH proof. No book or Lean source was changed.

The reference remains Alpöge's proof and lsernau/grh-lean's November 25
compact edition, 76,149 lines and 794 modules. Its A/B/C theta-lift proof
and the Brox/Rubinstein simplifications remain the book's SOTA baseline.
Classical RH and Dirichlet GRH have frozen Lean proofs. General
Dedekind/Hecke/Artin GRH, zero simplicity and an independent complete
human-readable proof retain their separate outstanding obligations.

## Complete finite result

All sixteen original unweighted tests pass. The weakest original carrier is
p={a['minimum_carrier']}, with matching endpoint {a['band_matching']} and
complete mixed floor {a['band_floor']} >659/100. The paired-row alternative has minimum
p={p['paired_minimum_carrier']}, matching {p['paired_band_matching']} and
mixed floor {p['paired_band_floor']} >824/125; the improvement of the independently
minimized band is {p['band_improvement']}. The exact original prefix stays
{a['prefix_floor']} >17/20. The paired estimates supplement the original
endpoints; they do not overwrite them or any stronger historical subband.

All 1055 predecessor pairs and 82 conclusions are preserved. The new data
prepares 1071 pairs and 84 conclusions. The predecessor candidate is fixed at
8942735c48e7485a9bac69778f674e56a2c02b34; the separately checked live local
baseline is {c['base']} with 1039 pairs and 80 conclusions. No claim about
the unedited future publication or a drifting landing tree follows from
this local check.

{chr(10).join(table)}

The producer covers all 253800448 upper-triangle entries and all 90112
fourth-power rows, retaining all 90112 residue rows in their original paired
order. Independent arbitrary-precision direct products sample 9680
first-square entries and 80 fourth-power entries, including both finite
endpoints. These samples do not replace the complete production rows or
constitute a full independent replay. All 322 signed terms, primitive
corrections, complex chords, ordered endpoint updates and integer-width
guards remain. Gamma retains its positive head and full logarithmic tail;
an independent rational log enclosure reconciles every lower endpoint.

## Exact dimensionless supplier headroom

Keep D=2^20, P=2^28, E=4096 and D^2=P E. The native R is the INTEGER
rounded square, and B_i bounds twice the absolute row sum of R^2; H_i
bounds twice the absolute row sum of U=Q_int^2-P R. For each carrier put

  r=D(L_p/2-delta11-T0)>0,
  delta11=58443/524288, T0=2057305236341/409600000000.

The established paired gate is d_i=2r^2-H_i>=0 and
d_i^2>=2P^2 B_i. Its finite Hermitian proof remains unchanged: row
quadratic estimates yield R^2<=diag(B_i/2); with
C=diag((2r^2-H_i)/(2P))>=0 they give ||Rx||<=||Cx||. A negative
eigenvalue mu of C-R would imply Rv=Cv-mu v and

  ||Rv||^2-||Cv||^2=mu^2||v||^2-2mu sum_i C_ii |v_i|^2>0,

a contradiction. Hence R<=C, and the U row estimate proves
D^2||Qx||^2<=r^2||x||^2. No commutation is assumed. The frozen complex
quadratic-row theorem is reused twice with a_i=conj(x_i).

Now enlarge the SUPPLIED upper bounds by a common dimensionless factor
s>=1, to s B_i and s H_i. This does not assert a physical error model.
For exact r=n/d and s=u/v with n,d,u,v positive integers, the gate is
equivalent to the two INTEGER tests

  z_i=2n^2 v-H_i u d^2>=0,
  z_i^2>=2P^2 B_i u v d^4.

Both guards are necessary. Scalar monotonicity of
s H_i/2+P sqrt(s B_i/2) makes the admitted factors an initial closed
interval. With the baseline admitted and at least one positive supplier,
the interval has finite endpoint s_max. Exact rational bisection gives

  paired:    {h['paired']['admitted_factor']} <= s_max
              < {h['paired']['rejected_factor']},
  rectangle: {h['rectangle']['admitted_factor']} <= s_rect
              < {h['rectangle']['rejected_factor']}.

Each bracket has width 1/4294967296. The paired admitted lower factor
minus the rectangular rejected upper factor is
{h['paired_improvement_lower']}; strict improvement certified:
{h['strict_factor_improvement_certified']}. The first rejected paired row is
carrier {h['paired']['first_rejected_row']['carrier']}, scalar row
{h['paired']['first_rejected_row']['row']}. Every correctly paired row
participates. The boundary factors were also checked directly as rational
inequalities in {h['boundary_rational_checks']} comparisons, independently
of the denominator-cleared bisection expression.

Rectangular admission implies paired admission at every s. Both baseline
gates pass here, so their numerical maximal-factor comparison is defined.
Abstract supplier-class sharpness follows separately for each fixed s by
diagonal R_ii=sqrt(s B_i/2), U_ii=s H_i/2 and
Q_ii=sqrt(P R_ii+U_ii)/D. This is not a perturbation path or sharpness
claim for the actual fixed Toeplitz/truncation matrices. Rejection supplies
no negative vector for those matrices. Equality gives a weak norm gate;
strict true matching still comes from the separately strict Gamma bound.
It does not itself give a strict displayed rational endpoint margin.

## Lean blueprint and review limits

Reuse frozen
D5/S3/Weil/ProjectiveRayleigh/ScaledComplexQuadraticRowBound.norm_complex_quadratic_le_scaled_rows
with a_i=conj(x_i), unit scaling, eta=1 and individual row weights, then
use the finite Hermitian eigenbasis as in the prior paired-row proof.
The scalar relative-factor equivalence needs positive n,d,u,v,P and
nonnegative B_i,H_i. Clearing positive denominators and ring normalization
proves the displayed z tests. The inspected Real.sqrt_le_iff explicitly
retains both the nonnegative comparison and square comparison;
Real.sqrt_le_sqrt gives monotonicity and Real.sq_sqrt handles the
nonnegative radicand. These source APIs and their Mathlib revision are
recorded in scalar-api-provenance.json; no Lean compilation was run. Each rational
endpoint can be checked with exact integer arithmetic after finite row
production has its own formal supplier proof. This is an uncompiled
blueprint, not an already formalized analytic or numerical consumer.

The independent r276_source_review worker checked source adaptation,
Hermitian mathematics and normalization, with 35940 additive-radius and
50609 relative-factor exact rational diagnostics. The owner reused 2767
paired-root diagnostics. No reviewer compiled Lean or independently
recomputed the full native matrices. No oracle or heterogeneous reviewer
seat is claimed. The existing frozen states were read at dev
{frozen['current_dev']} and at book lock {c['lock']}; all four relevant
theorems and their frozen state bytes match the prior inspected versions.
The final limited independent audit recomputed all sixteen original and
paired endpoints and four selected rational boundary comparisons, including
the p=1060, row=5625 upper rejection. It confirms both dyadic brackets and
the positive factor gap. It does not independently replay all 180256
boundary checks or the native matrices; final-mathematical-review.py/.json
preserve its exact scope and source.

## Actual acceptance and remaining obligations

The scientific runner's three stages all exited 0, taking
{run['seconds']:.3f} seconds; recorded maximum child RSS is
{run['max_child_rss_bytes']} bytes. Exact reconciliation, paired-row
postprocessing, relative-factor postprocessing and diagnostics exited 0.
./tbook check --book omega-unification exited 0 in {check['seconds']:.3f}
seconds, with 0 errors, {check_summary[1]} existing warnings and all
{len(check['input_sha256'])} captured inputs unchanged.
No local PDF, browser or film build was run. Original stdout, stderr,
source fingerprints and actual terminal records are retained in
r276-evidence; final-guard.json binds this note to those inputs.

The predecessor archive #1257 is {archive['state']}; books #8456 is
{pred['state']}. Full receipts preserve their actual candidate/landing
identities and checked scope; Pages deployment is not claimed. No new
manuscript PR is opened in this research round.

There remain 148927 positive blocks p=1073,...,149999, the other 1013
phase sectors, the full continuous tail and the corrected 17/2 Schur gap.
Use the exact Gamma weighted form domain and finite-carrier form core.
Apply ell=1435648021/344064000 ONCE to the whole vector, including all
cross-carrier and cross-sector couplings; do not sum already-debited floors.
The historical >79/10, >649/100, >659/100, >31/5, >331/50 and >3289/500
subbands retain their original ranges and suppliers.

All owned scientific and checking children have ended before final Guard.
Native binaries, rounded matrices and bytecode are removed. The new
regenerable coefficient input and unique source/evidence checkpoint remain
in persistent lane storage until archive/publication acceptance. One clean
continuing book worktree is reused, with no additional tree, donor,
unpushed source or change to another owner. Actual cleanup is recorded.

Next: synchronize fresh main containing merged #8456, archive the original R276
sources/receipts and publish all sixteen original pairs plus the exact
relative-supplier headroom argument in the existing bilingual unnumbered
CM appendices. Preserve 1055 prior pairs, 82 conclusions, all original
suppliers/historical floors, full tails, both endpoints, sign/equality and
width guards, weighted domain and one debit. Keep proof pages <=1000
lines. A sound blueprint now exists; the next round should publish it,
without a second consecutive insight-only round.
'''
(B.parent/'notes-r276.md').write_text(text)
print('Wrote notes-r276.md from accepted scientific and check receipts.')
