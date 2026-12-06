# Round 241: complete eleven-sector CM blocks p=817,...,832

All sixteen complete matching blocks beat the unchanged original p=3 endpoint. The minimum occurs at p=822; after one complete crossing debit the band exceeds 25/4, with exact floor 34392399152129/5376000000000 and strict margin 792399152129/5376000000000. The signed prefix through 832 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, proof compression or a proof of the continuous CM gap.

Scope: https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7440463109. Preserve all 815 earlier matching pairs p=2,...,816 and all 52 earlier subband/prefix conclusions. The fixed local manuscript is through 800; pending #8138 contains 801,...,816. This research round changes no book files and opens no new book PR. Publish the accepted endpoints before researching another band.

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

    D_P={c:sum_(p in P)tau_0(|p|T)*||c_p||^2<infinity}.

The uniform difference polarizes to a bounded Hermitian form. Thus the full Gamma form is the closed weighted diagonal form plus a bounded form, with equivalent form norms after adding the Hilbert norm; finite carrier sums form a core. Bare Hilbert convergence is insufficient. For any nonzero family fix c_p0!=0. Its actual positive surplus g0=(tau_0(|p0|T)-L_p0)*||c_p0||^2/2 remains in every truncation containing p0, so strictness survives form convergence even if the crossing estimate is attained. No uniform surplus over all carriers is required.

## A shorter source-inspected operator-norm bridge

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
    {i : Type*} [Fintype i] [DecidableEq i]
    (A : Matrix i i ℂ) {alpha : ℝ} (hpos : 0 ≤ alpha)
    (hrow : ∀ k, ∑ j, ‖A k j‖ ≤ alpha)
    (hcol : ∀ j, ∑ k, ‖A k j‖ ≤ alpha) :
    ‖A‖ ≤ alpha
```

The proof starts by rewriting the goal with the reverse of Matrix.l2_opNorm_toEuclideanCLM, applies ContinuousLinearMap.opNorm_le_of_re_inner_le hpos, introduces arbitrary unit x,y and discharges the displayed finite pairing inequality. This is a proof obligation list, not compiled Lean.

The existing compact-source l2_opNorm_le_of_apply in Lib/General/Analysis/OstrowskiTaussky.lean bounds by (#rows)*(#columns)*M and would lose the required constant. New/Filling/SchurTest.lean treats weighted adelic integral amplitudes rather than this finite matrix consumer. These are local named/source searches, not a complete remote-dev no-match survey. No new Lean file or frozen GID is claimed.

## Exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
| 817 | 42722339907/1000000000 | 1370399/131072 | 2791898961221/256000000000 |
| 818 | 42724786391/1000000000 | 5573569/524288 | 10989213679067/1024000000000 |
| 819 | 8545445977/200000000 | 11185765/1048576 | 4381097227323/409600000000 |
| 820 | 21364835199/500000000 | 11217815/1048576 | 21845387565677/2048000000000 |
| 821 | 42732107937/1000000000 | 11084305/1048576 | 22108645324363/2048000000000 |
| 822 | 10683635627/250000000 | 707609/65536 | 1352961892387/128000000000 |
| 823 | 42736974119/1000000000 | 1382279/131072 | 2770569015357/256000000000 |
| 824 | 42739402777/1000000000 | 11136425/1048576 | 22014318365523/2048000000000 |
| 825 | 4274182849/100000000 | 11090985/1048576 | 4421110459127/409600000000 |
| 826 | 8548850253/200000000 | 5628189/524288 | 2178500001411/204800000000 |
| 827 | 10686667777/250000000 | 5539631/524288 | 11066703810421/1024000000000 |
| 828 | 21374544013/500000000 | 5458611/524288 | 11226183459937/1024000000000 |
| 829 | 10687875507/250000000 | 5592531/524288 | 10965856928961/1024000000000 |
| 830 | 42753913119/1000000000 | 694465/65536 | 1379873486491/128000000000 |
| 831 | 42756321307/1000000000 | 11096769/1048576 | 22109096065243/2048000000000 |
| 832 | 42758726599/1000000000 | 2769283/262144 | 5537478149969/512000000000 |

The weakest carrier p=822 has B=422722424780, r=459741, refined k=11204858 and conservative k=11244308. Its refined arithmetic endpoint is 707609/65536; its exact improvement over the conservative certificate is 19725/524288. The floor after one crossing debit is 34392399152129/5376000000000>25/4, with exact strict margin 792399152129/5376000000000.

Relative to the preceding band's minimum p=802, the Gamma endpoint changes by 1970543/40000000, the arithmetic endpoint by -332967/1048576, and the matching certificate by 28030882907/81920000000. This compares the same Gamma/arithmetic endpoints at each minimum. Gamma growth alone does not justify carrying forward any certificate floor; a weaker sufficient certificate is neither a negative vector nor a refutation of a stronger true bound. All earlier endpoints and individual subband floors are preserved without rewriting them.

The cumulative complete fourth-power enumeration through 832 covers 4680192 scalar rows and 13181760768 upper-triangle entries, supplemented by 502755 direct first-square entry checks and 4155 direct fourth-power entry checks. Inherited counts preserve prior evidence; this round computes only its sixteen new blocks.

The prefix contains 831 positive blocks, 1662 signed carriers and dimension 9360384. Adding the unit carriers gives dimension 9371648, retaining the earlier -6620796675503/43008000000000>-4/25 lower bound. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149167 unresolved positive intermediate blocks p=833,...,149999. The other 1013 phase sectors, continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate open obligations.

## Execution, independent review and actual book validation

The three scientific stages exited [0, 0, 0] in 13.882, 132.526, 769.139 seconds. Complete square-row bounds were inconclusive for all sixteen blocks; complete rounded fourth powers passed the unchanged target. The producer covered 90112 scalar rows and 253800448 upper-triangle fourth-power entries. Arbitrary-precision products checked 9680 first-square and 80 fourth-power entries, including both finite endpoints. Independent exact full-Gamma enclosures and exact acceptance passed. Recorded Darwin RUSAGE_CHILDREN.ru_maxrss is 599228416 bytes, not aggregate host usage.

One separate mathematical/source reviewer checked the new ranges, ordered products, chord bounds, refined Hermitian allowance, integer-width logic and weighted-domain argument. Nine separate rational assertions passed. The reviewer did not inspect live norm results, replay every entry or compile Lean. Its simpler row/column proof is included above. No complete independent numerical audit or three-seat consensus is claimed.

The exact command ./tbook check --book omega-unification exited 0 in 1242.924 seconds on fixed head 2d4c92a3d32a085f925319b6d20a67ca21190e2f; all 415 captured inputs remained unchanged. Its actual summary is: check: 1 book(s), 0 error(s), 44 warning(s). This checks the unchanged through-800 local manuscript. Separate scientific acceptance covers the new through-832 endpoints, and bytewise predecessor reconciliation covers the pending through-816 publication. It does not claim a through-832 publication check, Pages acceptance, PDF/browser/film build or Lean compilation. Any HTTP registration warnings in the original log remain locally unverified.

## Predecessor delivery and remaining technical boundary

Archive #872 is MERGED at 93f7c002bce1245335e3122d155b7468ba06b572 after all five completed checks passed. All 113 original blobs, including the manifest, match the actual landed tree. No duplicated archive was opened.

Book #8138 remains OPEN at 9e6d514c6e78563b143fdbadf08f332a764ab35e. Its content checks, selected-input validation and HTML build passed; registry checks failed because immutable base 2d4c92a3d32a085f925319b6d20a67ca21190e2f contains two unregistered arc-body reflection appendices, introduced by #5064. Existing repair #8141 adds both rows but encounters the same base-inventory rejection. The exact owner and failing boundary are recorded in r241-predecessor-ci-diagnosis.json. No identical CI rerun, duplicate repair, managed-tool patch, direct main push or failing-check merge was attempted. Recovery belongs to the managed registry judge/template owner, after which #8138 must pass normal checks. This technical boundary does not refute or suspend independent CM mathematics.

The current reference is grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207 (25 November 2026): the supplied 76149 code-LOC baseline and 794 project modules. A direct count of the same src/**/*.lean files gives 112827 physical lines and 95030 nonblank lines; upstream README explicitly distinguishes about 76000 code lines, 95000 nonblank lines including comments and 113000 total lines. This round does not claim a new exact lexical code-line recount. Keep the separately sourced Brox fixed-modulus endgame and Rubinstein v1.5 simplifications. At the actual local book lock 63d08100f31ab7d8563971cba7bc4d27c5a48c5f, the three cited RH/Dirichlet-GRH rows are frozen theorems with axioms {propext,Classical.choice,Quot.sound}. This is metadata/source inspection, not kernel replay. These finite certificates do not compress that proof, establish general Dedekind/Hecke/Artin GRH, prove zero simplicity or give an independent complete human proof.

Sources, compact receipts and this note are retained in the persistent lane workspace for the next archive/publication and acceptance. Generated rounded matrices are removed only after independent entry checks and hash reconciliation; coefficient arrays and native binaries are removed after exact acceptance. No extra worktree was created. The assigned clean core worktree remains for this continuing lane, with no unpushed commits.

Next atomic delivery: finish the already owned registry recovery and predecessor #8138, synchronize main through 816, archive the original R241 evidence, and publish all sixteen accepted endpoint pairs bilingually in the existing unnumbered proof/endpoint appendices. Preserve p=822, band >25/4, original p=3 prefix >17/20, all 815 earlier pairs and 52 conclusions, the refined Hermitian debit, full Gamma, ordered products, both endpoints, integer widths, exact weighted domain, one crossing debit and 149167 unresolved positive blocks. Keep the 1000-line page limit and certified/open SOTA boundary. Do not research another band before this publication.
