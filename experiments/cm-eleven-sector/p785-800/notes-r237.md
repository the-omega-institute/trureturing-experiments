# Round 237: complete eleven-sector CM blocks p=785,...,800

All sixteen complete matching blocks beat the original p=3 endpoint. The minimum is p=785: after one complete crossing debit, the new band exceeds 25/4, while the signed prefix through 800 retains >17/20. A diagonal-aware Hermitian truncation bound raises the weakest certificate from below 25/4 to above it without changing any coefficient, finite endpoint, crossing constant or target. All three original scientific stages and exact acceptance exited 0. The fixed-input book check and final guard also exited 0, with all 411 captured inputs unchanged. All finite certificates and norm arguments here are manual ARGUED work, not Lean verification.

Scope: https://github.com/the-omega-institute/trureturing-books/issues/5917#issuecomment-7438803908. Preserve all 783 inherited positive matching blocks p=2,...,784 and every earlier subband. The fixed local manuscript contains p=2,...,768; the original R235 acceptance supplies the sixteen through 784, published by predecessor book #8072. No competing publication of the new band was found.

## Exact finite contract

N=512, M=1024, n=11N=5632, h=10/(NM), T=2*pi/h, sectors -5,...,5, D=2^20, W=2^25 and E=4096. The basis is zero-extended on the original interval of length ten. Include all 322 signed arithmetic terms, their adjoints and primitive corrections at 25,625,15625. Combine fractional-shift contributions for the same sector pair and lag before rounding; the checked no-carry condition leaves two envelope lags. The complete coefficient-error debit remains

    delta=44*322*(200/2^25+2/2^20)=58443/524288.

For q(-d)=q(d)* and Q_ij=q(j-i)/D, define the unscaled finite square by

    S_ij=sum_(k=0)^(N-1) q(k-i)q(j-k).

Replacing k by k-1 in the shifted square changes the summation interval to -1,...,N-2, and therefore

    S_(i+1,j+1)-S_ij
      =q(-i-1)q(j+1)-q(N-1-i)q(j-N+1).

The left addition, right subtraction and displayed product order all matter. For N=2 and q(0)=0, q(1)=[[0,1],[0,0]], the two diagonal products BB* and B*B differ. This is neither periodic completion nor commuting scalar convolution.

The native producers enumerate all scalar rows and check integer bounds before products, endpoint updates and chord numerators. First-square row accumulators use signed 128 bits. Before squaring R they check 8*n^2*maxComponent(R)^2<2^61. Direct arbitrary-precision products independently inspect selected full 11-by-11 blocks and both finite endpoints; these supplements are not a complete independent numerical audit.

For x=max(|Re z|,|Im z|), y=min(|Re z|,|Im z|), the upward integer ceilings of 2x+2y/5, (7x+4y)/4 and (53x+46y)/35 bound twice the full complex modulus on y/x in [0,5/12], [5/12,3/4], [3/4,1]. The squared chord difference from 4(1+r^2) is concave and nonnegative at both segment endpoints. The final endpoint gap is 1/1225. Handle x=0 separately; no imaginary term is omitted.

## A smaller Hermitian truncation debit

Let n>=1 and E>0. Let Q be Hermitian, and construct the integer-component matrix R by truncating the real and imaginary components of E*Q^2 toward zero. Truncation is odd, so it commutes with conjugation and R is Hermitian. Thus F=Q^2-R/E is Hermitian. Every component of F has magnitude strictly less than 1/E, and its diagonal has imaginary part exactly zero. Since

    (99/70)^2-2=1/4900>0,

we have |F_ii|<1/E and |F_ij|<99/(70E) for i!=j. Every absolute row sum is consequently bounded by

    alpha=(1+(n-1)*99/70)/E=(99n-29)/(70E).

For completeness, the Hermitian row bound follows directly from the quadratic form. Write w_ij=|F_ij|=w_ji and u_i=|z_i|. By the triangle inequality and 2u_i*u_j<=u_i^2+u_j^2,

    |<Fz,z>| <= sum_(i,j) w_ij*u_i*u_j
                <= sum_i (sum_j w_ij)*u_i^2
                <= alpha*||z||^2.

The self-adjoint Rayleigh norm identity gives ||F||_2<=alpha. Hermitian symmetry is essential: a matrix with its first column equal to one and every other entry zero has row sums one but Euclidean norm sqrt(n). The diagonal refinement also fails without Hermitian symmetry: the one-by-one matrix (9+9i)/10 has squared modulus 81/50>1 although both component truncations at E=1 vanish.

Now suppose every absolute row sum of R^2 is at most r^2, with r>=0. R need not be positive semidefinite. Hermitian symmetry and the C*-identity give

    ||R||^2=||R^2||<=r^2,
    ||Q||^2=||Q^2||<=r/E+alpha=(70r+99n-29)/(70E).

For n=5632, E=4096 the old squared-norm debit 2n/E=11/4 becomes 557539/286720. The exact reduction is 230941/286720. This is a reduction in the upper-bound error allowance, not a claim about the true matrix norm or the full continuous CM gap.

Keep the original native integer B and r, checking 2(r-1)^2<B<=2r^2. Choose the smallest nonnegative integer k satisfying

    D^2*(70r+99n-29)<=70E*k^2,

and check failure for k-1. Then C_p=k/D+delta bounds the full arithmetic norm. Retain the old k, old C_p and old matching endpoint for comparison; the coefficient error is unchanged. This sharper consumer was fixed before reading the new norm receipts. It does not silently change the original p=3 target or rewrite earlier published endpoint pairs.

Exact diagnostics cover 1024 rational Hermitian squares in dimensions 1..8, odd truncation at 4001 rational inputs, the chord-square gap and the non-Hermitian counterexamples. The argument above proves the universal inequality; the diagnostic cases alone do not. No separate reviewer or independent complete numerical audit is claimed.

## Exact uncompiled upstream blueprint

No Lean is written in the book repository. The following are actual source-inspected interfaces; the bridge remains uncompiled and has no new frozen GID.

1. Work under Matrix.Norms.L2Operator. Use Matrix.IsHermitian.pow for Q^2, prove odd truncation commutes with conjugation, and use Matrix.IsHermitian.ext to obtain Hermitian R. Real scaling and Matrix.IsHermitian.sub give Hermitian F.
2. Matrix.IsHermitian.coe_re_apply_self states that each diagonal entry equals its real part. Combine this with the component truncation bound; for off-diagonal entries use Complex.sq_norm and Complex.normSq_apply, then the exact positive gap (99/70)^2-2=1/4900.
3. Split each finite row sum at i using Finset.sum_erase_add, count n-1 other entries and obtain alpha=(99n-29)/(70E). For the empty index type supply the zero-matrix case separately, rather than using the n>=1 formula with n=0.
4. Transfer the Hermitian quadratic bound through Matrix.isSymmetric_toEuclideanLin_iff, ContinuousLinearMap.norm_eq_iSup_rayleighQuotient and Matrix.l2_opNorm_toEuclideanCLM. The scalar estimate uses 2ab<=a^2+b^2 and symmetry of |F_ij|. No entrywise-max norm is substituted for the Euclidean operator norm.
5. Use Matrix.l2_opNorm_conjTranspose_mul_self for R and Q, norm_add_le and the exact neighboring-square inequalities to derive the refined consumer. Preserve coefficient delta by the triangle inequality.

Still required upstream: identification of the original basis and fold; sound transcendental intervals and arithmetic source interpretation; correctness of the complete finite enumeration; full Gamma and crossing suppliers; weighted form closure. A finite norm lemma alone does not provide any of these obligations. Named local reuse searches are not a complete remote-dev no-match survey.

## Full Gamma and the original matching target

For t_p=327680p<pT retain

    H_p=sum_(j=0)^63 2t_p^2/((j+1/2)*((j+1/2)^2+t_p^2))
          +log(1+4t_p^2/129^2).

Every summand increases with t_p. The omitted positive decreasing Gamma tail strictly exceeds its integral from 129/2 to infinity, which is exactly the logarithm displayed above. Twelve positive atanh terms, rounded down at denominator 10^9, supply L_p. A separate fifty-term enclosure with an explicit positive geometric remainder and independently rearranged head verifies all sixteen lower endpoints. No Gamma tail is discarded.

Before observing any new norm result, fix

    TARGET=2057305236341/409600000000=L_3/2-C_3.

The complete crossing constants remain epsilon=45056021/172032000, eta=97/24 and

    LOSS=epsilon/2+eta=1435648021/344064000.

Take the minimum of the matching endpoints for a carrier union and subtract LOSS once. Do not add separate band floors. If every new block beats TARGET, the inherited prefix retains

    TARGET-LOSS=7312209438161/8601600000000>17/20.

## Infinite unions and the exact weighted form domain

For the same finite positive Gamma index set J on both sides, retain |G_J(c)-D_J(c)|<=epsilon*||c||^2 uniformly on finite carrier vectors. Each D_J is bounded because every Gamma summand is bounded by 2/a. Extend this comparison to the Hilbert space before increasing J. Positivity makes both partial forms increasing. Their suprema are finite together, and Tonelli identifies the diagonal supremum with sum_p tau_0(|p|T)*||c_p||^2. The exact form domain is

    D_P={c:sum_(p in P) tau_0(|p|T)*||c_p||^2<infinity}.

Polarization makes the limiting difference a bounded Hermitian form of norm at most epsilon. The full Gamma form is the closed weighted diagonal form plus this bounded form; their form norms are equivalent after the Hilbert norm is added. Finite carrier truncations form a core. Hilbert-space convergence alone is insufficient.

Strictness persists by fixing one nonzero component c_p0. Its surplus g0=(tau_0(|p0|T)-L_p0)*||c_p0||^2/2>0 survives in every truncation containing p0. The common matching lower bound and one crossing debit retain that same g0. Form convergence preserves this fixed positive margin even if the limiting crossing estimate is attained. A uniform surplus over all carriers is not needed.

## SOTA and evidence boundary

The fixed baseline is grh-compact@72fead102f663d5c7a407964a13dc0cf9d977207, 25 November 2026: 76149 code lines and 794 project Lean modules. The existing guide separately sources Brox's fixed-modulus endgame and Rubinstein v1.5. The actual local book lock is 056ec8011afd4b7508b40d7639b3b79bea476184. All three referenced RH/Dirichlet-GRH frozen theorem rows were checked there; their axioms are {propext,Classical.choice,Quot.sound}. This is metadata/source inspection, not kernel replay.

The finite certificates neither compress that baseline nor extend it to general Dedekind/Hecke/Artin GRH, prove zero simplicity or supply an independent complete human proof. The other 1013 phase sectors, continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Exact accepted endpoints

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
| 785 | 42642429153/1000000000 | 356021/32768 | 669204217271/64000000000 |
| 786 | 21322487651/500000000 | 10924949/1048576 | 22330663693623/2048000000000 |
| 787 | 21323759107/500000000 | 10868097/1048576 | 22444306698011/2048000000000 |
| 788 | 42650057897/1000000000 | 681983/65536 | 1397605658533/128000000000 |
| 789 | 42652594359/1000000000 | 11201033/1048576 | 21799239045491/2048000000000 |
| 790 | 42655127609/1000000000 | 11074645/1048576 | 22048684655991/2048000000000 |
| 791 | 42657657653/1000000000 | 11089505/1048576 | 22022251983547/2048000000000 |
| 792 | 42660184501/1000000000 | 2738777/262144 | 5571833404131/512000000000 |
| 793 | 42662708161/1000000000 | 11048979/1048576 | 22106576047489/2048000000000 |
| 794 | 266657679/6250000 | 10942407/1048576 | 4463461091097/409600000000 |
| 795 | 42667745947/1000000000 | 11223303/1048576 | 21771258177853/2048000000000 |
| 796 | 42670260089/1000000000 | 10985739/1048576 | 22237824846761/2048000000000 |
| 797 | 1706910843/40000000 | 10971319/1048576 | 890742406357/81920000000 |
| 798 | 42675278913/1000000000 | 10944663/1048576 | 22323190685037/2048000000000 |
| 799 | 42677783609/1000000000 | 5402415/524288 | 11299433410933/1024000000000 |
| 800 | 42680285173/1000000000 | 5569217/524288 | 10974929055451/1024000000000 |

The weakest carrier p=785 has B=433716779822, r=465681, refined k=11275786 and old conservative k=11314988. Its refined full arithmetic bound is 356021/32768. One complete crossing debit gives 33781153922639/5376000000000, with margin 181153922639/5376000000000 above 25/4. The old conservative certificate gives 134320668424931/21504000000000, with deficit 79331575069/21504000000000 below 25/4. The exact gain is 19601/524288=19601/524288. Thus the new Hermitian rounding supplier changes the supported display threshold from >6 to >25/4; the old failure at 25/4 is a failure of that conservative certificate, not a negative vector or a refutation of the actual form bound. Both consumers beat the unchanged original p=3 target.

Relative to the preceding band's minimum p=771, Gamma rises by 1124709/31250000 but the refined arithmetic endpoint rises by 83379/1048576. The full mixed floor changes by -125995144863/2048000000000. The floor is lower although Gamma grows. All earlier endpoint pairs and subband floors remain intact.

The prefix now has 799 positive matching blocks, 1598 signed carriers and dimension 8999936, with the original minimum still at p=3. Adding the unit carriers gives dimension 9011200 and retains -6620796675503/43008000000000 > -4/25. The union with the inherited high carriers retains -16013478709693/5376000000000 > -3 on the exact weighted form domain. There remain 149199 unresolved positive intermediate blocks p=801,...,149999. The other 1013 sectors and all continuous/kernel/17/2-Schur obligations remain.

## Predecessor landing, scientific execution and cleanup

Predecessor book #8072 is MERGED at 638a15795a135f0e3b94a9b45b94bd99b31faef0. All 23 checks are terminal and successful/skipped; all four original checked publication files match the landed Git blobs. Archive #847 is MERGED at 8ebf33e4abc5b60a18b4efe75010c93093c3afeb, after all five checks succeeded; all 102 original archive blobs match the landed files. The formerly reported #8039 HTML failure is also resolved. No Pages or Release acceptance is claimed.

The original scientific stages exited 0 in 14.977, 175.008 and 834.411 seconds. Both native producers compiled without diagnostics. All sixteen complete squared-row bounds were inconclusive against the original p=3 target, and all sixteen complete fourth-power refinements passed it before applying the new sharper consumer. Complete enumeration covers 90112 scalar rows and 253800448 upper-triangle fourth-power entries. Arbitrary-precision direct products check 9680 first-square entries and 80 fourth-power entries, including both finite endpoints. The recorded Darwin RUSAGE_CHILDREN.ru_maxrss is 603275264 bytes; this is not aggregate host-memory usage. Independent Gamma checking, the diagonal-aware Hermitian diagnostics and exact final scientific acceptance exited 0. No independent complete numerical audit or separate reviewer is claimed.

Each successful producer removed its rounded matrix after direct-entry checking and hash reconciliation. After all original scientific children and exact acceptance ended, the coefficient array and both native binaries were hash-checked and removed. The local bytecode cache is removed. Original scientific sources and compact receipts remain protected under r237-evidence/ for the next archive/publication and their acceptance. No additional worktree was created.

## Final scoped check and handoff

The original ./tbook check --book omega-unification exited 0 in 1417.163 seconds on fixed head 4b8b83d635bada414d3539544925454342942a42. All 411 captured inputs remained unchanged and stderr was empty. The exact summary is: check: 1 book(s), 0 error(s), 4 warning(s). All four warnings are inherited heading jumps in the zh/en appendix-a-native-quotient-sections.md and appendix-a-native-observer-normalizer.md pages. No HTTP-registration warning was emitted in this run. The command checks the unchanged through-768 manuscript; separate exact scientific acceptance covers the new band through 800, and predecessor terminal CI plus landed-byte checking covers publication through 784. No through-800 publication check or new Lean verification is claimed. No local PDF, browser or film build ran.

The final source/input guard exited 0. It reconciles original source and receipt hashes, all three original scientific exits, the scoped book exit, every captured manuscript input, all 783 inherited endpoint pairs and 49 earlier subband/prefix minima, the actual frozen theorem metadata, inspected SOTA/Mathlib source and the new Hermitian rounding diagnostics. All owned scientific and book jobs have ended. The generated arrays, rounded matrices, native binaries and local bytecode cache are removed. Original source and compact receipts remain protected for archive/publication acceptance. The last disk observation showed 12 GiB available; no equal physical-release estimate is inferred from logical sizes. The clean provided core worktree has no unpushed commit and is retained for this continuing lane; no additional worktree was created. The registered PR-reminder entry returned no outstanding local reminder.

Next atomic publication: synchronize main containing merged #8072, archive the original R237 scientific sources/receipts and publish all sixteen endpoint pairs bilingually in the existing unnumbered proof and endpoint appendices. Integrate the exact diagonal-aware Hermitian truncation argument and keep the old conservative consumer as comparison. Preserve p=785, band >25/4, original p=3 prefix >17/20, all 783 earlier endpoint pairs/subbands, corrected 721..736 interval, full Gamma head/tail, all signed terms and primitive corrections, ordered products, both finite endpoints, integer widths, the exact weighted form domain and one complete crossing debit. Retain 149199 unresolved positive intermediate blocks and the 1000-line page limit. The upstream Lean blueprint stays explicitly uncompiled; all compact/Brox/Rubinstein, frozen RH/Dirichlet-GRH and beyond-Dirichlet/frontier boundaries remain. This ready publication takes precedence over researching another band.
