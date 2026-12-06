# Round 249: one sign-guarded quartic gate for complete CM blocks p=881,...,896

All sixteen new complete eleven-sector blocks beat the unchanged original p=3 target. The weakest new carrier is p=889; after one complete crossing debit the new band gives 136400263747253/21504000000000>63/10, with strict margin 925063747253/21504000000000. The signed original prefix through 896 retains >17/20. These are manual ARGUED finite certificates, not Lean verification, a shorter compact GRH proof, an independent human proof of RH or a continuous CM-gap proof.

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

Let r be the previous least integer with 2r^2>=B, and k_old its staged root with 2k_old^2>=2Wr+H. Then d_old>=2Wr>=0 and d_old^2>=4W^2r^2>=2BW^2. Therefore the new least k<=k_old for the identical matrix, H and B. This compares matching endpoints, not unrelated band minima. On this accepted band 15/16 integer roots improve strictly; the gains in carrier order are [2, 3, 2, 10, 12, 10, 5, 7, 9, 1, 3, 3, 1, 1, 8, 0], in units of 1/D. The four retained norm consumers use the staged radical H, the chord Hc, the uniform real-diagonal Hermitian debit (99n-29)/(70E)=557539/286720, and the conservative debit 2n/E=11/4. None is discarded or recalculated on another matrix.

| p | Complete B | Full radical H | Quartic k | Staged radical k | Chord k | Uniform k | Conservative k |
|---|---|---|---|---|---|---|---|
| 881 | 399279827798 | 2319460656654 | 11004527 | 11004529 | 11004909 | 11048890 | 11088895 |
| 882 | 391994371150 | 2319824047697 | 10954475 | 10954478 | 10954859 | 10999033 | 11039218 |
| 883 | 382574243831 | 2335909220375 | 10889074 | 10889076 | 10889457 | 10933529 | 10973954 |
| 884 | 364875306091 | 2324894585018 | 10761902 | 10761912 | 10762293 | 10807144 | 10848040 |
| 885 | 362032469205 | 2315508870554 | 10740872 | 10740884 | 10741264 | 10786421 | 10827395 |
| 886 | 379068356812 | 2315425826274 | 10863816 | 10863826 | 10864200 | 10908852 | 10949368 |
| 887 | 384563840696 | 2323556619177 | 10902781 | 10902786 | 10903160 | 10947466 | 10987839 |
| 888 | 362833416883 | 2322598086736 | 10746913 | 10746920 | 10747302 | 10792268 | 10833220 |
| 889 | 451385392633 | 2322518511562 | 11344040 | 11344049 | 11344414 | 11387020 | 11425841 |
| 890 | 397232659900 | 2327243787832 | 10990707 | 10990708 | 10991077 | 11034948 | 11075003 |
| 891 | 368658391153 | 2323497790292 | 10789379 | 10789382 | 10789773 | 10834531 | 10875324 |
| 892 | 402167659648 | 2320243516045 | 11024199 | 11024202 | 11024574 | 11068467 | 11108401 |
| 893 | 376186092797 | 2319842634162 | 10843411 | 10843412 | 10843793 | 10888421 | 10929013 |
| 894 | 408994813041 | 2317255193745 | 11070180 | 11070181 | 11070551 | 11114330 | 11154100 |
| 895 | 353409007859 | 2326577307545 | 10677240 | 10677248 | 10677632 | 10722798 | 10764014 |
| 896 | 410559325022 | 2332179930312 | 11080988 | 11080988 | 11081361 | 11124759 | 11164491 |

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

    D_P = {c : sum_(p in P) tau_0(|p|T)*||c_p||^2 < infinity}.

The full form is the closed weighted diagonal plus a bounded Hermitian form. Adding the Hilbert norm gives equivalent form norms, with finite carrier sums as a form core; bare Hilbert convergence is insufficient. For nonzero c fix c_p0!=0. Its strict surplus (tau_0(|p0|T)-L_p0)*||c_p0||^2/2 stays in every finite truncation containing p0, preserving strictness without a uniform surplus assumption.

## Accepted exact endpoint pairs

| p | Full Gamma lower L_p | Complete arithmetic upper C_p | Matching lower L_p/2-C_p |
|---|---|---|---|
| 881 | 42873176969/1000000000 | 11121413/1048576 | 22180623450631/2048000000000 |
| 882 | 4287544583/100000000 | 11071361/1048576 | 4456140915359/409600000000 |
| 883 | 42877712119/1000000000 | 1375745/131072 | 2801345198107/256000000000 |
| 884 | 42879975843/1000000000 | 2719697/262144 | 5665365612683/512000000000 |
| 885 | 2680139813/62500000 | 5428879/524288 | 11352426051221/1024000000000 |
| 886 | 42884495619/1000000000 | 5490351/524288 | 11233519960053/1024000000000 |
| 887 | 21443375841/500000000 | 11019667/1048576 | 22393246612993/2048000000000 |
| 888 | 10722251301/250000000 | 10863799/1048576 | 22699983907021/2048000000000 |
| 889 | 42891256189/1000000000 | 5730463/524288 | 10768012621893/1024000000000 |
| 890 | 42893504643/1000000000 | 11107593/1048576 | 22228431176307/2048000000000 |
| 891 | 42895750573/1000000000 | 10906265/1048576 | 22623949758627/2048000000000 |
| 892 | 42897993983/1000000000 | 11141085/1048576 | 22167614197967/2048000000000 |
| 893 | 42900234879/1000000000 | 10960297/1048576 | 22523010437971/2048000000000 |
| 894 | 10725618317/250000000 | 5593533/524288 | 11041197172591/1024000000000 |
| 895 | 21452354577/500000000 | 5397063/524288 | 11426072414973/1024000000000 |
| 896 | 2681683909/62500000 | 5598937/524288 | 11032930754403/1024000000000 |

Through 896 there are 895 positive matching blocks, 1790 signed carriers and prefix dimension 10081280. Adding two unit carriers gives dimension 10092544 and retains -6620796675503/43008000000000>-4/25. The low/high union retains -16013478709693/5376000000000>-3 on the exact weighted domain. There remain 149103 unresolved positive blocks p=897,...,149999. The other 1013 phase sectors, full continuous tail, kernel identification and finite-rank-corrected 17/2 Schur gap remain separate obligations.

## Actual verification and delivery limits

Scientific stages exited [0, 0, 0] in [15.038, 191.175, 766.493] seconds. Complete squared rows were inconclusive for all sixteen carriers; the complete fourth powers accept the unchanged target. The run covers 90112 scalar fourth-power rows and 253800448 upper-triangle fourth-power entries, with 9680 arbitrary-precision first-square and 80 direct fourth-power entry checks, including both finite endpoints. All 90112 radical and 90112 old chord residue rows are retained. A distinct direct-convolution algorithm reproduces 50 selected COMPLETE rows (281600 scalar entries), including both endpoints and both norm maxima. These selected checks complement the full producer; they are not an independent complete numerical replay.

Primary radical diagnostics pass 110269 assertions; the new quartic diagnostics pass 4601 parameter cases. One independent read-only mathematical/source review found no error and passed 232613 assertions without reading any carrier receipt. The review source and inspected Mathlib files have recorded hashes. The scoped production command ./tbook check --book omega-unification exits 0 in 1149.076 s on the fixed pending THROUGH-880 manuscript: `check: 1 book(s), 0 error(s), 43 warning(s)`. All 417 captured inputs are unchanged. The new p=881..896 endpoints are in this note, not in the checked manuscript. Any HTTP warnings do not establish remote URL acceptance. The current lock is 6ff53d5be1e4dc8d9ac72a2f8ca42909183609f4; its three cited frozen theorem rows and local SOTA sources match their recorded hashes. No new Lean build, heavy publication build, CI acceptance or Pages acceptance is claimed.

The four original local manuscript files are restored byte-for-byte after checking; pending through-880 snapshots are preserved. Owned regenerable matrices, coefficient arrays and native binaries are removed after exact acceptance; compact sources, original receipts, this note and the one continuing core worktree remain for next-round publication. No extra worktree or testing copy is created. The existing safe reaper was awakened and verified: protected/active caches remained protected and no reclaimable queue item existed. Physical disk availability is read from df, not inferred from apparent artifact sizes.

Existing #8156 has normally merged at 4c0ad5baf58bddb99ea9bb60d1e80cb88a9b9752 after its applicable checks passed; all four actual manuscript paths match their checked bytes. The obsolete cancelled naming run is superseded by the later successful naming run on the same head. Archive #896 has merged and all 97 cited files match the originals at the actual landing. Pages acceptance is not yet verified and is not awaited.

Next: synchronize main containing merged #8156 and verify a covering Pages deployment when available; preserve archive #896 landing 8e5fdcc8820e94ee53018b488941bcafa2811456, archive these original R249 sources and publish all sixteen endpoint pairs plus this shorter scalar proof bilingually in the existing unnumbered appendices. Preserve p=889, band >63/10, original p=3 prefix >17/20, all 879 predecessor pairs and 60 prior conclusions, the four retained estimates, full Gamma, ordered products, both endpoints, integer widths, exact weighted domain, one crossing debit, 149103 unresolved blocks and the 1000-line page limit.
