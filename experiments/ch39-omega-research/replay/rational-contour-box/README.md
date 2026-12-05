# Rational midpoint/derivative contour-box certificates

The implementation for [issue 804](https://github.com/the-omega-institute/trureturing-experiments/issues/804) has an observed final25-test GREEN, three successful CLI whole-box records and one diagnostic-only cap18 record, followed by four public-API replays. The final suite preserves the original21 behavior groups and adds four regressions for point diagnostic bounds and bytecode-cache bypass. Sections10-12 distinguish the earlier RED/GREEN stages, identify the exact executed source bytes and give the finite results. The analytic conclusion remains conditional on the PAPER contracts below.

The sibling [rational EM point package](../rational-em-zeta/README.md) is reused unchanged, at the exact source identities below. Its successful point bounds are distinct from an enclosure of a whole rectangle. This package specifies the latter using a midpoint certificate and a derivative estimate. No root-free-point assumption, RH, simple-zero claim, contour winding/count, state preparation, physical identification or native/kernel theorem is included.
## 1. Placement and APIs

The six-path scope is five new files under experiments/ch39-omega-research/replay/rational-contour-box/: zeta_box.py, independent_replay_box.py, verify_box_contract.py, README.md and .gitattributes, plus one row of the existing ch39 README map. No natural interval evaluator, generic framework, dependencies, workflow or archive work is included.

Producer API:

    certify_box(a,b,c,d,delta,*,max_order,max_point_terms,max_geometry_ops,max_bits)

Inputs are exact Fraction or non-bool integers. Limits are positive non-bool integers. Types/limit positivity are checked without approximate conversion; violations raise ValueError with box_input or box_limit diagnostic. Admit all input/limit integer bit sizes before domain arithmetic. For admitted computations require 1/4<=a<=b<=3/4, c<=d, delta>0. A detected domain violation raises ValueError(box_domain). A resource stop may occur before a later domain violation is classified.

Checker public APIs:

    load_box_result(path,*,max_record_bytes,max_parse_bits)
    verify_box_result(result,*,max_order,max_point_terms,max_geometry_ops,max_bits)

The first validates its caller caps, binds the trusted point-checker dependency and delegates only to its public bounded load_result. It returns a generic dictionary; outer BoxResult checking remains the new checker’s responsibility. The second independently decodes the outer rationals, reconstructs geometry and validates the nested point result through the public verifier. Success returns status PASS_CONDITIONAL_PAPER_BOX_REPLAY. Structurally valid non-success returns NO_BOX_CERTIFICATE, with no authentication of cause/host history. Wrong schema, arithmetic, dependency, nested acceptance, checker admission or semantics raises ValueError. Checker caps are its own; record-declared limits do not enlarge them.

## 2. Fixed dependencies and execution boundary

The trusted external dependency record is exactly:

* pointPackageCommit: 2a72926c8b378b5ce7d16c12d2195dfc55b8fc89
* pointProducerSHA256: 4ca2695c08ff2a5618ea6b29cf99c4a79c20a961f45f6b06a768b717fd960a7f
* pointCheckerSHA256: c711a640045ae009659bbc327321a66527d77f68e32a8d3991700350ce30a499

Resolve the existing sibling rational-em-zeta package by source-relative paths, never a record-provided path or arbitrary sys.path hit. Bounded-read and hash the exact captured point producer/checker bytes before either dependency executes. Compile those same verified bytes with dont_inherit=True,optimize=0 and execute them in a fresh module dictionary; do not delegate execution to a loader that can select a sidecar .pyc. The box producer's per-file source-read cap is65,536 bytes; the independent box checker's cap is1MiB. These are separate source-IO admission bounds, not numeric-work charges or shared ledgers. Dependency mismatch/unavailability raises ValueError(dependency_identity); do not execute a mismatched dependency. The new box checker imports neither producer nor any private point helper. It may import only the pinned point checker's public loader/verifier. Its own reviewed hash is an external trust input; no verifier or record is claimed to authenticate its own code.

The box producer invokes the public point producer once at the computed midpoint, then the pinned public point verifier once, each with max_order, max_terms=max_point_terms, max_bits forwarded with their numeric values unchanged. No max_geometry_ops is passed as point work. These are two separately bounded operations, not a shared point-work ledger or total CPU cap. The nested point ledger is the producer's existing six-category ledger, not the cost of replaying it. Neither library call is charged as a geometry primitive.

Require point status success AND verifier summary status exactly PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY before using center/radius. A genuine point refusal/unverified result must be presented to the public verifier, whose expected NO_ANALYTIC_CERTIFICATE is explicitly handled as non-success. Absence of an exception is never acceptance. A verifier ValueError or inconsistent/unexpected summary becomes an outer unverified outcome with reason point_verification, never a false budget claim or analytic certificate. Unexpected host/runtime errors, timeout or killed process are separate observations and may produce no BoxResult.

## 3. Rational representation and portable schema

Q is exactly {num_hex,den_hex}: canonical reduced lowercase signed hex numerator, strictly positive denominator, zero encoded0x0/0x1. G is exactly {real:Q,imag:Q}. I is exactly {lower:Q,upper:Q,width:Q}, with ordered endpoints and exact width. Square is exactly {real:I,imag:I}. No float, JSON constant or boolean occurs anywhere, including nested data/metadata. The existing generic loader enforces this boolean boundary.

The box checker writes its own bounded Q decoder, using only public point APIs. Before int conversion it checks token characters, canonical spelling and a conservative four-bits-per-hex-digit bound, then exact bit size; it checks positive denominator and gcd reduction. It does not import the point private decoder. Decimal JSON integer tokens, bounded byte read, UTF-8, duplicate keys, float/constants and tree-wide bool admission are provided by the pinned public loader. A direct verify_box_result call must also scan/admit its already constructed dictionary before arithmetic, including bool rejection. Host allocation by a caller before entry is not covered.

BoxResult has exactly:

| Key | Exact contract |
| --- | --- |
| schema | omega.rational-contour-box.result.v1 |
| status | success, resource_refused, unverified |
| reason | Null on success; otherwise max_bits, max_geometry_ops, point_max_order, point_max_terms, point_max_bits, or point_verification |
| stoppedPhase | One phase in section5; complete on success |
| limits | Exactly max_order, max_point_terms, max_geometry_ops, max_bits, ordinary JSON integers; declared values may not exceed the corresponding checker-owned caps |
| geometryLedger | The nine categories and total in the construction table in section9 |
| pointDiagnostic | Exactly status,reason,stoppedPhase,ledger,replayStatus, defined below |
| certificate | Complete BoxCertificate on success; null on every non-success |
| metadata | Exactly utc, null or a nonempty string |

Before a point call, pointDiagnostic is {status:not_called,reason:null,stoppedPhase:null,ledger:null,replayStatus:not_called}. After a returned call, copy the point status/reason/stoppedPhase/ledger unchanged. replayStatus is not_called until verification, then PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY, NO_ANALYTIC_CERTIFICATE, or rejected. rejected denotes an observed verifier ValueError/unrecognized summary, not proof of an incorrect analytic enclosure. Successful BoxResult requires pointDiagnostic's status success, reason null, stoppedPhase complete and replayStatus PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY.

No full failed point record or partial image is hidden in certificate=null. Failure diagnostics are not analytic proof or host/cause authentication. Fresh outer/nested UTC and record hash are allowed; only formula/source/protocol fields are fixed.

BoxCertificate has exactly:

| Key | Exact contract |
| --- | --- |
| schema | omega.rational-contour-box.certificate.v1 |
| algorithm | midpoint-eta-cauchy-inner-strip-v1 |
| input | Exactly a:Q,b:Q,c:Q,d:Q,delta:Q |
| limits,geometryLedger | Exact copies of outer fields |
| dependencies | Exactly the three literal externally pinned fields of section2 |
| producer | Exactly file:zeta_box.py,sha256:64 lowercase hex characters, matching sibling source bytes |
| point_result | The complete unchanged successful PointResult from the point API |
| geometry | Exactly midpoint:G,T:Q,h:Q,L:Q,pointRadius:Q,R:Q |
| square | Exact coordinate Square |
| zero_status | Exactly excluded or not_excluded |

The declared dependency fields must equal the verifier’s trusted constants and observed file hashes. They are not an authority to choose code. Producer source identity authenticates neither a run nor mathematics. No private path, observer payload, credential, model configuration or host account information is portable metadata.

## 4. Geometry and charged operation definition

Compute s0=((a+b)/2,(c+d)/2), widths wR=b-a,wI=d-c, h=(wR+wI)/2, T=max(abs(c),abs(d)), L=1024*T+1152. Nested point input must equal s0 and the SAME delta; its T is abs(Im s0), not the box T. Use its center c0 and r<=delta, set R=r+L*h, and square=c0+[-R,R]+i[-R,R]. Delta controls point error, not the square's whole width. For a degenerate point h=0, the image square is exactly the nested point square.

Each named rational add/subtract/multiply/divide/absolute/compare, and each of the three explicitly listed point-limit integer equalities, charges one geometry primitive. Internal controlled integer products/sums, decoding, schema/representation checks, metadata, dependency hashing and the nested calls do not add logical geometry charges; their arithmetic still receives own-bit guards. This convention counts construction formulas, not CPU instructions or total checker work.

The exact numbered schedule in section9 is mandatory. There is no zero/unit/degeneracy shortcut in CHARGES, and all four zero comparisons run without logical short-circuiting. Implementations may avoid non-growing numerical zero/unit products while retaining the charge. For a successful request the nine categories are 5,4,4,3,2,7,2,6,4 and total37. The checker reconstructs that same construction ledger; schema/record equality uses canonical admitted numerator/denominator integer equality, not extra hidden Fraction cross-products or extra geometry credits. It does not claim that actual checking overhead is37 operations.

For each geometry primitive, first check that a work slot exists. Then guard already-owned operands and predict every new unreduced product/sum, including compare cross-products. Only after all preflight checks pass, charge one and evaluate. A bit preflight failure does not charge that primitive. Thus an exhausted work cap wins over a simultaneous bit failure at the same next primitive. Guarded addition bounds candidate numerators by max(bits(a)+bits(d),bits(c)+bits(b))+1 and denominator by bits(b)+bits(d); multiplication/division use corresponding sums, bits(0)=1. Comparison guards both cross-products. Abs preserves bit size but still charges. Equality comparisons in the mathematical point-binding rows use the listed guarded compare; record representation equality elsewhere uses already admitted canonical integer pairs.

Before geometry, bit-admit mathematical constants/indices0,1,2,3,4,1024,1152 and the positive denominators of1/4 and3/4. Check constants in that exact ascending order; admit them before constructing the rational constants. Ledger increments are prebounded by admitted max_geometry_ops; loop/control indices are bounded by these admitted constants or that cap. No unrestricted arithmetic may occur merely because it constructs a later constant or counter. Bit-size guard bookkeeping and independently bounded source IO are not an absolute CPython scratch claim.

There is no all37-operations reservation or later-stage lookahead. In particular cap18 permits the first18 geometry operations and a real nested point+replay call, then stops before operation19 if that call succeeds. Its expense is separately bounded and recorded; do not pretend it was skipped or shared work.

## 5. Deterministic phases, outcomes and precedence

The phase order is admission, constants, domain, midpoint, span, height, derivative, point, point_validation, radius, image, zero_status, complete.

1. Extract exact types and validate positive non-bool limit types. Invalid types/limits raise ValueError. Set zero counters, not_called diagnostics and certificate=null.
2. admission: bit-check limits in API order max_order,max_point_terms,max_geometry_ops,max_bits, then a,b,c,d,delta numerator followed by denominator. First oversized value gives resource_refused/max_bits with no geometry charge and no domain classification.
3. constants: admit the fixed constants in section4. A cap stop is resource_refused/max_bits and no geometry charge.
4. Run scheduled domain through derivative operations. Before point begins, any work/bit stop is resource_refused with the observed reason/phase and current counters. The first admitted comparison detecting invalid geometry/target raises ValueError(box_domain). A stop before that comparison takes precedence.
5. point: bind/import the trusted exact dependencies, call point once with the fixed mapping, then its public verifier. Identity failure raises dependency_identity; never execute mismatched code. Consistent point resource_refused/unverified plus NO_ANALYTIC_CERTIFICATE gives outer unverified, stoppedPhase=point and reason point_ plus its max_order/max_terms/max_bits reason. Keep all returned point diagnostics; geometry total remains18. Verification rejection/inconsistent verdict gives unverified/point_verification at point. Never let an unattempted future geometry-cap check override this earlier nested outcome.
6. Only the explicit nested success/PASS pair reaches the seven point_validation operations, then radius/image/zero_status. Any later geometry bit/work stop gives unverified with max_bits or max_geometry_ops, certificate=null and retained success/PASS diagnostics.
7. Assemble the strict success certificate; exact field encoding performs no uncharged growing rational arithmetic. Reuse computed endpoints/widths. Recheck source identities as appropriate without changing numeric ledgers. All required source/record checks must pass before success.

The independent checker validates outer representation/caps, derives the pre-point geometry, and invokes the actual nested public verifier BEFORE accepting copied point diagnostics or decoding a nested radius. Any verdict other than explicit PASS, even a normal NO_ANALYTIC_CERTIFICATE return, raises nested_not_accepted for a claimed success. Then require child status success, validate point bindings, finish all geometry and compare every stored field/ledger/enum. A failed mathematical point-binding equality/inequality raises point_binding rather than being mislabeled as a budget stop. A different midpoint or target can be an independently sound point enclosure while still failing point_binding for this wrapper schema; do not label that a false analytic theorem.

For non-success BoxResults the checker checks only field types/enums, admitted counters/limits, certificate=null and diagnostic consistency; it does not reproduce a reported failed call or authenticate first-cause history. Its summary is NO_BOX_CERTIFICATE.

## 6. Mathematical and evidence scope

The accepted eta/Cauchy argument supplies abs(zeta')<=1024T+1152 on the inner strip at height at most T. Radius1/8 circles expand to [1/8,7/8] and |Im|<=T+1/8, where abs(s)<=T+1, abs(eta)<=8T+9 and abs(1-2^(1-s))>1/16. This implies abs(zeta)<128T+144 there and the derivative bound at the centers. It is not a bound licensed on every point of the expanded strip.

The straight segment from s0 to s stays inside S, with distance at most h, so abs(zeta(s)-c0)<=r+Lh. At bounded heights T<=T*, each image width is2R<=2(delta+L(T*)h); successful enclosures converge along every joint delta+h->0. Fixed execution caps need not succeed, and unbounded-height uniform convergence is not claimed. No RH, simplicity or zeta-nonzero premise is used.

zero_status is excluded iff real.lower>0 OR real.upper<0 OR imag.lower>0 OR imag.upper<0. A coordinate touching0 includes0. not_excluded does not prove existence of a zero. A sound containing-zero example need not use or invent an exact rational zero height. Later physical contour adjacency, shared endpoints, orientation, generic ray, winding, analytic multiplicities, state/gate/native delivery remain separate contracts.

## 7. Deterministic clarification and protocol outcomes

### 7.1 Zero/unit shortcuts preserve the full frozen preflight

For every named operation, including a zero/unit numerical shortcut, execute exactly the same work-slot check, owned-operand checks and conservative unreduced integer-growth prediction that the full operation would use. An optimization is allowed only AFTER that complete frozen preflight and charge; it may avoid a numerical product but may not relax the bit predicate or change whether/when that operation is charged. Guard failure remains uncharged. This resolves the possible ambiguity in contract section4 without altering its bit policy.

A symbolic boundary example is a=b=1/2,c=d=0,delta=1/2,max_order8,max_point_terms1024,max_geometry_ops64,max_bits11. Admission/constants and the first16 geometry primitives fit. Primitive17's declared numerator-product preflight needs bits(1024)+bits(0)=11+1=12. It must therefore stop with resource_refused/max_bits in derivative and geometry total16, even though the mathematical product is0. No actual run or practical performance conclusion is implied. Exact cancellation/zero does not waive the advertised conservative admission policy.

### 7.2 Producer versus checker point-binding failure

After an actual child success and explicit trusted replay PASS, the producer evaluates the seven charged pointBindings in schedule order. If the first evaluated equality or radius-target inequality is false, return unverified/point_verification at point_validation with certificate=null, the already-observed child success/PASS diagnostics and the ledger INCLUDING that failed logical comparison. Do not call this a work/bit stop or fabricate an image. A preflight/work failure still wins before the comparison is charged/evaluated, as elsewhere. With the trusted correct point API this defensive protocol failure is not expected; the result definition remains explicit.

For a CLAIMED SUCCESS record, the independent checker raises ValueError(point_binding) on a reconstructed binding mismatch. That is distinct from the producer reporting its observed non-success. An independently valid certificate at a different point is not being declared mathematically false.

If a returned child object does not even have the prescribed point diagnostic field types/enums/counters, raise ValueError(point_protocol) without fabricating diagnostic values or a BoxResult. The real process failure must be observed separately. Unrecognized verifier summaries are standardized as replayStatus=rejected per the original proposal. Individually well-formed but inconsistent child/verifier status pairs may be retained only in unverified/point_verification at point; the disagreement is precisely why no box proof is accepted.

### 7.3 Non-success structural matrix

The checker checks the following structural matrix for non-success. It does not authenticate whether a reported stopping event occurred, reproduce an omitted child, or establish a first-cause history from bytes.

* resource_refused at admission/constants: reason=max_bits, geometry total0, pointDiagnostic=not_called.
* resource_refused at domain/midpoint/span/height/derivative: reason=max_bits or max_geometry_ops, geometry ledger is an admitted strict prefix ending before the failing primitive in that phase, total<=17, pointDiagnostic=not_called.
* unverified at point with point_max_order/point_max_terms/point_max_bits: geometry total18; child diagnostic is a matching well-formed resource_refused/unverified result and replayStatus=NO_ANALYTIC_CERTIFICATE.
* unverified/point_verification at point: geometry total18, a returned well-formed point diagnostic, and a rejected/unrecognized or inconsistent verification outcome. This reports no analytic certificate.
* unverified/max_bits or max_geometry_ops at point_validation/radius/image/zero_status: geometry ledger is the strict prefix BEFORE the failing primitive in that phase (total18 through36); child success/complete/null reason and explicit replay PASS.
* unverified/point_verification at point_validation: geometry ledger is the prefix INCLUDING the failed binding primitive (total19 through25); child success/complete/null reason and replay PASS, as section2.

All non-success certificates are null; other reason/phase/status combinations reject. The nine-category prefix must agree with the fixed37-row table, not only its total. Successful records retain exactly total37 and all original success bindings. Unknown metadata keys, booleans and malformed canonical rationals remain rejected by the frozen schema/loader rules.

## 8. Complete PAPER proof and scope of a successful square

Let S=[a,b]+i[c,d] satisfy 1/4<=a<=b<=3/4 and c<=d, and put T=max(abs(c),abs(d)). For every s in S consider the circle of radius1/8 about s. Its real parts lie in [1/8,7/8] and its imaginary parts have absolute value at most T+1/8. For any point z on or inside that circle,

    abs(z) <= Re(z)+abs(Im(z)) <= T+1.

For Re(z)=sigma>0, the alternating Dirichlet eta function has the Abel tail identity

    eta(z)=1+z*integral_1^infinity A_1(x)*x^(-z-1) dx,
    A_1(x)=sum_(2<=n<=floor(x)) (-1)^(n-1),  abs(A_1(x))<=1.

The integral converges absolutely, and on compact subsets its differentiated integrals have an integrable logarithmic majorant. It gives the same analytic eta function as the alternating series. Therefore on the expanded strip,

    abs(eta(z)) <= 1+abs(z)/sigma <= 8T+9.

The identity eta(z)=(1-2^(1-z))*zeta(z), initially obtained from the absolutely convergent Dirichlet series, extends analytically to this region. The denominator does not vanish there: its absolute value is at least 2^(1-sigma)-1 >= 2^(1/8)-1 >1/16. The last strict inequality follows from the integer inequality17^8<2*16^8. Consequently

    abs(zeta(z)) < 16*(8T+9)=128T+144.

Zeta is holomorphic on the circle and its interior: Re(z)<=7/8 excludes its pole1. Cauchy's derivative estimate at the circle center gives, for every s in the INNER strip with abs(Im(s))<=T,

    abs(zeta'(s)) <= (128T+144)/(1/8)=1024T+1152=L.

This derivative bound is licensed at the inner centers, not on every point of the expanded strip. It does not require zeta to be nonzero; zeros cause no singularity of zeta or its derivative here. This is a classical analytic PAPER derivation, not a newly compiled supplier.

The exact midpoint is s0=(a+b)/2+i(c+d)/2. For s in S the straight segment from s0 to s remains in S. Its length is at most the sum of the absolute coordinate displacements, hence at most h=((b-a)+(d-c))/2. Integrating zeta' along that segment gives abs(zeta(s)-zeta(s0))<=L*h. The pinned point certificate supplies abs(zeta(s0)-c0)<=r with r<=delta. The triangle inequality yields the whole-box Euclidean center-error bound

    abs(zeta(s)-c0) <= r+L*h=R  for every s in S.

Each real and imaginary coordinate is therefore in its exact center+[-R,R] interval. The containing square has coordinate width2R; it is not being called a Euclidean radius-R ball. Delta is the requested point precision, not a target for that whole width. When h=0, R=r and the square agrees exactly with the nested point square.

At a fixed bounded height T<=T*, R<=delta+(1024T*+1152)h, so successful square widths converge to0 along EVERY joint sequence delta+h->0. This proof is independent of the failure of naive natural Euler-Maclaurin interval joint convergence. Fixed resource caps may refuse or remain unverified; they do not provide an uncapped total runtime certificate. No uniform unbounded-height convergence, effective zero-free boundary search, complete winding algorithm or physical cost bound is asserted.

A complex number0 lies in the coordinate square exactly when0 belongs to BOTH coordinate intervals. Thus excluding0 is the OR of the four strict comparisons specified in the table. Equality of an endpoint with0 retains0. A not_excluded square proves neither a zero nor a rational zero ordinate. All four zero comparisons must still receive their charges, even when an earlier one already excludes0.

The proof uses the pinned point package's ordinary Euler-Maclaurin/log/Taylor PAPER contract and standard eta/Cauchy analysis. The point package provides the existing public bounded loader and verifier; it does not already supply this box wrapper. No old point source is altered, no private point helper is a new API, and no accepted scalar or point execution is relabeled as a box execution.

## 9. Exact construction schedule

The nested point call and its explicit public replay occur between rows18 and19, and do not add geometry credits. Work availability, complete bit preflight, charge and evaluation occur in that order for EVERY row, including zero/unit numerical shortcuts. A failed preflight leaves that row uncharged. The nine successful category counts are5,4,4,3,2,7,2,6,4, with total37.
| # | Phase | Category | Operation | Expression | Result |
| --- | --- | --- | --- | --- | --- |
| 1 | domain | domainComparisons | compare | a ? 1/4 | require >= 0 |
| 2 | domain | domainComparisons | compare | a ? b | require <= 0 |
| 3 | domain | domainComparisons | compare | b ? 3/4 | require <= 0 |
| 4 | domain | domainComparisons | compare | c ? d | require <= 0 |
| 5 | domain | domainComparisons | compare | delta ? 0 | require > 0 |
| 6 | midpoint | midpointOps | add | a+b | sumReal |
| 7 | midpoint | midpointOps | divide | sumReal/2 | midReal |
| 8 | midpoint | midpointOps | add | c+d | sumImag |
| 9 | midpoint | midpointOps | divide | sumImag/2 | midImag |
| 10 | span | spanOps | subtract | b-a | widthReal |
| 11 | span | spanOps | subtract | d-c | widthImag |
| 12 | span | spanOps | add | widthReal+widthImag | sumWidths |
| 13 | span | spanOps | divide | sumWidths/2 | h |
| 14 | height | heightOps | absolute | abs(c) | heightC |
| 15 | height | heightOps | absolute | abs(d) | heightD |
| 16 | height | heightOps | compare | heightC ? heightD | T=heightC if >=0, otherwise heightD |
| 17 | derivative | derivativeOps | multiply | 1024*T | derivativeProduct |
| 18 | derivative | derivativeOps | add | derivativeProduct+1152 | L |
| 19 | point_validation | pointBindings | integer_equal | point.limits.max_order ? limits.max_order | require equal |
| 20 | point_validation | pointBindings | integer_equal | point.limits.max_terms ? limits.max_point_terms | require equal |
| 21 | point_validation | pointBindings | integer_equal | point.limits.max_bits ? limits.max_bits | require equal |
| 22 | point_validation | pointBindings | compare | point.certificate.input.s_re ? midReal | require = 0 |
| 23 | point_validation | pointBindings | compare | point.certificate.input.s_im ? midImag | require = 0 |
| 24 | point_validation | pointBindings | compare | point.certificate.input.delta ? delta | require = 0 |
| 25 | point_validation | pointBindings | compare | point.certificate.radius ? delta | require <= 0 |
| 26 | radius | radiusOps | multiply | L*h | geometryInflation |
| 27 | radius | radiusOps | add | pointRadius+geometryInflation | R |
| 28 | image | imageOps | subtract | point.center.real-R | realLower |
| 29 | image | imageOps | add | point.center.real+R | realUpper |
| 30 | image | imageOps | subtract | realUpper-realLower | realWidth |
| 31 | image | imageOps | subtract | point.center.imag-R | imagLower |
| 32 | image | imageOps | add | point.center.imag+R | imagUpper |
| 33 | image | imageOps | subtract | imagUpper-imagLower | imagWidth |
| 34 | zero_status | zeroComparisons | compare | realLower ? 0 | positive excludes |
| 35 | zero_status | zeroComparisons | compare | realUpper ? 0 | negative excludes |
| 36 | zero_status | zeroComparisons | compare | imagLower ? 0 | positive excludes |
| 37 | zero_status | zeroComparisons | compare | imagUpper ? 0 | negative excludes |

## 10. Contract execution and fixture boundaries

The original21 numbered unittest methods correspond to the21 behavior groups in the frozen specification: exact point and boundary geometry; whole crossing-height square; OR/touching/wide-zero behavior; input/constants/work-before-bit precedence; real nested work at cap18 and earlier child refusal; checker-owned caps; self-consistent h=0, false-exclusion and valid-wrong-point mutations; explicit nested-PASS gating; arithmetic/source damage; bounded generic loading and changed metadata; isolated dependency damage; and the complete non-success structural matrix. Their original text and behavior were retained. Four appended regressions exercise the orderCandidates<=child.limits.max_order diagnostic bound separately in producer and checker, and timestamp-valid copied .pyc sidecars separately in both dependency wrappers.

Each method asserts the relevant new source exists before importing it. No new module is imported at file import time. No stub box producer/checker is supplied as the implementation under test. Regression23 injects a malformed point diagnostic at the existing dependency boundary while calling public certify_box and retaining the actual pinned point checker; no production stage hook is added. The protocol guard can reject before that checker is called. The dependency-damage fixtures permit rejection while importing the wrapper itself or on its public API call; the requirement is rejection before the mismatched dependency executes, not an invented import-timing API. Synthetic diagnostic-only records test the structural non-success matrix, not whether an alleged stopping history really occurred.

To run the contracts, create a fresh directory and set OMEGA_BOX_TEST_TMP to it, then run `python -I -B verify_box_contract.py` under the caller's admitted memory/time limits. The tests make parser files and disposable copies only beneath that supplied directory. They do not edit original point or box sources. Relative sibling resolution is portable to a fresh snapshot containing both package directories. Actual root/child exits, host caps, timeout and RED/GREEN evidence belong to the observer, not portable JSON certificate metadata.

The observed sequence is distinct at each stage:

| Stage | Actual result | Meaning |
| --- | --- | --- |
| Initial frozen21 RED |21 missing-module assertions:12 producer,9 checker; child exit1 | No point or box algorithm executed; implementation then separately authorized. |
| Original21 baseline GREEN |21 passed on the original implementations; child exit0 | The original suite passed before the later protocol/cache findings. |
| Integrated25 regression RED | Original21 still passed; four appended regressions failed; child exit1 | Demonstrated both diagnostic order-cap defects and both timestamp-valid bytecode sidecar defects before their fixes. |
| Final25 GREEN | All25 passed on the final source pins below; child exit0 | Covers unchanged original21 plus all four added regressions. |

The initial RED's peak aggregate Job commit was17,539,072 bytes. The integrated25 RED's peak was28,344,320 bytes, and the final25 GREEN's peak was28,819,456 bytes. The final run used the same512MiB/60-second/per-operation admission policy described in section12; it had no timeout, all known owned handles terminal and the Job closed. These observed finite checks are separate from the analytic PAPER justification. The producer author performed static source work; the root observer performed the actual bounded tests and CLI/replay operations. No private observer payload or host path belongs in the package or certificate metadata.

## 11. Producer implementation, usage and limits of evidence

`zeta_box.py` implements the exact public `certify_box` signature above. It accepts only exact rationals and positive non-bool limits. Its local geometry engine follows every row1-37 in order. Each row checks a work slot, admits operands, applies the full frozen unreduced bit predictions, charges once and evaluates. Numerical zero/unit cases receive the same preflight. Endpoints and widths are computed in their prescribed rows and reused for encoding, rather than creating uncharged rational arithmetic while serializing.

The input/limit bit checks precede constants and all domain comparisons. The independent decoder of nested Q fields checks character/length bounds before hex int conversion and exact bit size/reduction afterwards. Work availability is checked before preparing a decoded operand for its next row; a decoder's conservative bit rejection cannot bypass an already exhausted work cap. These checks concern owned exact values and controlled arithmetic, not CPython scratch, JSON strings, bytes allocated by the caller, wall time or total host memory.

Both point source files are captured by bounded reads and checked against their literal external pins before any dependency executes. Each selected module has the exact source-relative path and a fresh module dictionary. The wrapper executes `compile(raw,str(path),"exec",dont_inherit=True,optimize=0)` from those same checked raw bytes, followed by `exec` into that dictionary; it does not call loader.exec_module or get_code. This is necessary because -B suppresses writing bytecode but does not prevent a normal Python loader from reading an otherwise valid existing .pyc. The final producer and checker each bypass that cache path. The65,536-byte producer and1MiB checker per-file source-read caps are independent IO limits; neither changes the37 geometry charges or the point limits.

Only public `certify_point` and `verify_result` are called. Both receive the original numeric point limits; their costs are not called a shared geometry or total-CPU budget. Before copying or replaying a child diagnostic, the producer admits its ledger and requires orderCandidates<=child.limits.max_order as well as the existing term/bit/category checks; malformed data raises ValueError(point_protocol). The independent checker enforces that diagnostic cap too. The wrapper requires actual child success plus explicit public replay PASS, then checks all seven charged bindings. It preserves a genuine earlier child failure instead of proceeding to an unattempted later geometry cap. A failed logical binding after charging retains that failed row in the diagnostic prefix and returns no certificate.

The unchanged point package and the wrapper source identity are checked again before a success certificate is emitted. Hashes identify bytes, not execution or an analytic kernel proof. Full returned point data and both ledgers remain distinct. Metadata contains only UTC; all source references in portable data are fixed identifiers or basenames, never a private account/evidence path.

The CLI writes a single BoxResult to stdout and creates no witness file. Exit0 accompanies success; exit2 accompanies a returned resource/unverified outcome or invalid CLI input. Parse limit tokens use an independent18-decimal-digit bound (values below2^60), before the API cap applies; rational tokens are bounded before int conversion. Floats/exponents/approximate coercion are not admitted. A host timeout, missing result or unexpected failure still needs independent observation and supplies no box certificate.

Successful replay of the finite rational data remains conditional on the analytic point and eta/Cauchy PAPER contracts. No effective whole-contour search, winding/zero count, canonical zero catalogue, simplicity hypothesis, RH proof, finite gate synthesis, state preparation or physical unification follows from this producer.

## 12. Observed finite CLI records and public replay

The final25-test run and all four CLI/four replay operations used these exact source identities. This documentation update changes neither source nor tests.

| File | SHA256 |
| --- | --- |
| zeta_box.py |973ef72fe9c738b72e58692f43c7a22cac274dc82103a517ca2b19302f4db03a |
| independent_replay_box.py |9342460baccca2355656f04a5d91bc621391d405a8b3267ca4376be4e8abdc57 |
| verify_box_contract.py |bf76cc74f07d7e297603290ac237e581c0e1291b8811169c1db1c8931b3ec2cb |

The following repository-root commands preserve every actual child flag and producer argument. The observed operations used CPython3.13.13 with the same pinned files in an isolated source snapshot; the private interpreter/snapshot path prefixes are replaced here by `python` and the public repository-relative path. Redirect stdout in the calling shell if a record file is wanted; redirection is not part of the producer API.

```sh
python -I -B experiments/ch39-omega-research/replay/rational-contour-box/zeta_box.py --a=1/2 --b=1/2 --c=0 --d=0 --delta=1/2 --max-order=8 --max-point-terms=50000 --max-geometry-ops=64 --max-bits=131072
python -I -B experiments/ch39-omega-research/replay/rational-contour-box/zeta_box.py --a=3/8 --b=5/8 --c=-1 --d=1 --delta=1/2 --max-order=8 --max-point-terms=50000 --max-geometry-ops=64 --max-bits=131072
python -I -B experiments/ch39-omega-research/replay/rational-contour-box/zeta_box.py --a=1/2 --b=501/1000 --c=0 --d=0 --delta=1/4 --max-order=8 --max-point-terms=50000 --max-geometry-ops=64 --max-bits=131072
python -I -B experiments/ch39-omega-research/replay/rational-contour-box/zeta_box.py --a=1/2 --b=1/2 --c=0 --d=0 --delta=1/2 --max-order=8 --max-point-terms=50000 --max-geometry-ops=18 --max-bits=131072
```

The actual records, in that order, were:

| Case | Raw bytes | Raw SHA256 | Producer exit/status | Geometry total | zero_status / public replay |
| --- | ---: | --- | --- | ---: | --- |
| degenerate-half-zero |7898 |d434301cf75af390aeb32323e00959d221081a230329b08593fea164314a5003 |0 / success |37 |excluded / PASS_CONDITIONAL_PAPER_BOX_REPLAY |
| crossing-height |7928 |4d9d64406ef386815daec7859ac38ee00d3e85c62b8e2f1f0f8ec7ca46bcbb2c |0 / success |37 |not_excluded / PASS_CONDITIONAL_PAPER_BOX_REPLAY |
| short-horizontal |8895 |9fe67472bf1eb8a07bb4378e964632797e31b47550ce6df26c56aa71cb69f8a6 |0 / success |37 |excluded / PASS_CONDITIONAL_PAPER_BOX_REPLAY |
| point-then-cap18 |743 |9f2f8c73ece9e41f392012317859c89ac35412aaaecf9a8f072db7c0f4ef7385 |2 / unverified |18 |no certificate / NO_BOX_CERTIFICATE |

For crossing-height the midpoint is1/2+0i, h=9/8, T=1 and L=2176. Its point radius is r=167/648 and R=r+2448; both final coordinate intervals contain0, hence not_excluded. This accepted square supplies no zero-existence claim. The cap18 record has reason=max_geometry_ops and stoppedPhase=point_validation: the child really completed with public PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY, then the next geometry charge was unavailable. Its certificate is null and no whole-box image is claimed. NO_BOX_CERTIFICATE checks its structural diagnostic form, not a history or resource cause.

Each of the eight CLI/replay operations ran sequentially with a512MiB (536,870,912-byte) aggregate Job committed-memory cap and60-second timeout, after a per-operation available-memory admission floor of1,275,068,416 bytes. The separate15-process threshold remained2,348,810,240 bytes; none of these operations was a model CLI. All eight had no timeout, all known owned handles terminal and closed Jobs. Their peak aggregate Job commits ranged from16,449,536 to17,088,512 bytes; all four replay children exited0, including the expected NO_BOX_CERTIFICATE diagnostic replay. Aggregate commit is not a resident-RAM measurement, an API max_bits guarantee or a performance bound for other requests.

For public replay, trust the checker hash above independently of the record. This example from the repository root loads that exact captured source and uses the two public functions; it does not import the producer. `record.json` denotes a caller-supplied captured stdout file.

```python
from pathlib import Path
import hashlib
import importlib.util

path = Path("experiments/ch39-omega-research/replay/rational-contour-box/independent_replay_box.py").resolve()
with path.open("rb") as source:
    raw = source.read(1_048_577)
if len(raw) > 1_048_576 or hashlib.sha256(raw).hexdigest() != "9342460baccca2355656f04a5d91bc621391d405a8b3267ca4376be4e8abdc57":
    raise ValueError("external checker source pin")
spec = importlib.util.spec_from_file_location("reviewed_box_replay", path)
checker = importlib.util.module_from_spec(spec)
exec(compile(raw, str(path), "exec", dont_inherit=True, optimize=0), checker.__dict__)
result = checker.load_box_result("record.json", max_record_bytes=4_000_000, max_parse_bits=131_072)
summary = checker.verify_box_result(result, max_order=8, max_point_terms=50_000,
                                   max_geometry_ops=64, max_bits=131_072)
print(summary)
```

Loading bounds record bytes and integer parsing; it does not establish the outer semantics. Verification uses separate caller-owned replay caps and independently reconstructs the geometry and nested acceptance. A record cannot enlarge either policy. Treat only summary status PASS_CONDITIONAL_PAPER_BOX_REPLAY as a successful image; NO_BOX_CERTIFICATE is the explicit non-success verdict. The actual external replay adapter used these same parse/replay cap values and checked the expected status separately for each record.

Original raw witnesses, their host observer and the external replay adapter are retained as separate research evidence; they are not bundled in this public package. The table's hashes identify those original raw stdout bytes. A fresh successful run may have fresh outer/nested UTC metadata and a different raw SHA; replay does not require matching a historical witness hash. This source/replay contract does not promise access to the private original artifacts or a byte-identical new host execution.

The external evidence digests are: final25 GREEN acceptance `f0be876046ff5b4f6be17cbd04ef137f0ea85212de6f5ead19af7ecc034a7101`; four CLI/four public-API replay acceptance `1c09171f3fcc49e2488d57ecf6f8478fd606003d70cd787c21a1c2fbd0d061b8`; and the exact four-case argument/cap authorization `808dcc8b64c48825597165ca90ddcea86be943b63a27a2e22d5451b11ac75aec`. These digest references identify the separate evidence and confer no native/kernel, contour-count or physical status. No CI result is asserted here.
