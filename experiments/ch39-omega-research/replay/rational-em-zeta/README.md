# Rational Euler–Maclaurin zeta point certificates

This package specifies a bounded pure-rational point evaluator on the closed strip `1/8 <= Re(s) <= 7/8`, and an independent exact-arithmetic replayer. The contracts were frozen before implementation and the missing-module RED was observed separately. The producer is a reference implementation; the checker is authored independently. Source presence alone does not assert a passing test, executed point instance or accepted runtime bound. No zero catalogue, simplicity, RH, nonzero-zeta test, native/kernel certificate, contour count, state preparation or physical claim is part of point success.

## API and result

The producer interface is `certify_point(s_re, s_im, delta, *, max_order, max_terms, max_bits)`. Scalar inputs must be `Fraction` or non-bool integers; each limit must be a positive non-bool integer. Invalid types or limits raise explicit `ValueError`. Float and Python `complex` inputs are rejected, rather than approximately converted. The API first checks the bit sizes of all supplied limit values and input numerators/denominators. An over-budget request is `resource_refused` before domain arithmetic or classification. Only admitted values undergo the strip and `delta > 0` checks; an admitted domain-invalid request raises `ValueError`.

The return value is a plain JSON-compatible dictionary with exactly these keys:

| Key | Contract |
| --- | --- |
| `schema` | `omega.rational-em.point-result.v1` |
| `status` | `success`, `resource_refused`, or `unverified` |
| `reason` | Null for success; otherwise `max_order`, `max_terms`, or `max_bits` |
| `stoppedPhase` | `complete` for success; otherwise `admission`, `order`, `bernoulli`, `log`, `taylor`, or `assembly` |
| `limits` | Exactly `max_order`, `max_terms`, `max_bits`, as JSON integers |
| `ledger` | The seven integer fields defined below |
| `certificate` | The complete certificate below for success, otherwise null |
| `metadata` | Exactly `utc`, which is null or a nonempty string; recorded metadata is not execution authentication |

All records reject unknown or missing keys. `success` means a complete sound enclosure whose center-error radius is at most the requested delta. It does not require exclusion of zero. `resource_refused` means refusal before search: a producer input/limit integer exceeds its owned-value bit cap, or even `N_1+1`, where `N_1=ceil(abs(s_im)+3)`, exceeds `max_terms`. `unverified` means an admitted attempt stopped at a limit; it returns no partial zeta certificate. A partial log or remainder bound is not an enclosure. Cap counters never exceed the cap. External timeout, killed process, missing output or unknown exit is separate observer evidence with no successful result.

The checker interfaces are:

* `load_result(path, *, max_record_bytes, max_parse_bits)` returns the parsed JSON-compatible dictionary under caller-owned parsing limits.
* `verify_result(result, *, max_order, max_terms, max_bits)` independently reconstructs a success certificate under checker-owned limits, returning a summary with `status = PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY`. A structurally valid non-success result returns `status = NO_ANALYTIC_CERTIFICATE`; this does not authenticate the recorded stopping cause or a host execution. Invalid schema, exceeded checker admission, wrong arithmetic or false canonical assertions raise `ValueError`.

Neither checker function imports or executes `zeta_em`, the old scalar producer, a writer, or a subprocess. No `exec`, `eval`, `runpy`, dynamic producer import or dependency download is allowed. The checker may read/hash the sibling producer source to check its declared identity. Source identity does not prove that source generated a record.

## Exact encodings and parser admission

`Q` means a dictionary with exactly `num_hex` and `den_hex`, canonical Python-style lowercase signed hex strings. Denominator is positive, numerator/denominator are coprime, and zero is `0x0/0x1`. `G` means exactly `real: Q, imag: Q`. `I` means exactly `lower: Q, upper: Q, width: Q`, with ordered endpoints and width equal to their difference. A coordinate square means exactly `real: I, imag: I`. No decimal or binary floating values are proof inputs.

Parser/checker limits must themselves be positive non-bool integers. Before UTF-8 decoding or JSON parsing, `load_result` reads at most caller `max_record_bytes+1` bytes and rejects excess. It does not trust file stat or record-declared limits. Its `parse_int` callback first checks canonical decimal spelling and the conservative bound `4 * decimal_digit_count <= max_parse_bits`, excluding a minus sign from the count, before constructing `int`; it then checks exact `max(1, abs(value).bit_length())`. Conservative refusal is intentional. `parse_float` explicitly rejects ordinary decimal/exponent float tokens; `parse_constant` rejects NaN and infinities. An object-pairs hook rejects duplicate keys.

Before any hex-to-int conversion, recursively preflight all `num_hex`/`den_hex` string fields with `4 * hex_digit_count <= max_parse_bits`, and canonical spelling/character checks; then check exact bit length when converting. The verifier repeats conversion guards using its own max_bits and checks positivity/reduction. A declared small producer cap does not control parser admission. File-size, integer-token, fraction-token, float, constant, duplicate-key and UTF-8 failures use diagnostic markers `record_bytes`, `integer_token_bits`, `fraction_token_bits`, `json_float`, `json_constant`, `duplicate_key`, and `utf8`, respectively. These checks bound owned values and controlled operations, not all CPython parser/string scratch space.

## Certificate schema and canonical choices

The success certificate has exactly these keys:

| Key | Exact content |
| --- | --- |
| `schema` | `omega.rational-em.point-certificate.v1` |
| `algorithm` | `em-strip-firstpass-p-dyadiclog-degree-v1` |
| `input` | Exactly `s_re: Q, s_im: Q, delta: Q` |
| `limits`, `ledger` | Exact copies of the result fields |
| `producer` | Exactly `file: "zeta_em.py", sha256: <64 lowercase hex chars>`, matching the sibling source bytes |
| `order` | Exactly `P: int, N: int, T: Q, E: Q, theta: Q` |
| `bernoulli` | Ordered Q list B0 through B_(2P), length 2P+1 |
| `pochhammer` | Ordered G list `(s)_j`, j=0 through 2P, length 2P+1, with `(s)_0=1` |
| `coefficient` | Exactly `value: G, normSquared: Q` |
| `terms` | Ordered list of the n=1,...,N term records below, without omission or duplicates |
| `center` | G finite formula center |
| `radius` | Q Euclidean error bound to that center |
| `square` | Coordinate square with exact endpoints center +/- radius |

For `T=abs(s_im)`, choose the first integer `P>=1` with `N=ceil(T+2P+1)` and `E=4N/(P*36**P) <= delta/2`; set `theta=delta/(18N)`. Bernoulli numbers use `B0=1` and `Bm=-sum(binomial(m+1,j)*Bj, j=0..m-1)/(m+1)`, giving `B1=-1/2`. Rising products use exact Gaussian rational multiplication. The exact coefficient is

    C = N/(s-1) + 1/2
        + sum_(k=1..P) B_(2k)/(2k)! * (s)_(2k-1) * N^(1-2k).

The declared normSquared equals Re(C)^2+Im(C)^2 and is at most `(8N+1)^2`. Neither `s-1` nor zeta is approximated for division: `abs(s-1)>=1/8`, and zeta is never a divisor.

Every term record has exactly `n: int, log, taylor, value: G`. At n=1, `log` and `taylor` are null and `value=1+0i`. At n>=2, `log` has exactly:

| Field | Content |
| --- | --- |
| `M` | First passing member of 1,2,4,... |
| `exponent` | Unique integer h>=0 with n=2^h*u and 1<=u<2 |
| `reduced` | Q value u |
| `log2`, `unit` | Each exactly `partial: Q, tail: Q`, at argument 2 or u and M terms |
| `bounds` | I range-reduced logarithm interval |
| `midpoint` | Q midpoint ell_n |

For argument v in [1,2], put z=(v-1)/(v+1), `partial=2*sum(z**(2j+1)/(2j+1),j=0..M-1)` and `tail=2*z**(2M+1)/((2M+1)*(1-z*z))`. The bounds are `h*log2 + unit` using lower and upper endpoints. The first M has width at most `theta/(T+1)`. The unit at u=1 has zero partial and tail, but its M series terms are still counted under the no-cache ledger.

`taylor` has exactly `B: int, K: int, tail: Q`. Set `z_n=-s*ell_n` and `B=max(1,ceil(abs(Re z_n)+abs(Im z_n)))`. K is the first integer degree K>=0 with `tail=3**(B+1)*B**(K+1)/(K+1)! <= theta/2`. The declared term value is exactly `W_n=sum(z_n**j/j!,j=0..K)`. The checker reconstructs all earlier P, dyadic M and degree K comparisons. It checks canonical P before dependent table lengths; for each n it checks canonical M/K from input-derived expressions before stored partial/value equalities. A later valid stage fails with diagnostic marker `noncanonical`; rejection means noncanonical-for-this-schema, not a theorem that the alternative mathematical enclosure is false.

Finally `center=sum_(n<N)W_n+C*W_N`, `radius=E+9N*theta <= delta`, and `square` is the exact coordinate square. This square contains the zeta value, with a Euclidean norm bound to the center; the square itself is not called a Euclidean radius-r ball.

## Ledger and bit policy

No cached/reused row changes these counts. A completed certificate has exactly:

| Ledger key | Count |
| --- | --- |
| `orderCandidates` | P, including each tested candidate |
| `bernoulliSummands` | sum(m,m=1..2P) = P*(2P+1) |
| `emSummands` | (N-1)+P; main finite sum and even corrections |
| `logSummands` | sum(4*M_n-2,n=2..N); both M-term basic series are evaluated at every dyadic attempt, with no cache |
| `tailCandidates` | sum(K_n+1,n=2..N), testing degrees 0 through K_n |
| `taylorTerms` | sum(K_n+1,n=2..N), finite polynomial terms formed once |
| `total` | Sum of the six preceding categories, at most max_terms |

Charge before forming the next term. The phase order is admission, order search, Bernoulli/rising products, emSummands admission, then logs in increasing n, Taylor searches/sums in increasing n, and assembly. The emSummands admission block retains `stoppedPhase=bernoulli`; there is no additional phase value. An incomplete attempt reports only charged counters, with total equal to their sum. It may not charge beyond the caller cap. The ledger is a deterministic formula-work admission convention, not a count of CPU instructions or proof of elapsed time.

max_bits controls producer-owned exact input/limit values, rational numerators/denominators and explicit controlled integer operations. For addition a/b+c/d use conservative unreduced bit bounds `max(bits(a)+bits(d),bits(c)+bits(b))+1` and `bits(b)+bits(d)`; multiplication/division use corresponding summed bounds before forming products, with `bits(0)=1`. Powers, factorials and binomials use guarded integer recurrences, never huge unguarded computation followed by a claimed pre-allocation check. Conservatively rejecting a cancellation that would reduce to a small answer is allowed. It is not a bound on every CPython/stdlib internal scratch allocation. Independent host memory/time observation remains necessary for actual executions.

## Mathematical and verification boundaries

The identity used is the ordinary Euler–Maclaurin formula with finite sum n=1,...,N-1, half N term, corrections k=1,...,P, and negative integral remainder

    R = -(s)_(2P)/(2P)! * integral_N^infinity Btilde_(2P)(x)*x^(-s-2P) dx.

The periodic Bernoulli Fourier bound gives `abs(R)<=4*abs((s)_(2P))/(6**(2P)*(sigma+2P-1)*N**(sigma+2P-1))`. On the strip this is at most E above, and `E<=4*(T+4)/36**P -> 0`. The exact C satisfies `abs(C)<8N+1`. Each log-midpoint error and exponential Taylor error contributes at most theta/2, so the finite formula error is at most 9N*theta. These are classical analytic PAPER contracts, not newly compiled Lean theorems.

Reusable public pinned suppliers are [D5 first-order EM](https://github.com/the-omega-institute/trureturing/blob/5937d0b9bcb3df11be731996bf9055117ac17e34/D5/S3/Weil/ZetaPntBase/EulerMaclaurin.lean), Mathlib [Bernoulli](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/Bernoulli.lean), [polynomials](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/BernoulliPolynomials.lean), [Fourier values](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/ZetaValues.lean), and [zeta analyticity/Dirichlet identity](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LSeries/RiemannZeta.lean). The old [positive-log core](../catalogue-free-scalar/scalar_intervals.py) is unchanged; its SHA256 is `057a08dbbd461cce633b804ab9845ec1012fad496c2be251685b20e4f60cbda5`. Its formula is locally adapted only to expose guards/proof rows; its old source is not edited or imported by the checker. The [old independent replay](../catalogue-free-scalar/independent_replay_scalar_witnesses.py) supplies the portable structural pattern, not EM constants or a new analytic proof.

Point termination does not require zeta(s)!=0. A wide successful square may contain zero. Unknown irrational zero heights cannot be fabricated as exact rational point inputs; a rounded critical height is not an executed exact zero. Whole-edge box enclosure and its convergence repair remain a separate PAPER stage; no box API or winding implementation is part of this milestone. In particular naive natural EM interval joint convergence is false and is not claimed here.

Run the contracts with `python -I -B verify_zeta_em_contract.py`. To confine temporary parser fixtures, create a fresh evidence directory first, then set `OMEGA_EM_TEST_TMP` to that existing directory. The tests import no producer until an individual test requests it, so the initial RED consisted of explicit missing-module assertions rather than import errors. The observed GREEN and standalone CLI results are reported below. No host paths, observer payloads, credentials or model configuration belong in portable records.

## Complete point-enclosure proof

Write `s=sigma+i*t`, `T=abs(t)`, and `(s)_j=product(s+h,h=0..j-1)`, with `(s)_0=1`. Real positive powers below use the ordinary real logarithm. For integers N>=1 and P>=1 the exact identity is

    zeta(s) = sum_(n=1..N-1) n^(-s) + N^(1-s)/(s-1) + N^(-s)/2
              + sum_(k=1..P) B_(2k)/(2k)! * (s)_(2k-1) * N^(1-s-2k)
              - (s)_(2P)/(2P)! * integral_N^infinity
                                      Btilde_(2P)(x)*x^(-s-2P) dx.       (1)

It holds on `Re(s)>1-2P`, excluding s=1. In particular the finite sum ends at N-1, the N term has coefficient one half, the last correction has rising-product length 2P-1, and the negative integral remainder has length 2P.

To derive (1) from the pinned first-order supplier, let integer N<M and let f be smooth on [N,M]. Convert its Ioc sum to the sum N<=n<M, adding f(N)-f(M). Since B1(x)=x-floor(x)-1/2, the result is

    sum_(n=N..M-1) f(n) = integral_N^M f(x)dx + (f(N)-f(M))/2
                          + integral_N^M Btilde_1(x)*f'(x)dx.

Integrate the last term by parts on each unit interval, using `B'_(j+1)=(j+1)*B_j`. Higher Bernoulli polynomials have matching endpoints; odd endpoint values above one vanish. All internal integer contributions cancel. The higher corrections are `B_(2k)/(2k)!*(f^(2k-1)(M)-f^(2k-1)(N))`, and the final remainder is `-integral_N^M Btilde_(2P)*f^(2P)/(2P)!`. No ordinary derivative across the jump of B1 is used. For f(x)=x^(-s), `f^(j)=(-1)^j*(s)_j*x^(-s-j)`. Initially sigma>1 allows M to tend to infinity and identifies the series with zeta by the pinned Dirichlet-series contract. The integral of f gives N^(1-s)/(s-1), and the negative odd derivative at N gives the plus corrections in (1).

The remainder integral is absolutely convergent when sigma>1-2P. On a compact subset of that half-plane it and its complex derivatives are dominated by a constant times `x^(-a-2P)*log(x)^j`, with a>1-2P and finite j. It is therefore holomorphic there. All other terms and zeta are holomorphic away from 1. The identity theorem on the connected punctured half-plane proves (1) throughout the claimed domain. This high-order assembly is proved here on paper; the retained D5 first-order supplier does not already export this specialization.

The pinned Bernoulli Fourier theorem gives, for P>=1 and every periodized real argument x,

    Btilde_(2P)(x)/(2P)!
       = (-1)^(P+1)*2/(2*pi)^(2P)
           * sum_(h>=1) cos(2*pi*h*x)/h^(2P).

The series is absolutely summable and the periodized endpoints match. Its absolute value is at most `2*zeta(2P)/(2*pi)^(2P)`. The positive Dirichlet series satisfies `zeta(2P)<=1+integral_1^infinity x^(-2P)dx<=2`. Also pi>3: the even eight-term Leibniz lower value `135904/45045` exceeds 3 by `769/45045`. Hence

    sup_x abs(Btilde_(2P)(x))/(2P)! <= 4/6^(2P).

Integrating the absolute value of the remainder in (1), with q=sigma+2P-1>0, proves

    abs(R) <= 4*abs((s)_(2P)) / (6^(2P)*q*N^q).                       (2)

For `N=ceil(T+2P+1)` and 0<=j<2P,

    abs(s+j) <= sigma+j+T <= T+2P-1/8 < N.

Thus `abs((s)_(2P))<=N^(2P)`, q>=P, and `N^(1-sigma)<=N`. Equation (2) gives `abs(R)<=E=4N/(P*36^P)`. Since `N<=T+2P+2`,

    E <= 4*(T+4)/36^P -> 0.                                         (3)

The integer search for the first E<=delta/2 terminates mathematically at each fixed rational input. It uses rational comparisons and no unknown real constant or accuracy oracle.

For each even coefficient the same Fourier bound at zero gives `abs(B_(2k))/(2k)!<=4/36^k`. As `abs(s-1)>=1-sigma>=1/8`, the exact C in the certificate obeys

    abs(C) <= 8N + 1/2 + sum_(k=1..P) 4/36^k
            < 8N + 1/2 + 4/35 < 8N+1.                              (4)

Here `abs((s)_(2k-1)*N^(1-2k))<=1` uses the same factor bound. No condition on the value of zeta is involved.

For the logarithm, integrating the positive geometric series gives `log(v)=2*sum_(j>=0)z^(2j+1)/(2j+1)`, with z=(v-1)/(v+1) and 0<=z<=1/3. After M terms its nonnegative tail is at most `2*z^(2M+1)/((2M+1)*(1-z*z))`. Range reduction n=2^h*u has finite h>=0, so the declared log interval is sound and its width tends to zero along M=1,2,4,... . The exact n=1 row needs no search.

Let ell_n be the nonnegative midpoint. Its distance from log(n) is at most theta/(2(T+1)). Along the nonnegative real segment joining them,

    abs(d/du exp(-s*u)) = abs(s)*exp(-sigma*u) <= T+1.

The log substitution error is therefore at most theta/2. Put z_n=-s*ell_n. For integer B>=abs(Re z_n)+abs(Im z_n), the complex exponential tail after degree K has norm at most `exp(B)*B^(K+1)/(K+1)!`. This follows by comparing absolute series terms and using `(K+1+l)! >= (K+1)!*l!`. Since e<3, the rational bound `3^(B+1)*B^(K+1)/(K+1)!` is sufficient. For fixed B it tends to zero; once K+2>=2B, successive bounds have ratio at most one half. Thus the degree search terminates and

    abs(n^(-s)-W_n) <= theta.                                      (5)

Using the factorized finite expression `F=sum_(n<N)n^(-s)+C*N^(-s)`, equations (4)–(5) show

    abs(F-center) <= ((N-1)+abs(C))*theta <= 9N*theta=delta/2.

Combine this with (2)–(3): `abs(zeta(s)-center)<=E+9N*theta=radius<=delta`. Consequently both exact coordinate intervals in `square` contain the corresponding coordinates of zeta. Cancellation, negative real values and zero values require no special branch.

All uncapped searches have now been proved finite, and only finitely many rational terms are needed for each input. This statement is distinct from any capped execution: a chosen bit/work/order limit may stop before a certificate is complete. The code preserves the first observed limit and returns certificate=null. It uses conservative unreduced-product guards; even an ultimately small reduced rational can be refused. Domain validation occurs only after bit admission and uses nonexpanding divmod/ceil/subtraction bounded by the now-admitted input denominator. Thus an oversized caller Fraction is refused before those operations can construct further oversized owned integers. Controlled arithmetic guards check each subsequent exact product and sum before construction. None of these facts establishes a total bounded process, a time estimate, or a CPython scratch-memory bound.

## Producer usage and evidence

The module API accepts `Fraction` values directly. The CLI accepts canonical decimal integer or numerator/positive-denominator strings, with integer token length checked before conversion. Its limit-token frontend is independently bounded to at most 18 decimal digits (at most 60 value bits); that parser runs before the API and is not claimed to obey the later API max_bits. The s/delta token parser retains its pre-int max_bits check. The CLI writes one PointResult JSON object to stdout, creates no witness file, and uses only a source basename plus source hash and UTC metadata. For an authorized bounded run, from this directory:

```sh
python -I -B zeta_em.py --s-re 1/2 --s-im 0 --delta 1/2 --max-order 8 --max-terms 50000 --max-bits 131072
```

This particular example is usage documentation; the observed CLI inputs are listed below. CLI exit 0 accompanies success; exit 2 accompanies a budget outcome or invalid CLI input. Callers must inspect the JSON status and separately retain their process/resource observations. Replaying rational fields proves their finite arithmetic under the stated analytic contracts; UTC, source hashes and a mathematically valid record do not prove a host execution occurred.

### Observed contracts and standalone CLI samples

On 2026-12-05, Windows CPython 3.13.13 ran the frozen 17-contract suite: all 17 passed, with actual child exit 0 and `Ran 17 tests in 0.168s`. Its test source SHA256 is `0a580839f471a8f68980c600727c64c7e03722c8e5b74ab5987098f3697dd5f0`. This includes damaged-center, wrong-Bernoulli, incomplete-table, noncanonical-choice, parser, caller-cap and containing-zero cases; it does not replace the analytic proof above.

Four subsequent standalone CLI executions used exact `delta=1/100`, `max_order=12`, `max_terms=100000`, `max_bits=1048576`. Each exited 0 with `status=success`. A separate checker process loaded the complete original JSON with its own `max_record_bytes=8388608`, `max_parse_bits=1048576` and the same order/work/value-bit caps; all four returned `PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY` without importing or executing the producer. The producer SHA256 was `4ca2695c08ff2a5618ea6b29cf99c4a79c20a961f45f6b06a768b717fd960a7f`; the checker SHA256 was `b5dafe7c3d7d653c4d05d4f79b519a3c7bb5feb3e8e95354908397717f7c668e`.

The published checker removes two trailing newline bytes from that reviewed version; its full Python syntax tree is unchanged and its final SHA256 is `c711a640045ae009659bbc327321a66527d77f68e32a8d3991700350ce30a499`. The same frozen 17-contract suite and a fresh independent replay of all four unchanged original CLI stdout records also passed with this final checker. The producer and frozen test source were unchanged; these checks do not relabel regenerated data as the original executions.

The following decimal endpoints round the exact rational coordinate intervals outward to 12 places. They display the returned square; `delta` bounds the Euclidean error from its center, rather than either displayed interval's width.

| Exact s | P, N | Real interval, outward | Imaginary interval, outward | Square contains 0 |
| --- | --- | --- | --- | --- |
| 1/2 + 14 i | 3, 21 | [0.016641002164, 0.027841276513] | [-0.108858279746, -0.097658005397] | No |
| 1/2 + (2827/200) i | 3, 22 | [-0.005662976487, 0.005594453783] | [-0.005413419387, 0.005844010884] | Yes |
| 1/8 + 14 i | 3, 21 | [-0.307791584851, -0.296591310501] | [-0.209430076888, -0.198229802538] | No |
| 7/8 + 15 i | 3, 22 | [0.384971134774, 0.396228565045] | [0.538455744585, 0.549713174856] | No |

In the second row, 2827/200 is the exact rational input 14.135, not an asserted exact zero height. A square containing zero proves neither a zero at that point nor existence of a zero in a contour. The endpoint rows exercise both boundaries of the closed strip.

Each producer/checker pair used sequential owned Windows Jobs with a 536870912-byte aggregate committed-memory cap and a 60-second timeout per operation. No timeout occurred; all known owned process handles were observed terminal before the Jobs closed. The largest observed peak Job commitment across the eight operations was 30580736 bytes. These are measurements of those executions, not RSS limits or general runtime guarantees; neither these Python processes nor the contract run contributes a Codex CLI process to a model-agent concurrency count.

The original CLI stdout records have these byte lengths and SHA256 values. UTC metadata is intentionally fresh, so rerunning the same input need not reproduce the whole-record hash. These identify the observed records; the hashes alone are not execution authentication, and the full records are not bundled in this source-only package.

| Exact s | JSON bytes | Original record SHA256 |
| --- | --- | --- |
| 1/2 + 14 i | 488507 | `4489137e96926a1951ce792c5fc1c723dd9e03fce605484e099b05ab73e3aaa9` |
| 1/2 + (2827/200) i | 542594 | `d264c2b86a37d04278f2faa5e8877727e842048ebef86aa47b25ba46a2911070` |
| 1/8 + 14 i | 483882 | `f9ca0c1cafe9e8a4047fdcc7f30a3064354b0a951fec5fefd405b9b7ae3fac43` |
| 7/8 + 15 i | 566162 | `67f0368e9a05eb226233b92fed608e6b43abdef34040ea6a9754b0a94902b3d4` |

For example, to produce a fresh first-row record, use the command below, inspect its status, then pass that file to `load_result` and `verify_result` with the independent caller caps stated above:

```sh
python -I -B zeta_em.py --s-re 1/2 --s-im 14 --delta 1/100 --max-order 12 --max-terms 100000 --max-bits 1048576 > point-14.json
```

These observations verify capped finite arithmetic against the stated PAPER contracts. They add no native/kernel theorem, root existence or contour count, phase-state preparation, or complete omega-unification result. RH remains unnecessary for this point-value algorithm; the chapter's separate spectral interpretation still uses its explicit RH premise.
