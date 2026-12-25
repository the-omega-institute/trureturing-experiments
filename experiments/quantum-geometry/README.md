# Quantum geometry replay programs

These programs accompany the book [Geometric Intuition for Quantum Computing](https://github.com/the-omega-institute/trureturing-books). Run the commands from this repository root. The replay directory contains the numerical certificates for the octant geometry, quaternion fits, Tribonacci estimates, and finite Robin address tests.

A spherical shell with a single equation of state has two radially stable radii, the same exterior ADM mass, and different central clock rates. The exact replay checks the material law and the conditional two-path clock channel in §39.13. [Bistable shell and central clock](bistable-shell-clock.md)

The quadratic octant-edge replay checks the cycle trace equation through 36 blocks of two steps each. [Finite block periods](octant-edge-block-periods/README.md)

For the 64 matrix units of Chapter 38, a signed graph checks which linear maps can act identically within every chair and preserve Hermiticity. Four channels test which features purity and XOR readouts distinguish. [Chair transposition and coherence](chair-transpose.md)

For independent noise on the twelve cube edges, three mean edge rates bound four unseen mean rates. An exact replay reconstructs all 28 pairs and tests the effect of dropping locality. [Cube-edge noise and the three-site flip](cube-edge-noise.md)

An explicit pair of spherical stars has identical optical arrival times and angles. A massive test particle distinguishes the two sources. [Conformal optical control](conformal-optical-control/README.md)

Sections 38.33 to 38.41 state worked ledgers in their definitions, examples and remarks: counts, ranks, hexadecimal codes and bit streams. Nine standard-library programs, one per section, recompute the statements that a finite exact computation can decide and compare each with the value printed in the book, in 1180 checks. [Worked ledgers of §38.33–§38.41](ch38-s33-s41-ledgers/README.md)

Two sets of notes prove the general statements behind finite examples of Chapters 38 and 39, such as field degrees in the octant subdivision, uniqueness of the chair dissection, commuting FRACTRAN rules, the ranks that ternary comparison allows and the rational Peter–Weyl theorem on the three-sphere. Each note has a program that recomputes its finite cases. [Chapter 38](ch38-structure-theorems/README.md) · [Chapter 39](ch39-structure-theorems/README.md)

The [archives](archives/README.md) directory holds fourteen earlier verification bundles. The book cites thirteen of them by checksum. They are stored unchanged, each with its own `SHA256SUMS`.

Most programs use the Python standard library. The certificates that import `flint` use python-flint, and the JavaScript variance certificate runs with Node.js. Keep adjacent programs and data together when reproducing a result.

To reproduce the positive-octant measurement channel using six algebraic directions, run `python3 experiments/quantum-geometry/replay/octant-six-direction-channel.py` with python-flint 0.9.0. Two four-point rules for rational cross moments share two nodes. Mixing their weights gives the uniform octant moments, including the cross moment $2/(3\pi)$. The replay checks all ten normalization, first- and second-moment entries at the reference configuration. It also verifies that on a specified open parameter interval every node stays in the octant and has nonzero latitude derivative. [Octant channel and finite directions](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7438801827)

To measure how long a single direction keeps choosing only the first-corner frame and the center frame, run `python3 experiments/quantum-geometry/replay/octant-corner-center-tail.py` with python-flint 0.9.0. For the maximally mixed state conditioned on the positive octant, the probability that the first $t$ frames all belong to this pair is asymptotic to $c_0/t^2$ with $0.03819954<c_0<0.03820127$. The replay sums the finite cell areas for the first three depths and bounds the scaled transverse Pauli product from two qubits prepared along the same surviving direction. [Survival law and angular readout](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7440043237)

To read one bit after such a prefix, run `python3 experiments/quantum-geometry/replay/octant-raw-divisibility-readout.py` with python-flint 0.9.0. The §39.11 blueprint uses raw digits 21 for the first-corner frame and 0 for the center. The replay constructs two mirror-image Bloch vectors from eight integer amplitudes, appends the next raw digit, and reports only whether the resulting integer is divisible by 3. It sums the spherical effects before conditioning, so the individual prefix words are erased. After two accepted frames the probabilities are 0.23375724 and 0.23547426. It also evaluates the two rational coefficients of the all-corner asymptotic from the 21 selected child cells.

To compare the two Robin addresses of the same measured cell, run `python3 experiments/quantum-geometry/replay/robin-two-reader-minima.py` with python-flint 0.9.0. It matches the 4096 two-frame cells by their integer vertices in the two chapter diagrams. It certifies the minimum and runner-up of the larger Robin margin for separate numerical depths, a common numerical depth, and a single physical continuation obtained by following either reader’s zero gate. Requiring a positive physical continuation gives a minimum of 2.2420839451 after one frame, at the actual endpoints 484416 and 307125. [Child orders and legal two-frame addresses](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7439699352)

For example, the chapter on the critical line gives the deterministic two-frame test at input 5042:

```sh
python3 experiments/quantum-geometry/replay/robin-two-frame-test.py 5042
```

The specified input chooses frame 4 and the absolute margin increases. See the book for each certificate's hypotheses, input and expected bounds.

For the absolute Robin margin at one specified frame, supply the parent address, the frame number and the desired width in bits.

```sh
python3 experiments/quantum-geometry/replay/robin-two-frame-test.py 16841448 --endpoint-frame 0b10101 --precision-bits 22
```

The parent comes from the four arithmetic gates `0,15,43,40`. At frame 21 the rational interval lies between 4.993 and 4.994 and has width at most $2^{-22}$. The calculation uses bit lengths to scale logarithms and bound the contribution of the final power of two. Trial division of the odd part stops at a bound depending on the parent bit length and the requested precision. Run `python3 experiments/quantum-geometry/replay/test_robin_compressed_endpoint.py` to compare small inputs against expanded integers and to check a 16385-bit frame number. [Endpoint proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7437790341)

To recover up to two adjacent substituted gates from a 512-frame record, run

```sh
python3 experiments/quantum-geometry/replay/robin-single-gate-correction.py --two-gate --verify-burst --verify-amplitudes
```

The calibration changes two zeros to the ordered digits 46 and 63. Its remainder 354527011 modulo the least sufficient divisor, 898380153 (30 bits), identifies those gates, starting at zero-based index 409 from the left. Including zero, 4,120,831 changes fit wholly within the record. Allowing two gates even at the leftmost position gives the larger set of 4,128,769 syndromes checked by the program. It also tests ten-prime separation of unequal single-gate changes independent of their positions. Supply a JSON array of 512 received digits to decode another record whose original address is divisible by the specified odd least common multiple. Add `--verify-minimum` to check a collision at each of the 2,022,300 smaller divisors above the four-digit lower bound. The 34-bit modulus gives remainder 5404580137 for the same change. All rays in the calibration layer have positive Robin margins. [Separation of bounded minima](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434542073) · [Burst correction proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434623902) · [Minimum modulus](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434780423)

In §39.11, an eight-state register stores the first blueprint gate. To check its recovery rate when the same measured direction is refined further, run

```sh
python3 experiments/quantum-geometry/replay/blueprint-eight-state-recovery.py
```

Use python-flint 0.9.0. The calculation measures the conditional solid angle of the positive octant. It evaluates a specific eight-symbol decoder after one, two and four further frames. It also bounds the probability that a list selected *after* observing the whole tail contains the true first gate. This latter probability gives an upper bound for the physical register. [Research question and proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7414092126)

When the first or last of three arithmetic gates is erased and the missing end is unknown, reproduce the optimal noise radii with

~~~sh
python3 experiments/quantum-geometry/replay/robin-erased-end-radius.py
~~~

Use python-flint 0.9.0. For the promise that the ray minimum is at most one half or at least two, the program classifies all 262144 addresses and checks every two-gate record. The error-radius supremum is about 0.50932811 with a single probe fixed in advance and 0.75178797 when the two visible gates choose the probe. A common pair of compatible addresses bounds even a reader allowed to query the whole ray. The replay also verifies every pair pooled by the three-state forward decoder and the four-state reverse decoder, along with witnesses requiring those dimensions. [Finite enumeration and endpoint bounds](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7432361096) · [Memory masks and witnesses](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7432502326)

To reproduce the §30.12 decision between the two cells sharing an edge at addresses 323778 and 323790, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-independent-born-qubits.py
~~~

The two cells have equal priors. With the maximally mixed source, each preparation draws a fresh direction uniformly by area from the same true cell. Using python-flint 0.9.0, the program encloses the optimal joint success probabilities with 151423 and 151424 preparations on opposite sides of two thirds. It also computes the optimal error exponent per preparation and compares it to measuring each qubit along the edge normal. [Arithmetic cells and source law](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431472790) · [Finite certificate and asymptotic exponent](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431651898)

To verify a shortest trace that identifies all 64 anonymous gate names from one sequence of measurements, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-single-trace-calibration.py
~~~

The trace has 63 distinct names and its first scalar reading is at depth three. The script uses exact divisor sums and python-flint 0.9.0 interval bounds to check that each competing digit is excluded for every measurement error of at most 1/1024. The smallest separation among later intervals occurs at frame 42. Bijection determines the unobserved digit 61. [Single-trace measurement protocol](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431078069) · [Shortest trace and noise certificate](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431098676)

The depth-three replay also checks a reversible yes/no test for each of the 54- and 1024-address candidate tables. It computes the lower bounds of 84 and 150 states and checks all 262144 gate words against fixed permutations of those sizes. [Membership proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7433214220)

To group the three-frame addresses by their native signed Hurwitz gate product, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-hurwitz-products.py
~~~

The same program compares two constant gates whose signed products are both the identity at the chosen depth. After 69 frames, gates 1 and 63 reach their respective minima after 2 and 1 appended zeros. After 7236 frames the counts are 2 and 3. Trial division and a multiplicative-order bound certify these four infinite-ray minima without factoring the full addresses. [Same-depth reversal and proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435687657)

The first positive difference in minimizing frame numbers occurs at depth 69. The first negative difference occurs at depth 7038, with minima after two and three zeros. The program resolves both infinite rays at every positive multiple of three through this depth, using exact prime powers and directed bounds on the unexamined divisor factors. [Exclusion of all preceding depths](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7436057789)

On the same layers, maximizing the normalized Robin score gives a different stopping rule. By binary search with 1000-bit directed arithmetic the replay finds the first depth divisible by three at which any two odd parents have distinct maximizing frames. Gates 1 and 63 attain the two possibilities after 39 and 40 appended zeros. [Threshold proof and exact first depth](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7436356773)

For a constant word of depth at least 58, only gate zero has its Robin minimum at the parent. The replay constructs a three-query probe with a two-state reference from 16 amplitudes of equal magnitude. Its zero-gate output has exact integer inner product zero with each of the other 63 outputs. [Arithmetic threshold](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435221627) · [Probe construction and optimal reference dimension](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435335056)

A periodic physical reference can visit every terminal relevant to zero padding. The replay multiplies the 24 listed native gates for twelve periods. The adjusted signed terminal $H_t=U_0^{-t}g_t$ takes all 288 values before repeating. With the global sign identified, all 144 channels occur in the first 144 frames. The program also checks every group element’s order, giving a lower bound of 24 gates on a periodic reference that covers every state. [Periodic native reference and strict Robin search](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7436526987)

The same replay pairs the 288 signed terminals across 576 sampling indices. It checks the reference transitions at square, cubic, sixth-power and ninth-power depths. Of the 225 compatible pairs of companion residues modulo 45, ten require the second slot. The four gates 0, 15, 43, 40 give an example at square depths 4 and 25. Its starting Robin margin lies between 1.93454 and 1.93456. For each smaller odd modulus greater than one, the replay finds a signed-identity word on which that divisibility rule leaves one companion unresolved at each of two paired cubic samples. [Endpoint certificate and residue proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7437457800)

To bound common-seed coverage at a fixed frame depth, run `python3 experiments/quantum-geometry/replay/robin-cover-seeds.py 3 --weighted-seed`. It uses the same strict rational Robin threshold as the full scan and returns the number of covered prefix frames to within one frame. At depth 3 its actual threshold gives zero coverage. Adding `--seed-threshold 3` gives the calibration witness 180 and a coverage interval of [1, 2]. The lower endpoint is certified by the returned seed. Run `python3 experiments/quantum-geometry/replay/test_robin_weighted_seed.py` to compare against exhaustive small layers.

To enclose the least Robin margin over all zero-gate rays whose parent has no prime factor greater than 7, run `python3 experiments/quantum-geometry/replay/robin-cover-seeds.py 3 --prime-cap 7`. The lower bound certifies all 178 eligible rays at depth 3. The upper bound comes from the actual parent 491520, which is its own unique ray minimum. At cap 17 the returned interval includes zero. An independent exhaustive check of both cases is available with `python3 experiments/quantum-geometry/replay/test_robin_smooth_layer.py` (python-flint 0.9.0). [Construction and verified minima](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7437939731)

To cover every prime support at depth 600, run `python3 experiments/quantum-geometry/replay/robin-cover-seeds.py 600 --marginal` with python-flint. Its two rational endpoints place the whole layer's minimum in (0.02298, 0.03707), including every zero-gate descendant. The program chooses one actual parent by sorting prime-power gains per unit of logarithmic size. The parent supplies the upper bound. A bound on the gains available to every other parent certifies the lower endpoint. Add `--prefix H` for a fixed sentinel-prefixed cell or `--prime-cap Z` to restrict the primes.

The replay composes exact integer matrices for all 262144 gate words. The identity represents 640 words, of which only 478170 belongs to either candidate table. That parent attains its minimum after one zero frame, while the three-zero word 262144 already attains its minimum at the parent. Both minima are strictly positive. The replay follows the next zero gates on the three quaternion axes and compares their period three with the 330-digit arithmetic cycle of 478170. It verifies success probabilities 1/110 and 4/55 for the operator alone and with eight auxiliary states, and the distinct one-qubit probability. [Phase readout and auxiliary dimensions](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434341714) · [Operator counts, margin certificates and labeling convention](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7433784239)

For the 64 constant three-gate words, the same command certifies a shared identity operator and a strictly positive least ray margin of 1.86552299466252962 at parent 328720. A separately prepared Hoggar state stores the original gate in eight complex dimensions. All 2016 candidate pairs have inner-product modulus 1/3. Measuring after the pair is known gives optimal unambiguous success 2/3. Measuring this encoding first and retaining the classical outcome gives optimal unambiguous success 4/9. If every readout must guess, a finite fixed measurement succeeds with probability at least 18065/23996. The two frame moments bound the optimum above by 0.753941. [Preparation, timing and bounds](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434861884) · [Finite measurement and upper bound](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434991954)

Of the 64 constant words $(d,d,d)$, 20 attain their Robin minimum at the parent and 44 after one zero frame. The 1760 ordered pairs with opposite answers realize all 143 nonidentity projective relative operators. The replay checks two explicit integer-amplitude probes against every class. Three parallel uses of the same unknown gate with a four-dimensional idle reference distinguish all 64 gates. The second probe uses a fourth application of that gate and needs no reference. [Constant-word minimum and parallel probes](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435048430)

For the known pair of gates 1 and 63, one integer quaternion with squared norm 41 attains absolute output overlap 1/82. A second integer reflection gives 1/866 at squared norm 433. The replay checks the two quadratic forms exactly and identifies all 748 ordered cross-depth pairs with the same overlap curve at every budget. [Reflection argument and limiting error rates](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435865415)

When the candidates are withheld until both queries have finished, the depth-three test cannot be exact, even with adaptive control and an arbitrary auxiliary system. The replay reconstructs 880 cross-depth overlap equations and 136 isometry constraints, then enforces unit trace. The [integer certificate](replay/robin-two-query-dual.txt) lists the zero-based equation number and its signed multiplier on each line. Pairs are ordered by larger gate first, then smaller gate, both increasing. The isometry rows follow in lexicographic order on the upper triangle of the 16 first-query indices. These 234 multipliers cancel all 2090 unknowns and leave the unscaled right side 10. In particular some pair has absolute output overlap at least 5/153. [Three-frame minimum groups and the three-query probe](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435048430)

If the two candidates are revealed after the first query, three signed coordinate permutations cover all 880 unordered pairs with opposite minima using a second query on one quaternion. If the control must itself be a native gate, the candidates may be revealed after the second query. Gates 8, 53 and 60 give an orthogonal pair of outputs on a third query for 666, 176 and 38 additional pairs. All 64 choices for the known native control give 48 different coverage sets, and no two of them cover all 880 pairs. [Timing and single-quaternion input classes](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435121709) · [Three native controls and the two-query limit](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435283204)

At depth four the same replay checks every one of the 64 words. Exactly the right-hand labels 0 and 4 attain their minimum at the parent. Two parallel native queries without a reference identify this pair.

For a single gate written repeatedly, this replay also checks the transition at depth 58. At every greater or equal depth the zero gate alone has its ray minimum at the parent address. At depth 57, digit 32 still has a strictly positive first increment, between 0.00008102988095042 and 0.00016111842418174. Exact alternating sums on the eight one-sided sign choices check the obstruction to two adaptive native queries. When every origin test must answer, optimized one- and two-query probes attain worst-case success 4/5 and 49/50. [Repeated-gate threshold and query proof](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435221627) · [Optimal error tolerance](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435302321)

With no candidate supplied, zero through three native queries guarantee lists of size 64, 16, 4 and 1, respectively. Naming a single gate on every run has optimal worst-case success 1/64, 1/4, 49/64 and 1. The replay checks the ranks of the exact Gram matrices and the support of each one-sided measurement effect. [Full-name and list readout](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7435367632)

To compare the native terminal laws under divisibility by $64^\ell-1$ and $64^\ell+1$, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-mirrored-hurwitz.py
~~~

The replay verifies the two operator support sizes (32 and 98 for every $\ell\ge3$), their limiting probabilities, and the exact total variation distances from the uniform law on all 288 operators. For $\ell=3$ it checks all 4096 parents in either family and bounds the infinite tail on every ray. Both minima occur one zero frame after the parent. At depths 7 and 8 the program also folds blocks of three frames in both directions. It verifies all 64 and 4096 passing parents, covering 16 and 32 signed operators respectively. [Square-root block filter and minimum margins](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434134179) · [Finite group and interval certificates](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434078697) · [Unconditional limiting minimum](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7434047190)

To generate the two Robin ray dictionaries for depth three, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-ray-dictionaries.py
~~~

The python-flint 0.9.0 replay generates candidates using a primorial divisor bound and checks the resulting set against an exhaustive totient sieve. With the published rational thresholds the inner dictionary is empty. The 54 outer parents produce 52, 54 and 54 distinct records for the three cyclic labelings. Any identified pair recovers a dictionary hit. The program also checks the positive margins on every remaining zero-gate ray. [Candidate generation](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7430615493) · [Dictionary definitions and message widths](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7430690806)

On the 1024 totient candidates, three arithmetic readings identify the parent with errors at most $2^{-21}$ per reading. The tighter table of 54 needs only $2^{-17}$. The replay certifies both closest adjacent pairs with Arb. For a reader that can see each gate as it arrives, it also constructs 64 fixed permutations for each table and runs all three gates of every candidate word. Each candidate reaches a distinct state in a register of exactly the table size. If every word outside the table must produce a rejection, the minimum dimensions rise to 2078 and 150, respectively. The program derives the lower bounds from live prefixes and verifies the matching constructions on all 262144 gate words. [Three-reading reconstruction](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7432797200) · [Register construction and minimum dimensions](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7433035238) · [Recognizing the whole layer](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7433106773)

To identify the parent with one arithmetic reading at a depth chosen in advance, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-single-candidate-probe.py
~~~

A 65-bit fractional reading identifies 332640 in the whole three-frame layer. When the parent is already known to belong to a candidate table, the most noise-tolerant depth is 28 for the 54-entry table and 694 for the 1024-entry table. The replay certifies the nearest readings at both depths, excludes every competing integer depth with interval arithmetic, and bounds each infinite tail with one pair of parents. [Single-reading proof, precision and optimal radii](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7433269261)

For the minimum Robin margin over all depth-20 addresses and all their zero-gate extensions, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-depth20-minimum.py
~~~

With python-flint 0.9.0 the replay verifies optimal prime exponents by integer comparisons. It bounds every extension by two or more zero gates at once and enumerates the 13 and 21 eligible integers at the two remaining depths. The smallest margin lies between 0.15452890200859768179003 and 0.15452890200859768179005 and occurs after one zero gate. [Prime-factor bound](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7430275990) · [Unique minimum and integer budgets](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7430335923)

For the §39.11 positive-margin precision thresholds, run

```sh
python3 experiments/quantum-geometry/replay/robin-prefix-precision.py
```

With python-flint 0.9.0 this computes 1,000 certified positive zeta ordinates at 120-bit precision, bounds the omitted spectral mass, and checks the finite frequency separations for consecutive exponent windows. The result gives the least precision for signing a strictly positive ray minimum from a reading with absolute error. The replay also checks the explicit error bounds from exponent 72, four finite precision examples, and the allowance for exponents below 60000 in each frequency window. [Effective depth and four certificates](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7426225850) [Prefix bounds and dyadic depths](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7425837582)

To reproduce the earliest-frame measurements in §§22.4, 30.12 and 39.11, run

~~~sh
python3 experiments/quantum-geometry/replay/robin-earliest-frame-readout.py
~~~

The python-flint replay checks the excess margin of the first candidate for the depth-77 address $3^{292}$. It also encloses the sixth Fourier coefficient for equally weighted depths and the single-label success proportion under logarithmic sampling with absolute error $1/128$ in the odd divisor ratio. [Single-endpoint certificate](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7427842991) · [Earliest-frame sampling law](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7427614268)

The same command checks a pair of three-frame addresses distinguishable only after five zero gates at the specified error and a second pair whose first distinguishable indices are 775, 50977412 and 53453693183750. At depths 23 and 24 it checks that the uniform error budget requires two and three zero frames, respectively. [Finite peak and first-probe certificates](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431671928) · [Uniform cutoff](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7431792094)

## Three-label LCM precision from a blueprint prefix

Let $Z$ be the limit superior of the least separation precision among the three labels in the LCM endpoint comparison. Run the standard-library replay with a string of blueprint substeps in reading order. Digit `0` is the center, digits `1` through `3` are corners, and three substeps make one frame.

```sh
python3 experiments/quantum-geometry/replay/robin-lcm-prefix-limsup.py 001 001111 001211
```

The prefix `001` is pending. The two complete two-frame examples certify $Z=7$ and $Z=8$, respectively, for every continuation. The output gives the highest and lowest label addresses, the exact extreme ratios over joint future digits, and rational Taylor bounds on the threshold exponential. With no arguments the replay also checks first-corner examples giving $Z=2$ and $Z=3$. [Finite-prefix proof in issue #6995](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7429098568) · [Three-label section in the book](https://books.trureturing.org/quantum-geometry/en/ch39-s41-octarcon-klein64-master-blueprint-and-holographic-dissector.html)

## Worst-case prefix length for the three-label precision reader

Run `python3 experiments/quantum-geometry/replay/robin-lcm-prefix-horizon.py` with python-flint 0.9.0. The replay counts the additional four-way substeps needed after the first corner. It enumerates all prefixes whose two outcomes are still possible for first-corner positions 1 through 7. A single interval calculation covers every later position by checking the two long center runs and the remaining branches. [Definition of the precision readout](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7429098568) · [Proof of the sharp horizons](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7429191051)

## One-frame contraction and same-direction qubit copies

```bash
python3 experiments/quantum-geometry/replay/blueprint-frame-contraction.py
```

Using python-flint 0.9.0, this replay enumerates the 64 three-step cells, verifies that their relative plane areas sum exactly to one, and groups the 25 strictly positive matrices by cross-ratio and area. The resulting 128-bit Arb interval certifies a coefficient above 0.57346 for the exponential lower bound on the number of qubit copies. The perimeter estimate gives the upper coefficient $2\ln 27$. [Copy bounds and six-row calculation](https://github.com/the-omega-institute/trureturing-books/issues/6995#issuecomment-7428362787)

## First raw blueprint gates passing the odd Robin divisibility sieve

Start the integer address at 1, append $t$ gates from $\{0,21\}$ in base 64, then append a terminal digit $d$. A possible nonpositive Robin margin above 5040 requires $M=3^{13}7^7$ to divide the resulting address, since a zero continuation preserves its odd divisors. The prefix is always $1\bmod21$, so only $d=20,41,62$ can pass. [Hertlein, Theorem 2](https://arxiv.org/pdf/1612.05186)

```bash
python3 experiments/quantum-geometry/replay/robin-blueprint-first-sieve-hits.py
```

The standard-library replay checks each depth from 0 through the first hit. It grows one half of the word forward from 1 and the other half backward from the terminal congruence using the inverse of 64 modulo $M$. The first passing depths for the three digits are 35, 33 and 34, with 3, 1 and 2 prefixes, respectively. The printed hexadecimal masks use one bit per gate, most significant first, with 1 for gate 21 and 0 for gate 0. Pad on the left to the reported depth. Each match is checked against the original integer address.

A complete prefix has the form $64^t+21\sum_{i<t}\epsilon_i64^i$. The normalized subset sums cover every residue modulo $M/21=63^6$ for the first time at depth 78. The Python replay independently excludes residue 4732 at depth 77. Since each weight is 1 modulo 63, reaching that residue would require choosing seven terms or omitting seven. The program checks both possibilities by matching ordered triples and quadruples.

The optional C++20 replay checks the full set at depths 77 and 78. It uses about 7.4 GiB for the bit table. Run it separately on a machine with enough memory.

```bash
c++ -O3 -std=c++20 experiments/quantum-geometry/replay/robin-blueprint-sieve-coverage.cpp -o /tmp/robin-blueprint-sieve-coverage
/tmp/robin-blueprint-sieve-coverage
```

The recurrence takes the union of the current set with its cyclic shift by $64^{t-1}$ at stage $t$. Each step retains the previous set. At depth 77 it reports 7,774,736 missing residues, the least of which is 4732. At depth 78 every residue occurs. At each depth the replay also looks up the subset sum required by each of the final digits 20, 41 and 62. For each digit the last depth with no matching prefix is 63. Thus from depth 64 onward, each gate has at least one matching prefix at every depth. The prefix may depend on the gate and the depth.

To keep the mirror orientation as well, run the same C++ program with `--mirror`. This mode uses about 14.7 GiB of bit storage. Let $S=\sum_{i<t}\epsilon_i64^i$ modulo $63^6$ and $K=\sum_i\epsilon_i$, the number of corner frames. Row $K\bmod126$ determines both $S\bmod63$ and $K\bmod2$. Column $j$ in row $r$ represents residue $63j+(r\bmod63)$. At fixed depth the center parity, which gives the reflection sign, equals $(t-K)\bmod2$. Each next corner advances one row and each center retains the same pair $(S,K\bmod2)$.

At depth 138, 46 of the $2\cdot63^6$ joint states are missing. The least missing pair in residue-then-corner-parity order is $(1353502212,0)$. At depth 139 all pairs occur. The Python first-hit replay also excludes this particular even-parity state independently: reaching it at depth 138 requires 6 or 132 corners, so two searches over disjoint triples suffice for the chosen or omitted six positions.

## A Robin threshold bit with a shared hidden clock

Run `python3 experiments/quantum-geometry/replay/robin-erased-clock-bit.py` with python-flint 0.9.0. The early clock measures a direction conditional on the positive octant. The late clock also conditions on the first raw frame being gate 0 or 21, erases that gate, and then reads the next frame. The experiment uses the two integer preparations in the raw divisibility replay. In each setting the bit reports whether the least Robin margin on the legal zero continuations of the resulting address is strictly below 1. The replay checks all 64 early and 128 late addresses. Its increasing lower bound on all remaining legal margins stops each minimum calculation.

Write the two conditional click probabilities at clock $i$ as $p_i\pm\delta_i$. There are nine passing addresses at the early clock and six at the late clock. The signs of $\delta_0$ and $\delta_1$ are opposite. Choose the early clock with probability $w=\delta_1/(\delta_1-\delta_0)$ among accepted samples and erase that choice. A single bit then has the same click probability for both preparations. For a pair, draw the hidden clock once and take two independent accepted samples of the same preparation at that clock. The difference in probabilities of two clicks is $g=4w\delta_0(p_0-p_1)$. Since each one-bit marginal agrees, the four ordered-pair probability differences are $g,-g,-g,g$. The optimal equal-prior success rate is $1/2+|g|$, enclosed between 0.50037252699088114 and 0.50037252699088116.

## Eventual sign of equal-weight gate counts

Run `python3 experiments/quantum-geometry/replay/robin-fair-gate-sign-period.py` with python-flint 0.9.0. For each length-$t$ prefix of blueprint digits 0 (center) and 21 (corner), append a fixed digit $d=41$ or $62$ and keep the word if its raw sentinel-1 address is divisible by $21L$, $L=63^6$. Count each retained word with sign $(-1)^{\#\mathrm{centers}}$ for gate 41 and its negative for gate 62. From $t=7000$ onward, the respective signs equal those of $\cos((7t-116)\pi/126)$ and $-\cos((7t+12)\pi/126)$. Each has least period 36. This experiment counts words with equal weight.

To reproduce the bound, write the retained condition as $\sum_{j<t}\epsilon_j64^j=h\pmod L$, with $\epsilon_j=1$ at a corner. Then $h\equiv-3(t+1)-(d+1)/21\pmod{63}$. The normalized Fourier factors are $(\exp(2\pi i k64^j/L)-1)/2$. Among the 63 frequencies fixed by multiplication by 64, the conjugate pair $k/L=\pm31/63$ contributes twice $\cos(\pi/126)^t$ times the indicated cosine before applying the gate orientation. The other 61 fixed terms have absolute value at most $\cos(3\pi/126)^t$. All terms have the common prefactor $2^t/L$.

For a nonfixed frequency the replay bounds every block of ten absolute factors by $0.958774$. A normalized phase outside $[13/32,19/32]$ already gives a factor at most $\cos(3\pi/32)$. Applying the first six window constraints by integer intervals and the last four by modular multiplication leaves 3,416 frequencies. The replay checks the sine products on these by directed intervals. Nonfixed frequencies stay nonfixed under multiplication by 64. The two dominant cosines have absolute value at least $\sin(\pi/63)$, and the replay compares this leading margin against the sum of error bounds for all ten time residues.

## Two gate-41 addresses with different minimizing continuations

Run `python3 experiments/quantum-geometry/replay/robin-gate41-two-minima.py` with python-flint 0.9.0. Both 2,860-frame words begin with 2,604 centers and have 109 corners. Appending gate 41 gives two odd addresses $N$ with the same valuations $(13,8,7,6)$ at primes $(3,5,7,11)$. The first ray has its unique minimum at $64^2 N$ with margin in $(11.8794,11.9030)$. The second ray has its unique minimum at $64^3 N$ with margin in $(11.5019,11.5272)$. The replay reconstructs the addresses from two hexadecimal suffix masks, bounds the unresolved cofactor's contribution after trial division, and checks every continuation beyond the finite comparisons using the limiting divisor ratio.

## A Robin threshold reverses the gate-62 signal at depth 79

Run `python3 experiments/quantum-geometry/replay/robin-gate62-margin-switch.py` with python-flint 0.9.0. Retain directions whose first 79 blueprint frames all take gate 0 or 21 and whose next frame takes gate 62. Starting at sentinel 1, let $N$ be the resulting raw address. Exactly 180 prefixes satisfy $3^{13}7^7\mid N$. For each, the replay bounds $D(n)=\sigma(n)/n$ by trial division and an explicit estimate for the remaining cofactor. It certifies that $R(64N)$ is the unique minimum over all $64^jN$ for $j\ge0$.

With local Bloch vectors $\pm(0,1/2,-1/2)$, the click probability difference is proportional to the integral of $v_2-v_3$ over the accepted direction cells. Reporting a click only when the minimum is below 6 accepts 33 cells, all with negative transverse moment. Raising the threshold to $31/5$ accepts 34 such cells and one cell with positive moment. The directed sums certify that the sign changes from negative to positive.

## Optimizing the common Robin threshold over three hidden depths

Run `python3 experiments/quantum-geometry/replay/robin-optimal-clock-threshold.py` with python-flint 0.9.0. At depth $t=0,1,2$, retain directions with $t$ raw corner or center frames, followed by one unrestricted frame. For each accepted address $N$, the output bit is $[\min_{k\ge0,\,64^kN>5040}R(64^kN)<\theta]$. The replay checks the $64+128+256$ addresses. At depth 2 only $N=263520$ has minimum below 1, attained at $k=0$.

A shared hidden depth is drawn among accepted samples. For the two preparations let $p_i\pm\delta_i$ be the click probabilities at depth $i$. If each single bit has the same law under both preparations, the weights satisfy $\sum_i w_i\delta_i=0$. The two-bit advantage is $|4\sum_i w_i p_i\delta_i|$. Its maximum occurs at a vertex of the feasible weight polytope, hence either at a single zero-contrast clock with zero advantage or on a pair with opposite signs. The replay tests these pairs on every constant interval of the real threshold axis. It certifies the ordering of the 443 distinct minimizing endpoints with disjoint Arb enclosures.

The optimum is attained for $R(265344)<\theta\le R(262464)$ using clocks 0 and 1, with weight about 0.192507521 on clock 0. The equal-prior two-bit success probability lies between 0.50282633154057962520 and 0.50282633154057962522. The internal boundary at $R(16866432)$ changes only depth 2, so both sides have the same optimum.

## A twenty-frame certificate for the fair-word sign from depth 530

Give each length-$t$ word in raw corner gate 21 and center gate 0 one vote. Append terminal 41 or 62 and retain addresses divisible by $3^{13}7^7$. For each terminal separately, the positive-signed words strictly outnumber the negative-signed words exactly when $8\le t\bmod36\le25$, for every $t\ge530$. Here 530 is a sufficient onset. The weights are counts of words.

Run the integer enumeration with a C++17 compiler, then the analytic check with python-flint 0.9.0.

```bash
c++ -O3 -std=c++17 experiments/quantum-geometry/replay/robin-sign-block20.cpp -o /tmp/robin-sign-block20
/tmp/robin-sign-block20 && python3 experiments/quantum-geometry/replay/robin-sign-onset-530.py
```

For $L=63^6$, the first replay enumerates the nonfixed frequencies whose first ten base-64 digits have total squared distance at most 256 from the pair of digits 31 and 32. The union with their inverse shifts by ten frames contains every frequency of twenty-digit cost below 514. The minimum is 498. All $2^{20}$ subset sums of the twenty positional weights are distinct, giving a squared Fourier norm of $L/2^{20}$ by orthogonality. The second replay combines these two bounds using Hölder's inequality. It compares the resulting error against exact signed binomial sums at every depth 530 through 1999. The remaining tail is bounded using the 36 phases of the leading pair and the decay of every other term.

[Fixed-direction classical simulation of two clocks](world-operator-directed-distance.md) gives the optimal single-use error with a calibrated final noise stage and an example where the marginal signaling bound is strict.

[Finite source calibrations](world-operator-source-calibration.md) reconstruct the measured tungsten-ring phase and derive the sharp reciprocal truth-table threshold for entanglement on a specified balanced input at controlled phase π.

[Selective records and causal mass transport](world-operator-causal-mass.md) tests a proposed mass law on the eight diagonal slots and determines how much the same pinching channel can change conditional path weights.

[Eight shell radii and a clock revival](world-operator-shell-clock.md) realizes the eight path coherences using equal-ADM radial equilibria and tests an independent prediction at eight times the calibration interval.

[Clock shifts and a radar geometry check](redshift-attribution/README.md) replays fourteen published strontium runs and computes how a same-run radius readout affects the shell–clock entanglement test.

[Reconstructing a spherical clock rate](clock-rate-tomography/README.md) uses the energy dependence of massive flight times at fixed detector endpoints.

## Entanglement at a fixed §39.13 world-operator budget

At $\eta=1/2$, take the eight amplitudes to be either $(+,+,+,+,+,+,+,+)$ or $(+,+,+,+,+,+,-,-)$. Both preparations give eight diagonal readings of $1/8$ and curvature budget $1-\operatorname{tr}(\Omega^2)=21/32$. Across the first qubit versus the last two, the first state is separable and the second has a negative partial transpose (NPT). Their smallest partial-transpose eigenvalues are $1/16$ and $-3/16$. [Chapter §39.13.1](https://github.com/the-omega-institute/trureturing-books/blob/3477585f87085f189df20979e956adefde007adf/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#sec-ch39-43-1)

Run the exact replay with the Python standard library.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-signed-cut.py
~~~

Write a sign vector $s$ as two rows $u,v$ of four entries, in computational basis order, and let $d=u\cdot v$. For $0\leq\eta\leq1$, computational-basis pinching gives $\Omega=(\eta I_8+(1-\eta)ss^\top)/8$. Every sign vector has purity $(1+7(1-\eta)^2)/8$. The program partially transposes the integer matrix $ss^\top$ on the first qubit and computes its characteristic polynomial from the matrix entries for each of the 256 sign vectors. The result is

$$
\chi_{(ss^\top)^{T_1}}(x)=x^4\big((x-4)^2-d^2\big)\big(x^2-(16-d^2)\big).
$$

The least eigenvalue of $\Omega^{T_1}$ is $(\eta-(1-\eta)\sqrt{16-d^2})/8$. The table counts signed vectors, including both global signs. For each of the 16 first rows, choosing the positions where the second row disagrees gives the binomial counts.

| Absolute row dot product | Sign vectors | Pinching rates with NPT |
| ---: | ---: | --- |
| 4 | 32 | None (the two rows are proportional) |
| 2 | 128 | $0\leq\eta<2\sqrt{3}/(1+2\sqrt{3})$ |
| 0 | 96 | $0\leq\eta<4/5$ |

At either positive threshold the least eigenvalue is exactly zero for the corresponding class. For rational $\eta=a/b$, $0\leq a\leq b$, $b>0$, the exact NPT test is $a^2<(b-a)^2(16-d^2)$. The replay checks the matrix directly by symmetric elimination at $\eta=0,1/2,31/40,7/9,4/5,1$ and counts $224,224,224,96,0,0$ NPT vectors. The middle two fractions bracket the irrational threshold. At $4/5$ the 96 balanced vectors have partial-transpose rank seven.

An observer can measure the first qubit in the Pauli $X$ basis on repeated preparations. The mean outcome $m=\langle X\otimes I_4\rangle=(1-\eta)d/4$ gives NPT exactly when $\eta^2<16((1-\eta)^2-m^2)$. Within this family the scalar budget fixes $\eta$ since $1-\operatorname{tr}(\Omega^2)=7\eta(2-\eta)/8$ increases strictly on $[0,1]$. For the example at $1/2$ the two means are $1/2$ and $0$. The replay computes each mean from the eight cross-row matrix entries and compares the prediction with the direct partial-transpose test.

For this white-noise family the same threshold gives separability at and above equality. Vidal and Tarrach's random robustness formula (Eq. 41) gives the least white-noise to pure-state weight ratio as $8a_1a_2$ for Schmidt coefficients $a_1,a_2$. Here their squares are the eigenvalues of the reduced matrix $\frac18\left(\begin{smallmatrix}4&d\\d&4\end{smallmatrix}\right)$, so $8a_1a_2=\sqrt{16-d^2}$. The criterion uses this specific form of the state. [Vidal and Tarrach, *Robustness of entanglement*, §4.B](https://arxiv.org/html/quant-ph/9806094)

The chapter's sparse Bell seed $(1,0,0,0,0,0,1,0)$ pinches to its own two-entry diagonal. At the chapter's $3$-$4$-$5$ Bell measurement crossing $\eta=4/7$, the replay recovers budget $20/49$ and least partial-transpose eigenvalue $-3/14$. All budgets here are calculated from the finite density operator. Inferring a spacetime curvature observable or its evolution would require a separate geometric measurement or dynamical law.

The replay also tests the next computational-basis populations under a specified intervention. Apply §39.12's $B_0=(3Z_2+4X_2)/5$ coherently on the second qubit before measuring it. At half pinching, the probability of reading zero is $37/50$ for the all-positive preparation and $1/2$ for the balanced example above. Both preparations start with identical populations and curvature budget. Exact matrix multiplication over all 256 preparations gives five probabilities from $13/50$ to $37/50$ in steps of $3/25$, with counts $16,64,96,64,16$.

For a real orthogonal control $U$, let $u$ be one row. Its output population on sign vector $s$ is $p'_u=\eta/8+(1-\eta)(u\cdot s)^2/8$. At fixed $\eta<1$, varying two signs independently isolates the coefficient of their product. Thus equal output populations across all preparations require $u_i u_j=0$ for each $i\ne j$. Orthogonality makes such a control a signed permutation, and every signed permutation preserves the uniform populations. At full pinching every orthogonal control preserves them. With uniform sign sampling, the mean output is the uniform vector. Orthogonality of the sign products gives the minimum mean squared Euclidean error of a prediction based on the initial populations and budget as $2(1-\eta)^2(8-\sum_{ki}U_{ki}^4)/64$. The replay checks the resulting $18/625$ for the half-pinched rational control. Connecting these population changes to clock or spacetime measurements requires a physical readout law. [Derivation and model scope](https://github.com/the-omega-institute/trureturing-experiments/issues/914#issuecomment-7446176016)

## Five clock rates and two transverse tidal components

Can five synthetic population readings predict a sixth clock rate in a specified vacuum geometry? Run the exact standard-library replay from the repository root.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-tidal-clocks.py
~~~

The input contract fixes a marked screen frame and a stationary Brinkmann metric $ds^2=-2\,du\,dv+H(x,y)\,du^2+dx^2+dy^2$. An ideal timelike clock held at fixed $x,y$ with $dv/du=1/2$ has $(d\tau/du)^2=1-H$. The experiment **assigns** $q=2P(\text{second bit}=0)=d\tau/du$ at each input site. Each Born probability comes from a separately prepared eight-state system. The screen coordinates, clock trajectories, calibration and quadratic vacuum profile are supplied inputs. The trace-free transverse Hessian and its two components are the standard Brinkmann plane-wave description. Prior gravitational clock-compass work derives curvature from comparisons among suitably prepared clocks. [Puetzfeld, Obukhov and Lämmerzahl, *Gravitational clock compass in General Relativity*](https://arxiv.org/abs/1805.10673) [Harte, *Optics in a nonlinear gravitational plane wave*, §2](https://arxiv.org/abs/1502.03658)

At half pinching, use $\Omega=(I+ss^\top)/16$ with the second-qubit gate $B_0=(3Z+4X)/5$. The replay computes the entire $8\times8$ output density matrix and sums its second-bit-zero populations. An all-positive seed, a seed carrying the sign $(-1)^{\text{second bit}}$, and the balanced seed $(+,+,+,+,+,+,-,-)$ give $q=37/25,13/25,1$, respectively. Put the first seed at corners with $xy=+1$, the second at corners with $xy=-1$ and the balanced seed at $(1,0)$. Thus $q=1+\delta\,xy$ at the four corners with $\delta=12/25$. [Coherent population control, #917](https://github.com/the-omega-institute/trureturing-experiments/pull/917)

Fit $H=C+Dx+Ey+A(x^2-y^2)+2Bxy$ from the rates alone. Write $h=1-q^2$ and denote the mean over the four labeled corners $(\pm1,\pm1)$ by an overbar. Then $C=\bar h$, $D=\overline{xh}$, $E=\overline{yh}$ and $B=\overline{xyh}/2$. The four corners cannot see $A$, since $x^2-y^2=0$ there. A fifth clock at the center has the same blindness. Any fifth clock with $x^2\ne y^2$ determines $A$ by subtracting the four reconstructed terms. In particular $A=h(1,0)-C-D$. This works with arbitrary affine terms and gives $C=-\delta^2$, $D=E=0$, $A=\delta^2$, $B=-\delta$ for the prepared inputs.

| Input assignment | $A$ | $B$ | Signed transverse loop parameter $(s_x,s_y)$ | Held-out $q(0,1)^2$ |
| --- | ---: | ---: | --- | ---: |
| Given signs | $144/625$ | $-12/25$ | $(48/625,-4/25)$ | $913/625$ |
| Swap the two corner seeds | $144/625$ | $12/25$ | $(48/625,4/25)$ | $913/625$ |
| All five seeds balanced | $0$ | $0$ | $(0,0)$ | $1$ |

The rectangle follows $+x,+u,-x,-u$ over width $b=5/6$ and duration $T=2/5$. On a constant-screen time leg, transverse transport of a vector with $V^u=1$ accumulates $\frac12\nabla H\,\Delta u$. The two time legs give $\mathbf{s}=T(\nabla H(b,0)-\nabla H(0,0))/2=bT(A,B)$. The replay multiplies all four transport matrices and checks the full null rotation in $(u,v,x,y)$, also for nonzero $C,D,E$. Reversing the preparation signs changes the cross component only. [Positive rectangle convention and connection benchmark, #920](https://github.com/the-omega-institute/trureturing-experiments/pull/920)

The sixth clock at $(0,1)$ has predicted $q=\sqrt{913}/25$, since $H(0,1)=C+E-A=-2\delta^2$. The integers $30^2<913<31^2$ exclude exact representation as twice a rational Born probability. For one flat signed input at this fixed pinching and gate, the five possible population numerators over 50 are $13,19,25,31,37$. The closest probability is $31/50$, separated from the prediction by $(31-\sqrt{913})/50$. Arbitrary rational mixing weights allow arbitrarily close approximation. For arbitrary input rates the held-out squared rate is $q_{NE}^2+(q_{NW}^2+q_{SE}^2)/2-q_E^2$, where $E=(1,0)$. Errors of at most $\epsilon$ in each input square therefore contribute at most $3\epsilon$ in the predicted square. A separately calibrated sixth clock or a transported vector around the marked rectangle would test the predictions. This replay supplies synthetic input probabilities and computes both predictions.

If the vacuum prior allows any harmonic $H$, the same five rates admit different predictions. Let $z=x+iy$. Adding a small multiple of $\operatorname{Re}((z^4+4)(z-1))$ preserves all five inputs and changes the held-out profile value by $-5$ times that multiple. Even with the sixth rate supplied, $\operatorname{Re}(z^2-z^6)$ vanishes at all six sites and at the center, while its Hessian at the center is $\operatorname{diag}(2,-2)$. Both additions are harmonic as real parts of holomorphic polynomials. The finite fit therefore needs the quadratic prior to infer curvature. A physical connection from quantum population dynamics to this metric would require a separate coupling law. [Experimental question and acceptance criteria, #922](https://github.com/the-omega-institute/trureturing-experiments/issues/922)

## Can a clock measure the same coherence loss on three paths?

Recombine two arms at a time in an equal-population three-arm interferometer. Applying a variable phase at the output gives the fringe visibility $V_{ij}$. A single §39.13 pinching rate predicts $V_{ij}=1-\eta$ on every occupied pair in this ideal readout. The path populations are measured separately so the interference term can be normalized. An experiment would also need independent calibration of each pair's instrumental contrast, for example with the internal clock held in one energy eigenstate.

A clock carried on arm $i$ evolves by $U_i=\exp(-iH\tau_i/\hbar)$ in that arm's proper time. Assume the same internal Hamiltonian throughout, an initially uncorrelated path and clock, and coherent transport with other path information erased. Tracing out the clock multiplies the input path coherence by

$$
G_{ij}=\operatorname{Tr}(U_i\rho_{\rm clock}U_j^\dagger)
      =\sum_a w_a e^{-iE_a(\tau_i-\tau_j)/\hbar},
\qquad V_{ij}=|G_{ij}|,
$$

where $w_a$ is the population at distinct energy $E_a$. Arm phases can rotate $G_{ij}$ in the complex plane. Its magnitude and the loop product $G_{01}G_{12}G_{20}$ are invariant under that change. The two-path proper-time visibility formula is due to Zych et al. Here we compare several pairs at the same setting. [Proper-time interference](https://arxiv.org/abs/1105.4531)

Take three equally spaced proper times, with spacing $s$ seconds, and equally populate energies $0$ and $\hbar\omega$. Choose $e^{-i\omega s}=(3-4i)/5$. The adjacent pairs have $V^2=4/5$, and the outer pair has $V^2=9/25$. The squared-visibility difference $11/25$ rules out every common pinching rate at this setting. More generally, for a finite clock with a nonzero energy variance, $|G(s)|^2=1-\operatorname{Var}(H)s^2/\hbar^2+O(s^4)$. Thus at small spacings the outer pair loses visibility squared four times as fast in $s^2$ as an adjacent pair.

There is a second test even when all measured magnitudes coincide. On $r$ occupied paths the clock matrix has rank at most the number of populated distinct energies, since it is the Gram matrix of the phase vectors with components $\sqrt{w_a}e^{-iE_a\tau_i/\hbar}$. Scalar pinching gives $(1-\eta)\mathbf 1\mathbf 1^\dagger+\eta I$, with eigenvalues $r-(r-1)\eta$ and $\eta$ (multiplicity $r-1$). Its rank is $r$ at $0<\eta\le1$, also after any path rephasing. Comparing the full matrices therefore requires at least $r$ populated energies to realize scalar pinching by this clock mechanism. At coincident proper times all overlaps are one. For a phase-sensitive control, occupy three of the four fourth-root frequencies, omitting the zero frequency and assigning equal weights to the others. Every distinct overlap is $-1/3$. All six visibilities agree, but the triangle product is $-1/27$, whereas scalar pinching with $1-\eta=1/3$ gives $+1/27$.

The bound is attainable. With $\tau_j=js$, take $E_a=2\pi\hbar a/(rs)$, $0\le a<r$. Prepare energy weights $w_0=1-\eta+\eta/r$ and $w_{a>0}=\eta/r$. The sum of the $r$th roots of unity vanishes on every distinct path pair, leaving $G_{ij}=1-\eta$. Changing $\eta$ in this construction changes the prepared clock populations. The replay checks the half-pinch and both endpoints for four occupied paths. It calculates output probabilities at four port phases for each pair and reconstructs the complex overlap.

```sh
python3 experiments/quantum-geometry/replay/world-operator-proper-time-fringes.py
```

The spacings and internal spectrum here are supplied inputs. Predictions for a gravitational experiment require the proper-time differences along its actual arms and calibrated fringe scans. Margalit et al. measured two-path clock interference with an induced difference in clock rates. Their experiment illustrates the readout and uses a simulated proper-time lag. The present three-path contrast is a prediction for the specified parameters. [Two-path clock experiment](https://arxiv.org/abs/1505.05765) · [Laboratory issue #946](https://github.com/the-omega-institute/trureturing-experiments/issues/946)

## A fourth energy can be necessary on three prescribed paths

Let the path proper times be $0,s,3s$, with $s\ne0$. A clock energy $E_a$ then contributes the phase $u_a=e^{-i E_a s/\hbar}$ per step. Write $\mu_k=\sum_a w_a u_a^k$ for the clock moments, $c=1-\eta$ for the retained coherence, and allow independent level-blind path phases. The least number of distinct populated energies realizing the full scalar-pinching matrix on these paths is **four** for $0\le c<1/\sqrt5$, **three** for $1/\sqrt5\le c<1$, and **one** at $c=1$.

The measured differences cover all three lags $1,2,3$. For $0<c<1$ agreement up to path rephasing requires the three magnitudes to equal $c$ and the triangle product $\mu_1\mu_2\overline{\mu_3}$ to equal $c^3$. Those conditions are sufficient on a triangle. A common shift of all clock energies can make $\mu_1=c$, leaving $\mu_2=\mu_3=cz$ for some $|z|=1$. Include the virtual sampling time $2s$ in the moment matrix $T_{ij}=\mu_{i-j}$ for $0\le i,j\le3$, where $\mu_0=1$ and $\mu_{-k}=\overline{\mu_k}$. This uses the common Hamiltonian on the three physical arms. No fourth arm has to be measured. If the clock has at most three populated energies, the four columns are dependent. Expanding gives

$$
\det T=1-6c^2+4c^3+c^4+4c^3(1-c)\operatorname{Re}z.
$$

Its minimum and maximum over $z$ are $(1-c^2)(1-5c^2)$ and $(1-c)^3(1+3c)$. Below $1/\sqrt5$ the determinant is strictly positive at every phase. At $c=0$ the virtual matrix is the identity. Four energies always suffice: take fourth-root step phases with weights $(1+3c)/4$ at the unit root and $(1-c)/4$ at each other root. On the prescribed time set these weights give real moments $c$ at all three lags.

For $1/\sqrt5\le c<1$ the determinant vanishes at a permitted phase. Substitution into the leading three-by-three determinant $1-3c^2+2c^3\operatorname{Re}z$ gives $(1-c)^2(1+c)/2>0$. The first two leading determinants are $1$ and $1-c^2$, so the leading three-by-three block is positive definite. The last Schur complement is zero. Consequently $T$ is a positive Gram matrix of rank three. If $v_0,\ldots,v_3$ are its Gram vectors, the Toeplitz entries make the map $v_j\mapsto v_{j+1}$ ($j=0,1,2$) an isometry between two bases. Its unitary extension on this three-dimensional space gives the clock step operator. The squared spectral projections of $v_0$ supply normalized weights; its first three iterates span, so all three eigenphases are distinct and occupied. Taking real frequency representatives realizes them for any fixed $s\ne0$. The measured three-path pinching matrix has rank three at $c<1$, proving minimality. At $c=1$ a single phase suffices.

At the transition one can prepare step phases $1,e^{2\pi i/5},e^{-2\pi i/5}$ with weights $1/5,2/5,2/5$. They give $\mu_1=1/\sqrt5$ and $\mu_2=\mu_3=-1/\sqrt5$, with positive triangle product. The replay enumerates determinant terms by permutations, checks the moment identities in the fifth cyclotomic field and verifies a separate interior completion at $c=1/2$.

```sh
python3 experiments/quantum-geometry/replay/world-operator-prescribed-clock.py
```

A physical test needs the calibrated time differences, complex pair fringes at a shared phase reference, and a characterized clock spectrum. The sharp boundary concerns exact samples at $0,s,3s$. For a setup with timing error, each lag-$k$ moment changes in magnitude of complex difference by at most $\sum_a w_a |\omega_a|\,|\delta t_k|$ in a fixed frequency convention, since $|e^{ix}-e^{iy}|\le|x-y|$. Selecting frequency offsets relative to a known clock line and propagating the timing and fringe uncertainty is necessary before excluding a level count near the boundary. [Research question #954](https://github.com/the-omega-institute/trureturing-experiments/issues/954)

## Does the branch clock assignment depend only on the one-copy state?

The five-clock replay above also tests the order of two operations, averaging over an unrecorded preparation label and assigning $H=1-q^2$ from the controlled second-qubit population $q=2P(0)$. For bits $(a,b,c)$ and a uniform three-bit label $t$, prepare the Walsh signs $s_t(a,b,c)=(-1)^{t_1a+t_2b+t_3c}$, or multiply every seed by the same controlled-Z sign $(-1)^{ab}$. In either ensemble the eight normalized seeds are orthonormal. Uniform mixing gives $I_8/8$ before pinching, after pinching and after the control. Thus every one-copy observable has identical statistics. The existence of different pure-state ensembles with the same density matrix is classical ensemble theory. [Hughston, Jozsa and Wootters (1993)](https://www.sciencedirect.com/science/article/pii/0375960193908809)

Write $d=24(1-\eta)/25$. The second-bit control couples $(a,0,c)$ to $(a,1,c)$. Each Walsh sign product across such a pair is $(-1)^{t_2}$, giving $q_t=1+(-1)^{t_2}d$. The controlled-Z twist multiplies the pair product by $(-1)^a$, cancelling its sum over $a$ and giving $q_t=1$. Applying the clock assignment to the one-copy mixture gives zero in both cases. Applying it per branch and then averaging gives $-d^2$ for Walsh and zero for the twist. Their difference persists for every $0\leq\eta<1$ and equals the difference in the negative variances of $q_t$.

The two-copy control draws either one common label for two conditionally independent preparations, or an independent label for each copy. Let $\Pi$ be the second-bit-zero projector conjugated back through the control. The observable $I-4\Pi\otimes\Pi$ has mean $1-4P(00)$. With a shared label this equals the mean branch profile. With independent labels the two-copy state is $(I_8/8)^{\otimes2}$ for either ensemble.

| At $\eta=1/2$ | Walsh | Controlled-Z Walsh |
| --- | ---: | ---: |
| Mean branch $H$ | $-144/625$ | $0$ |
| $P(00)$, shared label | $769/2500$ | $1/4$ |
| $P(00)$, independent labels | $1/4$ | $1/4$ |

The replay checks every entry of each averaged density matrix and enumerates the eight shared and 64 independent label choices. Three exact pinching rates $0,1/2,1$ suffice for these identities because each state entry is affine in $\eta$ and the pair probabilities have degree at most two. The two-copy distinction uses source correlations. Giving the branch average an independently readable gravitational effect would require a physical coupling law and a field observation with the label inaccessible. [Experimental question, #929](https://github.com/the-omega-institute/trureturing-experiments/issues/929)

## Can a remote choice of basis change a local clock port?

Prepare a maximally entangled pair of eight-state registers, $|\Phi_8\rangle=\sum_i |i\rangle_A|i\rangle_B/\sqrt8$. Alice measures her register in either real basis from the preceding experiment and withholds her label. For outcome $t$, contracting the joint state with her basis vector gives Bob's unnormalized matrix $s_t(i)s_t(j)/64$, with trace $1/8$. Bob applies the same computational-basis pinching and the same middle-bit control in both cases. His unconditioned state is $I_8/8$. This realizes both branch decompositions from one physical input. [Hughston, Jozsa and Wootters](https://doi.org/10.1016/0375-9601(93)90880-9)

Test the additional hypothesis that an independent local Ramsey clock accumulates a **deterministic** proper time $q_t T$ on each trial, with $q_t=2P_t(0)$ and a common reference interval $T$. Set the analyzer phase to subtract $\omega T$. At half pinching the Walsh rates are $1\pm12/25$ with equal probabilities. Every twisted-basis rate is one. Both mean rates are one. Choosing $\omega T=25\pi/12$ gives the ideal compensated port probability $(1+\cos[\omega T(q_t-1)])/2$. The Walsh port is always zero and the twisted-basis port is always one. If all relative phases, including the reference phase, differ from their assigned values by at most $\delta<\pi/2$ radians, unit-contrast ports retain a difference of at least $\cos\delta$.

Any fixed local quantum instrument on Bob and an independently prepared clock gives identical blind port statistics for these two bases by linearity. For a spacelike test, the entire local interrogation and output registration must finish outside the future light cone of Alice's independently chosen setting. Use all trials under a common predeclared inclusion rule and withhold Alice's label and setting from Bob until the comparison. Ramsey contrast, readout bias and the spacetime separation need independent calibration. With those conditions a null contrast tests the instantaneous, branch-conditioned clock law. An observed contrast would also require accounting for classical communication, selection and instrumental coupling. Retarded sources and clocks coupling to local measurement records have different dynamics. [Simon, Bužek and Gisin](https://doi.org/10.1103/PhysRevLett.87.170405) · [Physical data sought in #933](https://github.com/the-omega-institute/trureturing-experiments/issues/933)

**How noisy must an unbiased local readout be?** Let $a=24/25$, $h=1-\eta$, and require one common single-copy measurement to report a real rate $Y$ whose mean equals $q_t$ on each of the sixteen labeled preparations. Grouping the Walsh inputs by the sign $s=\pm1$ of their middle bit gives $\sigma_s=(I+shX_2)/8$ before the control. Define $\tau_x=(I+xX_2)/8$ for $x=\pm1$. The fixed measurement induces outcome distributions $P_x$ on $\tau_x$. Since $\sigma_s=\sum_x(1+shx)\tau_x/2$, the two required means $1+sah$ force $\mathbb E_{P_x}Y=1+ax$ whenever $h>0$. The unconditioned distribution on $I_8/8$ is the equal mixture of $P_+$ and $P_-$. Total variance gives
$$
\operatorname{Var}_{I_8/8}Y
=a^2+\tfrac12\big(\operatorname{Var}_{P_+}Y+\operatorname{Var}_{P_-}Y\big)
\ \ge\ 576/625 .
$$
Measuring $X_2$ before the control and assigning rates $1\pm24/25$ attains equality on all sixteen inputs. Each has zero $Z_2$ expectation, and the control gives $q=1+(24\langle X_2\rangle-7\langle Z_2\rangle)/25$. Coupling an independent clock locally to these two $X_2$ projectors produces a concrete Ramsey implementation. The two conditional phase shifts at the selected delay are $\pm2\pi$ after compensation, giving port one in both unconditioned ensembles. At complete pinching all the input states coincide and $Y=1$ has zero variance. If the two Walsh means can each differ from their calibration by $\epsilon$, the sharp lower bound softens to $\max(0,a-\epsilon/h)^2$ for $h>0$, attained by reducing the coefficient of $X_2$. The bound concerns a single copy and this calibration set.

The existing standard-library replay checks the remote projections, controls, port outcomes and unbiased local coding. The physical clock and spacelike separation are proposed experimental inputs. [Laboratory question #968](https://github.com/the-omega-institute/trureturing-experiments/issues/968)

## Can the purity budget supply the modular first variation?

At full pinching there is a perturbation of an eight-amplitude preparation for which the budget $L(\rho)=1-\operatorname{tr}(\rho^2)$ is stationary while modular energy increases. Run the exact check alongside the signed-cut controls with the Python standard library.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-signed-cut.py
~~~

Take $m=(1,2,4,1,1,1,1,1)$ and $v=(4,-5,1,0,0,0,0,0)$. Vary the amplitudes as $m_i(t)=m_i+t v_i/(2m_i)$, then fully pinch in the computational basis. For rational $t$ near zero, clearing a common denominator gives an integer seed with the same normalized state. The reference $\sigma$ has positive probabilities $p_i=m_i^2/26$. Since the squared norm has derivative $\sum_i v_i=0$, the normalized tangent is $\dot p_i=v_i/26$. The replay finds $\dot L=-2\sum_i p_i\dot p_i=0$. Fixing $K=-\log\sigma$ at the reference gives

$$
\exp\!\left(26\,\frac{d}{dt}\langle K\rangle\right)
=\prod_i p_i^{-v_i}=\frac{4^5}{16}=64 .
$$

The log identity is checked by exact rational multiplication. The same modular response is the von Neumann entropy derivative at this reference, since differentiating $-\operatorname{tr}(\rho\log\rho)$ adds only a multiple of the trace derivative. Thus any finite rescaling of the budget derivative fails on this preparation.

The same tangent gives zero budget response and positive modular response at **every** fixed $0<\eta\leq1$. Put $\sigma=\Omega_\eta(0)$ and keep $K=-\log\sigma$ fixed as the seed varies. To see the sign without computing matrix logarithms, write $F(x)=\det(xI+\Omega_\eta)=\sum_{k=0}^8 e_k x^{8-k}$. Each principal minor of size $k$ is the product of its $k$ probabilities times $f_k=\eta^{k-1}(\eta+k(1-\eta))$, the determinant of a diagonal-plus-rank-one matrix with diagonal part $\eta I$. In the polynomial $\prod_i(1+zp_i)$, the varying first three factors have product derivative $180z^3/26^3$. The five remaining factors equal $(1+z/26)^5$. Thus $\dot e_1=\dot e_2=0$ and

$$
\dot e_k=f_k\frac{180}{26^k}\binom{5}{k-3}>0,\qquad 3\leq k\leq8.
$$

Trace one gives $L=2e_2$, and $\dot F(x)>0$ for every $x\geq0$. The resolvent integral for $-\log\sigma$ and $\operatorname{tr}\dot\Omega_\eta=0$ give $\operatorname{tr}(K\dot\Omega_\eta)=\int_0^\infty \dot F(x)/F(x)\,dx>0$. Full rank makes the integrand finite at zero and the two vanished leading derivatives give $O(x^{-3})$ decay. The replay checks all eight coefficient derivatives independently at $\eta=0,1/3,1/2,1$ by replacing one row of the matrix at a time and computing characteristic polynomials. At $\eta=0$ the reference has rank one and the full-rank modular argument ends.

For which full-rank references can a constant $c$ satisfy $\delta\langle K\rangle=c\,\delta L$ for **every** traceless Hermitian perturbation? This requires $-\log\sigma+2c\sigma$ to be scalar, since only scalars are orthogonal to all traceless matrices under the trace pairing. Equivalently the values of $-\log p$ lie on one line over the distinct eigenvalues $p$ of $\sigma$. Strict convexity allows at most two distinct eigenvalues. With eigenvalues $h>l>0$ the coefficient is $\log(h/l)/(2(h-l))$. With a single eigenvalue both derivatives vanish. This necessity concerns all perturbations at a reference. Proportionality on a restricted choice of directions can occur at other references.

For a flat signed seed and $0<\eta<1$, $h=(8-7\eta)/8$ on the seed direction and $l=\eta/8$ on its orthogonal complement. At half pinching the replay uses the all-positive seed and checks all eight independent eigenvectors, finding $h=9/16$, $l=1/16$ and $c=\log9$. This proportionality holds at that reference and changes with pinching.

Jacobson's horizon argument independently specifies stress-energy flux across a local causal horizon, the accelerated observer's Unruh temperature, and an entropy-area relation. His entanglement-equilibrium argument also imposes a local vacuum and geometric fixed-volume condition. Identifying those physical quantities for the §39.13 operator would require additional input beyond this finite-state variation. [Jacobson, *Thermodynamics of Spacetime*](https://arxiv.org/abs/gr-qc/9504004) · [Jacobson, *Entanglement Equilibrium and the Einstein Equation*](https://arxiv.org/abs/1505.04753) · [Experimental question, #935](https://github.com/the-omega-institute/trureturing-experiments/issues/935)

## A signed radial tidal estimate from three static clock arms

With two clock energies and energy-resolved path fringes, a second difference of the **signed** fringe phases tests the lapse across three static radial arms. The inputs are their proper-distance spacing $h$, the clock transition angular frequency $\omega=(E_1-E_0)/\hbar$, and their common coordinate hold duration $T$ (equivalently an independently timed central hold $\Delta\tau_0=N_0T$). The replay supplies a metric and synthesizes ideal port probabilities. [Path-fringe normalization, #949](https://github.com/the-omega-institute/trureturing-experiments/pull/949)

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-radial-clock-fringes.py
~~~

In $ds^2=-N(\ell)^2 c^2dt^2+d\ell^2+\cdots$, put the three arms at $\ell_0-h,\ell_0,\ell_0+h$ with positive lapse. A static arm accumulates proper time $N_iT$. On each **outward** pair $(i,j)=(+,0),(0,-)$ read the normalized complex path coherence separately for each occupied energy $e$ from four calibrated analyzer settings. A level-independent external phase contributes the same factor to $G^{(1)}_{ij}$ and $G^{(0)}_{ij}$. Their ratio is $Q_{ij}=\exp[-i\omega T(N_i-N_j)]$ for the ideal hold. Its adjacent-bond ratio $Q_{+,0}/Q_{0,-}$ has unwrapped phase $\phi=-\omega T(N_+-2N_0+N_-)$. Measuring only the contrast after tracing out the clock loses this signed phase. The replay explicitly builds conditional port probabilities and reads their complex coherences before taking the ratios.

The finite estimate is $-\phi/(\omega\Delta\tau_0 h^2)$. It approaches $N''/N_0$ in inverse length squared, with error bounded by $h^2\max|N^{(4)}|/(12N_0)$ for a smooth lapse on the marked interval. With $R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots$, this is the orthonormal radial component $R_{\hat0\hat\ell\hat0\hat\ell}$. The relative radial acceleration per unit separation is $-c^2 R_{\hat0\hat\ell\hat0\hat\ell}$. Independent proper-distance calibration matters. For unequal spacings $h_+,h_-$, divide the two unwrapped bond phase changes by their respective spacings before differencing, then multiply by $2/(h_++h_-)$. An apparent second difference of a linear lapse can otherwise arise from the spacing mismatch.

**Schwarzschild and Rindler controls.** Take $N=\sqrt{1-r_s/r}$, $dr/d\ell=N$. Then $dN/d\ell=r_s/(2r^2)$ and $N''/N=-r_s/r^3$. At $r=4r_s$ the target is $-1/64$ in units of $r_s^{-2}$. The code inverts proper radial distance numerically and compares its phase-derived estimates to the centered differences of the supplied lapse at $\omega T=50$. For $h/r_s=1/2,1/4,1/8,1/16$ they are $-0.015781384924,-0.015663860773,-0.015634700559,-0.015627424227$. An affine Rindler lapse with the same central value and gradient gives zero to floating-point accuracy.

**Hold-time and phase controls.** An energy-dependent phase from fixed splitting, trapping or recombination segments can have its own second difference. Comparing two otherwise identical runs with different hold durations cancels that fixed offset. A shift that accumulates during the hold survives. In the replay a level-dependent shift at the upper site adds $0.001$ to the dimensionless phase slope. Physical interpretation requires independent calibration of level shifts, energy-dependent trajectories and hold durations, along with a stable phase reference and calibrated detection in each energy class. A measured principal phase has a $2\pi$ ambiguity. The long-hold example gives $1.10071$ radians as a principal value and $13.66708$ radians after continuity-based unwrapping. The latter uses a bound below $\pi$ on each sampled phase increment.

Roura proposed energy-resolved comparisons across initialization times in clock interferometry. Covey, Pikovski and Borregaard proposed a distributed clock at three locations to probe proper-time beat notes. Zheng and collaborators obtained differential clock frequencies with five static ensembles. The specific inputs for this test would be energy-tagged, phase-referenced fringe data from both bonds and an independent record of the site geometry and central clock. [Roura](https://doi.org/10.1103/PhysRevX.10.021014) · [Covey, Pikovski and Borregaard](https://doi.org/10.1103/q188-b1cr) · [Zheng et al.](https://doi.org/10.1038/s41467-023-40629-8) · [Experimental question, #951](https://github.com/the-omega-institute/trureturing-experiments/issues/951)

## Which pinching paths have a fixed Gibbs Hamiltonian?

Fix one nonzero integer seed $m$, with normalized pure state $P=mm^\top/\sum_i m_i^2$, basis probabilities $p_i=P_{ii}$ and $D=\operatorname{diag}(p)$. Restrict to the $r$ occupied basis states. Every point $\Omega_\eta=(1-\eta)P+\eta D$ with $0<\eta\leq1$ is a Gibbs state of one temperature-independent Hamiltonian **exactly when all occupied probabilities are equal**. Run the matrix and observable checks from the repository root.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-signed-cut.py
~~~

Two functions of the same Hermitian Hamiltonian commute. Direct multiplication gives $[\Omega_\eta,\Omega_\mu]=(\mu-\eta)[P,D]$ and $[P,D]_{ij}=P_{ij}(p_j-p_i)$. Every occupied pair has $P_{ij}\ne0$. Two distinct rates therefore exclude a common Gibbs Hamiltonian whenever any occupied probabilities differ.

Conversely, on flat support $D=I_r/r$. Choose the unit-gap Hamiltonian $H=-P$, with zero energy on the orthogonal complement. For $r>1$ the seed-direction eigenvalue of $\Omega_\eta$ is $1-\eta+\eta/r$ and all $r-1$ orthogonal eigenvalues are $\eta/r$. Their ratio fixes the dimensionless inverse temperature
$\beta(\eta)=\log[(r-(r-1)\eta)/\eta]$. The replay reconstructs the full matrix from $e^{-\beta H}=I_r+(e^\beta-1)P$. At $\eta=1$ it gives $\beta=0$ (infinite temperature). The pure endpoint $\eta=0$ is obtained as $\beta\to+\infty$ for $r>1$. For $r=1$ the only state is constant at every temperature. The support restriction matters because a finite-temperature Gibbs state of a finite Hamiltonian has full rank on its state space.

**Two-copy test.** Take independent preparations at rates $\eta$ and $\mu$ for the same real seed. Choose an occupied pair $i,j$, set $X=|i\rangle\langle j|+|j\rangle\langle i|$ and $Z=|j\rangle\langle j|-|i\rangle\langle i|$, and assign zero to outcomes outside this pair. Measure $X,Z$ on one set of pairs and $Z,X$ on another. Their product-mean difference is the expectation of the Hermitian observable $X\otimes Z-Z\otimes X$. It equals $2(\mu-\eta)P_{ij}(p_j-p_i)$ for this common-seed path. All other summands of the matrix commutator entry cancel because all off-diagonals share the same damping factor. For the seed $(1,2,0,\ldots,0)$ and $(\eta,\mu)=(1/4,3/4)$ the predicted expectation is $6/25$. The replay compares the product expectations to direct commutator multiplication on every pair for five seeds, including sparse, sign-changing and flat controls.

**A time evolution with the same states.** Given a dephasing rate $\gamma>0$ and computational-basis pinching map $\Delta$, the generator $\mathcal L=\gamma(\Delta-\mathrm{id})$ gives the channel $\Phi_t=e^{-\gamma t}\mathrm{id}+(1-e^{-\gamma t})\Delta$. Since $\Delta^2=\Delta$, coherence retention factors multiply under composition. Acting on $P$ yields the stated path with $\eta(t)=1-e^{-\gamma t}$, reaching complete pinching as $t\to\infty$. The replay composes two rational pinching fractions $1/4$ and $2/3$ using a uniform average over eight diagonal Walsh phase operations. The resulting state equals $\Omega_{3/4}$. Every diagonal observable, including any specified fixed diagonal energy, has constant expectation. The Gibbs construction uses $H=-P$, which is generally a different energy observable. The chosen generator and rate supply a time law. Identifying a reservoir, an energy observable or a physical temperature requires independent physical input. [Lindblad, *On the generators of quantum dynamical semigroups*](https://doi.org/10.1007/BF01608499) · [Experiment #945](https://github.com/the-omega-institute/trureturing-experiments/issues/945)

## Reciprocal two-clock coupling with the same single-clock fringe

Two nearby clocks with fixed separation $r$, definite internal gaps $\Delta E_A,\Delta E_B$, and negligible motion have a reciprocal interaction in the weak-field model of Castro-Ruiz, Giacomini and Brukner. Their effective term is $-G H_A H_B/(c^4r)$. Taking $H_i=\Delta E_i(I-Z_i)/2$ and removing the global and local phases leaves $U=\exp(-iJt\,ZZ/4)$ with $J=-G\Delta E_A\Delta E_B/(\hbar c^4r)$. For illustrative gaps $h\times430$ THz on both clocks and $r=1$ cm, $|J|\simeq6.36\times10^{-46}$ rad/s. The gaps and distance fix this predicted angular rate. An actual coherent interaction could include other couplings with the same $ZZ$ term. [Castro-Ruiz, Giacomini and Brukner, *Entanglement of quantum clocks through gravity*](https://arxiv.org/abs/1507.01955)

Prepare $|++\rangle$ and choose local rotating frames for readout. Write $\chi=Jt/2$, $a=e^{-\gamma t}$. Each channel damps coherences across one bit by $a$. For §39.13 pinching in the four resolved product basis states, every off-diagonal element is damped by $a$, including at equal total energy. For independent equal-rate local dephasing a coherence across two bits is damped by $a^2$. Denote that two-bit retention by $b$. At $J=0$ both clocks individually give $\langle X\rangle=a$ under either model. The joint control gives $\langle XX\rangle=b$, distinguishing the noise laws before any coupling is inferred.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-two-clock-entanglement.py
~~~

With $XI=X\otimes I$ and similarly for the other products, the density matrix is $[II+bXX+a\cos\chi(XI+IX)+a\sin\chi(YZ+ZY)]/4$. Transposing the second qubit flips the sign of $ZY$. In the $XX=+1$ sector the eigenvalues are $(1+b\pm2a\cos\chi)/4$. In the $XX=-1$ sector they are $(1-b\pm2a\sin\chi)/4$. For both channels $b\geq a^2$, making the first pair nonnegative. The two-qubit positive-partial-transpose criterion therefore gives entanglement exactly when $2a|\sin\chi|>1-b$. Independent local dephasing gives $|\sin\chi|>\sinh(\gamma t)$, as in the decohering two-path mass calculation of Rijavec and colleagues. [Rijavec et al.](https://arxiv.org/abs/2012.06230) · [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

**Rate threshold.** Both channels belong to the model of independent Poisson $ZI,IZ,ZZ$ flips with respective rates $x,x,y\geq0$. One-bit coherences have rate $\gamma=2(x+y)$ and two-bit coherences have rate $\kappa=4x$, so $b=e^{-\kappa t}$ and $0\leq\kappa\leq2\gamma$. The exact test becomes $2|\sin(Jt/2)|>2e^{(\gamma-\kappa/2)t}\sinh(\kappa t/2)$. The left side is bounded above by $|J|t$ and the right side below by $\kappa t$. Their right derivatives at zero are $|J|$ and $\kappa$. Hence entanglement appears for some positive time exactly when $|J|>\kappa$, including arbitrarily early positive times in that case. Equality gives no entanglement. The thresholds are $\gamma$ for four-basis-state pinching and $2\gamma$ for the independent model. At an individual observation time the strict sine inequality still applies.

**Three local settings.** From the four sign outcomes at each of $XX$, $YZ$ and $ZY$ estimate their product means. For either fixed $s=\pm1$, $W_s=1-\langle XX\rangle-s(\langle YZ\rangle+\langle ZY\rangle)$ is nonnegative on separable states. The correlation sum on a product state is a dot product of two Bloch vectors after an orthogonal signed permutation, hence is at most one. Convexity extends the bound to mixtures. Here $\langle YZ\rangle=\langle ZY\rangle=a\sin\chi$. Choosing $s$ from the calibrated sign of $\sin\chi$ gives the exact entanglement test for this family. At $a=4/5$ and $e^{i\chi}=(143+24i)/145$, the two models give $W_{+}=-47/725$ and $+69/725$, respectively. The replay computes the Born probabilities with exact rational arithmetic and checks all four eigenvalues via the first four power traces of the independently transposed matrix.

A negative witness establishes two-clock entanglement given trusted preparation and measurement settings. Attributing it to gravity additionally requires an independent bound on other interactions and on correlated noise. A null result at one duration also admits excessive dephasing, a phase node or limited precision. Kafri, Taylor and Milburn derive a coupling-versus-noise benchmark for mechanical resonators under classical feedback. The two-clock thresholds above use the specified Markov channels and calibrated spin observables. [Classical-channel benchmark](https://arxiv.org/abs/1401.0946) · [Experimental question, #957](https://github.com/the-omega-institute/trureturing-experiments/issues/957)

### What can a single classical message simulate?

Allow the two clock laboratories to share randomness and compare channels at one specified time. Put $f=a e^{-i\chi}$ and $p=\sqrt b$. In the symmetric Poisson model above, $a\le p$. An input matrix unit $|i\rangle\langle j|$ keeps its coefficient on the diagonal, gains the factor $b$ across two flipped bits, and gains $\operatorname{Re} f+i z_Az_B\operatorname{Im} f$ across one flipped bit, where $z_A,z_B$ are the signs of the row $i$. Thus agreement on all 16 units includes inputs entangled with arbitrary reference systems.

**Random direction.** A local-operations-and-classical-communication (LOCC) protocol realizes this entire channel exactly when $2|\operatorname{Im} f|\le 1-b$. Above this boundary the $|++\rangle$ witness already detects entanglement. For sufficiency, choose the sender by a fair coin. The sender measures $M_m=(\cos u\,I+m\sin u\,Z)/\sqrt2$ and sends $m=\pm1$. The receiver applies $V_m=\cos u\,I-im\sin u\,Z$, with $\cos(2u)=p$. The two effects sum to $I$. On a single flip the coefficient is $p$ when the sender's bit flips and $p-i z_Az_B(1-b)$ when the receiver's bit flips. Each direction gives $b$ on a double flip. Averaging directions, reversing the feedback sign, and optionally applying local $Z$ on both clocks gives four choices $(\operatorname{Re} f,\operatorname{Im} f)=(\pm p,\pm(1-b)/2)$. Shared randomness fills that rectangle, including its edges and the collapsed cases $b=0,1$. This reproduces the random-direction result for a special case of the symmetric Schur channels of Theorems 2 and 5 of the unrefereed Evidence Press manuscript. The replay sums the diagonal Kraus operators on every matrix unit and checks completeness in every branch. [Manuscript and archived checks](https://doi.org/10.5281/zenodo.24763416) · [Feng and Vedral, Appendix G](https://arxiv.org/abs/2611.12229)

**Fixed direction.** If only Alice can send to Bob, the best error in half the diamond norm for the symmetric model is $|\operatorname{Im} f|/2$. For a lower bound, prepare Alice in $|+\rangle$ and let Bob choose $|0\rangle$ or $|1\rangle$. The two target marginals on Alice have trace distance $|\operatorname{Im} f|$. A fixed-direction simulator gives the same Alice marginal on both inputs, so its maximum error is at least half that distance. For an upper bound, use shared local Pauli operations $I,ZI,IZ,ZZ$ with probabilities $(1+2\operatorname{Re} f+b,\,1-b,\,1-b,\,1-2\operatorname{Re} f+b)/4$. They are nonnegative since $2|\operatorname{Re} f|\le2\sqrt b\le1+b$. The channel reproduces the real part of every matrix-unit multiplier. Its entire residual is $i(\operatorname{Im} f)[ZZ,\,\cdot\,]/2$. Left and right multiplication by $ZZ\otimes I_{\rm ref}$ each preserve the trace norm, giving the matching upper bound even with an arbitrary reference. In this model shared randomness alone attains the optimum.

**Unequal independent dephasing.** Let $D_{r_A,r_B}$ denote independent local dephasing with one-clock coherence retentions $r_A,r_B$. The target is $D_{r_A,r_B}\circ\operatorname{Ad}_{U}$ with $U=e^{-i\chi ZZ/2}$. Suppose the candidate must be followed by a specified local dephasing $D_{s_A,s_B}$, where $0\le r_i\le s_i\le1$. Proposition 6 of the cited manuscript leaves the sharpness of its fixed-direction lower bound open. For $r_B\le s_A$, the exact optimal half-diamond error is
\[
                        d_{A\to B}=r_A|\sin\chi|/2 .
\]
This includes every pair of total retentions when $s_A=s_B=1$. The lower bound uses the same two input preparations, now with target marginal distance $r_A|\sin\chi|$.

To attain the bound, first split Alice's pre-stage dephasing into $t_A\,{\rm id}+(1-t_A)\Delta_A$ with $t_i=r_i/s_i$ (choose $t_i=0$ at a zero denominator). In the $\Delta_A$ branch Alice measures $Z$, sends the eigenvalue $z$, and Bob applies $e^{-i\chi z Z/2}$. In the identity branch use a shared random choice between $I$ and $ZZ$ with weights $\cos^2(\chi/2)$ and $\sin^2(\chi/2)$. Apply Bob's local dephasing with retention $t_B$ in both branches, then the prescribed final stage. The residual on all inputs is $-i\,t_A\sin\chi\,D_{s_A,r_B}([ZZ,\,\cdot\,])/2$. The commutator has support only on single flips. For $0<s_A$ and $r_B\le s_A$, $D_{s_A,r_B}$ acts there as $s_A D_{1,r_B/s_A}$. Contraction by this channel and the commutator bound give the stated distance. If $s_A=0$, Alice is completely dephased and the measurement branch is exact for any allowed Bob retention. For $r_B>s_A>0$ this construction still bounds the error by $t_A r_B|\sin\chi|/2$. The fixed-direction optimum in that remaining unequal-arm regime is unresolved here.

These are single-use channel comparisons with local controls and separately calibrated noise. A one-bit branch needs time for a signal to travel between laboratories before feedback. Attribution to a gravitational interaction requires independent physical evidence. [Fixed-direction question and replay, #971](https://github.com/the-omega-institute/trureturing-experiments/issues/971)

## A second beat in any frame split by share cannot lower the weight ratio

```bash
python3 experiments/quantum-geometry/replay/klein64-two-beat-certificate.py
```

This replay needs SymPy (checked with Python 3.13.18 and SymPy 1.14.0, about half a minute). Split $\mathbb R^8$ into two shares of four cells. A beat in an orthonormal frame adapted to the split replaces a state $\rho$ by $S^2$, where $S=c\rho+(1-c)\operatorname{diag}\rho$, the diagonal is taken in that frame, and $0<c<1$. Start from a pure state whose first share carries at least four times the weight of the second, and take the first beat in any such frame. The replay certifies that no frame in the second beat lowers the ratio of the two weights, that the ratio rises strictly when the initial ratio exceeds 4, and that at initial ratio 4 equality requires five equal amplitudes, four in the first share and one in the second.

The program builds the degree-six polynomial from the $8\times 8$ matrices, rewrites it in power sums of the squared amplitudes, verifies the reductions used in the proof, and then checks the exact rational Bernstein coefficients of eight polynomials in four variables on sixteen boxes. It also lists the faces on which a polynomial vanishes. One reduction is a paper argument: for fixed first and second power sums, the minimum over the first share is attained with at most two distinct nonzero cell weights. The docstring states it and the program uses only its conclusion. The exit status is 0 when all 38 checks pass. The statement and the paper argument are in Appendix J.5.16 of the book.

## Two beats: the flat history is extremal below a threshold, and the threshold is exact

```bash
python3 experiments/quantum-geometry/replay/klein64-two-beat-threshold-certificate.py
```

This replay needs SymPy and mpmath (checked with Python 3.13.18, SymPy 1.14.0 and mpmath 1.3.0, about 4 seconds). Split $\mathbb R^8$ into two shares of four cells. A beat in an orthonormal frame adapted to the split replaces a state $\rho$ by $S^2$, where $S=c\rho+(1-c)\operatorname{diag}\rho$, the diagonal is taken in that frame, and $0<c<1$. Start from a pure state whose first share carries $z_0\ge4$ times the weight of the second. The flat history takes, in every beat, the frames that minimise the weight ratio after that beat. The replay certifies that after two beats no pair of frames ends below the flat history when $z_0\le250$ or $c\ge c_\sharp\approx0.0969513663$, where $c_\sharp$ is the unique positive root of an integer polynomial of degree 13. For $0<c<c_\sharp$ it certifies the exact threshold: a degree-8 polynomial in $z_0$ has one positive zero $z_\sharp(c)>250$, and above it an explicit history ends below the flat one.

The program builds the traces after the first beat from the $8\times8$ matrices, rebuilds the polynomial in the central moments of the first-beat weights and compares it with the coefficients printed in the book. It then checks the exact rational certificates: the bracket $\tfrac{969513663}{10^{10}}<c_\sharp<\tfrac{969513664}{10^{10}}$, Bernstein coefficients for the signs of the nine $z$-coefficients, five Bernstein boxes for $z_0\in[4,250]$, and the feasibility of the explicit history. It runs two beats in exact rational arithmetic for the book's example, the five-point table and three counterexamples beyond the threshold. Here the matrices are stored as $D_vMD_v$ with $D_v=\operatorname{diag}(v)$, so irrational amplitudes need no approximation. A 50-digit run with explicit frames reproduces the four differences. The program also checks the identities of the book's section on the tie trajectory symbolically and replays some values that the book marks as numerical. The moment inequalities, the reduction to a quadratic in one variable, the existence of the minimising frames and the logic that assembles the certificates are paper arguments. The docstring lists them, and the program uses only their conclusions. The exit status is 0 when all 56 checks pass. The statements and the paper arguments are in Appendix J.5.21 of the book (Theorems E and E′).

## Small retention: the constants of the potential argument for the pure-state threshold 1/5

```bash
python3 experiments/quantum-geometry/replay/klein64-small-retention-constants.py
```

This replay needs SymPy (checked with Python 3.13.18 and SymPy 1.14.0, about 2 seconds). With the same beats, a pure state whose second share carries less than $\tfrac15$ of the weight makes the first share win for every sequence of frames when $0<c\le\tfrac1{10}$. While neither share has won, the excess of the weight ratio over 4 grows by at least a factor 1.9135 per beat. The proof is a potential argument with explicit constants. The replay checks the algebra and the arithmetic that the argument relies on.

The first part verifies, as exact polynomial identities in general symbolic matrices, the one-beat formulas, the decompositions along the principal direction of the second share, the expansion of the quantity $Q(\mathsf S^2)$ that drives the next beat (Lemma 3), the derivative bound of the reference map and the exact difference that the one-beat lemma starts from. In these the frame is rotated to put the principal directions on coordinate cells, which loses no generality because every quantity is invariant under block-orthogonal changes of frame. The second part works with exact fractions and the displayed values hard-coded. It recomputes every constant of the book's table from its formula, with square roots bounded on the safe side, and checks that each displayed value lies on that side. It checks that every condition at $c_0=\tfrac1{10}$ is at least its displayed lower bound, together with the numbers in the theorem. It evaluates all conditions at the 20 points $c=k/200$ as side evidence for checking only at $c_0$, and replays the range remark at $c_0=\tfrac{51}{500}$ and $\tfrac{103}{1000}$. The inequality steps of the lemmas, the monotonicity argument in $c$, the induction and the corollary are paper arguments; the docstring lists them. The exit status is 0 when all 83 checks pass. The statement and the paper arguments are in Appendix J.5.22 of the book.

## One cell in the second share: the interval certificate for the pure-state threshold up to retention 7/20

```bash
cc -O2 -frounding-math -ffp-contract=off -o /tmp/klein64-one-cell-threshold-certificate experiments/quantum-geometry/replay/klein64-one-cell-threshold-certificate.c -lm
/tmp/klein64-one-cell-threshold-certificate
```

This replay is a single C file that needs only a C99 compiler and the C math library. It was checked with GCC 13.3.0 on x86-64 and took about 30 seconds on one core. The build flags are part of the proof. `-frounding-math` makes the compiler respect the rounding mode set at run time, and `-ffp-contract=off` stops it from fusing multiplications and additions. Do not add `-ffast-math`. The program needs IEEE 754 double precision with directed rounding and double expressions evaluated in double precision, as on x86-64 (SSE2) or AArch64. It checks the rounding mode at start and stops with exit status 1 if that mode is not in effect.

Background. Split $\mathbb R^8$ into two shares of four cells. A beat in an orthonormal frame adapted to the split replaces a state $\rho$ by $S^2$. Here $S=c\rho+(1-c)\operatorname{diag}\rho$, the diagonal is taken in that frame, and $0<c<1$. In the restricted model of the page, the initial pure state has its second-share part along one fixed vector $f_5$, and every frame of the second share contains $f_5$. The adversary then chooses only the frame of the first share. The theorem states the following for $0<c\le\tfrac7{20}$ in this model. A pure state with less than $\tfrac15$ of its weight in the second share makes the first share win, that is, the weight of the second share tends to zero. This holds for every sequence of frames.

The proof is a potential argument. Suppose the first share does not win. Then the weight ratio stays below an explicit bound $4+L_Q(c)$. A potential $\mathcal V=L+bQ-kc^2\breve x\tilde y^2$ is positive at the start and is multiplied by at least $g>1$ in each beat, but it is bounded inside the window. This is a contradiction. The one-beat step reduces to a family of scalar inequalities in six real variables, split into three regions.

What the program checks. It checks the scalar inequalities listed in Section 7 of Appendix J.5.23 for the five segments of $c$, the three regions and the three sets of constants $b,k,g,\ell$ in the page's table. These constants are written in the program. For each segment, the program computes the initial boxes from the formulas of the page with outward rounding. It then bisects until every box either satisfies all requirements or is discarded. A box is discarded only when interval arithmetic shows that one of the window constraints (W1) to (W4), or the definition of the region, fails on the whole box. For each segment and region, it prints the number of boxes, the passed and discarded leaves, the maximum depth and the number of failures.

The arithmetic runs entirely in the rounding mode toward $+\infty$. Lower ends are computed as $-((-a)\circ b)$. Square roots are moved one floating-point number outward from the hardware result and then checked by squaring with directed rounding, so they do not depend on the accuracy of the library. Products that give NaN, and quotients by intervals containing zero, give $(-\infty,\infty)$. A NaN lower end fails the box. With `--point SEG REGION`, the program reads points from standard input and prints the intervals of the required quantities. The Python replay below uses this mode to compare the C formulas with an independent 40-digit evaluation of the page's formulas.

What is not checked by the program. The program proves only that these scalar inequalities hold on the listed regions. The theorem also depends on paper arguments of the page. These are Facts 1 to 4, Lemmas 1 to 6 and the proof in Section 8. They show that the scalar bound $E_-$ bounds the true one-beat change of the potential, that (W1) to (W4) hold inside the window, that the three regions cover all points, and that the induction closes. The side conditions (A1) to (A3) are checked by the Python replay below. The C program also checks, at start, the parts of (A1) on which the initial boxes rely.

Exit status. The status is 0 when all 15 runs pass, 1 when a box fails or a check at start fails, and 2 on a usage error. The program stops after the first failing run. The statement and the paper arguments are in Appendix J.5.23 of the book.

## One cell in the second share: identities, exact side conditions and a numerical side check

```bash
python3 experiments/quantum-geometry/replay/klein64-one-cell-threshold-identities.py
```

This replay needs SymPy and mpmath. It was checked with Python 3.13.18, SymPy 1.14.0 and mpmath 1.3.0 and took about 25 seconds. It covers the algebra and the exact numbers around the interval certificate of the previous section.

Part 1 checks, as exact polynomial identities, the following parts of the page:

- Lemmas 1, 2 and 3 of Appendix J.5.23, which decompose the next half-step along the direction $\mathbf e$ of the cross block and expand $Q(\mathsf S^2)$;
- the coordinate identities of the page's Section 3 and the one-beat formula (F1);
- the identities behind the four bullets of Fact 4, the inequalities for traceless symmetric $3\times3$ matrices;
- the algebra of Fact 3.

The frame is rotated so that $\mathbf e$ is a coordinate vector. This loses no generality, because every quantity is invariant under orthogonal changes of the first share. The other vectors and matrices are kept general.

Part 2 works with exact fractions and bounds square roots on the safe side by rationals. It checks the following:

- the side conditions (A1), (A2) and (A3) on each of the five segments, and every number the page prints for them (the margins of (A3) are truncated on the page);
- the numbers of Fact 3;
- the remark that $k$ must stay below about $34.9$ in the last segment, or about $35.5$ when $L_Q$ itself is used;
- the example table of initial-box upper ends.

Part 3 is a numerical side check and is not part of the proof. It takes states that satisfy (W1) to (W4) and the hypotheses of Lemma 4, with $c=0.1,0.2,0.3,0.33,0.35$. On these states it compares the scalar lower bound of Lemma 4 with one true beat of the $5\times5$ matrices in a random frame of the first share. It uses random sampling and constrained hill climbing, and recomputes the worst point of each $c$ from the matrices with 40 digits.

With `--compare-with PROGRAM`, Part 4 runs the compiled C program in point mode at 400 random points for each region and each group of constants. It checks that every interval contains the 40-digit value of the page's formula and is narrow.

What is not checked. The inequality steps of Lemmas 3 to 6, Fact 2, the parts of Fact 1 that concern the diagonal map, the monotonicity arguments in $c$, the region split and the proof of Section 8 are paper arguments. The docstring lists them. The scalar inequalities themselves are certified by the C program.

Exit status. The status is 0 when all 78 checks pass, or all 87 with `--compare-with`, and 1 otherwise. The statement and the paper arguments are in Appendix J.5.23 of the book.

## Full model up to retention 1/5: the interval certificate

```bash
cc -O2 -frounding-math -ffp-contract=off -o /tmp/klein64-retention-fifth-threshold-certificate experiments/quantum-geometry/replay/klein64-retention-fifth-threshold-certificate.c -lm
/tmp/klein64-retention-fifth-threshold-certificate
```

This replay is a single C file. It needs only a C99 compiler and the C math library. It was checked with GCC 13.3.0 on x86-64 and took about 1.5 seconds on one core.

The build flags are part of the proof:

- `-frounding-math` makes the compiler respect the rounding mode set at run time.
- `-ffp-contract=off` stops it from fusing multiplications and additions.
- Do not add `-ffast-math`.

The program needs IEEE 754 double precision with directed rounding, with double expressions evaluated in double precision, as on x86-64 (SSE2) or AArch64. It checks the rounding mode at start. If that mode is not in effect, it stops with exit status 1.

Background. Split $\mathbb R^8$ into two shares of four cells. A beat replaces a state $\rho$ by $S^2$, where $S=c\rho+(1-c)\operatorname{diag}\rho$ and $0<c<1$. The diagonal is taken in eight cells split by share, and the adversary chooses these cells again at every beat.

Appendix J.5.24 proves the following theorem for $0<c\le\tfrac15$. Take a pure state with $0<\gamma_2<\tfrac15$, where $\gamma_2$ is the weight of the second share. Then the first share wins: the weight of the second share tends to zero, for every sequence of cells.

The proof is a potential argument. Suppose the first share does not win. Then the weight ratio stays in a window below $4+L_Q(c)$. The potential is

$$\mathcal U=L+bQ+\tfrac12\breve s-kc^2\breve x\tilde y^2.$$

It is positive at the start and is multiplied by at least $g>1$ in each beat, but it is bounded inside the window. This is a contradiction. Lemma 8 of the page reduces the one-beat step to two families of inequalities:

- a box inequality in seven real variables, split into three regions;
- two scalar coefficients being positive.

The seventh variable is the offset $\nu_o\in[-\breve s_{\max},0]$ of the first-share component $\nu$ from $1+4\breve x^2$. This program certifies the box inequality. The replay in the next section certifies the scalar coefficients.

What the program checks. Section 7 of Appendix J.5.24 lists the requirements of each region. The program checks these requirements on three segments of $c$, namely $[0,\tfrac1{10}]$, $[\tfrac1{10},\tfrac3{20}]$ and $[\tfrac3{20},\tfrac15]$, and in all three regions. The constants $b,k,g,\ell,h_{12}$ are written in the program and are those of the page's table.

For each segment, the program computes the initial box from the formulas of the page, with outward rounding. It then bisects until every box either satisfies all requirements or is discarded. A box is discarded only when interval arithmetic shows that, on the whole box, the definition of the region or one of the window constraints (W1) to (W4) fails. (W4) uses $\nu_{\boldsymbol\beta}$, so $\nu_o$ is never used to discard a box. For each segment and region, the program prints:

- the number of boxes;
- the passed and discarded leaves;
- the maximum depth;
- the number of failures.

On the last segment, it takes $483017+6527+473=490017$ boxes with maximum depth $45$. These are the numbers the page reports for its second implementation.

Interval arithmetic. The arithmetic runs entirely in the rounding mode toward $+\infty$.

- Lower ends are computed as $-((-a)\circ b)$.
- Square roots are moved one floating-point number outward from the hardware result. They are then checked by squaring with directed rounding, so they do not depend on the accuracy of the library.
- Products that give NaN, and quotients by intervals containing zero, give $(-\infty,\infty)$. A NaN lower end fails the box.

Point mode. With `--point SEG REGION`, the program reads points from standard input and prints the intervals of the required quantities. The Python replay below uses this mode. It compares the C formulas with an independent 40-digit evaluation of the page's formulas.

What is not checked by the program. The program proves only that the box inequalities hold on the listed regions. The theorem also depends on:

- the paper arguments of the page: Facts 1 to 3, Lemmas 1 to 9 and the proof in Section 8;
- the scalar certificate;
- the side conditions (S1) to (S5).

The paper arguments show four things:

- the bound of Lemma 8 bounds the true one-beat change of the potential;
- (W1) to (W8) hold inside the window;
- the regions and the degenerate points cover all states;
- the induction closes.

The Python replay below checks the scalar certificate and the side conditions. The C program also checks, at start, the parts of (S1) on which the initial boxes rely.

Exit status. The status is:

- 0 when all 9 runs pass;
- 1 when a box fails or a check at start fails;
- 2 on a usage error.

The program stops after the first failing run. The statement and the paper arguments are in Appendix J.5.24 of the book.

## Full model up to retention 1/5: identities, the scalar certificate, side conditions and a numerical side check

```bash
python3 experiments/quantum-geometry/replay/klein64-retention-fifth-threshold-identities.py
python3 experiments/quantum-geometry/replay/klein64-retention-fifth-threshold-identities.py --compare-with /tmp/klein64-retention-fifth-threshold-certificate
```

This replay needs SymPy and mpmath. It was checked with Python 3.13.18, SymPy 1.14.0 and mpmath 1.3.0, and took about 35 seconds.

Part 1 checks the following as exact identities:

- the identities that Appendix J.5.24 marks as checked by symbolic computation:
  - the one-beat difference (D);
  - the expansions of $B'\mathbf u$ and $\boldsymbol\delta$ in Lemma 5;
  - $\lVert T_{\mathbf e'}-T_{\mathbf e_+}\rVert=4\sqrt2\sin\vartheta_{\mathbf p}$;
  - the decomposition of $n_j$ in Lemma 6;
- the other equalities used in Sections 4 to 7:
  - the two writings of the $Q$ part and the coefficient $\mathrm{BL}_-$;
  - the step of (S2) and the substitution in (W4);
  - the completed squares of Lemma 8;
  - the rescaling to the box variables.

The frames are rotated so that the principal directions are coordinate vectors. This loses no generality, because every quantity is invariant under orthogonal changes of each share.

Part 2 is the scalar certificate of Section 7. On each segment, it bounds the coefficients $\mathrm{BS}^{(i)}_\pm$ and $\mathrm{BN}^{(i)}$ from below with exact rational interval arithmetic over the whole segment, and checks that they are positive. Square roots are bounded outward by rationals. Part 2 also checks:

- the side checks of the same paragraph;
- every number of the page's table, in the rounding direction the page states;
- the numbers of Fact 2, Section 7 and Section 9 that come from the same formulas, including the remarks on $k=14$ and $k=16$ on $[\tfrac15,\tfrac{21}{100}]$;
- the page's claims that $k=30$, or the coefficient $\tfrac18$ of $\breve s$, makes a scalar bound negative.

Part 3 checks the side conditions (S1) to (S5) on each segment, and every number the page prints for them, in exact rational arithmetic.

Part 4 checks every entry of the page's example table of initial-box upper ends.

Part 5 is a numerical side check and is not part of the proof. It takes $8\times8$ states that satisfy (W1) to (W8) and the hypotheses of Lemma 8, with $c=0.05,0.1,0.15,0.2$. On these states it compares the page's one-beat lower bound with one true beat in a random frame, and checks $E_{\boldsymbol\beta}\ge0$. It uses random sampling and hill climbing, and recomputes the worst states with 40 digits.

With `--compare-with PROGRAM`, Part 6 runs the compiled C program in point mode at 300 random points for each segment and region. It checks that every interval contains the 40-digit value of the page's formula and is narrow. It then runs the program once in full and checks three things:

- the exit status;
- the initial box of the last segment, against the page's table;
- the box counts, against the numbers the page reports.

What is not checked. The following are paper arguments:

- Facts 1 to 3, which are quoted from earlier pages;
- the inequality steps of Lemmas 1 to 9;
- the monotonicity arguments in $c$;
- the region split and the degenerate points;
- the proof of Section 8.

The docstring lists them. The box inequalities themselves are certified by the C program.

The two programs are needed together. Each one leaves some constants or formulas unconstrained, and only together do they pin down the page's constants.

- The box certificate still passes with $k=30$, or with the coefficient $\tfrac18$ of $\breve s$. Only the scalar certificate of Part 2 fails then.
- With $k=6$, the scalar certificate and the side conditions still hold, and the box certificate fails. Python then reports only the page's printed numbers and the numerical side check of Part 5.
- Changing $h_{12}$ to $4$ or $32$ in the box formulas, or widening the lower end of $\nu_o$ to $-0.0871$ in the initial box, affects only the box certificate, and the box certificate fails.
- A wrong coefficient inside the C formulas can leave the box certificate passing. It is caught only by the point comparison of Part 6.

Exit status. The status is:

- 0 when all 97 checks pass, or all 109 with `--compare-with`;
- 1 otherwise.

The statement and the paper arguments are in Appendix J.5.24 of the book.

## A Klein64 beat can reveal correlations hidden from real local tomography

Run the replay from the repository root with Python 3.10 or newer. It uses the standard library.

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py
~~~

For a real state $\rho$, keep its computational-basis diagonal and multiply the off-diagonal entries by the retention $c\in[0,1]$. Write $S$ for this matrix. The beat in Appendix J.3 returns $S^2/\operatorname{Tr}(S^2)$.

For two rebits, use $(I_4+(X\otimes X\pm Y\otimes Y)/2)/4$ and read $Z\otimes Z$ after the beat. For three rebits, use $(I_8+Y\otimes Y\otimes (I_2\pm Z)/2)/8$ and read $I_2\otimes I_2\otimes Z$. Although $Y$ has imaginary entries, $Y\otimes Y$ is real. Each pair has identical input expectations for every product of real symmetric one-site observables. The listed output expectation has magnitude $c^2/(2+c^2)$ and opposite signs for the two states. At $c=0$ the full outputs coincide. At $c=1/2$ the expectation gap is $2/9$ in both examples.

The replay verifies exact positive projector decompositions, all 9 and 27 real Pauli product expectations, and the trace-normalized outputs at 47 rational retentions in each dimension. The formalization request also tracks the sharp three-rebit bound on the full set of states with the same real local-product statistics as $I_8/8$. [State-space question](https://github.com/the-omega-institute/trureturing-books/issues/8449) · [Klein64 beat model](https://github.com/the-omega-institute/trureturing-books/issues/7381) · [Formalization request](https://github.com/the-omega-institute/trureturing-requests/issues/1822)

### Single-site output disk with more rebits

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --output-disk
~~~

Extend the same matrix update to $k+1$ rebits and require every initial real local product expectation to agree with the maximally mixed state. For $m=2^k$ with $k\ge1$, the sharp radius of the real single-site Bloch disk is $c^2(m-2)/(4+c^2(m-2))$. The replay constructs a Wootters rank-two density matrix in one conditional block and the maximally mixed matrix in the other. It checks both signs, one rational rotation, and mixtures of each witness with the uniform state. The replay covers two through five rebits, includes a negative retention as an algebraic check, and recovers the three-rebit diameter $2/9$ at $c=1/2$. [Wootters, Eqs. (21)–(24)](https://doi.org/10.1007/s10701-010-9488-1) · [Formalization request #1825](https://github.com/the-omega-institute/trureturing-requests/issues/1825)

### A two-level control over two real three-level systems

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --three-level
~~~

Use the same beat on a real tensor product with local dimensions $3,3,2$. The dot and cross products give a Gram factor for a rank-four state on the first two sites. The replay checks purity $7/27$, flat input statistics on a basis of 108 symmetric product tests per witness, and 24 exact output vectors. The endpoint places this state in one control block and the maximally mixed state in the other. It gives readout radius $1/7$ at $c=1/2$ and $2/5$ at $c=1$. The general bound from purity at most $1/3$ gives $1/2$ at $c=1$. The sharp upper bound is argued in the formalization request. [Formalization request #1827](https://github.com/the-omega-institute/trureturing-requests/issues/1827)

### Real two-by-n purity and parity

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --rectangular-purity
~~~

At dimensions $2\times n$, match all real symmetric product statistics of the uniform state. The replay constructs a Gram factor from disjoint two-dimensional skew rotations, with one extra row for an odd-dimensional null direction. It checks exact trace-one purity $1/n-(n\bmod2)/(2n^2)$, the attained rank $n+(n\bmod2)$ by rational row elimination, and all basis product moments for $1\le n\le10$. For a further two-level control, it computes the full normalized-square matrix at four rational retentions and three mixtures and checks a rational rotation of each endpoint. [Formalization request #1828](https://github.com/the-omega-institute/trureturing-requests/issues/1828)

### Seven-state certificate for conditional preparation

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --seven-state-instrument
~~~

For two independently prepared copies of a real rebit, consider a single fixed accepted completely positive trace-nonincreasing operation $\Phi$. Require positive acceptance probability on each input and the normalized-square state as the conditional output. The two pure computational inputs force accepted outputs $a|0\rangle\langle0|$ and $b|1\rangle\langle1|$. For the three diagonal mixtures with populations $p=1/3,1/2,2/3$ and $q=1-p$, the replay checks the exact homogeneous linear system on $(a-b,x,y)$, where $x,y$ are the diagonal entries of $\Phi(|01\rangle\langle01|)+\Phi(|10\rangle\langle10|)$. Matching the conditional odds gives rows $(pq,q^2,-p^2)$ of rank three. The mixed outputs are positive, so their zero traces force all accepted Kraus columns at $01$ and $10$ to vanish.

The two inputs with equal populations and coherences $\pm1/4$ then give identical accepted outputs because their two-copy matrices agree on the $00,11$ support. The replay verifies the target square polynomial, giving opposite normalized coherences $\pm2c/(4+c^2)$ for every real $c\ne0$. The obstruction applies to every operation under these hypotheses. At $c=0$ the replay runs the fixed collision instrument on all seven inputs. It accepts with probability $p^2+q^2$ and returns the corresponding normalized squared populations. The claim concerns preparation of a conditional state, while two-copy expectation estimates give measurement statistics. [Formalization request #1859](https://github.com/the-omega-institute/trureturing-requests/issues/1859)

### Local response of a finite-copy preparation operation

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --finite-copy-local-response
~~~

At the pure computational anchor, the accepted operation returns the anchor and succeeds with probability $q>0$. The replay constructs real Kraus families for 120 parameter choices with one or four input copies and three acceptance probabilities. It computes each effect matrix and checks that it is bounded by the identity. It propagates the first-order coefficients of the diagonal path $\operatorname{diag}(1,t)/(1+t)$ and the coherent path proportional to $(|0\rangle+t|1\rangle)(\langle0|+t\langle1|)$ through the accepted operation. Both observed numerators vanish at the anchor, so the conditional slopes divide the corresponding output coefficients by $q$.

The sampled pairs of slopes obey $0\le\ell\le k/q$ and $|z|^2\le\min(k\ell,k/q)$, where $\ell$ is the wrong-label probability slope and $z$ is the off-diagonal slope. The checks include zero leakage, the cases of equality, and the one-copy case with zero remaining capacity. The analytic region for arbitrary $k$ and complex $z$ requires the Cauchy–Schwarz argument and the general Kraus construction. [Registered local response](https://github.com/the-omega-institute/trureturing-requests/issues/1859#issuecomment-7546227182)

### Real three-by-n purity modulo four

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --qutrit-by-n
~~~

Fix flat real symmetric product statistics at dimensions $3\times n$. In each group of four second-factor coordinates, multiplication by an imaginary quaternion gives a Gram factor. The residual block has dimension zero, one, two or three. The replay constructs integer factors for $1\le n\le12$ and checks exact purity $(9n-\delta)/(9n^2)$ with $\delta=0,6,8,6$ in residue order. It also checks the diagonal and skew-block identities, a rational product input across all summands, and the transported blocks and total Frobenius deficit after a rational orthonormal change of frame. The request gives the argument for the upper bound. [Formalization request #1831](https://github.com/the-omega-institute/trureturing-requests/issues/1831)

It also checks by exact row elimination that the attaining Gram matrices have rank $n+(0,2,2,1)_{n\bmod4}$. For $n=6$ and $10$, replacing a four-coordinate block and the two-coordinate residual with two three-coordinate blocks preserves flatness and rank and reduces the raw trace of the square by four. At $n=6$ both states have rank eight, and their raw traces of the square are 46 and 42. [Rank proof and Stiefel attribution](https://github.com/the-omega-institute/trureturing-books/issues/8449#issuecomment-7539473337)

### Real four-by-n purity and rank

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --four-by-n
~~~

Fix all real rank-one product statistics of $I_{4n}/(4n)$. For $1\le n\le12$, the replay forms integer Gram matrices from full and restricted quaternion blocks, verifies each polarized product moment through its diagonal and skew blocks, and checks the sum of the four three-coordinate squared traces. For $n=4q+r$, the attaining raw squared trace is $64q+4r^2$ and exact elimination returns rank $4\lceil n/4\rceil$. At $n=6$ the two rank-eight witnesses give raw traces 80 and 72. Their trace-one two-copy swap expectations differ by $1/72$ in a measurement model with a calibrated global swap. [Formalization request #1843](https://github.com/the-omega-institute/trureturing-requests/issues/1843)

### Restricted octonion witness for real five-by-five purity

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five
~~~

Restrict each input to the first five Cayley–Dickson basis vectors. The output of each basis product occupies the coordinate indexed by the bitwise XOR of its inputs, with a sign. For the raw Gram matrix $C$, exact elimination gives rank 8 and the row Gram diagonal is $(5,4,4,4,2,2,2,2)$. The trace of the square is 89, giving purity $89/625$ for the trace-one state $C/25$. The replay checks 225 product moments spanning the real symmetric tests on the two factors, all ten pairs of first-factor slices, and the same moments after a rational change of both local bases. Lean verifies this maximum for the model at every allowed rank. [Frozen purity theorem](https://github.com/the-omega-institute/trureturing/pull/42345) · [Formalization request #1853](https://github.com/the-omega-institute/trureturing-requests/issues/1853)

From one copy of this witness, two fixed local complex filters give a two-qubit singlet with joint success probability $4/25$. The sharp aggregate probability is $16/25$ over finite fixed local instruments, attained with two success outcomes per side and local corrections. [Proof and exact replay](flat-product-fixed-herald-singlet.md)

A complete separable instrument attains $2101/3275$ on the same input. Six product-vector averages and a positive diagonal give its exact failure completion. [Separable construction and limits](flat-product-separable-herald.md)

The finite two-register transport model realizes the $16/25$ herald with a common-past source and a causal setting schedule. For the chapter's rational CHSH settings, relative projective transport with Cayley norm below $1/3$ preserves strict violation. [Folded singlet herald and transport](folded-singlet-herald-transport.md)

For the same five-by-five witness, the replay checks all 625 entries of the partial transpose identity `C^Γ = 2I − C`. Consider the trace-one mixture $\rho_t=((1-t)I+tC)/25$ for $0\le t\le1$. Its partially transposed eigenvalues are $(1+t(1-\lambda))/25$, where $\lambda$ runs over the raw Gram spectrum. The largest raw eigenvalue is 5, so the partial transpose is positive semidefinite exactly for $t\le1/4$. The negativity, defined as the sum of the absolute values of the negative eigenvalues, is $(\max(4t-1,0)+3\max(3t-1,0))/25$. It reaches $9/25$ at the octonion endpoint. The real product readouts remain flat on the entire segment.

For the full real product-flat class, two additional eigenvalue-prefix bounds give the normalized negativity upper bound $(401+60\sqrt2)/1250$. The octonion endpoint attains $9/25$. [Proof and exact arithmetic replay](flat-gram-negativity.md)

At the PPT endpoint $t=1/4$, the state $\rho_{1/4}$ has an exact complex separable decomposition. After a local sign change, write $C-I$ in the tensor products of the coordinate skew matrices $J_p=e_a e_b^{\mathsf T}-e_b e_a^{\mathsf T}$ for planes $p=(a,b)$. Its 16 nonzero coefficients $s_{pq}$ are $\pm1$. With $P_p=e_a e_a^{\mathsf T}+e_b e_b^{\mathsf T}$ and $R_p^{\pm}=(P_p\pm iJ_p)/2$, the matrices $R_p^{\pm}$ are rank-one complex projectors. The equal mixture of $R_p^+\otimes R_q^{-s_{pq}}$ and $R_p^-\otimes R_q^{s_{pq}}$ has real part $(P_p\otimes P_q+s_{pq}J_p\otimes J_q)/4$ and zero imaginary part. Add these 16 mixtures with raw weight one each. The replay checks that the remainder in $(3I+C)/4$ is a nonnegative diagonal, so it consists of coordinate product projectors. Thus the complex separability threshold on this particular line is exactly $t=1/4$. Convexity gives separability below the threshold and the negative partial transpose certifies entanglement above it.

With all eight basis vectors on the second input, the companion $5\times8$ witness has rank 8 and purity $1/8$. Each cross block has squared Frobenius norm 8. This saturates the per-pair bound from the two isometric slices, giving raw $\operatorname{tr}(C^2)=40+2\cdot10\cdot8=200$.

### Five-by-five purity for signed-coordinate products

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-signed
~~~

Suppose every product of input basis vectors is a signed vector from one orthonormal output basis. Each used output label contributes its multiplicity as an eigenvalue of the row Gram matrix. There are at least eight used labels by the independent four-by-five rank bound, applied to a restriction of the first input. Two distinct rows share an even number of labels because the cross Gram is skew and pairs shared labels at transposed positions. The replay exhausts all ten multiplicity profiles with at least eight labels, multiplicities at most four, and raw squared trace above 81. None has row supports of size five with all pair intersections even. [Four-by-five rank bound](https://github.com/the-omega-institute/trureturing-requests/issues/1843)

If a label occurs five times, put it on the diagonal by permuting the columns. Skew symmetry then requires the other labels to occur at paired positions across the diagonal. For each label those pairs form a matching, so its multiplicity is two or four. With at least eight used labels, raw squared trace is at most 89, and equality forces spectrum $(5,4,4,4,2,2,2,2)$. The replay checks all 784 polarized mixed coefficients of the signed octonion table and all 3,136 five-by-five coordinate boxes. Of those boxes, 448 give 89 with a label occurring five times and 2,688 give 81 with maximum multiplicity four. It also constructs an exact Gram witness for each value. These bounds concern the signed-coordinate subclass of the five-by-five problem. [Registered subclass probe](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7544331441)

### Ranks of five-by-five octonion sign mixtures

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-sign-mixtures
~~~

Mix a restricted octonion Gram with its conjugate by independent local diagonal sign matrices, with equal weights. Every XOR label occurs because two five-element subsets of the eight labels intersect after any translation. In the mixture each label contributes one to the rank for each nonempty sign class among its cells. The replay enumerates 3,136 coordinate boxes with 256 sign choices per box, fixing the first sign in both lists. The 802,816 mixtures have ranks 8, 11, 13, 14, 15 and 16. The rank-11 witness uses the first five basis vectors on both factors and flips the second vector on each. Its raw Gram has trace 25 and squared trace 65, giving purity $13/125$. The replay checks its rank by exact elimination, verifies the signed mixture equality, and checks all 225 spanning real product moments.

A structural argument excludes rank nine in this family. If a label splits, two cells of that label have opposite local sign products. Those cells lie on one diagonal of a rectangle and the other diagonal carries a distinct XOR label. The products of the two cell signs on the two diagonals agree because each uses the same two row signs and two column signs once. The second label therefore splits as well. [Registered sign-mixture probe](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7547389713)

For the box using the first five octonion coordinates on both factors, let $C_0$ be the raw Gram. Let $C_1$ conjugate $C_0$ by a right-factor rotation with diagonal $(-1,-1,-1,-1,1)$. Both endpoint Grams have trace $25$ and flat real product readings, so $C(t)=(1-t)C_0+tC_1$ has the same readings for $0\le t\le1$. The eight XOR blocks each have two possible nonzero eigenvalues. If a block has $n$ cells with $m$ negative signs, its two roots have sum $n$ and product $4m(n-m)t(1-t)$.

For small positive $t$, the eight larger roots precede all smaller roots. The raw purity deficit is $\varepsilon=64t(1-t)$ and the mass after the eighth ordered eigenvalue is $8t+(5-\sqrt{25-64t(1-t)})/2$. The tail-to-deficit ratio tends to $7/40$ from above, or $35/8$ after trace-one normalization of the Gram. The replay verifies three exact rational spectra, each with rank $13$. It also enumerates all $256$ independent diagonal sign choices on this fixed box. For every nonconstant mixture it computes the limiting ratio from the XOR blocks. The largest is $7/40$. The unrestricted stability coefficient remains open.

#### Sharp directional tail bound at the octonion Gram

Fix the trace-$25$ maximizing octonion Gram $C_0$ and let $P$ project onto its kernel. For any other feasible raw Gram $C$, form the chord $C(t)=(1-t)C_0+tC$. The positive spectrum of $C_0$ is separated from zero, so the right derivative of the tail at $t=0$ is $\operatorname{tr}(PC)$. The purity deficit has derivative $d(C)=2(89-\operatorname{tr}(C_0C))$. This is positive because it equals $89-\operatorname{tr}(C^2)+\|C-C_0\|_{\mathrm F}^2$.

Let $k=7/40$. For two cells with the same XOR label $g$, let $h$ be the common label of the opposite rectangle diagonal. Put $n_g$ and $n_h$ for their support sizes. The signed edge difference is $\sigma_a e_a-\sigma_b e_b$, where $\sigma_a$ and $\sigma_b$ are the signs of the corresponding column entries of the octonion factor. Form $S$ by summing the outer products of these differences with weights $2k-(1/n_g+1/n_h)/2$. The replay checks all 32 nonnegative weights. Each difference is orthogonal to the range of $C_0$.

In $Y=P+2kC_0+S$, the entries on opposite diagonals of every input rectangle agree. Thus the block-flat constraints give $\operatorname{tr}(YC)=\operatorname{tr}Y=178k$ for every feasible $C$. Since $S$ and $C$ are positive semidefinite, $k\,d(C)-\operatorname{tr}(PC)=\operatorname{tr}(SC)\ge0$. The right-factor sign rotation above attains equality with derivative pair $(56/5,64)$. The sharp limiting tail-to-deficit ratio along fixed chords is therefore $7/40$. The next bound controls all paths in a neighborhood of the local orbit. [Directional proof record](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7568457787)

#### Uniform tail bound near the octonion orbit

Let $C$ be a feasible real product-flat Gram in the model above. Let $\mathcal O$ be the local $SO(5)\times SO(5)$ orbit of $C_0$. Write $\delta=\operatorname{dist}_{\mathrm F}(C,\mathcal O)$, $\epsilon=89-\operatorname{tr}(C^2)$, and $T$ for the sum of the 17 smallest raw eigenvalues. When $\delta\le 1/4$ and $\epsilon\le 1/4$, the replay certifies the finite calculations for

$$
T\le \frac7{40}\epsilon+\frac{343}{13200}\epsilon^2.
$$

For $\epsilon\le 1/140$ at the same orbit distance, the quadratic coefficient improves to $343/16000$. For the trace-one state $C/25$, the sharp linear coefficient is $35/8$. The rank-13 sign chord approaches the sharp coefficient and has positive raw quadratic term $157/64000$. Thus a uniform remainder of order $o(\epsilon^2)$ is impossible.

Choose a closest point on $\mathcal O$ and conjugate it to $C_0$. The difference $D=C-C_0$ is orthogonal to the orbit tangent $U$ and lies in the flat difference space $L$ spanned by the signed rectangles. Put $Q=P+S$ and $k=7/40$. The dual identity gives $\operatorname{tr}(QC)=k(\epsilon+\delta^2)$ and $P\preceq Q\preceq(3/2)P$. The replay decomposes the forms into eight XOR grades using the local product signs that fix $C_0$ and $Q$. The subspace $D\in L$ with $PDP=0$ has dimension 22. In this subspace the quadratic form $h(D)=\operatorname{tr}(QD C_0^+D)-k\|D\|_{\mathrm F}^2$ has radical $U$ of dimension 14 and equals $(21/160)\|D\|_{\mathrm F}^2$ on its orthogonal complement. Here $C_0^+$ is the inverse of $C_0$ on its range and zero on its kernel. The replay also verifies $h(D)+a\|PDP\|_{\mathrm F}^2\ge b\|D\|_{\mathrm F}^2$ on $L\cap U^\perp$ for $(a,b)=(1,3/40)$ and $(7/10,1/1000)$ by rational congruence elimination.

Use the range and kernel blocks of $C_0$ to write $C$ with diagonal blocks $A,N$ and off-diagonal block $B$. Here $A$ is positive definite, $N=PDP$, and the block column $Z=(-A^{-1}B,I)^{\mathsf T}$ satisfies $Z^{\mathsf T}CZ=H=N-B^{\mathsf T}A^{-1}B\succeq0$. Testing the projection onto its range in the variational formula for $T$ gives $T\le\operatorname{tr}((Z^{\mathsf T}Z)^{-1}H)\le\operatorname{tr}H$. Also $A^{-1}\succeq(1+\delta/2)^{-1}(C_0|_{\operatorname{ran}C_0})^{-1}$ because the least positive eigenvalue of $C_0$ is 2.

Set $\Delta=T-k\epsilon$ and $x=\delta^2$. Combining the trace bound, the dual identity, and either certified pair $(a,b)$ gives

$$
(1+\delta/2)\Delta\le ak^2\epsilon^2-[b-k\delta/2-ak^2(2\epsilon+x)]x.
$$

The projector $P$ also gives $\Delta\le kx$. With the first pair, the bracket is at least $919/25600>k^2$. If $\Delta>0$, this forces $\delta<\epsilon$ and yields $\Delta\le\min\{kx,k^2\epsilon^2-x/32\}$. Its maximum is $(343/13200)\epsilon^2$. When $\epsilon\le1/140$, substituting $\delta<\epsilon$ makes the bracket for the second pair strictly positive, giving the smaller coefficient. The estimate applies to every feasible Gram at the stated distance. Extending it by compactness to all near-maximizers requires identifying the full maximizing set with $\mathcal O$.

For paths approaching the local orbit, the sharp asymptotic quadratic coefficient is $157/64000$. Write $d(D)=-2\operatorname{tr}(C_0D)$ and $h(D)=\operatorname{tr}((P+S)DC_0^+D)-k\lVert D\rVert_{\mathrm F}^2$ for $D=C-C_0$. The same replay verifies $h(V)+(157/64000)d(V)^2\ge0$ on the 23-dimensional space $SPVP=0$ inside the real product-flat difference space. It computes each XOR-graded kernel and checks the restricted form by exact elimination. The existing local bound forces $\delta<\epsilon$ whenever $\Delta=T-k\epsilon>0$. Thus $D/\epsilon$ stays bounded and any limiting direction $V$ satisfies $d(V)=1$ and $SPVP=0$. The latter follows from $PDP\succeq0$ and $0\le\operatorname{tr}(SPDP)\le k\delta^2-\Delta$. The Schur-complement bound gives $\Delta\le-h(D)+O(\delta^3)$, so $\limsup\Delta/\epsilon^2\le157/64000$. The rank-13 sign chord attains this coefficient in the limit. Extending the statement to every near-maximizing sequence requires the separate classification of the purity maximizers.


### Spectral stability near the five-by-five maximum

```sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-spectral-stability
```

Let $C_*$ be the raw rank-eight octonion Gram at the maximum and take $C_s=(1-s)C_*+sI_{25}$. The replay checks six rational values, including both endpoints, and all 225 spanning real product moments at each value. For $s>0$ the rank is 25, even as the purity approaches $89/625$. In raw units the trace-of-square deficit is $64s(2-s)$, the leading-eigenvalue loss is $4s$, the spectral mass after the eighth entry is $17s$, and the $\ell^1$ displacement is $34s$. Their ratios show that the linear order of the corresponding near-maximal bounds is optimal. The global stability estimates follow from the spectral argument in the linked derivation. [Proof and constants](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7560625162)

### A transverse tilt of the five-by-five maximizer

```sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-orbit-tilt
```

Tilt the first octonion input vector to $ce_0+se_5$ with $c^2+s^2=1$. The replay verifies six rational tilts, including the unperturbed maximizer and both signs. The exact raw purity deficit is $8s^2$. The difference between two specified Gram entries equals $-s$ on the tilted family and vanishes on all twenty generators of the local rotation orbit tangent. The linked proof uses this transverse displacement to establish the sharp square-root order of matrix distance. [Distance proof](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7562270415)

Write $u=s^2$. The output covariance has singleton eigenvalues $4$ and $2$. Its remaining eigenvalues occur in three pairs. One pair is $(7\pm\sqrt{9-8u})/2$. Each of the other two is $3\pm\sqrt{1-u}$. The replay checks the three quadratic factors with exact rational arithmetic. The raw Gram has these eight positive eigenvalues and seventeen zeros. As $u$ decreases to zero, the leading eigenvalue loss divided by the raw purity deficit tends to $1/12$. The ordered spectrum's $\ell^1$ distance from the maximizing spectrum divided by the same deficit tends to $5/12$.

### A four-dimensional restriction of five-by-five norm composition

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-four-plane
~~~

These witnesses use quaternion multiplication on the first four coordinates of each input. The projection of the product of the two unit normals onto the four-dimensional output span has length $\theta$. For $\theta=0,3/5,1$, the replay checks all 225 spanning real product moments and obtains ranks $13,13,8$ and raw squared traces $73,1969/25,89$, respectively. These are the values of $73+16\theta^2$ for the three witnesses. The raw trace is 25, so the normalized purity is the squared trace divided by 625.

At $\theta=0$, the four-form component of the alternating Gram residual has operator norm zero when the two input bases are identified by their original coordinates. The SVD identification from the top output direction given by the real unit conjugates the second quaternion input. Under that identification the same four-form computation gives operator norm two. [Registered four-plane comparison](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7548532010)

### Exact five-by-five spectral relaxation

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-spectral-cap
~~~

For the raw Gram matrix let $\lambda_i$ denote its decreasing eigenvalues, $p_k=\sum_{i\le k}\lambda_i$, $\delta=5-\lambda_1$, and $t=\lambda_7$. This replay takes as premises the trace $p_{25}=25$, nonnegativity, the contraction cap $\lambda_2\le4$, and the projection-tail bounds $p_6\le22,\ p_7\le23$. It uses the near cap $\lambda_5\le 2+(75/16)\delta$ on $0\le\delta\le32/75$, and the cap $\lambda_5\le4$ on $32/75\le\delta\le1$.

With $b$ the applicable fifth-eigenvalue cap, the majorizing sixth prefix is $S=\min(22,23-t,\lambda_1+12+2b)$. The earlier prefixes must leave room for entries at least $t$ through the sixth entry, so the program caps them by $S-(6-k)t$. Later prefixes fill the remaining mass with entries no larger than $t$. The bounds switch on affine lines in $(\delta,t)$. Within each resulting polygonal cell the majorizing spectrum is affine, and its squared norm is convex, so a maximum is attained at a vertex. Strict convexity in the spectrum ensures that any maximizing point has the spectrum of a maximizing vertex. The replay evaluates all feasible line intersections with exact fractions.

Each interval attains the same relaxed raw maximum $505973/5625$, or $505973/3515625$ after normalization. Both maximizing spectra start with $(343/75,4,4,4,4)$. Their positive tails are $(91/75,91/75,91/75,59/75)$ and $(107/75,1,1,1)$. At their common deficit $32/75$, the sharper analytic estimate with $\sqrt{1-\delta}\ge53/70$ gives $\lambda_5\le11475454/2868975<4$. The replay verifies the scalar arithmetic for this exclusion. [Spectral premises and strictness argument](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7549479418)


### Five-by-five spectral bound with an explicit improvement

```sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-explicit-gap
```

This mode reuses the exact vertex enumeration. It checks cap 3, the cutoff `533377/1250000` from the original weighted estimate, and the cutoff `433/1000` from the tighter weighted estimate. It verifies the two maximizing spectra for each rational relaxation and brackets the original nonlinear cap crossing. The tighter bound on normalized squared trace is `44955489/312500000`. The spectra attaining each relaxation maximum satisfy the tested eigenvalue constraints. The later rank-two skew estimate excludes these maximizing relaxed spectra from the flat Gram model. [Model and tighter estimate](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7552091073) · [Majorization proof](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7551971606)

### Sharp unrestricted purity after the rank-two skew reduction

```sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-sharp-purity
```

This mode checks the two rational spectrum relaxations used after the real Grassmannian intersection. At leading eigenvalue `17/4` or higher, it applies the affine fifth-eigenvalue cap from the square-root chord and returns the unique relaxed maximizing spectrum `(5,4,4,4,2,2,2,2)` with raw squared trace 89. Between leading eigenvalues 4 and `17/4`, it checks the constant fifth cap 4. The argument for leading eigenvalues below 4 and the rank-two skew reduction are in the written proof. The octonion Gram realizes the maximizing spectrum. [Unrestricted derivation](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7552803848) · [Exact octonion witness](https://github.com/the-omega-institute/trureturing-experiments/pull/2354)

### Same-prefix distances without an eigenvalue-five anchor

At raw leading-five prefix $69/4$, two real product-flat Grams have attained squared Frobenius distances $49/24$ and $1$ to the full purity-maximizer orbit. The unanchored Gram is positive definite and satisfies the full raw product cap. Such pairs exist at every raw prefix in $[13,19)$. [Proof and exact rational replay](flat-product-unanchored-distance.md)

### Fifth spectral prefix of a real flat Gram

The five largest raw eigenvalues sum to strictly less than $19243/1000$. When the leading two eigenvalues are equal, the bound is $95681/5019$. The proof uses the residual of a singular direction in the leading plane and a rank-two alternating slice. [Proof and exact scalar replay](flat-product-fifth-prefix.md) An exact local product involution gives the sharp conditional bound $p_5≤19$, and a small cross-block norm yields the same bound without a symmetry assumption.

### Five-by-five spectra at leading eigenvalue five

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --five-by-five-leading-five
~~~

In top-output aligned coordinates, the scalar component is the dot product. On antisymmetric coordinates the remaining Gram block is $2I-Q$, with $Q$ the operator of a four-form. A four-form amplitude $q\in[0,2]$ gives eigenvalues 5, three copies of $2+q$, four copies of 2, three copies of $2-q$, and fourteen zeros. The raw squared trace is $65+6q^2$. The rank is 11 for $q<2$ and 8 at $q=2$.

The replay builds rational Grams for $q=0,1/2,1,3/2,2$. It checks all 225 spanning product moments, a complete eigenbasis with nonnegative eigenvalues, and the rank and squared trace by exact arithmetic. [Leading-eigenvalue classification and registered replay](https://github.com/the-omega-institute/trureturing-requests/issues/1853#issuecomment-7550764129)

### Exact distance to the five-by-five purity maximizers

For a real product-flat PSD Gram with an exact eigenvalue-five anchor, the leading five raw eigenvalues determine the attained Frobenius distance to the full maximizer orbit. At four-form amplitude $q=0$, the nearest matrices form a $4$-sphere, with raw squared distance $24$ and trace-one squared distance $24/625$. [Proof and standard-library rational replay](flat-product-anchored-distance.md)

### Sharp distance bound from the leading eigenvalue

For a real product-flat positive semidefinite five-by-five Gram $R$, the Frobenius distance $d$ to the purity-maximizing product rotation orbit is attained. In raw trace-25 units,
$d^2\ge(125/44)(5-\lambda_1(R))^2$, with strict inequality when $\lambda_1(R)<5$.
An explicit rational positive definite sequence has a unique nearest maximizer and approaches the coefficient $125/44$.
[Proof and exact replay](flat-product-maximizer-distance.md)

### Cross-block energy in three real two-level factors

~~~sh
python3 experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py --three-factor-cross-energy
~~~

The two states have the same control sectors and match the uniform state's 27 basis moments for real product statistics. One has a zero cross block and the other a skew cross block made from two orthogonal support vectors. The raw states have trace eight. Their Schur complements are respectively the first sector and half of it, giving exact positivity certificates. The two-copy expectation of the half-weighted opposite-control exchange times the swap of the two joint spectators is respectively 0 and $1/32$. The normalized-square vertical readouts are $1/3$ and $1/4$ at retention one, and $1/9$ and $1/10$ at retention one half. [Registered comparison](https://github.com/the-omega-institute/trureturing-requests/issues/1828#issuecomment-7543600104)

### Purity under positive partial transpose with flat real product readouts

Let $C=d^2\rho$ be a real symmetric positive semidefinite matrix on $\mathbb R^d\otimes\mathbb R^d$, and impose $(x\otimes y)^TC(x\otimes y)=\|x\|^2\|y\|^2$ for every real $x,y$. Write $X=C-I$. Its entries are alternating in each factor's pair of indices by polarization. The frozen identity $C^\Gamma=I-X$ makes positivity of both $C$ and its complex partial transpose equivalent to $-I\preceq X\preceq I$. [Frozen partial-transpose identity](https://github.com/the-omega-institute/trureturing/blob/a8c5977ed0e9c4e9c0c22905e766f97bb4b060a0/D5/S3/Quantum/Entanglement/AbsolutePPT/RealProductFlatTranspose.lean#L101)

For $d=3$, let $(K_r)_{ij}=\varepsilon_{rij}$ for the three oriented coordinate axes. The two alternating symmetries give $X=\sum_{r,s}T_{rs}K_r\otimes K_s$ for a unique real $3\times3$ matrix $T$. The skew matrices have $\operatorname{tr}(K_rK_s)=-2\delta_{rs}$, so $\operatorname{tr}(C^2)=9+4\|T\|_{\mathrm F}^2$. Proper rotations on the two local factors act by $T\mapsto R T S^T$. This follows from $x^TK(v)y=\det[v,x,y]$ for $K(v)=\sum_r v_rK_r$. A signed singular value decomposition therefore reduces $T$ to $\operatorname{diag}(a,b,c)$.

On the diagonal cells $(1,1),(2,2),(3,3)$, $X$ has zero diagonal and upper entries $(c,b,a)$. It also has three isolated two-cell blocks on the swapped off-diagonal cells, with off-diagonal entries $-c,-b,-a$. Put $q=a^2+b^2+c^2$. The determinants of the two diagonal-cell blocks of $I\pm X$ are $1-q\pm2abc$. Thus positivity of both requires $q+2|abc|\le1$. Conversely this inequality gives $|a|,|b|,|c|\le1$, so all the smaller principal minors and the swapped-cell blocks are positive semidefinite in both signs. Hence the exact maximum of $\operatorname{tr}(\rho^2)$ is $13/81$. The maximizers are exactly the coefficient matrices $T$ of rank at most two and Frobenius norm one. A single unit rectangle gives $T=\operatorname{diag}(1,0,0)$.

For $d=5$, the 25 eigenvalues of $X$ belong to $[-1,1]$ and sum to zero. At a maximum of the squared sum on this slice, two interior entries would admit an equal and opposite displacement that increases the squared sum in at least one direction. The 24 endpoint entries have even sum, leaving the one interior entry equal to zero. This yields the upper bound $49/625$ for the full five-by-five PPT class. The five cyclic rectangles with rows $(r,r+1)$ and columns $(r+2,r+4)$ modulo five partition the 20 off-diagonal cells. On each rectangle take $X=J_p\otimes J_q$, where each $J$ has upper entry $+1$ in the chosen ordered pair and is skew. This gives two signed edges on each rectangle, yielding eigenvalues $2,1,0$ of $C$ with multiplicities $10,5,10$ and purity $9/125$. A rank-nine projective bundle forces a large rectangle compression. Applying the contraction twice on two rectangles that share one factor gives a strict full-model upper bound. The five-by-five maximum remains open within $[9/125,12201613/156250000)$. [Proof and exact replay](flat-product-ppt-strict-gap.md)

The 225 real settings also give a tolerance for the same model. With trace 25 and PPT, an absolute error at most $1/22000$ on the unnormalized settings, or $1/36000$ on the unit settings, still gives raw purity below 49. The same finite data bound the change in the upper estimate for negativity under positive semidefiniteness. [Calibration proof and exact replay](flat-product-calibration.md)

Twenty-five product bases with calibrated quadrature recover the 100 signed odd rectangle coefficients. Real calibration and conjugate phases give a certified interval for the smallest partial-transpose eigenvalue when the real product readouts have finite error. [Phase readout proof and exact replay](flat-product-phase-readout.md)

A simultaneous confidence bound uses the 16 distinct product bases that contribute to each matrix row. It also gives finite-copy budgets for the two exact PPT and NPT fixtures. [Confidence proof and exact replay](flat-product-phase-confidence.md)

The same grouping with real sum and difference ports gives a finite calibration bound. Under PPT, a true probability deviation of at most $1/91281$ in each of the 400 signed ports gives raw purity strictly below 49. The four sign averages control the diagonal defect. [Four-port proof and exact replay](flat-product-four-port-calibration.md)

The witness has a complex product decomposition. For an ordered coordinate pair $p$, write $P_p$ for its diagonal projector and $R_p^\pm=(P_p\pm iJ_p)/2$ for its two orthogonal rank-one projectors. The rectangle contribution to $C$ is $2(R_p^+\otimes R_q^-+R_p^-\otimes R_q^+)$. The five diagonal cells give coordinate product projectors. Thus the trace-one witness is a mixture of ten complex product vectors of weight $2/25$ and five coordinate product vectors of weight $1/25$. Its rank is 15, so 15 is the minimum number of product terms. Real product readouts of this mixture equal $1/25$. The complex product projectors $R_p^+\otimes R_q^-$ and $R_p^+\otimes R_q^+$ instead read $2/25$ and zero.

The five-by-five lower bound is sharp in the family $C=I+\sum_R t_RJ_p\otimes J_q$ with $\sum_{R\ni(i,j)}|t_R|\le1$ at every cell. Each signed rectangle contributes its phase-sensitive mixture with weight $|t_R|$, with the phase choices reversed for a negative coefficient. The unused cell weights go to coordinate projectors. This proves complex separability and makes the same construction available for the partial transpose by reversing all signs. Distinct rectangle matrices are Frobenius-orthogonal with squared norm four, giving $\operatorname{tr}(C^2)=25+4\sum_R |t_R|^2$.

Each row has incident weight at most $5/2$, since each rectangle uses two cells of that row. Call a weight heavy when it exceeds $1/2$. The heavy rectangles have disjoint cells. With zero or one heavy rectangle incident to a row, the row's squared weight sum is at most $5/4$ or $7/4$, respectively, by bounding each light square by half its weight and each heavy square by its weight. With two heavy weights $a,b$, every light rectangle in the row meets one of the four occupied cells, so their sum is bounded by $4-2a-2b$. The row's squared weight sum is then at most $2-a(1-a)-b(1-b)$. Summing over five rows counts each rectangle twice and gives $\sum_R|t_R|^2\le5$. Equality forces two unit weights in each row and is attained by the cyclic fixture.

If the raw purity deficit $d_0=45-\operatorname{tr}(C^2)$ is less than $1/2$, the row bounds force two heavy weights in each row. Round the five heavy coefficients to their signs and drop the light ones to obtain a maximizer $C_*$. The row deficits sum to $d_0/2$. They bound the sum of heavy rounding errors by $d_0/2$ and the sum of light absolute weights by $d_0$, using the four occupied cell budgets in each row. Frobenius orthogonality then gives $\|C-C_*\|_{\mathrm F}^2\le5d_0^2$.

The standard-library replay verifies the three-by-three block pattern, exact complex product decompositions for both signs of the partial transpose, the attaining spectra, and a rational example for the rounding estimate. The all-state upper bounds use the arguments above.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-purity.py
~~~

#### Local maximality in the full PPT model

In the five-by-five model, write $X_0$ for the centered five-rectangle witness. Let $d$ be the raw Frobenius distance of $X=C-I$ to the orbit of $X_0$ under independent $SO(5)$ rotations of the two factors. The bound
$$45-\operatorname{tr}(C^2)\ \ge\ d/\sqrt{2}-d^2$$
holds for every feasible $C$. Thus the witness has strictly greater purity than every feasible matrix at orbit distance $0<d<1/\sqrt{2}$. This bound applies to feasible directions with arbitrary real coefficients. In trace-one units, distance divides by $25$ and purity deficit divides by $625$.

Choose a closest orbit point, which exists by compactness, and rotate both matrices so that this point is $X_0$. The difference $D=X-X_0$ is orthogonal to the twenty local commutators by first variation of the squared distance. Let $D_{++}$ and $D_{--}$ be its compressions to the $+1$ and $-1$ eigenspaces of $X_0$. Positivity of $I\pm X$ gives $D_{++}\preceq0$ and $D_{--}\succeq0$. Consequently $-\operatorname{tr}(X_0D)$ is at least the square root of $\|D_{++}\|_{\mathrm F}^2+\|D_{--}\|_{\mathrm F}^2$.

Write $\theta$ for the coefficients of $D$ in the 100 orthogonal rectangle matrices, each of Frobenius norm two. The rows of $V$ are the rectangle coefficients of the twenty commutators. Let $M\theta$ list the entries of both compressions in the signed edge bases, using vectors of norm $\sqrt{2}$. The replay checks $\operatorname{rank} M=80$, $\operatorname{rank} V=20$, $MV^{\mathsf T}=0$, and $M^{\mathsf T}M+V^{\mathsf T}V\succeq2I$ by exact rational elimination. Then $V\theta=0$ implies $\|M\theta\|_2\ge\sqrt{2}\|\theta\|_2$. Converting to orthonormal bases divides the compression entries by two. Since $\|D\|_{\mathrm F}=2\|\theta\|_2$, we get $-\operatorname{tr}(X_0D)\ge d/(2\sqrt{2})$. Expanding $45-\operatorname{tr}(C^2)=-2\operatorname{tr}(X_0D)-\|D\|_{\mathrm F}^2$ proves the bound.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-orbit.py
~~~

The two signs of the witness lie in distinct local rotation orbits. A crossed trace polynomial of degree five takes values $10$ and $-10$ on the anchors. If $d$ is the raw Frobenius distance to either orbit, then $45-\operatorname{tr}(C^2)\ge\sqrt{560/199}\,d-d^2$. This also holds for distance to their union. [Proof and exact replay](flat-product-ppt-signed-orbits.md)

When some real orthonormal first-factor basis gives at most three nonzero blocks in each row, the exact maximum raw purity is 45. This subclass has at least four local orthogonal orbits at equality. The new pair has one product line in the centered kernel, while the two five-rectangle witnesses have five each. [Proof and exact replay](flat-product-ppt-degree-three.md)

With a degree-four center, a matching on the leaves gives a raw PPT purity upper bound of $43+4/(3\sqrt3)$. A three-leaf path with one isolated leaf gives the sharp bound 43. An isolated four-leaf star has sharp bound 35. [Proof and exact replay](flat-product-ppt-degree-four.md)

Appendix M of the book asks how many zeta zeros decide, for every integer $n$ in $[2,N]$, whether $n$ is a prime power. A truncation to the first $K$ zeros decides it once the error bound satisfies $B(n;K)<\tfrac12\log2$ at every node. Two replays certify this inequality in Arb ball arithmetic on two tracks. One uses the frozen classical Riemann hypothesis for the zeros beyond $\gamma_K$. The other uses only $0<\beta<1$ there. The thresholds are values that pass for the listed parameters, with no claim that they are minimal.

For kernels supported in $[n-1,n+1]$ the replay runs three certificates: a B-spline difference on a uniform grid, a B-spline on a logarithmic grid, and a Kaiser–Bessel type window. Mode `10` takes about three minutes and mode `100` about 42 minutes on one core.

~~~sh
python3 -B experiments/quantum-geometry/replay/explicit-truncation-narrow-kernel-certificate.py 10
~~~

A Gaussian-damped sinc kernel with wider support passes with fewer zeros. For $N=10$, $100$ and $1000$ the replay certifies $K=13$, $199$ and $2880$ on the first track and $K=15$, $213$ and $2954$ on the second. It also evaluates a lower bound for every certificate of the form supremum times tail mass with support in $[n-1,n+1]$. At node $N$ that form cannot pass for $K\le5$, $320$ and $7121$ on the first track. On the second it cannot pass for $K\le10$ and $511$ when $N=10$ and $100$, and for every $K\le9000$ when $N=1000$, where the computation stops.

~~~sh
python3 -B experiments/quantum-geometry/replay/explicit-truncation-wide-kernel-certificate.py 100
~~~

Three further results on the wide kernels are proved in the [note](replay/explicit-truncation-per-zero-and-n0-certificate.md) and checked by a third replay. First, a lower bound: for kernels that vanish at every other integer and satisfy a mass condition, every certificate of the form supremum times tail mass needs $K\ge91$ at the node $100$ and $K\ge2247$ at the node $1000$, and asymptotically the number of zeros used by the wide-kernel certificate cannot be improved even in its second term. Second, bounding the zeros up to a larger index $K'$ one at a time lowers the thresholds to $5$ on $[2,10]$, to $154$ on $[2,100]$ and to $2693$ on $[2,1000]$; for the eight kernel parameter sets used, $154$ is the true threshold. Third, a frozen theorem of trureturing that counts zeros in unit windows makes the threshold $N_0$ of the asymptotic statement explicit, for example $N_0=24392$ with the frozen classical Riemann hypothesis and $N_0=32345971$ without it; the counting bound is about 800 times the true density of zeros, so these values are far from minimal. The default run takes a few minutes on one core; `--n1000` adds the interval $[2,1000]$ and takes several minutes more. The assumptions on the zeros returned by Arb are listed in the note.

~~~sh
python3 -B experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py
~~~

On the RH track the remaining spectral mass has a much better bound than the frozen count gives. A [second note](replay/guinand-weil-mass-bound-under-rh.md) proves, from the frozen explicit formula and the frozen Riemann hypothesis, that $R(T)\le(1+\varepsilon_\delta)(1+2\times10^{-6})\frac{\log\frac{T-\delta}{2\pi}+1}{\pi(T-\delta)}$ for ten values of $\delta$ and $T\ge\delta+500$, with $\varepsilon_{30}<1.77\times10^{-4}$ and $\varepsilon_{150}<3.25\times10^{-10}$; the test functions are built from the square of an infinite product of sinc factors, whose support is short enough to remove the prime term. With this bound the explicit $N_0$ of Appendix M on the RH track drops to $1547$ for $c=8$ (from $24392$ at best with the frozen count), and a per-zero certificate with $5200$ zeros gives the threshold $4484$ on $[2,1546]$, so the range $1000<N<N_0$ is closed on that track. For the unconditional track see the next paragraph. The first command checks the constants of the bound and the new $N_0$ table in about half a minute; the second computes the threshold on $[2,1546]$ in about seven minutes.

~~~sh
python3 -B experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py --gw
python3 -B experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py --gap
~~~

The same kind of bound holds on the unconditional track. A [third note](replay/guinand-weil-mass-bound-unconditional.md) proves it from the frozen explicit formula alone, without the Riemann hypothesis: $R(T)\le1.0031\,\frac{\log\frac T{2\pi}+1}{\pi(T-20)}$ for $T\ge520$ and $R(T)\le1.0006\,\frac{\log\frac T{2\pi}+1}{\pi(T-30)}$ for $T\ge530$, as corollaries of a lemma with ten values of $\delta$ and $T\ge\delta+500$. The test functions are the same, on disjoint windows; a zero off the critical line is handled by moving the line of integration and applying Jensen's inequality to a convex weight, and the negative contributions of the zeros below the windows are summed with the frozen unit-window count. With this bound the explicit $N_0$ of Appendix M on the unconditional track drops to $5303$ for $c=16$ (from $32345971$ with the frozen count). Under the assumption on the list of zeros stated in the note, a per-interval certificate with $20400$ zeros gives the threshold $18518$ on $[2,5302]$, so the range $1000<N<N_0$ is closed on the unconditional track as well. The first command checks the constants, the two corollaries and the new $N_0$ table in about five minutes; the second compares the constants with a floating-point computation in a few seconds; the third computes the threshold on $[2,5302]$, where the zeros take about twenty minutes and are cached in `DIR`, which should lie outside the repository, and the certificate takes one to two hours.

~~~sh
python3 -B experiments/quantum-geometry/replay/guinand-weil-mass-bound-unconditional.py
python3 -B experiments/quantum-geometry/replay/guinand-weil-mass-bound-unconditional-float-crosscheck.py
python3 -B experiments/quantum-geometry/replay/explicit-truncation-per-interval-unconditional.py 5302 20400 --cache DIR
~~~

Appendix E.8.1.15 bounds the Jung constant of $\ell_1^5$ and $\ell_1^6$ above by $3/4$. If the radius of a point cloud of diameter at most one exceeded $3/4$, every weight of a minimal contact certificate would be below $1/4$, which leaves six labels split $3|3$ in every coordinate, or seven labels split $3|4$ in dimension six. The replay lists these sign patterns up to relabelling. For one pattern of each class it finds antisymmetric vectors by an exact rational simplex run and checks the balance identity and the value of the bound in exact arithmetic. It uses only the standard library and takes about two minutes.

~~~sh
python3 -B experiments/quantum-geometry/replay/l1-jung-five-six-certificate.py
~~~

The same appendix page asks for a chordal graph or gain that lifts the lower bound for the reconstruction constant of $\ell_1^5$ and $\ell_1^6$ above $3/2$, which is all the path construction can give there. A [note](replay/chordal-strand-lower-bound.md) does this with strands that advance at different speeds: every new vertex is joined to the current ends of all strands, gains vanish along a strand, and the gain between two strand ends drifts by $x_b-x_a$ per period for a family of pairwise intersecting balls $B(x_a,r_a)$. A closed flow along the strands and plain weak duality give $\kappa_5\ge35T/(23T+18)$ and $\kappa_6\ge(115T+1)/(75T+35)$ for every number $T$ of periods, hence $\kappa_5\ge35/23$ and $\kappa_6\ge23/15$. The upper bound $15/8$ is unchanged, and whether $\kappa_5<15/8$ stays open. The certificate builds the graphs with exact fractions, enumerates every triangle from the adjacency alone and checks the flow; it uses the standard library only and runs in well under a minute. The second-reader check was written from the statement alone; it also needs numpy and scipy for a linear-programming control on four small graphs.

~~~sh
python3 -B experiments/quantum-geometry/replay/chordal-strand-lower-bound-certificate.py
python3 -I experiments/quantum-geometry/replay/chordal-strand-lower-bound-second-reader.py
~~~

Section 38.33 asks whether a symmetry of the eight-address model selects a decoherence generator without free parameters. For a finite group $G$ of unitary matrices on $\mathbb C^8$, the generators of completely positive trace-preserving semigroups that commute with conjugation by $G$ form a convex cone of real dimension $F-c$. Here $F=\frac1{\lvert G\rvert}\sum_g\lvert\operatorname{tr}g\rvert^4$ and $c$ is the dimension of the space of matrices commuting with $G$. The cone is a single ray exactly when $c=1$ and $F=2$, and the ray is $\rho\mapsto\operatorname{tr}(\rho)I-8\rho$, which sends diagonal matrices to diagonal matrices. The replay computes $F$ and $c$ with integers only, as numbers of sign-consistent orbits of signed permutations. The XOR translations give a cone of dimension $504$, the $56$ maps generated by $x\mapsto x+1$ and $x\mapsto tx$ on the field of eight elements give $72$, the $48$ symmetries of the cube give $116$, all permutations of the eight addresses give $13$, the three-qubit Pauli group gives $63$ and the three-qubit Clifford group gives $1$. Without the Hadamard gates the Clifford generators give dimension $2$. The proof of the dimension formula is in the program's docstring; it takes the uniqueness of the Gorini–Kossakowski–Sudarshan–Lindblad form from the literature.

~~~sh
python3 -B experiments/quantum-geometry/replay/covariant-generator-cone-certificate.py
~~~

In §38.58 the 4096 coordinatewise $\mathbb F_4$-affine maps of $\{0,\dots,63\}$ are recovered from their values at the two probes $0$ and $21$. Call a pair of points good when its two values determine every element of a transformation monoid and every pair of values occurs. Three-axis independence together with goodness of every pair that differs in all three coordinates forces this 4096-element monoid, and neither condition can be dropped. Without three-axis independence there are 529 monoids whose good pairs are exactly these pairs, in 28 conjugacy classes; all have unit group $A_4^3$ and contain the constants, and only the coordinatewise affine monoid is regular. The standard-library replay checks the one-axis case on two to six points, a graph-colouring count, the reading data and one explicit monoid per class, a cross-axis counterexample and two further examples. [Proof and exact replay](two-probe-monoid.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/two-probe-monoid-certificate.py
~~~

Section 38.59 asks how the eight-element Boolean algebra of coordinate subspaces of one cell $\mathbb F_4^3$ extends to the subspaces that are not parallel to the axes. The lattice of all linear subspaces of $\mathbb F_4^n$ has no orthocomplement for any $n\ge2$. For $n=3$ exactly ten inclusion-reversing involutions extend the coordinate complement, two up to rescaling the axes; the subspaces on which each is an orthocomplement form an orthomodular lattice with 81 or 12 two-valued states. That lattice is also the lattice of idempotent matrices that are self-adjoint for the form, and two of them commute exactly when they lie in one Boolean block. It is not modular; the families closed under sum, intersection and the orthocomplement are small, and in the Hermitian case none of them properly contains the coordinate Boolean algebra. With four or more axes there are no two-valued states. The [proof note](f4-cell-orthocomplement.md) gives the derivations, and the [exact replay](replay/f4-cell-orthocomplement-certificate.py) needs only the Python standard library and takes about ten seconds.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-cell-orthocomplement-certificate.py
~~~

The same section asks which complements on one cell do not come from an inclusion-reversing involution. A compatible family is a set of subspaces of $\mathbb F_4^3$ that contains the eight coordinate subspaces, with an inclusion-reversing involution that equals the coordinate complement on them and sends every member to a complementary subspace. These families are the cliques of a graph on 81 pairs of a point and a line. There are 155870 of them, in 1704 classes under the group of order 108 that preserves the coordinate subspaces. Each is an orthocomplemented lattice with a two-valued state. The 3079 maximal ones have between 16 and 34 elements, and the ten lattices of the involutions above are the only maximal ones that come from an involution. Of the 532 maximal orthomodular families, 522 are not restrictions of an involution, and for 72 of them even the set of subspaces lies in the domain of none of the 1288 involutions. The [classification note](f4-cell-compatible-complements.md) gives the derivations and two tables of representatives, and the [exact replay](replay/f4-cell-compatible-complements-certificate.py) needs only the Python standard library and takes about twenty seconds.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-cell-compatible-complements-certificate.py
~~~

With more than three axes the two orthogonality relations of that section leave no two-valued state. On four axes the compatible families, now containing the sixteen coordinate subspaces, are again the cliques of an explicit graph, with 21879 vertices, but they need not be lattices and frames no longer determine the states. Inside the 322 and 402 non-degenerate subspaces of the Hermitian and the bilinear form, the largest subfamily that contains the coordinate subspaces, is closed under the complement and has a two-valued state has 314 elements for the Hermitian form and between 374 and 390 for the bilinear one; when an orthomodular lattice is required the Hermitian maximum is 178, attained by one family only, and the bilinear one lies between 202 and 256. A 258-element orthomodular compatible family with $4\cdot2^{121}$ two-valued states is not the restriction of any of the 28 diagonal polarities. On five or more axes a two-valued state restricts to four axes when the family is closed under relative complements in a four-axis coordinate subspace that contains the axis carrying the value 1. The [note on four axes](f4-four-axis-compatible-complements.md) gives the definitions, proofs and tables, and the [exact replay](replay/f4-four-axis-compatible-complements-certificate.py) needs only the Python standard library; its default run takes about two minutes and `--full` about ten.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-four-axis-compatible-complements-certificate.py
python3 -B experiments/quantum-geometry/replay/f4-four-axis-compatible-complements-certificate.py --full
~~~

Appendix O.2.6 of the book treats the open Tribonacci hopping chain of free fermions at half filling, at the strong-bond filling and at the two dimer fillings. For every other chemical potential in a gap of the bulk spectrum, the entropy of every interval of every finite chain is at most $12/\delta+2\log2\,(\lvert n-n_F\rvert+2)$, where $\delta$ is the distance to the bulk spectrum, $n$ the particle number and $n_F$ the number of levels below the chemical potential; the strong-bond filling gets the explicit bound $8/(1-\rho-\rho^2)$ without an area-law theorem. The [proof note](tribonacci-gap-filling-area-law.md) gives the derivations and the numerics at rational fillings inside the spectrum, where the entropy grows with the logarithm of the interval length except for one case that the numerics do not decide. The [replay](replay/tribonacci-gap-filling-area-law-certificate.py) needs numpy and scipy; its default run tests the lemmas and inequalities on sample chains in about one minute, and `--full` recomputes the numerical tables.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-gap-filling-area-law-certificate.py
~~~

Two further gaps of the same chain come from pairs of $B$ dimers joined by one $A$ bond. The [note on pair-block gaps](tribonacci-pair-block-gaps.md) proves that for $0<\rho\le1/4$ no finite open chain has an eigenvalue in $[-\rho-\rho^2/2+\rho^4,\,-\rho-8\rho^3/5]$, with exactly $\#C+\#BAB$ levels below it, and that for $0<\rho\le3/10$ none has an eigenvalue in $[-\rho+3\rho^4/2,\,-\rho+\rho^2/2-11\rho^3/10]$, with exactly $\#B+\#C-\#BAB$ levels below it. Rational interval certificates along the pivot recursion extend the two statements to $\rho\le403/1000$ and $\rho\le401/1000$ for all chains, and for long chains to $\rho\le0.474082109375$ and $\rho\le1/2$. The bulk gaps with integrated density of states $\beta^{-3}+\beta^{-5}$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}$ are therefore open in these ranges, and the interval entropy at the corresponding fillings is bounded uniformly in the chain. For $0.474082109375<\rho\le1/2$ the first of the two gaps is seen only in floating point. The default run takes about two minutes on one core; `--full` adds the long certificates and the floating-point scans and takes about 40 minutes, and `--only` runs one stage.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-gaps-certificate.py
~~~

A third [note](tribonacci-in-spectrum-entropy.md) treats a chemical potential inside the bulk spectrum. It proves directly that the integrated density of states in every gap lies in $\mathbb Z[\beta]$, so every rational density has its Fermi energy inside the spectrum, and it bounds the interval entropy by the logarithm of the transfer-matrix norms over the interval. That note proves neither unboundedness of the entropy nor a logarithmic bound at any energy of the spectrum other than zero; the fourth note below proves a logarithmic bound at one such energy. The replay also certifies, by integer residual bounds and integer Sturm counts, that the near-degenerate Fermi level at density $1/3$ and $\rho=1/2$ on the chains of 10608 sites is a triplet with splittings of about $3.7\times10^{-14}$. A second reader has rechecked the derivations and rerun the replay with two deliberately broken variants; the note contains the corrections of that review, including proofs of the uniform factor frequencies, of the facts about the density of states and of the strong continuity of Fermi projections, which the first version used without proof. The run takes about one minute on one core.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-in-spectrum-entropy-certificate.py
~~~

A fourth [note](tribonacci-bounded-supertile-energy.md) finds an energy of the bulk spectrum at which the supertile transfer matrices stay bounded. The traces of the supertile matrices follow a six-dimensional polynomial map with a quartic invariant, and at $\rho=1/2$ the energy curve of this map crosses the stable set of a family of period-4 points. Interval arithmetic verifies an isolating block around that family and so proves that an energy $\mu^*\approx-0.49941$, within $2^{-259}$ of a fixed dyadic number, lies in the spectrum and that every supertile transfer matrix has norm at most $3.303\times10^9$ there; the interval entropy at this Fermi level is then at most $5204\log_2\ell+13942$. The interval conditions are checked twice, with Arb balls and with integer-endpoint intervals. Floating-point level counts put the integrated density of states at $\mu^*$ at $1/3+6.84\times10^{-6}$, so this energy is presumably not the Fermi energy of a rational density, and rational densities stay open. The note also recovers, as a check of the framework, polynomial supertile growth at zero energy. The default run takes a few seconds; `--ids` adds the level counts.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-bounded-supertile-energy-certificate.py
~~~

Section 38.59 of the book asks for a designated-value consequence relation on the four states of an axis that is not explosive and is compatible with the eight coordinate projections. If conjunction and disjunction are lattice operations, the two classical states form a Boolean subalgebra and disjunction is the De Morgan dual of conjunction, the algebra is unique and is Belnap's four-valued lattice, and exactly two such relations exist: one validates adjunction and has no theorems, the other validates excluded middle and fails adjunction. The [proof note](four-valued-consequence-on-one-cell.md) proves this, gives a sound and complete calculus for the first relation, counts the relations that appear when the lattice laws are dropped, and compares both with the two orthomodular lattices on the cell. The [replay](replay/four-valued-consequence-certificate.py) uses only the standard library and takes under a minute.

~~~sh
python3 -B experiments/quantum-geometry/replay/four-valued-consequence-certificate.py
~~~

Appendix N of the book preconditions the Nyman–Beurling Gram matrix $G$ of size $N$ with its spatial truncation $M_N$ and asks for an upper bound $N^{o(1)}$, or a power of $\ln N$, for the largest eigenvalue $\Lambda_N$ of $M_N^{-1/2}GM_N^{-1/2}$. The note [nb-truncation-preconditioner-bounds.md](nb-truncation-preconditioner-bounds.md) proves an explicit lower bound for $\Lambda_N$ by a window sum of the Mertens function, from which $\Lambda_N=O(N^\theta)$ with $\theta<1$ gives a zero-free half-plane $\operatorname{Re}s>\frac{1+\theta}{2}$; an unconditional upper bound $1+24N(\ln N)^2+118N\ln N+350N$ that uses no information about the zeros; and a lower bound $\exp((\sqrt2+o(1))\sqrt{\ln N}/\ln\ln N)$, so no power of $\ln N$ bounds $\Lambda_N$. The three proofs are written out in the note. The replay checks the identities behind the first bound in exact arithmetic, the lemmas of the other two on instances in floating point, and the table of computed $\Lambda_N$ for $N$ up to $512$; `--rows 1024 2048 3072 4096` repeats the table checks for the larger sizes. Whether $\Lambda_N=N^{o(1)}$ holds is not decided.

~~~sh
python3 -B experiments/quantum-geometry/replay/nb-truncation-preconditioner-bounds-certificate.py
~~~

Section 38.59 asks whether effective realizability assemblies built from the monoid $\mathcal M_{4096}$ and payload throat coalgebras are closed under constructive power objects without ambient power sets. No category of assemblies over at least two realizers has a subobject classifier, whatever its trackers are, so none has power objects; the counterexample uses two-element sets and needs no power set. With trackers from $\mathcal M_{4096}$ there are not even binary products or a natural numbers object, and $\mathcal M_{4096}$ is not a partial combinatory algebra. Left $\mathcal M_{4096}$-sets form a topos whose 20 truth values are the down-sets of the Boolean core $\mathcal B_8$. The finite ones form a topos without a natural numbers object, in which the power object of the 64 constants has exactly 679239251011112448750894929895195968870 elements; this value comes from a counting formula that the replay compares with direct enumeration only in the smaller cases. Its $\neg\neg$-separated objects are just sets. The [proof note](m4096-assemblies-power-objects.md) gives the derivations and what each reading of "without ambient power sets" yields. The [exact replay](replay/m4096-assemblies-power-objects-certificate.py) needs only the Python standard library and takes under a minute.

~~~sh
python3 -B experiments/quantum-geometry/replay/m4096-assemblies-power-objects-certificate.py
~~~

Section 39.20 asks how the chart transitions between cells with their own centres and the gated three-phase rotations combine into a discrete gauge field. With the base-4 digits of an address read as elements of $\mathbb F_4$, the gated phase about the centre $a$ is the homothety $w\mapsto a+\omega(w+a)$, and the 64 charts together with the 64 gated phases generate the group of translations and homotheties of $\mathbb F_4^3$, of order 192; its commutator subgroup is the 64 translations, the quotient is cyclic of order 3, and it has 24 conjugacy classes. A connection made of chart transitions alone is pure gauge. Composed literally as in the problem statement, the centres drop out of every gauge-invariant quantity and the holonomy of a closed path is a power of one gated phase, the exponent being the net gate count; a translation-valued field strength needs a different transport rule. Flat connections on a periodic three-dimensional lattice fall into 87408 gauge classes, and into 1374 on a two-dimensional one. The [note](chart-transition-holonomy-group.md) gives the derivations and states what remains a modelling choice or open: the transport rule, the dynamics of the centres, the action and the continuum limit. The [exact replay](replay/chart-transition-holonomy-group-certificate.py) needs only the Python standard library and takes under half a minute.

~~~sh
python3 -B experiments/quantum-geometry/replay/chart-transition-holonomy-group-certificate.py
~~~

Section 38.59.2.2 computes the first cohomology of the octahedral arc complex and of its punctured version with coefficients in $\mathbb F_2$, and the problem that closes the section asks for a compatible lift to torsion-free integral cohomology along subdivisions. With integer coefficients the two complexes have cohomology $(\mathbb Z,0,\mathbb Z)$ and $(\mathbb Z,\mathbb Z,0)$, without torsion. With every arc oriented from the pole on the first axis of its plane to the pole on the second, the cochain $e_0+e_6+e_{11}$ is an integer cocycle of the punctured complex, its class generates the first cohomology, and its reduction mod 2 is the code 2113 of the book. Along the tower of midpoint subdivisions the summation maps on cochains are onto, an explicit compatible family of cocycles lifts the generator to every level, and the inverse limit of the first cohomology groups is $\mathbb Z$. The [note](octahedral-arc-complex-integer-cohomology.md) gives the derivations for every level; the [exact replay](replay/octahedral-arc-complex-integer-cohomology-certificate.py) checks levels up to 5 with integer Smith normal forms, needs only the Python standard library and takes a few seconds. The identification of the limit with Čech cohomology is stated in the note from memory of standard results and was not checked against a source.

~~~sh
python3 -B experiments/quantum-geometry/replay/octahedral-arc-complex-integer-cohomology-certificate.py
~~~

Appendix E.8.1.15 asks, for $5\le d\le22$ and $1\le p\le2$, where a chordal reconstruction cap lies strictly below the projection constant $\lambda(\ell_p^d)$. The note proves a lower bound for the projection constant near $p=1$: with $M_d(x)$ the mean of $\lvert\sum_i\varepsilon_ix_i\rvert$ over signs and $A_d=\lambda(\ell_1^d)$, the inequality $\Lambda_{d,p}\lVert x\rVert_p\le d^{1/p}M_d(x)$ holds for $1\le p\le p_1(d)$, where $\Lambda_{d,p}=A_d$ for even $d$ and $A_{d-1}(d/(d-1))^{1/p}$ for odd $d$, and $p_1(d)$ runs from $1.338$ at $d=5$ to $1.775$ at $d=22$. Hence $\lambda(\ell_p^d)\ge\Lambda_{d,p}$ there; for even $d$ this reads $\lambda(\ell_p^d)\ge\lambda(\ell_1^d)$. The proof writes $M_d$ as a Fourier integral, applies the weighted arithmetic-geometric mean inequality to the product of cosines, and reduces the claim to one-dimensional inequalities, which the replay checks at $p_1(d)$ with 160-bit interval arithmetic; log-convexity of $\lVert x\rVert_{1/t}$ carries them to the whole interval. For $d=16,18,20,21,22$ the convex-hull cap $2(2d/(d+1))^{1/p}$ is then strictly below $\lambda(\ell_p^d)$ for every $p^C_d<p\le2$, with $p^C_d$ about $1.40019$, $1.24731$, $1.13757$, $1.05544$, $1.05441$; for $d=10$ and $12\le d\le19$ except $16$ and $18$ there are new intervals that do not reach the known ones. The endpoint $p=1$ stays open in every dimension. The replay prints 46 checks and takes about one minute; it needs mpmath. [Statement and method](lp-sign-projection-gap.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/lp-sign-projection-gap-certificate.py
~~~

Appendix M constructs two degree-twenty-nine sources with the same canonical moments of orders one through seven and opposite signs of $D=175p_8-3r^4$, and leaves the minimal degree open. On the balanced doubly critical slice the squares $w_j=v_j^2$ satisfy $\sum w=1$, $\sum w^2=1/5$, $\sum w^3=2/35$ and $p_8=\sum w^4$, so a lower bound for $D$ is a minimum of $\sum w^4$ over a compact set. A Lagrange argument shows that a minimiser takes exactly three distinct positive values, which leaves finitely many multiplicity types; the replay solves all 406 types of total multiplicity at most 24 by resultants and ball arithmetic. Results: among symmetric sources $z\prod_j(1-cq_jz^2)$ the minimal degree of a pair with opposite signs of $D$ is exactly $23$; every real-rooted source on the slice with at most $17$ nonzero roots has $D>0$, and an explicit pair of degree $19$ with common drift $117/100$ exists, so $19$ is the minimum when a common nonzero drift is allowed; with zero drift an explicit pair of degree $21$ exists, so the minimum is $19$, $20$ or $21$; with $p_1=p_5=p_7=0$ and no symmetry it lies between $19$ and $23$. The explicit pairs are given by rational data and checked with Newton's identities in rational arithmetic. The default run prints 32 checks in a few seconds and needs python-flint; `--full` repeats the elimination with sympy and mpmath. [Statement and proofs](opposite-clock-sources-minimal-degree.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/opposite-clock-sources-minimal-degree-certificate.py
~~~

A [supplement](opposite-clock-sources-odd-moment-families.md) settles the two families that note left open. With zero drift the minimal degree is exactly $21$: every real-rooted source on the slice with $p_1=0$ and at most $19$ nonzero roots has $D>0$. With $p_1=p_5=p_7=0$ and no symmetry it is exactly $23$: every such source with at most $21$ nonzero roots has $D>0$. Second-order optimality conditions reduce a minimiser of $p_8$ to finitely many multiplicity types with at most seven values ($178$ and $675$ cases), and the replay excludes each type by a subdivision into dyadic boxes whose leaves are decided by comparisons of integers; floating point only proposes the subdivision. The run needs numpy and takes about seven minutes. A separately written [second-reader check](replay/opposite-clock-sources-second-reader-check.py) redoes the lower bounds of the first note by its own subdivision and recomputes the three explicit pairs in rational arithmetic; it needs sympy and takes a few seconds.

~~~sh
python3 -B experiments/quantum-geometry/replay/opposite-clock-sources-odd-moment-families-certificate.py
python3 -B experiments/quantum-geometry/replay/opposite-clock-sources-second-reader-check.py
~~~

Appendix J.3 proves that $\rho_{ii}>N(R)$ forces the orbit of the throat beat into slot $i$ for every continuous function $N$ on positive semidefinite matrices that is homogeneous and subadditive, satisfies $N(Q(R))\le N(R)^2$, and lies above $c^2\lambda_{\max}$ and below the squared length on rank-one matrices. It proves subadditivity for the rungs $N_0$, $N_1$ and $N_2$ of the ladder $N_n(R)=\mu(Q^n(R))^{1/2^n}$ and leaves $n\ge3$ open. The note proves a squaring lemma: if $F$ is convex, homogeneous of degree one, and has a positive semidefinite gradient on the image of $Q$, then $F(Q(\cdot))^{1/2}$ is convex. With it, $N_1$ and $N_2$ are subadditive in every dimension by a second proof, and $N_3$ is subadditive on matrices that occupy two slots, for every strength; the last step is an exact certificate that a $2\times2$ polynomial gradient is positive semidefinite, by 120 nonnegative Bernstein coefficients. For a state on three slots the criterion $\rho_{ii}>N_3(R)$ is therefore proved, and in the example of the page the proved range moves from $c<0.5885$ to $c<0.6021$. Two exact examples show that the hypothesis of the lemma fails for $N_2$ on four slots and for $N_3$ on three, so this argument stops there. A [supplement](weight-ladder-three-slot-gradient.md) gives an exact example at $c=\tfrac1{20}$ where it already fails for $N_2$ on three slots, so the lemma cannot give $N_3$ on three slots; at six hundred exact failure points the active piece of $N_3$ still has a positive semidefinite Hessian. They are not counterexamples to subadditivity, which stays open for $N_3$ on three or more slots, for every $n\ge4$ and for the limit $G$. The replay needs only the standard library; `--samples` adds an exact test at random rational points, which is evidence and not a proof. [Statement and proofs](weight-ladder-subadditivity.md) For two slots and every rung the gradient condition is still open; a [second supplement](weight-ladder-two-slot-gradient.md) proves it in the limit where one slot empties and records where an inductive proof gets stuck.

~~~sh
python3 -B experiments/quantum-geometry/replay/weight-ladder-subadditivity-certificate.py
python3 -B experiments/quantum-geometry/replay/weight-ladder-three-slot-gradient-certificate.py
python3 -B experiments/quantum-geometry/replay/weight-ladder-two-slot-gradient-certificate.py
~~~
