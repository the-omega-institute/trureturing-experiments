# Notes behind §30.12

Section 30.12 of *Geometric Intuition for Quantum Computing* reads the address of a three-level octant prototile with measurements and tests it against Robin's criterion. Several of its claims rest on short proofs and finite computations. This directory gives each one a note with the definitions and a complete written proof, and a program with the same name that recomputes the numbers in the book. Programs that reuse geometry or margin bounds load them from `../replay/`.

| Note | Section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [Single-frame gate weights of the tetrahedral readout](tetrahedral-gate-weights.md) | §30.12.1 | After dephasing at rate $\eta$, every gate has the same largest single-frame probability $\kappa_\eta$, a root of an explicit secular equation, with $1/\kappa_\eta=8$, $12.01127\ldots$, $16.30781\ldots$ at $\eta=0,1/2,1$; for real amplitudes the values are $10.36047\ldots$, $13.97705\ldots$, $16.30781\ldots$. | 25 |
| [Records with erased frames that keep a candidate](erased-frame-candidates.md) | §30.12.1 | A record missing a run of frames has at most one completion that passes the common-factor test, the number $H$ of such records does not depend on the window, and $\ln H=(2-\alpha+o(1))d$; at depth three $H/64^J$ is $217/4096$ or $13/64$. | 20 |
| [Orientation tolerance of the gate-62 threshold reversal](gate62-orientation-tolerance.md) | §30.12.1 | For the two preparations with cell Bloch vectors $\pm(1,-2,0)/3$, every rotation by less than $0.25215$ radians keeps the two Robin thresholds biased in opposite directions. | 7 |
| [Reaching a far zero-gate endpoint](zero-tail-hit-probability.md) | §30.12.1 | With the source state that minimizes misattribution, a direction in one of the two parent cells reads the $50977412$ zero frames with probability $1.1943\times10^{-17}$, and one full-sphere preparation hits with probability $7.8256\times10^{-28}$. | 9 |
| [An eight-level reader for all-zero blocks](zero-block-phase-reader.md) | §30.12.1 | A phase reader built on a perfect difference set modulo 57 recognizes all-zero blocks of up to 56 frames with false-alarm probability exactly $7/64$; no closed eight-state reader does better, and a real reader reads at most 35 frames. | 11 |
| [One integer quaternion probe for gates 1 and 63](quaternion-probe-overlap.md) | §30.12.1 | With squared-norm budget $T$ the least output overlap is $\sim1/(2T)$, so the least forced error is $\sim1/(16T^2)$ and the least inconclusive rate $\sim1/(2T)$; $(3,0,4,-4)$ gives $1/82$ at $T=41$. | 16 |
| [Zero-frame endpoints that keep a layer distinguishable](uniform-zero-frame-cutoff.md) | §30.12.1 | To keep every pair of a layer distinguishable to precision $e^\gamma/(6t)$ one needs the endpoints up to $K=2$ for $3\le t\le23$ and $K=3$ for $24\le t\le64$. | 62 |
| [Where a zero-frame ray separates and where a gate ray is lowest](ray-minimum-positions.md) | §30.12.1 | For $u=267855$, $v=267856$ only frame $5$ exceeds the gap $1.65845719$, over all frames; the rays of gates $1$ and $63$ repeated $69$ or $7236$ frames are lowest exactly after $2,1$ or $2,3$ extra frames. | 7 |
| [The record $34\mid?\mid29$ and the odd-part maximum of its layer](erased-middle-example.md) | §30.12.1 | The only passing completion of $34\mid?\mid29$ is $405405$, found from the convergent $6/17$, and it has the unique largest odd-part divisor ratio $1408/585$ of layer three. | 7 |
| [Three outcome probabilities from integer amplitudes](three-outcome-integer-amplitudes.md) | §30.12.1 | Eight integer amplitudes realize any three positive rational probabilities and $15:16:33$ needs eight; denominators $4$ to $32$ need at most seven, and five amplitudes reach a dyadic point in every open set. | 12 |
| [Memory of a frame-by-frame reader for the mod-49 sieve](mod49-sieve-memory.md) | §30.12.1 | Exactly $693$ residue sets occur and all are pairwise separated; with the threshold $5040$ the least readers have $1038$ states (unordered) and $113$ (ordered), and a zero-error quantum memory needs $1038$ dimensions. | 18 |
| [Deciding entry into Robin's domain from unordered records](robin-domain-reader.md) | §30.12.1 | The $1296$ two-frame records split $108$, $393$, $795$; the three-valued answer needs exactly seven orthogonal states and "all inside" exactly five dimensions, even with one-sided error. | 16 |
| [Unordered records that still depend on an undecided plateau](lcm-plateau-records.md) | §30.12.1 | A record depends on the plateau's index exactly when an extreme lies on it; for $[4139,4152]$ this affects $13$ of $36^2$ unordered records, $24$ of $4096$ erased ordered histories and $14$ ordered addresses. | 8 |
| [Robin margins at the four LCM endpoints of one unordered record](lcm-endpoint-margins.md) | §30.12.1 | For $\{0,1\},\{0,2\}$ all four endpoints $L_q$ have first minimum after one zero frame, and only $q=4610$ has $R(L_q)<0.03109$; it also maximizes $S$. | 15 |
| [A register that keeps the trailing zero count modulo eight](tail-count-register.md) | §30.12.1 | An exact reader of dimension $d$ for words of length $t$ exists if and only if $d\ge S_t$; for eight states this gives $3$ frames with unitary steps, $3,4,5,5,6,6,7$ frames for environments of dimension $s=1,\ldots,7$, and no bound for $s=8$. | 34 |
| [The least margin on the zero-gate rays of layers 3 to 64](ray-threshold-minimum.md) | §30.12.1 | The least margin $0.09015171710473\ldots$ is attained only at $m_*$ on layer $63$, the next value is $0.09105391946\ldots$ on layer $64$, and the threshold $181/2000$ isolates $m_*$; the program also gives its cell probabilities. | 19 |
| [Expected scores of ordered readings](ordered-reading-expectation.md) | §30.12.1 | Ordered readings share their tail, the score is negative definite under RH, every depth-$s$ cell has probability $2^{-18s}/(256\pi^2)$, and $\ln K_s(d)\sim\pi\sqrt{2d/(3C)}\,Y^{3/4}/\ln Y$. | 16 |
| [Second-order readings of a layer under the Riemann hypothesis](layer-second-order-readings.md) | §30.12.1 | Nicolas's primorial formula gives the colossally abundant second-order term, the layer least margin $A_s=\mu-CF(\ln Y)+o(1)$ with $\mu=2C(\sqrt2-1)$, and the sieve relation $(J_sh/(2Y^{3/4}))^2+A_s/C\to2\sqrt2$. | 12 |
| [Residues reached with the two gates 4 and 8](two-gate-residues.md) | §30.12.1 | Modulo $370861$ the two gates reach $369489$, $370857$ and all $370861$ residues after $21$, $22$, $23$ frames; generic infinite records have least margin $0$, and periodic records keep an odd prime. | 23 |
| [How many repeated blocks one direction measurement reads](periodic-block-tails.md) | §30.12.1 | The block count has tail $(d/\lambda^3)^n$, or $n^{2s}(d\theta^2/\lambda^5)^n$ for the reverse pure state; integer preparations of height $\lambda^{am}$ give the exponents $3$ on $46\mid59$ and $3+\min(4a,2)$ on $59\mid46$. | 18 |
| [Robin readings of a record with an erased window](erased-window-readers.md) | §30.12.1 | Windows of a fraction $\lambda$ of the depth are read when $2\delta+2\tau<-C\ln[\lambda(2-\lambda)]$ and admit indistinguishable rays when $\lambda>e^{-2\delta/C}$; windows of length $o(t)$ need $\log_2\ln Y-N_t-6k_t$ bounded, and length $t^\alpha$ has critical power $1-2^{-N-6k}$. | 20 |
| [Sending the valuation of every frame with an Elias gamma code](valuation-gamma-code.md) | §30.12.1 | Along almost every measured direction the code "gamma of $m+1$, then the parity" sends $v_2(q_t)$ at a mean of $2.99108094486\ldots$ bits per frame. | 8 |
| [One raw Robin reading of a record that lost frames at both ends](edge-erasure-readers.md) | §30.12.1 | For a fixed number of lost end frames one raw reading identifies the near-threshold parent; a budget $s_*(t)\to\infty$ is computable in polynomial time and covers $\exp(M/(\ln M)^2)$ frames; the record $332640$ is an example. | 15 |
| [Robin readings when every gate of the record is lost](blind-readings.md) | §30.12.1 | The two promise classes have least reading distance $[b-a-(B-a)/(2\cdot64^{k_t})]_++O(B^{-J})$, and recovering the parent needs $6t+\log_2t+O(1)$ bits per reading, reached at the depths $2t$ and $3t$. | 20 |
| [Gate-41 endpoints whose lowest steps differ by any prescribed number](gate41-endpoint-steps.md) | §30.12.1 | If the last $s$ corner or centre frames are free and $2^s/\ln\ln t\to\infty$, every prefix and parity has two gate-41 extensions with the exponents $13,8,7,6$, positive margins and unique lowest points exactly $A$ zero gates apart. | 10 |
| [Truncating the divisor ratio of a fair gate stream](fair-stream-truncation.md) | §30.12.1 | Reading $D(q_t)$ or $2D(\operatorname{odd}q_t)$ from $q_t$ modulo $\operatorname{lcm}(1,\ldots,c\ln t)$ has error with lower limit $0$ and window maxima tending to $e^\gamma\ln(1+1/c)$. | 6 |
| [Robin score peaks of three labels under independent frames](independent-frame-peaks.md) | §30.12.1 | The peak counts of the three labels on $[T,T^\alpha)$ tend to independent Poisson variables of mean $\ln\alpha/\ln2$, and each count to $T$ is almost surely $\sim\ln\ln T/\ln2$. | 8 |
| [Copies of a direction from two touching cells](touching-cell-copies.md) | §30.12.1 | For the cells of $323778$, $323790$ (shared edge) and $311049$, $311055$ (shared vertex), one drawn direction with $L$ copies has least error of order $L^{-1/2}$, respectively $\alpha/L+L^{-2}$; fresh directions give exponential decay. | 19 |
| [The deterministic two-frame distance on four frames](two-frame-distance.md) | §30.12.1 | For the parent $64^3$ the slot $\{0,7\}$ (or $\{0,1\}$) gives the distances $k=64$ and $2$; antipodal row markers decide between them with certainty, the slot $\{0,1\}$ with $(1+1/\sqrt3)/2$ or, error-free, $1-\sqrt{2/3}$. | 17 |
| [Certificates from row markers](row-marker-certificates.md) | §30.12.1 | Cube markers settle $60$ of the $393$ records straddling $5040$, one qubit rule at most $385$, a qutrit all; error-free recovery of $r$ orientations reaches $(1-\sqrt{2/3})^r$ or, measured first, $12^{-r}$; complementary slots with $q$ stored qubits give $4^{q-r}$, one qutrit $5/4^r$. | 18 |
| [Two crossing frames recover an unordered record](crossing-clock-decoder.md) | §30.12.1 | Each crossing frame lies in $(T_j(u)-1/200,\,T_j(u)+1+1/200)$; the frames of the larger and smaller digit streams recover the first $j$ slots with one-frame errors, and errors of two frames admit two records with different $j$-th slots. | 62 |
| [Recovering a prefix from a deeper layer](deeper-layer-tolerance.md) | §30.12.1 | Records with different first $r$ slots differ by at least $(20/3)64^{-r}$ in an extreme tail (sharp); at layer $r+d$ the frames differ by at least $\lfloor(640/189)64^d\rfloor$, attained for every $d$, so layer $r+1$ tolerates exactly $107$ frames. | 114 |
| [When two streams eventually share the endpoint index](eventual-index-agreement.md) | §30.12.1 | Densities $(v/u-1)/63$, $64(1-u/v)/63$ and $\log_{64}(v/u)$ of disagreeing depths; agreement iff $u=v$; one flip at frame $n$ gives $1/(4\cdot64^n)$; eventual agreement is $\Pi^0_1$-complete; marker readers that stop on the unflipped stream err with probability at least $1/2$ somewhere. | 54 |
| [Rational and algebraic limits leave the abstention zone](algebraic-limit-cutoff.md) | §30.12.1 | The rational endpoint reader stops abstaining from a computable depth when the limit $u$ is rational (orbit gaps) or algebraic (Gelfond–Schneider and the Mignotte–Waldschmidt bound); examples $u=4/3$ and $u=\sqrt2$. | 11 |
| [Quantum memory for one arithmetic answer](endpoint-index-memory.md) | §30.12.1 | The domain question needs dimension $4$; $85$ frames need one qubit; threshold words need $2^{k(w)}$ dimensions; classical readers with abstention have $rp_r\to1$; copies $(3,\dots,3,2)$ suffice and are necessary; two copies of the first marker at $6246$ frames still need dimension $4$, three need $2$. | 26 |
| [How many bits separate the two candidate frames](separation-bits.md) | §30.12.1 | Each plateau step raises $\ln Q_j$ by more than $1/(4Y)$; exponential moments $\mathbb E2^{\eta T}$ are bounded exactly for $\eta<1$ (one weight per $L_q$), and for $\eta<0.475$ (Baker–Harman–Pintz) or $\eta<0.48$ (a preprint of R. Li) with one weight per integer; limit means $3.53290545746\ldots$ and $3.56689921147\ldots$. | 12 |
| [Sieve addresses of 512 frames near the minimal paths](sieve-rays-512.md) | §30.12.1 | Sieve addresses share at most $462$ initial frames with the six minimal paths; exactly $22$ reach it, and all their zero-gate rays have $R>47/15$. | 10 |
| [A uniform margin near rational addresses](rational-address-margin.md) | §30.12.1 | $\max(a,\lvert bh-a64^t\rvert)\le(\ln t)^3$ implies $\inf_kR(64^kh)>C/(4(\ln t)^2)$ for large $t$, uniformly; parent cells whose closure contains $a/b$ have no non-positive descendant. | 8 |
| [Extremal rays completed with the gates 4 and 8](two-gate-extremal-rays.md) | §30.12.1 | Two gates reach every residue modulo $q$ in $O(\ln q\ln\ln3q)$ frames; completions keep the ray positive while the normalized divisor ratio tends to $1-2^{-(6k+a+1)}$; with $t^{\alpha+o(1)}$ free frames the worst prefix and almost every uniform prefix give $1-\alpha$. | 12 |
| [Three-gate distance between sieve multiples at large depth](sieve-gate-distance.md) | §30.12.1 | With the necessary modulus $L_z$ from a Vinogradov–Korobov error term, distinct multiples at large depth differ in at least three gates. | 8 |
| [Eight-symbol labels for the 64 three-frame parents](eight-symbol-labels.md) | §30.12.1 | Classical labels with eight symbols reach exactly $1/4$; real eight-dimensional states reach at least $1/2$ and stay strictly below $1-1/\sqrt5$. | 13 |
| [Accumulation points of the first lowest frame for gate 1](gate-one-frame-offsets.md) | §30.12.1 | For $t\equiv2\pmod3$ the finite accumulation points of $J_t-\log_{64}t$ are exactly $[L,\infty)$, $L=-0.05779989438\ldots$, with growth scale $\log_{64}\ln\ln t$. | 12 |
| [Clicks and false alarms when blueprint blocks are inserted](inserted-block-clicks.md) | §30.12.1 | Non-positive rays have density zero; with a faithful fixed state of least eigenvalue $\mu$, positive records keep an average click rate at least $\mu p$ on almost every path. | 9 |
| [Lowest frames of two rays that end at the identity](identity-terminal-frames.md) | §30.12.1 | For gates 1 and 63 at depths $3\mid t$, $G_t/H_t$ has upper limit $7/8$ and lower limit $-35/192$; equal-weight depth means oscillate by more than $0.0211$ above $0.00331$, and the $1/s$-weighted mean exceeds $0.05014712$. | 22 |
| [Four sibling cells lowering their margins together](sibling-gate-margins.md) | §30.12.1 | For the gates $\{1,8,57,26\}$ the best parent within any fixed prefix gives $A_t-\min_b\max_sm(q_s)\sim(505856A_t/25725)^{1/4}$; the constant comes from the odd primes $3,5,7,31$ shared by the gate differences. | 9 |
| [The shortest record that certifies the gate table](shortest-calibration-record.md) | §30.12.1 | With Robin readings of error at most $1/1024$ an explicit $63$-frame record certifies all $64$ gate names, no shorter record can, and the certification time of every reliable reader has an infinite second moment for every input state. | 11 |
| [Ergodic lemmas for one measured direction](direction-ergodic-lemmas.md) | §30.12.1 | The plane cells have invariant density $2/(\pi^2\prod(1-u_j))$; segments end balanced with tails $27/(k+3)^2$; finite permutation registers such as the address modulo an odd $M$ are equidistributed; gates $0,1$ occur linearly often, and a hidden block of them allows at most one choice divisible by $d$, with mass $O(d^{-\alpha})$. | 17 |
| [Running maxima of the divisor ratio along one direction](running-divisor-maximum.md) | §30.12.1 | Prime factors above $(\ln t)^{1+\delta}$ contribute $o(1)$; every scale $[T/100,T]$ hits $\operatorname{lcm}(1,\dots,\lfloor\ln T/10\rfloor)$; the running maxima of $D(q_t)$, $2D(\operatorname{odd}q_t)$ and $A_t-m_t$ are $(1+o(1))C\ln\ln T$; reading $q_t$ modulo $\operatorname{lcm}(1,\dots,(\ln t)^a)$ gives limits $1$ and $\max(1,1/a)$. | 7 |
| [Moment limits along one direction and calibrating the gate table](channel-moment-calibration.md) | §30.12.1 | Along one measured direction, means of products of saturated divisor ratios at affinely related addresses tend to the Haar values, e.g. $6\sum_{d\mid\operatorname{odd}(|s-v|)}d^{-3}$ for sibling gates; shuffled gate numbers are recovered from noisy readings ($2^{-22}$), and a single path with margin readings of error $1/1024$ excludes every wrong gate table in finite time. | 11 |
| [The second scale of ray margins with few free frames](completion-second-scale.md) | §30.12.1 | With $s=(\ln t)^{a+o(1)}$ free frames filled by gates $4,8$, the saving $A_t-m_t$ divided by $C\ln\ln t$ has lower limit $a$ and upper limit $\max(1,a)$; with no free frames the limits are $0,1$. | 6 |
| [Memory of an online reader of ray margins](online-reader-memory.md) | §30.12.1 | Two different pasts on one common tail have ray minima differing by $(1+o(1))C\ln\ln t$ infinitely often, so a reader with error below half the peak almost surely needs $64^j$ orthogonal memory states after $j$ frames; with dimensions $d_j$ the uniform stream allows success probability exactly $\inf_j\min(1,d_j/64^j)$; for one measured direction the critical space rate is $h_{\rm geom}=4.72006550035621\ldots$ bits per frame, given in closed form. | 10 |
| [What the unordered record leaves unknown about the address](unordered-record-posterior.md) | §30.12.1 | Swapping one slot changes a cell area by at least $\kappa_s$, positive for $27$ of the $28$ off-diagonal slots; so the largest single-address posterior given the infinite slot record decays faster than $2^{-t/350}$ almost surely, the best list of $L$ addresses hits with probability $\asymp(1+\ln L)/t^2$ for $\ln L=o(t)$, uniformly over qubit states, and the last hit $W$ of one guess per frame has $\Pr(W\ge T)=O((\ln T)/T^2)$, attained by an online reader. | 11 |
| [The extra rate that recovers the address from the unordered record](slot-record-critical-rate.md) | §30.12.1 | With the whole slot record known, lists of size $2^{Rt}$ contain the actual address only finitely often when $R<r=h(O)-h(S)$, while ranking by the slots seen so far recovers it eventually when $R>r$; Arb certifies $0.54830424822<r<0.57783782261$ bits per frame from the $\mu$-masses of all $262144$ three-frame cells. | 10 |

## Kinds of evidence

The notes give written proofs. The programs check the finite cases and the numbers. The values for real amplitudes at $\eta=1/2$ rest on a double-precision eigenvalue computation; all other numbers on sphere areas and Robin margins use Arb ball arithmetic. The counts of states, records and squares are exact integer computations. None of these statements has been checked by the Lean kernel.

## Running

Run from the repository root. `tetrahedral-gate-weights.py`, `zero-block-phase-reader.py`, `erased-middle-example.py`, `three-outcome-integer-amplitudes.py`, `mod49-sieve-memory.py`, `robin-domain-reader.py`, `lcm-plateau-records.py`, `tail-count-register.py`, `two-gate-residues.py`, `sieve-rays-512.py`, `rational-address-margin.py`, `two-gate-extremal-rays.py`, `sieve-gate-distance.py`, `eight-symbol-labels.py`, `inserted-block-clicks.py`, `sibling-gate-margins.py`, `direction-ergodic-lemmas.py`, `channel-moment-calibration.py`, `completion-second-scale.py`, `online-reader-memory.py` and `unordered-record-posterior.py` use only the Python standard library. The other programs need python-flint 0.9.0, and `erased-frame-candidates.py`, `gate62-orientation-tolerance.py`, `zero-tail-hit-probability.py`, `uniform-zero-frame-cutoff.py`, `ray-minimum-positions.py`, `ray-threshold-minimum.py`, `periodic-block-tails.py`, `blind-readings.py` and `touching-cell-copies.py` load files from `../replay/`. Each prints `PASS <n> checks` and exits with status 0 when all checks pass.

```sh
python3 experiments/quantum-geometry/ch30-s12-notes/tetrahedral-gate-weights.py
python3 experiments/quantum-geometry/ch30-s12-notes/erased-frame-candidates.py
python3 experiments/quantum-geometry/ch30-s12-notes/gate62-orientation-tolerance.py
python3 experiments/quantum-geometry/ch30-s12-notes/zero-tail-hit-probability.py
python3 experiments/quantum-geometry/ch30-s12-notes/uniform-zero-frame-cutoff.py
python3 experiments/quantum-geometry/ch30-s12-notes/zero-block-phase-reader.py
python3 experiments/quantum-geometry/ch30-s12-notes/quaternion-probe-overlap.py
python3 experiments/quantum-geometry/ch30-s12-notes/ray-minimum-positions.py
python3 experiments/quantum-geometry/ch30-s12-notes/erased-middle-example.py
python3 experiments/quantum-geometry/ch30-s12-notes/three-outcome-integer-amplitudes.py
python3 experiments/quantum-geometry/ch30-s12-notes/mod49-sieve-memory.py
python3 experiments/quantum-geometry/ch30-s12-notes/robin-domain-reader.py
python3 experiments/quantum-geometry/ch30-s12-notes/lcm-plateau-records.py
python3 experiments/quantum-geometry/ch30-s12-notes/lcm-endpoint-margins.py
python3 experiments/quantum-geometry/ch30-s12-notes/tail-count-register.py
python3 experiments/quantum-geometry/ch30-s12-notes/ray-threshold-minimum.py
python3 experiments/quantum-geometry/ch30-s12-notes/ordered-reading-expectation.py
python3 experiments/quantum-geometry/ch30-s12-notes/layer-second-order-readings.py
python3 experiments/quantum-geometry/ch30-s12-notes/two-gate-residues.py
python3 experiments/quantum-geometry/ch30-s12-notes/periodic-block-tails.py
python3 experiments/quantum-geometry/ch30-s12-notes/erased-window-readers.py
python3 experiments/quantum-geometry/ch30-s12-notes/valuation-gamma-code.py
python3 experiments/quantum-geometry/ch30-s12-notes/edge-erasure-readers.py
python3 experiments/quantum-geometry/ch30-s12-notes/blind-readings.py
python3 experiments/quantum-geometry/ch30-s12-notes/gate41-endpoint-steps.py
python3 experiments/quantum-geometry/ch30-s12-notes/fair-stream-truncation.py
python3 experiments/quantum-geometry/ch30-s12-notes/independent-frame-peaks.py
python3 experiments/quantum-geometry/ch30-s12-notes/touching-cell-copies.py
python3 experiments/quantum-geometry/ch30-s12-notes/two-frame-distance.py
python3 experiments/quantum-geometry/ch30-s12-notes/row-marker-certificates.py
python3 experiments/quantum-geometry/ch30-s12-notes/crossing-clock-decoder.py
python3 experiments/quantum-geometry/ch30-s12-notes/deeper-layer-tolerance.py
python3 experiments/quantum-geometry/ch30-s12-notes/eventual-index-agreement.py
python3 experiments/quantum-geometry/ch30-s12-notes/algebraic-limit-cutoff.py
python3 experiments/quantum-geometry/ch30-s12-notes/endpoint-index-memory.py
python3 experiments/quantum-geometry/ch30-s12-notes/separation-bits.py
python3 experiments/quantum-geometry/ch30-s12-notes/sieve-rays-512.py
python3 experiments/quantum-geometry/ch30-s12-notes/rational-address-margin.py
python3 experiments/quantum-geometry/ch30-s12-notes/two-gate-extremal-rays.py
python3 experiments/quantum-geometry/ch30-s12-notes/sieve-gate-distance.py
python3 experiments/quantum-geometry/ch30-s12-notes/eight-symbol-labels.py
python3 experiments/quantum-geometry/ch30-s12-notes/gate-one-frame-offsets.py
python3 experiments/quantum-geometry/ch30-s12-notes/inserted-block-clicks.py
python3 experiments/quantum-geometry/ch30-s12-notes/identity-terminal-frames.py
python3 experiments/quantum-geometry/ch30-s12-notes/sibling-gate-margins.py
python3 experiments/quantum-geometry/ch30-s12-notes/shortest-calibration-record.py
python3 experiments/quantum-geometry/ch30-s12-notes/direction-ergodic-lemmas.py
python3 experiments/quantum-geometry/ch30-s12-notes/running-divisor-maximum.py
python3 experiments/quantum-geometry/ch30-s12-notes/channel-moment-calibration.py
python3 experiments/quantum-geometry/ch30-s12-notes/completion-second-scale.py
python3 experiments/quantum-geometry/ch30-s12-notes/online-reader-memory.py
python3 experiments/quantum-geometry/ch30-s12-notes/unordered-record-posterior.py
python3 experiments/quantum-geometry/ch30-s12-notes/slot-record-critical-rate.py
```

The gate-62 program reruns the enumeration of `../replay/robin-gate62-margin-switch.py` and takes about a minute. That replay in turn loads `../replay/blueprint-eight-state-recovery.py`, which loads `../replay/first-frame-qubit-minimum.py`; all three are the files of commit `9ee359646496166b2278847b5f5187c757346ee8` of this repository. `blind-readings.py` and `row-marker-certificates.py` take about ten seconds each. `endpoint-index-memory.py` takes about a minute. `direction-ergodic-lemmas.py` and `slot-record-critical-rate.py` take about ten seconds each. The others finish in a few seconds.
