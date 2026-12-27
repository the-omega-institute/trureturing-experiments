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

## Kinds of evidence

The notes give written proofs. The programs check the finite cases and the numbers. The values for real amplitudes at $\eta=1/2$ rest on a double-precision eigenvalue computation; all other numbers on sphere areas and Robin margins use Arb ball arithmetic. The counts of states, records and squares are exact integer computations. None of these statements has been checked by the Lean kernel.

## Running

Run from the repository root. `tetrahedral-gate-weights.py`, `zero-block-phase-reader.py`, `erased-middle-example.py`, `three-outcome-integer-amplitudes.py`, `mod49-sieve-memory.py`, `robin-domain-reader.py` and `lcm-plateau-records.py` use only the Python standard library. The other programs need python-flint 0.9.0, and all but `quaternion-probe-overlap.py` and `lcm-endpoint-margins.py` load files from `../replay/`. Each prints `PASS <n> checks` and exits with status 0 when all checks pass.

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
```

The gate-62 program reruns the enumeration of `../replay/robin-gate62-margin-switch.py` and takes about a minute. That replay in turn loads `../replay/blueprint-eight-state-recovery.py`, which loads `../replay/first-frame-qubit-minimum.py`; all three are the files of commit `9ee359646496166b2278847b5f5187c757346ee8` of this repository. The others finish in a few seconds.
