# Notes on cell sampling, common tables and gate pairs of the Klein64 model

Appendix J.2 and Section 39.11 of *Geometric Intuition for Quantum Computing* study an $8\times8$ density matrix whose 64 entries label the cells of an octant. The notes here contain proofs that the book only summarises. Every note gives its definitions and a written proof. The program with the same name recomputes the numbers and the finite cases. A finite computation checks examples and constants. It does not replace the proof. The two exceptions are the interval certificates for the mirror law and for the collision minimum, where the enclosures are part of the proof.

| Note | Section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [Copies for a feedback tree](feedback-tree-copies.md) | Appendix J.2 | A batch of fixed size needs exactly $\sum_{j<k}2^jm_j+2^{k+1}m_k$ copies. With repeated trials the worst expected number is at least $\sum_{j\le k}4^j+4^k$ and at most of order $(2+4\sqrt2)^k$, or $4^k$ in two special cases. | 20 |
| [Purity of a compatible table](compatible-table-purity.md) | Appendix J.2 | The least purity of a density table that serves all three mirrors is $(47-24\sqrt2)/42$. For dephased integer amplitudes the infimum is about $0.3768061630$. | 18 |
| [Collisions of two independent tables](independent-table-collision.md) | Appendix J.2 | Two independent compatible tables agree with probability at least $2/17$, and exactly fourteen ordered pairs attain this. | 11 |
| [Collisions of correlated tables](correlated-table-collision.md) | Appendix J.2 | With correlated registers a rational state of rank two never collides at depth three, while this is impossible at depths one and two. Rational separable states come arbitrarily close to the minimum over states with positive partial transpose. | 21 |
| [An irrational collision minimum](irrational-collision-minimum.md) | Appendix J.2 | That minimum is irrational, so no rational density matrix attains it. | 16 |
| [Rational points on two circles of closed frames](fixed-circle-rational-points.md) | §39.11.2 | For $1/2<c<1$ there are 23 isolated symmetric closed frames and two circles. The rational frames on the circles are absent, exactly two on each circle, or dense on each circle. | 19 |
| [Dimension of the fair mirror law](mirror-law-dimension.md) | §39.11.2 | The limit law on the mirror has pointwise dimension $s$ with $0.90869876479517\le s\le0.90871136466234$. | 10 |
| [Orbits of gate pairs under ambient frames](ambient-frame-orbits.md) | §39.11.3 | The symmetry group of the 24 Hurwitz units sorts the 2016 exact gate pairs into 28 or 24 classes, and the 576 pairs up to sign into 9 or 8. | 15 |
| [Recovering an erased first frame](erased-first-frame.md) | §39.11.1 | With planar area the best guess of an erased first frame from the full tail succeeds with probability $1/16+(\sqrt[3]2-1)^3/24$; with spherical area the optimum lies in $(0.0396820572,0.0396820588)$, and an eight-level register loses more than $3\times10^{-18}$ against an eight-gate list. | 17 |
| [A finite octant instrument](octant-instrument.md) | §39.11.1 | Four freely chosen directions reproduce the octant measure-and-prepare channel and four are necessary; a fine table needs at most nine entries, and keeping the measurement but preparing table entries loses Bell pass probability. | 10 |
| [Companion returns under the sieve](companion-return-window.md) | §39.11 | Hits of the two companion labelings recur exactly with period $\operatorname{ord}_{3M}(64)$, which has 190,192 decimal digits for the fixed modulus; with the growing modulus each companion hits at most once in $\lfloor t^A\rfloor$ frames. | 7 |
| [Periodic blueprints and the divisibility sieve](blueprint-period-rays.md) | §39.11 | For blueprint periods of at most five frames no zero-gate ray reaches a non-positive Robin margin; the half-word count covers 11,184,810 and 715,827,882 words for four and five frames. | 18 |
| [Memory for the divisibility report](divisibility-memory.md) | §39.11 | Reporting whether one of the three labelled addresses is divisible by odd $M$ needs exactly $M^3/\gcd(M,9)$ states; a reader with confirmation probability $3/64$ needs between 11 and 30 qubits for the large modulus. | 26 |
| [Precision after a known prefix](prefix-precision.md) | §39.11 | Under the Riemann hypothesis, Nicolas's explicit bounds give the precision table, the exact bit counts $214$ and $216$, and the window fractions $80\%$ and $10^{-8}$; the program is `../replay/robin-prefix-precision.py`. | — |

## Running the programs

Use Python 3.10 or later. All programs except three need only the standard library.

~~~sh
cd experiments/quantum-geometry/klein64-path-sampling-notes
for f in feedback-tree-copies compatible-table-purity independent-table-collision \
         correlated-table-collision fixed-circle-rational-points mirror-law-dimension \
         ambient-frame-orbits companion-return-window blueprint-period-rays \
         divisibility-memory; do python3 $f.py || break; done
~~~

`irrational-collision-minimum.py` needs python-flint 0.9.0 and SymPy and runs in about half a minute. `erased-first-frame.py` and `octant-instrument.py` need python-flint 0.9.0 and run in a few seconds; `erased-first-frame.py` also reads `../replay/blueprint-eight-state-recovery.py` and `../replay/first-frame-qubit-minimum.py`.

~~~sh
python3 -m pip install python-flint==0.9.0 sympy
python3 irrational-collision-minimum.py
python3 erased-first-frame.py
python3 octant-instrument.py
~~~

`prefix-precision.md` is checked by `../replay/robin-prefix-precision.py`, which needs python-flint 0.9.0 and runs in a few seconds.

A program prints one line for every check, ends with `PASS <n> checks` and exits with a non-zero status at the first failure.
