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

## Running the programs

Use Python 3.10 or later. All programs except one need only the standard library.

~~~sh
cd experiments/quantum-geometry/klein64-path-sampling-notes
for f in feedback-tree-copies compatible-table-purity independent-table-collision \
         correlated-table-collision fixed-circle-rational-points mirror-law-dimension \
         ambient-frame-orbits; do python3 $f.py || break; done
~~~

`irrational-collision-minimum.py` needs python-flint 0.9.0 and SymPy and runs in about half a minute.

~~~sh
python3 -m pip install python-flint==0.9.0 sympy
python3 irrational-collision-minimum.py
~~~

A program prints one line for every check, ends with `PASS <n> checks` and exits with a non-zero status at the first failure.
