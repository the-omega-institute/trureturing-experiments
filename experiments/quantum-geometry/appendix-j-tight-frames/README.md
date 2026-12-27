# Seven-slot tight frames in three dimensions

Notes and programs for Appendix J.3.2 of the quantum-geometry book (seven-slot tight frames with retention $97/195$, four anchors of squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$). Each program uses exact arithmetic, prints one line per check and ends with `PASS <N> checks`; it exits with a nonzero status on a failed check. `seven_slot.py` holds the anchors and the shared helpers and needs only the standard library. `four_cycle.py` holds the function ring of the anchor curves and needs [python-flint](https://pypi.org/project/python-flint/) 0.9.0; programs that need it are marked (flint).

| Note and program | Book section | Result | Checks |
| --- | --- | --- | ---: |
| [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md), [.py](odd-prime-metric-obstructions.py) | proof of `prop-seven-slot-four-cycle-metric`, first and third paragraphs | An anisotropic odd prime forces $3e\equiv7k\pmod p$, which leaves only $2$ or $7$ as the finite ramified prime; at $4553453$ and $179$ an odd-valuation norm line excludes four determinant classes. | 63 |
| [reversed-leaf-circles.md](reversed-leaf-circles.md), [.py](reversed-leaf-circles.py) | proof of `prop-seven-slot-leaf-family`, paragraph on the three reversed circles | The three reversed metrics ramify at $181,19,2$; the first two admit no rational table, and on the third the completing lines have norm classes $\{1,5,2\}$ or $\{1,5,10\}$ in $\mathbb Q_2^\times/\mathbb Q_2^{\times2}$. | 61 |
| [rational-four-cycle-tables.md](rational-four-cycle-tables.md), [.py](rational-four-cycle-tables.py) (flint) | proof of `prop-seven-slot-four-cycle-rational-table`: missing entries, recovery of lines, zero readings, sign orbits, local parity | In a rational table the two missing signed entries are rational; four readings recover each completing line; at most one of the $21$ inner products vanishes; there are $64$ Gram preimages; only finitely many anchors extend. | 396 |
| [four-cycle-branch-classification.md](four-cycle-branch-classification.md), [.py](four-cycle-branch-classification.py) (flint) | proof of `prop-seven-slot-four-cycle-metric`, second paragraph and the class lists of the third | The common metric is similar to $\langle1,7,7\rangle$, and five of the $24$ branches remain with $b$ in an explicit list. | 28 |
| [reversed-square-class-cover.md](reversed-square-class-cover.md), [.py](reversed-square-class-cover.py) (flint) | proof of `prop-seven-slot-four-cycle-metric`, the independent check on missing edges $12,34$ with scale one and $g_{24}$ reversed | At most $112$ triples of square classes remain, and congruences at $2,3,13,19$ exclude $74,32,3,3$ of them. | 10 |
| [two-address-fibres.md](two-address-fibres.md), [.py](two-address-fibres.py) | proof of `prop-seven-slot-four-cycle-rational-table`, the eight-point fibres of two readings | On all $24$ branches and both orders a residue fibre has eight ordered completions with distinct second readings, so each reading has degree eight over the other. | 48 |
| [single-reading-real-fibres.md](single-reading-real-fibres.md), [.py](single-reading-real-fibres.py) (flint) | proof of `prop-seven-slot-irrational-counts`, last paragraph, and its table | With one squared reading $r$ of anchor $i$, the number of real tables changes only at $0$ and two positive critical values, with the counts of the table. | 18 |

Run from the repository root, for example:

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/odd-prime-metric-obstructions.py
python3 experiments/quantum-geometry/appendix-j-tight-frames/reversed-leaf-circles.py
```
