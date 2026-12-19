# Replay of the worked ledgers in §38.33–§38.41

Sections 38.33 to 38.41 of *Geometric Intuition for Quantum Computing* each carry two theorem boxes that cite frozen Lean declarations. The rest of each section states its own results in definitions, examples and remarks: worked ledgers, counts, ranks, hexadecimal codes and small tables, marked in the book as model statements or hand derivations. These nine programs recompute every such statement that a finite exact computation can decide and compare the result with the value printed in the book. [Question and record](https://github.com/the-omega-institute/trureturing-books/issues/10906)

The expected values were read from the Chinese edition at book commit [`e75c6710`](https://github.com/the-omega-institute/trureturing-books/tree/e75c6710850e325547b3de018161b300a441a52c/books/quantum-geometry/zh). All 1180 checks agree with the book.

## Running

Run from the repository root. The programs use only the Python standard library and read no files. They were run with Python 3.13.

```sh
python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s33.py
```

To run all nine and stop at the first failure:

```sh
for n in 33 34 35 36 37 38 39 40 41; do python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s$n.py > /dev/null || { echo "s$n failed"; break; }; done
```

Each program prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`. The last line is `<N> checks, <F> failures`. The exit status is 1 when any check fails.

| Program | Section | Main objects | Checks | Time |
| --- | --- | --- | ---: | ---: |
| `s33.py` | §38.33 | radix tower 2, 4, 16 and 8, 64, 4096; relative trace kernel of $\mathbb F_{16}/\mathbb F_4$; the two 12-bit codes `T_pair` and `T_axis`; denominator of $B_{12}$ | 159 | 15 s |
| `s34.py` | §38.34 | 4 × 4 torus and Klein bottle, integer and mod 2 homology; throat monodromy 512 + 3584; vierbein and Dirac counts; Pati–Salam and so(10) charge multisets | 157 | 1 s |
| `s35.py` | §38.35 | $\mathbb F_{16}$ traces; five-ring 64-bit packing; 512 and 4096 predecessor counts; chair tiling of the 56-cell skeleton | 131 | 3 s |
| `s36.py` | §38.36 | sedenion cross-shell pairs, 22 of rank 16 and 42 of rank 12; 84 singular elements and 336 ordered zero products; Liouville, Choi and tensor-cube ranks | 196 | 28 s |
| `s37.py` | §38.37 | static 64 and dynamic 4032 sectors; 64, 448, 448, 3136 split; subspace lattice of a qubit; Klein negation; octonion and sedenion products | 121 | 4 s |
| `s38.py` | §38.38 | cube $\{0,1\}^3$, flips and carries; exponent identities; flattening maps on 64 and 4096 states | 88 | 0.1 s |
| `s39.py` | §38.39 | 64-bit board operations; 3-smooth numbers; six-fraction FRACTRAN multiplier; Zeckendorf states; PrimeZeck64 streams | 116 | 11 s |
| `s40.py` | §38.40 | quotient–remainder machine examples; parity clause counts; the 32-clause formula with unique solution 42; 64-bit instruction fields | 101 | 2 s |
| `s41.py` | §38.41 | six axis masks and the logic-net predicate; prime-mask wave scheduler; exact 2-jet curvature; octree broad phase; ZigZag and PrimeZeck64 streams | 111 | 2 s |

## What is not replayed

The two theorem boxes of each section are checked by the Lean kernel and are outside this replay. Model interpretations, literature attributions, open problems and the interactive pages are also outside it. Each program lists in its docstring what it covers.

## Conventions

The book fixes $\mathbb F_{16}=\mathbb F_2[\zeta]/(\zeta^4+\zeta+1)$. The absolute trace then equals bit 3 of the nibble. With the other primitive quartic $\zeta^4+\zeta^3+1$ that reading fails, so the trace statements depend on the stated modulus.

Bit 0 of a word is its least significant bit. A 64-cell board uses index $8\cdot\text{macro}+\text{micro}$, as in §38.39. The statement in §38.41 that byte $m$ of the board is octant $m$ holds for this layout.

`s33.py`, `s36.py` and `s37.py` run the octonion and sedenion checks under two Cayley–Dickson doublings, $(a,b)(c,d)=(ac-d^*b,\ da+bc^*)$ and $(ac-db^*,\ a^*d+cb)$. The 22 and 42 rank split, the 84 singular elements and the 336 ordered zero products are the same under both. The Fano triples and structure signs are checked under the first doubling, which is the one the book fixes.

## Samples and additions

A few checks are seeded samples and say so in a label or comment: norm multiplicativity of the octonions, the involution test on random 64-bit words, and the zero net flux for symmetric weights. They support the stated identity on the sampled inputs and do not prove it. The tensor-cube ranks 1728, 512 and 4096 in `s36.py` are computed for the witness element, the witness pair and one full-rank pair.

Two results go beyond the book. `s39.py` checks that the FRACTRAN multiplier sends $2^a3^b$ to $5^{ab}$ in $3ab+2a+b$ steps for $0\le a,b\le 6$; the book states the case $a=2$, $b=3$ with 25 steps. `s35.py` enumerates the chair tilings of the 56-cell skeleton and prints their number, 1, as an information line.
