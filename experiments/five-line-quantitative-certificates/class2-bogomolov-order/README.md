# Exact general class-two both-order observation and Bogomolov controls

Run with Python 3, NumPy and SymPy installed:

```sh
python class2-bogomolov-order-replay.py
```

This tests actual finite central-extension group multiplication, the universal alternating wedge quotient S, its commuting-wedge relations, and the twisted group abelianization H. Exact signed paired-rectangle matrices are reduced by unimodular ±1 pivots with checked bounded integers, followed by integer Hermite/Smith normal form of the residual. No floating arithmetic is used. Larger examples test all exterior-vector pairs and exact finite abelian presentations; the order512 defect case checks every literal pair and streams all 261,121 rectangle columns over F₂.

Expected final summary lines:

```
{'panels': 12, 'Vpairs': 7500, 'literalPairs': 613860, 'Hpair': 26427, 'snfPanels': 7, 'snfColumns': 10349}
oddDefect Vpairs 6561 G 19683 S 729 K 3 K[2] 1 H 19683 invariants [3, 3, 3, 3, 3, 3, 3, 3, 3]
order4Defect Vpairs 65536 G 262144 S 4096 K 4 K[2] 2 H 524288 invariants [2, 4, 4, 4, 4, 4, 4, 4, 4, 4]
{'defect512RectangleCols': 261121, 'rows': 931, 'rankMod2': 921, 'deficiency': 10}
```

The companion general proof in trureturing-source-theories `docs/develop/theory/CLASS2_BOGOMOLOV_ORDER_OBSERVATION.md` determines the exact both-order signed completion quotient of every finite class-two group, including non-elementary derived subgroups and arbitrary exponent. Its exact index is |G| times the size of the 2-annihilator in the homological Bogomolov multiplier; the canonical extension identifies the full invariant factors. Established group-theoretic machinery is credited to Moravec and prior work. This result concerns signed integer group-word observation records, not nonnegative probabilities or arbitrary quantum state reconstruction. Exact finite tests are corroborating controls, not native Lean kernel certification.

Independent general proof and full replay PASS, including streaming rank and all higher-exponent cases.
