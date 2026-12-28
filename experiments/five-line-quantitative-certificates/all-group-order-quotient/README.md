# Exact all-finite-group both-order signed observation quotient controls

Run using Python 3, NumPy and SymPy:

```sh
python all-group-order-quotient-replay.py
```

Checks literal finite group products, actual conjugacy classes, commutator group and gamma3, abelianization coordinates, commuting wedge quotient, paired commutator subgroup, graph relation with class-two quotient, normalized conjugator-invariant obstruction, literal four-word identities, exact Smith factors by bounded integer unit pivots and SymPy HNF/SNF residual. No floating arithmetic.

Expected summary:

```
{'groupPanels': 14, 'literalPairs': 37336, 'smithPanels': 12, 'smithCols': 15100}
class2quotient C8rtQ8 {'G': 32, 'W': 4, 'gamma3': 1, 'V': [2, 2, 2], 'S': 4, 'K': 1, 'K2': 1, 'S_of_class2quotient': 4, 'H': [2, 2, 2, 2, 2], 'conj': 14, 'literal_pairs': 1024, 'smithCols': 961}
```

The nonclass2 order64 C8⋊Q8 group (primary topology object Ángel–Samperton–Segovia–Uribe arXiv2111.02693 §6.1) has H=C2^6 instead of the class2 quotient's C2^5: actual commuting lifts matter. A5's paired lattice saturates, and the direct-product examples corroborate the group functor property. Larger groups >64 only finite word and subgroup/obstruction checks, no entire SNF claim.

The full companion theorem in trureturing-source-theories `docs/develop/theory/ALL_GROUP_ORDER_OBSERVATION_QUOTIENT.md` covers arbitrary finite groups, no nilpotency assumption. Independent proof, primary topology source, and full replay PASS. The formula links actual signed group observation quotient to the image of established Moravec homological Bogomolov machinery in the commuting-wedge quotient, not the entire general multiplier. No positive probability, quantum-state, or native closed-form certification claim.
