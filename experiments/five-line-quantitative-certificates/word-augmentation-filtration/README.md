# Exact ordered group-word augmentation filtration controls

Run with Python 3 and SymPy installed:

```sh
python word-augmentation-replay.py
```

This checks literal ordered-product marginals against the exact predicted integer lattice from augmentation ideal powers. Coherent local orders include directed cycles of edge words without a global linear order. The program compares Hermite normal forms, modular ranks, Smith factors, and literal anchored contrasts. The prime cyclic checks use exact ideal multiplication and cyclotomic Smith formula. The D8 both-order test verifies every pair, and the specific 25×25 integer minor with determinant −8 in primitive target coordinates.

Expected final output (intermediate group progress lines omitted):

```
{'panels': 191, 'literalCols': 4608, 'hnfChecks': 191, 'rankChecks': 573, 'snfChecks': 99, 'wordChecks': 6050}
{'primePanels': 126}
{'D8cells': 64, 'D8det': -8, 'D8Smith': [2, 2, 2]}
```

Companion written proof in trureturing-source-theories, `docs/develop/theory/WORD_AUGMENTATION_FILTRATION.md`, extends actual anchored face marginal supplier #47796 and signed two-input group product solver #47855 (native delivery separate). Results concern signed coefficient compatibility; no universal nonnegative completion claim or arbitrary inconsistent-order classification. Classical augmentation ideals, Jennings and prime cyclic arithmetic credited. Independent proof audit passed. These finite exact tests do not replace general proof or native Lean kernel checking.
