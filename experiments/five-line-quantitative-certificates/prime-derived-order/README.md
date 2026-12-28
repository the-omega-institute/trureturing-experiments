# Exact class-two cyclic-prime-derived both-order product controls

Run with Python 3 and SymPy:

```sh
python prime-derived-order-replay.py
```

Exact literal group laws, including central carry, class-two commutators, symmetrized odd-prime groups, characteristic-two quadratic correction, and central direct products. The replay checks the explicit obstruction identity on each literal pair and computes integer rectangle-lattice Smith factors on groups up to order 32. It also checks a literal 3-vertex D8 graph with both single and double oriented edge words.

Expected final summaries (group-by-group outputs omitted):

```
{'groupChecks': 16, 'actualWordPairs': 124978, 'commutativePairs': 124978, 'snfPanels': 9, 'snfCols': 4351}
{'graphCols': 512, 'graphRank': 49, 'graphTorsion': [2, 2, 2, 2, 2, 2, 2, 2]}
{'noncyclicCases': 4, 'noncyclicPairs': 13634, 'noncyclicSNF': 2}
```

The companion written proof in trureturing-source-theories `docs/develop/theory/PRIME_DERIVED_ORDER_OBSERVATION.md` gives a complete signed integer compatibility theorem for every finite nonabelian class-two group with cyclic prime-order derived subgroup, and extends it to arbitrary mixed orientation graph observations. D8/Q8, Heisenberg/modular27, and full complex and real Pauli groups are explicit examples. General proof independently audited PASS and independent full original replay passed; extra noncyclic-center controls passed author replay. No nonnegative completion, density-matrix or channel claim. These exact finite tests are not substitutes for the general proof or native Lean checks.
