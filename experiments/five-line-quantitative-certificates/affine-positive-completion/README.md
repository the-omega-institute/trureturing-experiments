# Exact affine line-direction positivity and mixed dihedral coset controls

Run with Python 3, NumPy and SymPy:

```sh
python affine-positive-completion-replay.py
```

Checks actual finite-field line observation rank, modular rank and exact Smith invariants, backprojection, anchored signed lift, integral assignment certificate, and literal dihedral four-word readouts on rotation/reflection coset support. Exhaustive mixed D6 masses 0–5 and D10 masses 0–3 compare the entire set of moment-compatible positive candidates against attained nonnegative integer words. Exact arithmetic (integer, modular and rational Fraction), no floating optimization.

Expected summary lines:

```
{'rankPanels': 340, 'smithPanels': 131}
{'signedPanels': 1440, 'positive': 734, 'negative': 706, 'canonChecks': 58560}
{'candidateChecks': 1808360, 'signedCandidates': 22038, 'feasibleCandidates': 5278, 'attainableWords': 5278}
D10 signed but no positive 1 (2, 0, 1, 4, 3)
{'literalGroupCells': 83}
```

The 1,808,360 count accounts all equal-total marginal tuples combinatorially; the exact congruence-filtered candidates receive the positivity test. The companion written theorem in trureturing-source-theories `docs/develop/theory/AFFINE_POSITIVE_OBSERVATION_COMPLETION.md` classifies nonnegative cone facets and signed/integer completion for at most two omitted affine directions. D6 and D10 restricted mixed-coset four-word records have exactly 9/120 facets and normality relative to their own signed lattice, not the full unrestricted group lattice. Independent proof/full base replay PASS; literal group graph checks added and author final rerun PASS. Established finite Radon, Birkhoff assignment and abelian phylogenetic tripod normality credited; no claim of unrestricted dihedral normality or native closed-form certification.
