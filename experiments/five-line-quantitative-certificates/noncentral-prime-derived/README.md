# Exact noncentral prime-derived both-order controls

Run with Python 3 and SymPy:

```sh
python noncentral-prime-derived-replay.py
```

Literal semidirect group laws F_p ⋊ A with nontrivial conjugation, including nonsplit central lifts of the action quotient and noncyclic abelian complements. Complete rectangle lattice integer HNF/SNF for manageable groups and literal conjugacy/abelianization checks in larger groups. S3 mixed single/double orientation triangle verifies the independent network consequence.

Expected summaries (group-by-group outputs omitted):

```
{'groups': 17, 'literalPairs': 54888, 'snfGroups': 12, 'snfCols': 6979}
{'graphCols': 216, 'graphRank': 37, 'graphTorsion': [2, 2, 2]}
```

Companion written proof in trureturing-source-theories `docs/develop/theory/NONCENTRAL_PRIME_DERIVED_OBSERVATION.md` gives the complete signed integer both-order theorem for every finite group with prime-order noncentral derived subgroup. Together with class-two prime-derived #1479, this classifies all finite prime-derived groups: no extra opposite-order torsion in the noncentral case, explicit extra central-order obstruction in the class-two case. Independent general proof and full replay PASS. No nonnegative completion or native certification claim.
