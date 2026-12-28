# Golden WSS tame-class tower and monogenic presentation controls

Exact integer and rational replay companions for the written extension of the golden signed residue measure to the ordinary tame \\(\\chi_5\\omega\\)-component of the cyclotomic class tower. The parent mathematical suppliers are [GoldenCyclotomicDescent (#46914)](https://github.com/the-omega-institute/trureturing/pull/46914) and [GoldenAnalyticMoment (#47801)](https://github.com/the-omega-institute/trureturing/pull/47801). The complete field-level argument uses classical Mazur–Wiles and Ferrero–Washington theorems; these scripts check exact finite arithmetic, rather than replacing that argument.

Run from this repository root with Python 3.8 or later (standard library only):

```sh
python experiments/five-line-quantitative-certificates/dec29-wss-tame-tower/tame-tower-replay.py
python experiments/five-line-quantitative-certificates/dec29-wss-tame-tower/monogenic-tower-replay.py
```

The first script checks the signed five-lift CRT measure, Teichmüller/principal-coordinate regrouping and refinement, exact circulant and Sylvester determinant equality, generalized Bernoulli first-layer residues, and finite growth threshold arithmetic. Expected counts:

```text
{'cells': 4074, 'coefficients': 483, 'refinement': 27, 'determinants': 45, 'bernoulli': 18, 'growth': 288, 'rootcontrols': 245, 'synthetic': 64}
```

The second script uses synthetic monic distinguished polynomials to compare the full positive Smith-exponent vector of a companion-matrix quotient with that of its cyclic circulant presentation. It checks generator ranks, finite specialization valuations, exact matrix binomial lift and full invariant-factor shifts. Expected counts:

```text
{'profiles': 32, 'p_rank': 104, 'circulant_smith': 88, 'twist': 104, 'binomial': 64, 'all_smith_shift': 32}
```

All comparisons use exact Python integers or Fraction arithmetic. These are bounded controls for a specified tame class component and synthetic presentations; they do not compute actual class groups, establish a new Wall–Sun–Sun prime, or settle the prime-existence question.
