# Golden nilpotent twist probe exact controls

Replays for the mathematical extension of the ordinary golden tame class component to finite cyclotomic-weight and nilpotent twist probes. Prior protected suppliers [#46914](https://github.com/the-omega-institute/trureturing/pull/46914), [#47801](https://github.com/the-omega-institute/trureturing/pull/47801), and the written class tower in [source #1431](https://github.com/the-omega-institute/trureturing-source-theories/pull/1431) and [depth-one Eisenstein classification #1434](https://github.com/the-omega-institute/trureturing-source-theories/pull/1434) supply the mathematical context.

Run with Python 3.8 or newer, standard library only, from the repository root:

```sh
python experiments/five-line-quantitative-certificates/dec29c-wss-nilpotent-twist/nilpotent-twist-replay.py
```

Expected exact output (integer arithmetic only except exact Fraction valuations):

```text
{'moment_coeff': 144, 'moment_rows': 1396784, 'probe_panels': 750, 'ann_rows': 114210, 'pair_rows': 114210, 'sizes': 750, 'invariant_counts': 1905, 'scalar_formula': 270, 'rank_one_hist': 180}
```

The first part independently compares truncated analytic substitution against finite signed-measure moments at each nilpotent order. The second enumerates annihilators, anti-diagonal orthogonality, ideal cardinalities, invariant-factor counts and weight histograms in synthetic cyclic presentations. These are exact arithmetic controls, not a class-group computation or identification of a new Wall–Sun–Sun prime.
