# RT: automatic PSD and sharp two-contact compression of symmetrizable optima

This is the stronger structural extension of [source #1441](https://github.com/the-omega-institute/trureturing-source-theories/pull/1441): arbitrary gauge ties are allowed, and the previous PSD-slack hypothesis becomes a conclusion on the positive-price support. Every diagonally symmetrizable optimum at loss 0<t<1 has local exact product-law moment rank at most two, with one contact sufficient for a constant gauge on the positive-priced face. Exact rational Jensen and derivative checks, group-order checks, and concrete constant-gauge physical dual certificates. The criterion is conditional on diagonal symmetrizability, not unrestricted RT.

Run with standard Python and Node:

```sh
python3 author_replay.py
node independent_replay.js
```

The checks corroborate the independently audited written proofs, not replace them. Author controls: 440 grouped panels, 1,808 groups, 651 spanning groups, 1,869 ties, 14,464 derivative identities, 3,520 Jensen inequalities, 21,507 intermediate tests, 300 exact heterogeneous constant-gauge physical cap optimum certificates and 10,302 price/route comparisons. Independent BigInt exact replay: 500 synthetic algebra panels, 18,670 group interval pairs, 4,218 compressed derivative/strict excess identities and 56,017 Jensen tests including equal gauges. These are algebra controls, not sampled feasible optima. Independent review also verifies the strict copositive interior-zero argument and tied endpoint ordering.