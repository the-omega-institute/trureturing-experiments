# Degree-31 Pell loss coefficient

Use the fixed native gate alphabet at trureturing revision
33b070763fe518b562f133e8d4abe9b2ea54f734, the seed ray $(2,1,1,-2)$,
the reader $ZZ+ZX+XZ-XX$, and the shared retention $1-\eta$ of each finite word.
Both loss infima have the expansion
$$
P_{31}(\eta)=P_{30}(\eta)+\frac{7364681577585769245479045188563}{2^{85}}\eta^{31},
\qquad I(\eta)=P_{31}(\eta)+O(\eta^{32}).
$$
The lower estimate is uniform over finite word length. For every sufficiently
small positive real $\eta$, the upper construction uses an addressed word with
positive reader value and length below $31/\eta$. Fixed-strength global crossing
remains open. [Issue discussion](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7724109361)

Run with CPython 3.11.2 and the output directory of the
[degree-30 replay](../thirtieth-order/README.md).

~~~sh
python3 -EBS replay.py new-output --c30-receipts path/to/degree-30-output
~~~

The replay reconstructs both original inputs, proofs and process receipts.
It executes both calculations, compares each output stream with its original
and checks all 32 coefficients against each other and the degree-30 prefix.
The summary also records the selected native attachment and exact branch classes.
