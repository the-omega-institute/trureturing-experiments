# Degree-30 Pell loss coefficient

Fix the native gate addresses at trureturing revision
`33b070763fe518b562f133e8d4abe9b2ea54f734`, the pure seed with ray
$((2,1,1,-2))$, the reader $ZZ+ZX+XZ-XX$, and the shared retention
$1-\eta$ of each finite word. The two loss infima have the same next
coefficient
$$
P_{30}(\eta)=P_{29}(\eta)+\frac{8016236108369590087780261379981}{2^{86}}\eta^{30}.
$$
The lower remainder $O(\eta^{31})$ is uniform over all finite words.
For each sufficiently small positive real $\eta$, an addressed word
with positive reader value and length less than $31/\eta$ gives the
matching upper remainder. The fixed-strength global crossing stays open.

The degree-15 term of the earlier phase target requires a correction of
$1/(15\cdot 2^{50})$. The two exact calculations retain the common
degree-29 loss prefix, agree on the recentered phase, and compare all
31 loss coefficients and the original execution streams.
[Model source](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/Klein64NineMatrixSquare.lean) ·
[Issue discussion](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7723806020)

Run with CPython 3.11.2 from a checkout or extracted replay package. Use
the output directory of the [degree-29 replay](../twenty-ninth-order/README.md).

~~~sh
python3 -EBS replay.py new-output --c29-receipts path/to/degree-29-output
~~~

The command reconstructs the original source, inputs, proofs and streams
under `new-output/originals`. It saves the fresh streams under
`new-output/runs` and the reconciled coefficients in
`new-output/summary.json`. The lower calculation used a different
invocation schema. Its original receipt is retained and the replay records
its digest alongside the fresh run.
