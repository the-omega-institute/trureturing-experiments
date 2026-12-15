# Degree-28 exact Pell replay

In the fixed Pell model, the signed and absolute normalized loss infima over finite native words both have the expansion
$$
P_{28}$\eta$+O(\eta^{29}),\qquad
P_{28}(\eta)=P_{27}(\eta)+\frac{78465481079418551915457511657}{2^{81}}\eta^{28}.
$$

The seed is the normalized projector of $v=(2,1,1,-2)$. The reader is $B=E_{02}+E_{21}+E_{20}-E_{12}$, the native gate set is fixed at revision `33b070763fe518b562f133e8d4abe9b2ea54f734`, and each row uses the same retention $1-\eta$. A row conjugates, dephases in the laboratory basis, squares, and normalizes by trace. The two losses are $1-S/(2\sqrt{2})$ and $1-|S|/(2\sqrt{2})$.

The lower remainder is uniform over all finite words. For each sufficiently small positive real $\eta$, the upper witness has positive score and length below $31/\eta$. The selected positive attachment `[0]^3[8]^23[1,37]` has the zero-gap last 27 rows. The ninth bank leaves a one-sided phase error of order $\eta^{15}$. Its loss cost is $O(\eta^{30})$, and the equal-phase transfer is $O(\eta^{29})$. Fixed-retention crossing and finite attainment remain open.

## Replay

Use CPython 3.11.2 with assertions enabled. From the replay registry, run the launcher with the output directory of the [degree-27 replay](../twenty-seventh-order/README.md).

~~~sh
python3 -B ch39-folded-pell-native-phase/twenty-eighth-order/replay.py \
  'degree 28 receipts' --c27-receipts 'degree 27 receipts'
~~~

The launcher checks the C27 summary hash and reuses the exact original members recorded in the input index. It then executes the archived lower calculation, two upper recurrences, and an independent native and arithmetic check. All four polynomials must agree and extend the verified C27 prefix. A separate run reproduces the preliminary native enclosure assertion at 256-bit rounding. The successful independent check uses 512 bits. Each fresh execution preserves its invocation, input hashes, streams and exit status.

The historical review and both proofs are under `originals/r625/c28-cross-review/` in the generated output. The exact combined result is `summary.json`.
