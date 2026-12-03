# A three-draw prior that favors the rare threshold tag

In the marked-ray limiting rank experiment one orientation puts lower spread groups first, and the other reverses the order. Central parity is a threshold bit with clean mark probability 32/64. Marking only the six-word last group gives a second threshold bit with probability 6/64. For each threshold, a forward clean triple consists of zeros followed by ones, with the number of ones binomial with three trials. The reverse law reverses the word. The random permutation of the sample identifiers is ancillary. This model takes the height cutoff to infinity for fixed draw count.

Suppose the observed bits are flipped independently with probability 1/100. Give the forward orientation prior probability 1/301 and the reverse orientation 300/301. For forward likelihood $P(y)$ and reverse likelihood $P(y^{\rm rev})$, the minimum error is $\sum_y\min(P(y),300P(y^{\rm rev}))/301$. The optimum for the central parity tag has error $1/301$. The last-group tag has strictly smaller error $2047541261/616448000000$. Their difference is $458739/616448000000$.

The Lean module uses mark counts 16 and 3 on the common denominator 32. It explicitly multiplies the three binary-channel likelihoods, mixes the four threshold words with their binomial weights, reverses each of the eight observed triples, and takes the smaller prior-weighted integer likelihood. Each forward law has total mass 32,768,000,000 before normalization. The parity and last-group error numerators in these units are 32,768,000,000 and 32,760,660,176. The five kernel roots certify both totals, the two losses, and the positive difference of 7,339,824. The mapping from the rank model to the two binomial threshold laws is the model argument above.

This gives a finite decision problem where parity cannot statistically simulate the last-group tag. At equal priors parity is the uniquely optimal native tag up to bit complement for three draws. [Equal-prior integer certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/f5756eb75b672022aed45809b086b18cfa389fe4/experiments/ch39-omega-research/replay/native-axis-order/noisy-binary-tag-all-noise.md)

## Strict replay

Use the strict libraries of trureturing commit `3c2b40898227cb21e1bb59aaa3060dec83c488d8` and Lean 4.35.0. Set `PROOF_DIR` to this source directory and `TRURETURING_DIR` to the checkout containing the prepared libraries.

```sh
result_dir="$(mktemp -d)"
strict_lib="$TRURETURING_DIR/.lake/build/omega-strict/lib/lean"
hosted_lib="$TRURETURING_DIR/.lake/build/lib/lean"
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaNoisyRankPrior.olean" "$PROOF_DIR/OmegaNoisyRankPrior.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayNoisyRankPrior.lean" "$result_dir:$strict_lib"
```

The roots `parityMass`, `rareMass`, `parityLoss`, `rareLoss`, and `priorGap` in `Omega.NoisyRankPrior` replay in a fresh kernel with 54 transitive declarations, zero axioms, and imports limited to `OmegaInit.Prelude` and the certificate module.
