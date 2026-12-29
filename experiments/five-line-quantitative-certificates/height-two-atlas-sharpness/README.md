# Exact height-two plane atlas criteria and sharp chart-count families

Two standalone exact replays accompany the written proof. Run from this directory:

```sh
node exhaustive-coordinate-orders.js
python sharpness-families.py
```

The first is the original literal finite exhaustive checker, independently rerun. It enumerates both coordinate orders and compares actual whole-poset tightness with the augmented consecutive-ones criterion on all 682 incidence matrices of sizes one to three by one to three. It checks 37,448 prescribed tight subsets and verifies all 37,400 positive integer witnesses.

The second checks the new all-parameter sharpness family on small parameters, using literal neighborhoods, full-poset dominance and integer coordinates. Expected exact output: 6,294 three-element restrictions, 636 four-element exclusions, 116 integer chart certificates, 16,124 point checks.

These are finite supplementary controls; the all-size characterization and both sharpness bounds are established in the written general proof, not extrapolated from the tests.

The published graph-incidence result is credited to Felsner–Hodor–Ortali–Wolff, [Navigating Posets with Few Maps](https://arxiv.org/html/2605.20877v3), Theorem 4 and Lemmas 4.22/4.24. The consecutive-ones decision algorithm is due to [Booth–Lueker](https://doi.org/10.1016/S0022-0000(76)80045-1). The exact library definition is specialized to word posets in [ChartCounting](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Combinatorics/Poset/AtlasThickness/ChartCounting.lean), blob bcc236c211e442c20fc3a590124e36c0584f63fb. The related requests #4329 and #4330 remain distinct; there is no native Lean or worldwide priority claim.
