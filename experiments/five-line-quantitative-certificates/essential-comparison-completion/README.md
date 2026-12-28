# Exact essential comparison graph controls

Run `node independent-replay.js` (standard Node.js runtime, no external packages).

This exact independent replay tests the successor to source-theories [#1430](https://github.com/the-omega-institute/trureturing-source-theories/pull/1430) and native predecessor [#47829](https://github.com/the-omega-institute/trureturing/pull/47829), which is pending CI. It compares essential-edge universality against literal code-fibre connectivity, including forced atoms when some axis capacities are one, checks the exact minimum spanning tree plus cheapest-crossing acquisition formula against exhaustive small graph subsets, verifies minimal-cylinder robust shortest-path radii and tight signed-difference potentials, and exhaustively checks the one-cut compression / unique median property of majority-closed Boolean supports of dimension at most four.

Exact output:

```
supports: 4946, fullEssential: 4946, missingWitness: 36478
projectionChecks: 74376, robustChecks: 8708, potentialChecks: 1262668
mstPanels: 300, mstGraphs: 110546, signedChecks: 358520
medianSupports: 4356, medianPairs: 60389, medianTriples: 967402, compressed: 14244
```

All arithmetic is integer and all graph tests are literal finite controls. They corroborate the new written theorem and separate native candidate, not a general kernel certificate. They concern same-code comparisons, not unrestricted cross-code inference or stochastic noise.
