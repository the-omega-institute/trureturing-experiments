# Exact isometric-support block completion controls

Run `node independent-replay.js` (Node.js standard runtime; no external packages).

The replay independently enumerates observed supports on small mixed Cartesian products, tests ambient Hamming geodesicity by literal BFS, verifies every tested box restriction by rook connectivity and compares direct one-coordinate descent. Failed descent yields an explicit Boolean label / Boolean code local-to-global obstruction. For isometric supports it compares literal full code-fibre constancy with independent conflict-graph proper coloring, tests the Ferrers two-axis maximal partial-type formula against brute chromatic number, realizes all graphs up to five vertices as conflict graphs on explicit downset observation supports, and verifies deterministic weighted fibre bounds with integer labels.

Exact output:
```
supports: 5202, isometric: 1572, boxchecks: 206802,
descentChecks: 181233, labelPartitions: 328772, witnesses: 3630,
ferrers: 592, ferrersLabels: 22058, graphs: 1099,
graphPairs: 899110, graphColor: 54253, largedim: 5, robustChecks: 97580
```

Related source-theories manuscript PR #1430 and preceding trureturing native Cartesian box #47817 / full cofactor #47815. These finite exact controls corroborate the written general results and a separate native candidate; running this script is not a general proof, a kernel certification, or an unrestricted stochastic noise experiment. No external data or approximation.
