# Exact meet-closed sparse marginal and median inverse controls

Run `node meet-marginal-replay.js` and `node median-gate-replay.js` (standard Node runtime, no dependencies).

The first program checks the exact sparse support zeta coordinate characterization for chain products and nondistributive M3 meet-semilattices, literal face marginals, arbitrary face menus, modular ranks, exact integer inversions and compatible extensions. The second exhaustively checks majority-closed Boolean supports through dimension four, pairwise extension and forced labels, exact weighted gates, external nearest-point conflict-graph formula, antichain degree-r ranks and the robust diameter reduction.

Expected exact outputs:
```
supports: 2383, closed: 1253, thresholds: 31639, empty: 6146
transforms: 3759, menuPanels: 5012, rankChecks: 15036, groupChecks: 3759
faceChecks: 31639, extensions: 63242

supports: 65808, closed: 4352, partialChecks: 342288
forcedChecks: 825268, gateChecks: 1207106, externalChecks: 347890
degreeRank: 18596, indGraphs: 1099, diamPairs: 5924293
```

These are exact integer finite controls, not numerical estimates, general proof substitutes, or native kernel certification. The manuscript cites actual protected trureturing #47796 and #47829, and source-theories #1430/#1435. The new native meet-closed face-observer attachment is a separate locally compiled candidate.
