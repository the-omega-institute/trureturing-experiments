# Three exact upper panels for trial 14.29

Take a Hermitian positive semidefinite Gram on $\mathbb C^5\otimes\mathbb C^5$ with expectation at most one on every unit complex product vector. The hypothesis that its leading five eigenvalues sum to at least $14.29$ is excluded on the closed spread intervals listed below. The program replays three panels of the 14.29 investigation. The whole-spread bound at 14.29 remains open. [Chapter 39 research](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Verified 14.30 whole-spread experiment](../full-spread-1430/proof.md)

| Replay mode | Closed spread interval |
| --- | --- |
| west | $[145291/400000,36323/100000]$ |
| frontier | $[36323/100000,72647/200000]$ |
| east | $[93/250,149/400]$ |

Use the existing fixed-pencil reduction. Keep the top-five positive semidefinite truncation, then choose one coefficient slot of least centered Frobenius spread and keep that choice throughout. With $A=71/500$ the physical spread satisfies $0\le y\le4A$. Here the latitude budget is $25((4A)^2-y^2)/24$. The Chern count provides a marked squared singular value $u$ in this same pencil. Put $R=1-A-y-u+z$ with nonnegative marked trace surplus $z$. The two closed marked domains $R\le u$ and $R\ge u$ retain their common edge and the entire physically admissible fifth square $f$, including zero.

## Exact replay

Run from the experiment repository root with the Python standard library. Each command emits its canonical JSON receipt.

    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/upper-panels-1429/replay.py west
    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/upper-panels-1429/replay.py frontier
    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/upper-panels-1429/replay.py east

The replay uses existing checked source bytes from the 14.30, 14.31 and 14.32 experiments, with exact trial constants and comparisons selected for these panels. It recomputes the two marked roots. Each terminal interval carries either a direct signed reserve or a certified exchange calculation, including its directed witness and completion prices. The determinant phase floors use exact arithmetic. The west and frontier panels use mark $u=26137/100000$ and margin $1/1000000$ in the budget comparison. The positive floors are checked on both endpoint faces of the clipped surplus coordinate. Every split preserves the closed boundary.

The controls at modes west-old-floor, old-phase and constants each retain an explicit unresolved cell when their specified older floor, phase comparison or margin is used. They distinguish the added comparisons from a change of the trial label alone. The east replay is a disjoint panel that checks the underlying marked and exchange comparisons.
