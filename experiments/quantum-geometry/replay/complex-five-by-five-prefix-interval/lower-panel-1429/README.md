# Exact lower panel for trial 14.29

This MODEL experiment excludes a closed lower-spread panel of the complex five-mode Gram trial at 14.29. The Gram is positive semidefinite on $\mathbb C^5\otimes\mathbb C^5$, with expectation at most one on every unit complex product vector. Under these premises and the fixed least-spread pencil reduction, a sum of the five largest Gram eigenvalues of at least $1429/100$ is impossible on $[48437/200000,24219/100000]$. [Chapter 39 research](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Whole-spread result at 14.30](../full-spread-1430/proof.md)

Run the replay from the experiment repository root using the Python standard library.

    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/lower-panel-1429/replay.py

The program fixes $A=71/500$, chooses the marked squared singular value $u=65441/200000$, and reconstructs the two roots for $R=1-A-y-u+z$, where $z$ is the marked trace surplus. Both closed branches contain the shared boundary $R=u$. Their fifth-square range starts at zero. A separate packing bound excludes the region above the verified cutoff.

The direct signed comparison and the coupled witness-completion calculation reconstruct 2,455 terminal leaves. An independent pass checks the chronological tree, recalculates its comparisons and phase floors, and verifies the $f=0$ faces and moving $R=u$ seam on both branches. The receipt agrees byte for byte with the original exact panel. The verifier reuses source-pinned functions from the neighboring Gram experiments and recalculates each result with the stated trial constants. The 14.29 whole-spread question remains open.
