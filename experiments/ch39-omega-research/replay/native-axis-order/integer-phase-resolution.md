# The integer resolution threshold for rare axis returns

Use the lexicographic preparation with return first and the common continuation second. Six equal initial pair cells are refined for \(n\) independent decisions with return probability \(r\). Write \(S_{n,r}(D)\) for the worst total-variation error of the entire word readout when the input phase has circular interval discrepancy at most \(D\). At \(nr\to\lambda>0\), a nonintegral limit of \(\log(1/D)/\log(1/r)\) gives a Poisson tail. At an integer limit the subpower factor can matter. [Layer bounds for rare histories](rare-phase-resolution.md)

Fix an integer \(k\ge1\) and suppose \(r\downarrow0\), \(nr\to\lambda>0\), and \(D/r^k\to c\in(0,\infty)\). If \(Z\) has Poisson mean \(\lambda\), then
\[
 \lim S_{n,r}(D)
 =\Pr(Z>k)+\Pr(Z=k)\min(1,6c e^\lambda).
\]
Thus at resolution \(D\sim cr^k\), the fraction of the critical atom included in the worst error increases linearly up to \(c=e^{-\lambda}/6\). The argument uses the actual order of the half-open cells.

## Isolation of the critical words

Write \(p_j=r^j(1-r)^{n-j}/6\), the Haar mass of each word with \(j\) returns. Words with \(j=k\) are called critical here. There are \(N=6{n\choose k}\) of them. Let \(H_k=\Pr\{\mathrm{Bin}(n,r)>k\}\) be the total finer mass. The elementary sum of the individual cell deficit bounds gives
\[
 S_{n,r}(D)\le H_k+N\min(D,p_k)+6D\sum_{j<k}{n\choose j}.
\]
Its last term is \(O(r)\) in this regime.

For the lower bound, use the [exact circular run formula](phase-word-horizon.md): for a choice of selected cells the sum of \(\min(D,\text{run length})\) over its maximal cyclic runs is attainable as a lower bound on worst total variation. In each initial pair cell encode decisions by bit 0 for a return and bit 1 for the common continuation. They occur in increasing binary order. Keep a critical word as a singleton run whenever its two last bits are 11. Its predecessor ends in 10 and has \(k+1\) zeros. Its successor replaces the last 0 by 1 and a suffix of at least two 1s by 0s, so it too has at least \(k+1\) zeros. A critical word contains at least one 0 and the trailing 11 ensures that its neighbors stay in the same initial cell. Exclude these two neighbors. This isolates \(G=6{n-2\choose k}\) good critical cells at a cost of at most \(2G p_{k+1}\) in finer mass for \(r\le1/2\). Omit the other critical cells and all cells below layer \(k\).

Inside each still available stretch of finer cells, scan in order and keep cells until the next would push the current run above \(D\). Omit that next cell and resume with an empty run. Each fine cell has mass at most \(w=p_{k+1}\). For \(D>w\), each omission in this scan follows a disjoint run of mass greater than \(D-w\). Its total omitted mass over all stretches is therefore at most \(w/(D-w)\). The no-return word provides a cut of the circle. Every retained fine stretch contributes its full mass to the run formula, and each retained critical singleton contributes \(\min(D,p_k)\). In particular
\[
 S_{n,r}(D)\ge H_k+G\min(D,p_k)-2G w-\frac{w}{D-w}.
\]
Here \(N-G=O_k(n^{k-1})\), \(w=O(r^{k+1})\), and \(D\sim cr^k\). The two bounds differ by \(O(r)\) with constants bounded along the specified scaling. Finally \(Np_k\to\Pr(Z=k)\), \(H_k\to\Pr(Z>k)\), and \(D/p_k\to 6ce^\lambda\).

The [rational certificate](integer-phase-resolution.py) constructs the selected cyclic runs, checks both immediate neighbors of each critical singleton, and compares the resulting exact run value with the two bounds. It also computes bounds directly by layer counts at depths up to 1,024. The critical interpolation describes the worst phase measure compatible with the discrepancy budget. The actual zero-ordinate phase law has its own error within that budget.
