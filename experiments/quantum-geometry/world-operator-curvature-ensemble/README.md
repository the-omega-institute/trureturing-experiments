# Pure-ensemble variation of the world-operator pinching budget

Section 39.13 assigns \(B_\eta(P)=1-\operatorname{tr}(D_\eta(P)^2)\) to a pure projector \(P\), where \(D_\eta=(1-\eta)\operatorname{id}+\eta\Delta\) and \(\Delta\) erases off-diagonal entries. For \(0\le\eta\le1\) write \(g=\eta(2-\eta)\). Expansion gives \(B_\eta(P)=g(1-\sum_iP_{ii}^2)\). This experiment compares averages of \(B_\eta\) over different pure preparations of one fixed density matrix.

## Sharp interval on a rank-two support

Let \(V:\mathbb C^2\to\mathbb C^8\) be an isometry. The pure qubit inputs have unit Bloch vectors \(u\), and their eight populations after embedding have the affine form \(b+Au\). The real row vectors of \(A\) are the coefficients of \(X,Y,Z\) from the eight compressed coordinate projectors. Write \(Q=A^\mathsf{T}A\) and let its extreme eigenvalues be \(\lambda_{\min},\lambda_{\max}\). Fix a Bloch mean \(r\) with \(\|r\|<1\). Every finite ensemble with weights \(w_j\) and pure Bloch vectors \(u_j\) of mean \(r\) satisfies
\[
\sum_j w_j \|b+Au_j\|^2
  = \|b+Ar\|^2+\sum_j w_j (u_j-r)^\mathsf{T}Q(u_j-r),
\qquad
\sum_j w_j\|u_j-r\|^2=1-\|r\|^2.
\]
For a unit eigenvector \(n\), the line \(r+tn\) meets the sphere at the two real roots of \(t^2+2t(r\!\cdot\! n)+\|r\|^2-1=0\). With the convex weights that cancel the signed offsets \(t\), their covariance is \((1-\|r\|^2)nn^\mathsf{T}\). Thus two pure states suffice at each endpoint. Mixing the endpoint ensembles fills the interval. At a pure mean the interval collapses. The average budget consequently ranges over
\[
g\left[1-\|b+Ar\|^2-\lambda_{\max}(1-\|r\|^2),\
        1-\|b+Ar\|^2-\lambda_{\min}(1-\|r\|^2)\right].
\]
For \(g>0\) the width vanishes at an interior mean precisely when \(Q\) is a scalar matrix. This computation uses the quadratic geometry of convex and concave roofs on a Bloch ball. [Uhlmann, *Roofs and Convexity*](https://doi.org/10.3390/e12071799)

The complex rank-two calculation allows all pure rays in the support. The replay uses normalized Gaussian-integer seeds for two such supports. At \(r=(3/5,0,0)\) and \(\eta=1/2\), the anisotropic support gives interval \([1731/3200,75/128]\), of width \(9/200\). The isotropic control is \(Q=I_3/18\) and gives the single value \(7/12\), even though the density matrix has rank two. The two directional ensembles use \(X\) eigenstates with weights \(4/5,1/5\) and the \(Z\) chord with weights \(1/2,1/2\) respectively.

## An eight-slot remote-preparation control with real integer seeds

For a nonzero integer vector \(m\), let \(p_i=m_i^2/\sum_km_k^2\). Purify \(\operatorname{diag}(p)\) using amplitudes \(m_i/\sqrt{\sum_km_k^2}\) on \(|ii\rangle\). A computational-basis measurement on the remote register prepares coordinate states with probabilities \(p_i\). A Walsh-basis measurement prepares the sign twists of \(m\), each with probability \(1/8\). The local density matrix, with remote outputs ignored, is \(\operatorname{diag}(p)\) for either setting, including after pinching. The average branch budgets are \(0\) and \(g(1-\sum_i p_i^2)\). These are the sharp endpoints for a diagonal density matrix. Every branch budget is nonnegative, and Jensen's inequality bounds the expected squared population below by \(\sum_i p_i^2\). This applies the ensemble freedom of a fixed purification to the direct §39.13 budget. [Hughston, Jozsa and Wootters](https://doi.org/10.1016/0375-9601(93)90880-9)

If a single-copy apparatus assigns a local mean readout calibrated to the budget on each branch, its two mean absolute calibration-error bounds must sum to at least the gap. A common bound must therefore be at least half the gap. For the all-ones seed the gap is \(21/32\) at half pinching. The control with \(m=(2,1,\ldots,1)\) gives \(147/242\). A dynamical law that maps such hidden branch budgets into an immediate local gravitational mean would make that mean depend on a remote basis. The operational test requires a calibrated curvature observable, a common local initial apparatus state, all outcomes included, and spacelike separation while the remote basis and result are withheld. A coupling defined on the unconditioned density matrix has the same input in both settings. [Simon, Bužek and Gisin](https://doi.org/10.1103/PhysRevLett.87.170405)

Run **`python3 ch39-curvature-ensemble-roof.py`** from this directory. The replay independently constructs the eight-dimensional projectors, tests equality of the two full mixture matrices before and after pinching, computes the branch budgets directly from the matrix entries, and checks the directional formula against the compressed population matrix.
