# Can one phase origin optimize several observation lengths?

For the first 384 positive zeta ordinates let \(x_i=\{\gamma_i\log(2)/(2\pi)\}\). Choose a common \(\theta\) in turns and prepare every history from \(\{x_i+\theta\}\). Six equal half-open intervals give the lexicographically ordered distinct pairs of the three native axes. From the ordered pair $(a,b)$, a return produces $(b,a)$. At each subsequent decision use the first \(3/4\) of the current interval to return to the previous axis and the last \(1/4\) to use the missing axis. Let \(E_k(\theta)\) be the total-variation distance between the resulting empirical distribution of complete labelled histories and the Haar-phase distribution after \(k\) decisions. The offset moves the phase origin relative to all preparation cuts. Renaming the quaternion axes in both distributions permutes the labels and preserves total variation. [Preparation, gates and zero-counting convention](phase-word-horizon.md)

For \(k=0,2,4,6\), write \(m_k=\min_\theta E_k(\theta)\). The independently optimized depths and a joint optimum have the following errors.

| Decisions | Minimum | Maximum | At \(\theta=995/8192\) |
|---:|---:|---:|---:|
| 0 | \(7/96\) | \(41/384\) | \(29/384\) |
| 2 | \(3/32\) | \(13/96\) | \(13/128\) |
| 4 | \(241/1536\) | \(55/256\) | \(11/64\) |
| 6 | \(907/3072\) | \(2917/8192\) | \(3811/12288\) |

The minimum worst excess over the separate minima is
\[
\min_{\theta\in\mathbb R/\mathbb Z}\;
\max_{k\in\{0,2,4,6\}}\bigl(E_k(\theta)-m_k\bigr)
=\frac{23}{1536}.
\]
Thus every common origin incurs a positive excess at some depth. At the displayed setting depth 4 attains the worst excess of \(23/1536\). The depth-6 excess is \(61/4096\), smaller by \(1/12288\). The statement uses this ordinate prefix, this ordering of the preparation cuts, and one common setting for all depths.

## Certificate for all phase origins

Put \(S=6\cdot4^6\). All boundaries at the four depths are \(b/S\) for integer \(b\); the finest partition contains the other boundaries. Each genuine change occurs at \(\theta=(b/S-x_i)\bmod1\). The replay uses Arb to certify the integer \(m_i=\lfloor Sf x_i\rfloor\) with \(f=4^{30}\). In units of \(1/(Sf)\), the event for \(i,b\) lies in the width-one bracket with lower endpoint \((bf-m_i-1)\bmod Sf\). The computed brackets are separated from 0 and \(Sf\), and each bracket ends before the next begins. There are \(384\cdot6\cdot2^6=147456\) distinct crossings. At a crossing the half-open convention gives the cell on its increasing-phase side, so every value at a boundary also occurs immediately after it.

At each depth the exact error at a constant region is
\[
E_k=\frac1{384S}\sum_j \max(0,384\,w_j-S n_j),
\]
where \(w_j/S\) is the ideal cell mass and \(n_j\) is the observed count. At a crossing, one count leaves the cell to its left and enters the cell to its right at each affected depth. A full turn returns all four count vectors to their starting values. The first sweep finds the componentwise minima and maxima, and the second minimizes the largest excess over those minima. The program also counts all points directly at witnesses for the four individual minima and at the common dyadic setting. [Executable certificate](phase-frame-offset.py)
