# How much phase resolution transfers rare-return clock histories to zeta zeros?

Prepare the six equiprobable ordered distinct axis pairs on equal intervals of a circle. After each pair, split its current cell so the first fraction \(r\) returns to the previous-but-one axis and the remaining fraction chooses the third axis. Every labelled history is determined by its initial pair and its sequence of return indicators. Each full history is one half-open interval. Let \(S_{n,r}(D)\) be the maximum total-variation distance between the resulting \(n\)-decision history law and its uniform-phase counterpart, over phase measures with circular interval discrepancy at most \(D\). [Single-phase preparation and discrepancy](phase-word-horizon.md)

Suppose \(r\downarrow0\), \(nr\to\lambda\in(0,\infty)\) and \(\log(1/D)/\log(1/r)\to\alpha>0\) with \(\alpha\) nonintegral. Then
\[
 S_{n,r}(D)\longrightarrow \Pr\{\mathrm{Pois}(\lambda)>\lfloor\alpha\rfloor\}.
\]
For example, when \(nr\to1\) and \(D=r^{3/2}\), the maximal error tends to \(1-2/e\). When the log ratio tends to infinity and \(nr\) stays bounded, the worst error tends to zero. A grid of equally spaced phase atoms supplies the lower bound in the finite nonintegral case. This worst-case construction concerns the class of admissible phase measures.

## Bounds from a cutoff in the number of returns

A word containing exactly \(j\) returns has mass \(p_j=r^j(1-r)^{n-j}/6\). Fix \(0\le k\le n\), put \(H_k=\Pr\{\operatorname{Bin}(n,r)>k\}\), and let \(L_k=6\sum_{j=0}^k{n\choose j}\). For \(0<r\le1/2\) and \(0<D\le1\),
\[
 \max(0,H_k-\lceil 1/D\rceil p_{k+1})
 \le S_{n,r}(D)\le \min(1,H_k+L_k D),
\]
where \(p_{n+1}=0\). Indeed, the total positive deficit among words of at most \(k\) returns is at most \(L_kD\), since each is a single interval. The deficit over remaining words is at most their total Haar mass \(H_k\). For the lower bound place equal mass at each point of the grid of size \(\lceil1/D\rceil\). Its discrepancy on half-open circular arcs is at most the reciprocal grid size. Each occupied word above the cutoff accounts for at most \(p_{k+1}\) of ideal mass, so all the unoccupied words there contribute at least the displayed lower bound.

Choose \(k=\lfloor\alpha\rfloor\). For bounded \(nr\), \(L_k=O_k(r^{-k})\), so \(L_kD\to0\), and \(\lceil1/D\rceil p_{k+1}=O(r^{k+1}/D)\to0\). The binomial tail converges to the Poisson tail. For a log ratio tending to infinity, each fixed \(k\) makes \(L_kD\to0\). The remaining binomial tails vanish uniformly as \(k\to\infty\) by the bounded means. For integer \(\alpha=k\ge1\) the log ratio alone cannot specify one limiting error. For instance \(D=r^k/\log(1/r)\) makes the bounds with cutoff \(k\) converge to \(\Pr\{\mathrm{Pois}(\lambda)>k\}\), while \(D=r^k\log(1/r)\) and cutoff \(k-1\) give \(\Pr\{\mathrm{Pois}(\lambda)>k-1\}\).

The [exact rational replay](rare-phase-resolution.py) checks intervals containing left grid endpoints, computes the finite bounds at three discrepancy powers, and checks 315 finite grid/layer combinations. For example \(r=1/1024,n=1024,D=r^{3/2},k=1\) gives a lower bound greater than 0.2623 and an upper bound below 0.4520.

## The actual zero-phase clock comparison

Use the prime 2 phase of the positive ordinates through height \(T\), counted with analytic multiplicity, with the same one-phase refinement used for the ideal experiment. The pinned critical-line input identifies the ordinates being used, and the explicit-formula smoothing bound gives circular discrepancy \(O(1/\log T)\). Suppose \(r_T\downarrow0\) with
\[
 \log(1/r_T)=o(\log\log T).
\]
Every record of \(m_T\) single ticks uses \(m_T-2\) decisions, and the record of \(m_T\) double ticks is a deterministic observation of a fine word of \(2m_T-2\) decisions (take \(m_T\ge2\)). For bounded \(m_Tr_T\) the log-ratio condition makes the total-variation error of both simulated laws tend to zero. Their actual empirical distance therefore has the same critical limit as the ideal distance: at \(m_Tr_T\to\lambda\in[0,\infty)\) it tends to \(\|\mathrm{Pois}(\lambda)-\mathrm{Pois}(2\lambda)\|_{\rm TV}\). [Paired-clock path law and the Poisson limit](time-decimation.md) · [Pinned analytic source and the prime-phase discrepancy assumption](phase-word-horizon.md)

If \(m_Tr_T\to\infty\), fix any \(L>0\) and read only the first \(\lfloor L/r_T\rfloor\) increments. The projected empirical distance tends to the Poisson distance at \(L,2L\); restriction to a prefix can only decrease distance. Sending \(L\to\infty\) proves that the original empirical distance tends to one. For instance \(r_T=1/\log\log T\) satisfies the sufficient condition. This argument compares two clocks reading the same programmed trajectory at a single zero per trial. The corresponding necessary rate for the actual ordinate phases remains open.
