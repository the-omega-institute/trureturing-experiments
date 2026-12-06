# Nine levels reproduce a delayed two-polarization readout

At each delay $n$, write either of two preparations for source polarization $j$, then read the same binary detector for polarization $i$. Let $h_n[i,j]$ be the difference of their plus-port probabilities. The flat-spacetime tidal calculation predicts $h_n=\alpha I_2$ at $n=31$ and zero elsewhere, with example contrast $\alpha=0.0026768485$. The 63-delay record $0\le n\le62$ has exact minimum quantum memory dimension **nine** under a common autonomous CPTP step, two fixed pairs of normalized writes and two fixed effects. A fixed nine-level unitary fits even through $n=67$. Extending the contiguous ideal record through $n=68$ excludes every such unitary. The observable here is a calculated response. [Two-polarization source, detector and delay benchmark](https://github.com/the-omega-institute/trureturing-experiments/pull/1448)

## Explicit nine-level memory

For a $d$-level memory the traceless Hermitian write differences span a real space of dimension at most $d^2-1$. The $32$ by $32$ array of $2$ by $2$ blocks $h_{r+c}$ factors through this space by advancing the writes $c$ steps and the read functionals $r$ steps. The reversed block columns give $\alpha I_{64}$. Hence any nonzero $\alpha$ requires $d\ge9$. [Wolf and Pérez-García, *Assessing Quantum Dimensionality from Observable Dynamics*](https://doi.org/10.1103/PhysRevLett.102.190504)

Use nine levels indexed by the quartic residues
$S=(1,7,9,10,12,16,26,33,34)$ modulo 37. Every nonzero directed difference occurs twice, as direct enumeration verifies. One time step applies the same $U=\operatorname{diag}_{s\in S}\exp(2\pi i s/37)$. The residue difference set is classical. [Lehmer, *On Residue Difference Sets*](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/on-residue-difference-sets/9BA9A80AB91F82A3269BFB60DDFD9CCA)

Construct two traceless Hermitian matrices $X_1,X_2$. For each gap $k=1,\ldots,18$, assign its two directed pairs to different matrices. Put $1/\sqrt{37}$ in both conjugate entries of the assigned matrix. Each unordered pair is used once. For the diagonal of $X_1$ use $(+1,-1)/\sqrt{74}$ on levels 1 and 2. Use the same two entries on levels 3 and 4 for $X_2$, with levels numbered in the displayed order. Both matrices have Hilbert–Schmidt norm one. Their supports and the diagonal axes are orthogonal. The orbit correlations are
\[
\operatorname{Tr}(X_i U^n X_j U^{-n})
=\frac{\delta_{ij}}{37}\left[1+2\sum_{k=1}^{18}\cos(2\pi k n/37)\right]
=\delta_{ij}\,{\bf1}_{n=0\bmod37}.
\]
Use writes $\rho_j^\pm=(I\pm X_j)/9$ and effects $E_i=(I+9\alpha U^{31}X_i U^{-31})/2$. Since $\|X_j\|_{\rm op}\le1$, the writes have trace one and are positive, and $0\le E_i\le I$ for $|\alpha|\le1/9$. The measured probabilities are exactly
\[
\operatorname{Tr}(E_i U^n\rho_j^\pm U^{-n})
=\tfrac12\pm\tfrac\alpha2\delta_{ij}{\bf1}_{n=31\bmod37}.
\]
The first delay beyond the original table, $n=63$, gives zero in every channel. The next same-polarization peak is at $68$.

## A sharp last delay for the unitary test

Diagonalize any fixed nine-level unitary. The real space of Hermitian off-diagonal entries has dimension 72. The diagonal parts of the two writes stay fixed under conjugation and contribute at most two more dimensions. Thus the span of their orbits has dimension at most 74, including for repeated eigenphases. This applies to all fixed binary effects and all normalized pairs of writes.

Suppose the contiguous data agree with the causal impulse through $n=68$. Form a $76$ by $76$ block array of $h_{r+j}$ using the 38 row times $r=-6,\ldots,31$ and 38 column times $j=37,\ldots,0$ in descending order. Each unitary model predicts the negative-time entries by its inverse, so its whole matrix still factors through the orbit space. No negative-time measurement is required. The nonnegative delays give $\alpha I_{76}$ with a possible addition $K$ confined to the top-right $12$ by $12$ corner from negative times. Consequently $K^2=0$, and $\alpha I+K$ is invertible for any $\alpha\ne0$. Rank 76 exceeds 74. Combined with the explicit period-37 realization through delay 67, this gives the earliest end of a contiguous *exact* record starting at zero that excludes all nine-level unitaries.

There is also a conservative finite-precision test. Every negative-time probability difference has modulus at most one, giving $\|K\|_{\rm op}\le12$. From $(\alpha I+K)^{-1}=\alpha^{-1}I-\alpha^{-2}K$ the least singular value is at least $|\alpha|^2/(12+|\alpha|)$. If each nonnegative-delay contrast differs from the target by at most $\epsilon$, its perturbation has operator norm at most $76\epsilon$. Thus $\epsilon<|\alpha|^2/[76(12+|\alpha|)]$ still excludes all nine-level unitaries. At the benchmark this sufficient entrywise tolerance is $7.85518\times10^{-9}$. Applying it to data requires simultaneous uncertainty bounds on the underlying probabilities.

The second peak is a prediction of this particular memory. The longer-window exclusion uses unitarity, including a physical inverse. The dimension bound for the original window allows arbitrary autonomous CPTP dynamics. External timing-dependent controls or extra systems carrying the write between slots change the model. These finite records leave the physical identity of the memory open.

Run the [density-matrix replay](tt_nine_level_memory.py) with Python and NumPy. It checks both raw write probabilities through $n=68$, all 64 original Hankel singular values, and all 74 orbit correlations at the benchmark and the certified amplitude endpoint.
