# How long a native axis history can one zero phase prepare?

Start from a uniform ordered pair of distinct axes among \(i,j,k\). Given the current ordered pair $(a,b)$, choose $a$ next with probability \(1-\delta\), or the unique missing axis with probability \(\delta\), independently of earlier decisions. The pair remains uniform. These updates act by left quaternion multiplication at native addresses 450, 452 and 449. Three successive rays are pairwise orthogonal with probability \(s=1\). Four are pairwise orthogonal with probability \(t=1-\delta\). The prepared history consists of the initial ordered pair and \(k\) binary decisions. It determines all \(k+2\) labelled axes. [Stationary rays](stationary-axis-orthogonality.md) · [Mixing on the labelled pairs](refresh-spectrum.md)

Use one phase \(x\in[0,1)\). Divide the circle into six equal half-open cells in lexicographic order of the initial pair. Within each cell give the first fraction \(1-\delta\) to the return decision and the rest to the switch. Subdivide recursively in the same order. Each history \(w\) has a single interval of Haar mass \(p_w=\delta^{b}(1-\delta)^{k-b}/6\), with \(b\) switches. Sampling height \(0<\gamma\le T\) with analytic multiplicity and using \(x=\{\gamma\log(2)/(2\pi)\}\) prepares the complete word at once.

## Exact uncertainty from an interval discrepancy bound

Let \(\mu\) be the phase law and \(d(\mu)=\sup_I|\mu(I)-|I||\), with \(I\) ranging over all half-open circular arcs. For any finite ordered partition into positive lengths \(p_1,\ldots,p_n\), let \(S(D)\) be the largest total-variation distance of the induced word law from its Haar law over \(d(\mu)\le D\). For \(0\le D\le1\),
\[
 S(D)=\max_{A\subsetneq\{1,\ldots,n\}}
 \sum_{\text{cyclic runs }R\text{ of }A}\min\!\left(D,\sum_{i\in R}p_i\right).
\]
A run is a maximal consecutive string of chosen cells, including adjacency across the origin. The empty choice contributes zero, also for a one-cell partition.

Total variation is the largest deficit in probability over a union of cells. Each run's deficit is bounded by its Haar length and by \(D\). Conversely, choose a union and start at the beginning of one of its runs. On each run of length \(L\) decrease the uniform mass by \(\min(D,L)\) proportionally to length. Distribute the same excess uniformly on the following unchosen gap. Each cycle returns the cumulative difference \(\mu([a,x))-|[a,x)|\) to zero at the end of its gap. Within every run and gap that function stays in \([-D,0]\), so all circular arcs obey the budget. The resulting probability measure attains the stated sum. The upper bound also holds when the input measure has atoms.

## Word length and entropy

Fix \(0<\delta<1\). Define \(h=-\delta\log\delta-(1-\delta)\log(1-\delta)>0\) in nats per decision and \(V=\delta(1-\delta)\log^2((1-\delta)/\delta)\). Let \(S_k(D)\) refer to the history partition above. With \(W\) sampled from its Haar law, \(I_k=-\log p_W=\log 6+k[-\log(1-\delta)]+B\log((1-\delta)/\delta)\) where \(B\) has the binomial law with parameters \(k,\delta\).

For \(0<D<1,\ L=\log(1/D)\) and \(a>0\), the following bounds use only the single-word interval property:
\[
 \Pr(I_k>L+a)-(1+D)e^{-a}
 \ \le S_k(D)\le\
 \Pr(I_k>L-a)+e^{-a}.
\]
Indeed, each cell's deficit is bounded by \(\min(p_w,D)\). The sum over words with \(I_k\le L-a\) is at most \(e^{-a}\). For the lower bound take the equally spaced grid with \(M=\lceil 1/D\rceil\) atoms of equal mass. Every arc has error at most \(1/M\), and at most \(M\) histories are observed. Among the observed histories with \(I_k>L+a\), the ideal total mass is at most \(M e^{-L-a}\). All unobserved mass contributes to total variation.

In joint limits \(k\to\infty,\ D\to0\), the weak law gives \(S_k(D)\to0\) if \(\limsup kh/L<1\), and \(S_k(D)\to1\) if \(\liminf kh/L>1\). For \(\delta\ne1/2\), if \((\log 6+kh-L)/\sqrt{kV}\to z\in\mathbb R\), taking \(a=k^{1/4}\) and applying the binomial central limit theorem gives \(S_k(D)\to\Phi(z)\). At \(\delta=1/2\) all \(6\cdot 2^k\) histories have equal weight, \(V=0\), and the finite run formula applies directly. At \(\delta=0,1\) there are six deterministic continuations for every \(k\).

For the zero-phase law, the book uses the pinned critical-line theorem and an explicit-formula smoothing estimate. Its six-prime convolution has density uniformly \(1+O(1/\log T)\) at bandwidth \(H\asymp\log T\). Marginalizing to the prime 2 coordinate preserves that density bound. The interval enlargement argument gives \(\mu_T(J)\ll |J|+H^{-1}\) on the circle. For a displacement \(Z\) under the kernel, an interval indicator can change only in two endpoint strips of total width \(O(|Z|)\). Their expected mass is \(O(\mathbb E|Z|+H^{-1})=O(H^{-1})\). Thus \(d(\mu_T)=O(1/\log T)\). For each fixed \(0<\eta<1\), \(k\le(1-\eta)\log\log T/h\) suffices for the actual prepared word law to converge to its ideal law in total variation. The converse and the Gaussian transition concern the worst phase measure with the stated discrepancy budget. An upper bound on the discrepancy of the zeros supplies the sufficient direction for those zeros. Each trajectory uses one ordinate at every step of its recursive preparation. Dynamics driven by consecutive ordinates require their joint phase law. [Pinned RH declaration](https://github.com/the-omega-institute/trureturing/blob/a8466f5366a9955e26d34cf911d55e9c644ce3c8/D5/S3/Zeros/GRH.lean#L18) · [Sharp cutoff and the product kernel](https://github.com/the-omega-institute/trureturing-books/blob/4173ed467f0913f9c053dc17d9d570cf65929ea5/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md)

## First 384 ordinates

At \(\delta=1/4\) the measured circular discrepancy for the first 384 positive ordinates is \(0.11206937241403336394\) to the displayed precision. Arb isolates all 384 phase bins through depth 12 at 144-bit precision. The table gives exact total-variation distances against the specified stationary word law.

| Decisions | Occupied histories | Total variation |
|---:|---:|---:|
| 0 | 6 | \(35/384\) |
| 2 | 24 | \(7/64\) |
| 4 | 72 | \(51/256\) |
| 6 | 154 | \(7867/24576\) |
| 8 | 247 | \(33453/65536\) |
| 10 | 317 | \(1486565/2097152\) |
| 12 | 353 | \(21216229/25165824\) |

For the first three displayed depths the exact run formula, with \(D\) rounded up to \(0.112069373\), gives bounds \(0.336208119,\,0.75,\,0.9609375\). The replay checks the formula independently against integer measures for 1,722 small partition and budget cases. [Executable certificate](phase-word-horizon.py)
