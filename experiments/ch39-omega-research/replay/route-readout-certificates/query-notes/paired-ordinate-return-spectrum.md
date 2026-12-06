# Paired zeta ordinates and the spectrum of one and two independent gates

Use the eight lexicographic trigram sign triples at each of the base-2 and base-3 clocks. On a single positive ordinate $\gamma$ read both clocks on the same occurrence. Include its reflected ordinate $-\gamma$ with the same weight. Redraw independently at each step. This comparison distinguishes a one-step channel from two independent steps. For a deliberately retraced path using the inverse of the *same* gate, the two-step operation is the identity.

## What pairing preserves

At a positive hard-bin sample whose two coordinates avoid bin endpoints, reversal changes index $j$ to $7-j$. Both sign triples are negated. The corresponding unit quaternions $(1,s)/2$ are conjugated, so the bilateral operator becomes the inverse of the original one. Thus for a positive-ordinate channel $\Psi$, the paired channel is $\Phi=(\Psi+\Psi^\dagger)/2$ for the Hilbert–Schmidt inner product. The statement also holds for Fejér-randomized bins at all coordinates, since the even convolution kernel intertwines reflection with reversal of bin labels.

Write $R_s$ for the three-dimensional rotation by conjugation with $(1,s)/2$. The action on four-level operators splits into identity, left and right traceless single-qubit blocks, and the correlations between the two internal qubits. On the latter three blocks the matrices are $L=\mathbb E R_s$, $R=\mathbb E R_t$, and $K=\mathbb E(R_s\otimes R_t)$ in compatible local bases. Complex conjugation on one factor only orthogonally changes its coordinates. The real symmetric traceless quaternion signal space carries $K$. This follows by conjugating the nine real symmetric basis operators $x\mapsto e_i x\bar e_j$ with pure coordinate units $e_i,e_j$. Each sampled rotation has zero diagonal. Each of the three averaged blocks is consequently traceless, and each is real symmetric under the paired law. Every nonzero such block has eigenvalues of both signs. The sampled channel is completely positive even when its action on Hilbert–Schmidt space has negative eigenvalues. At two independent steps the three blocks are squared and all their eigenvalues are nonnegative.

Paired labels retain Walsh moments only if the total number of selected sign coordinates is even. On paired normalized laws an ordinary channel reads the even-parity part of the original 49 coordinates: 25 moments including the constant. Real signals without a reference read 19 including the constant. The counts are $4^2+3^2=25$ and $1+3^2+3^2=19$, respectively, by the [single-use moment calculation](trigram-query-moments.md) and [real quaternion preparation theorem](https://github.com/the-omega-institute/trureturing-experiments/blob/f189c91918cc9104c874edad4ec89314f0e7eb64/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/real-query-moments.md). Independence of the remaining coordinates follows from Walsh orthogonality on the sign cube restricted to even functions. This uses a common reflection on both clocks.

## Two direct return tests

Write $T_{\rm Bell}(d)$ for the probability that a maximally entangled four-level signal/reference pair passes the projection back onto the same pair at depth $d$. For a unitary $U$ this is $|\operatorname{tr}U|^2/16$. Linearity gives the superoperator trace of $\Phi^d$ divided by 16. In particular
$$
T_{\rm Bell}(1)=1/16,\qquad
T_{\rm Bell}(2)-T_{\rm Bell}(1)=(\|L\|_F^2+\|R\|_F^2+\|K\|_F^2)/16 .
$$
The equality case is exact: the two returns coincide precisely when all three blocks vanish, or equivalently when the channel is completely depolarizing.

There is a second test using only rational projective quaternion directions. Draw uniformly from the four coordinate axes and the eight lines $(1,s)$, and measure the output projector onto the prepared ray. Denote its averaged return by $T_{\mathbb R}(d)$. For normalized representatives the degree-four tensor average is $(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/24$. Indeed terms of odd coordinate multiplicity vanish by sign symmetry, a pure fourth moment equals $1/8$ and a mixed pair has mean $1/24$. This gives $T_{\mathbb R}(d)=1/4+\operatorname{tr}(K^d)/12$ and
$$
T_{\mathbb R}(2)-T_{\mathbb R}(1)=\|K\|_F^2/12 .
$$
Thus this return is blind to a marginal perturbation that the Bell return can detect.

## Exact positive and negative zero sample

Take the first 10,000 records in the uncompressed Odlyzko zeros1 table and their reflected records with equal probabilities. With the specified radius $3\cdot 10^{-9}$ each of the 20,000 signed records has both indices certified at 128-bit Arb precision. Exact arithmetic gives $\|L\|_F^2=208663/25000000$, $\|R\|_F^2=62521/5000000$, $\|K\|_F^2=341/5000000$. The two-minus-one return differences are $522973/400000000$ for the Bell projection and $341/60000000$ for the real directions. On the entire 16-dimensional operator space the one-step map has six negative eigenvalues: one from each marginal and four from the nine-dimensional correlation block. The Sturm calculation isolates all fifteen nonconstant eigenvalues at width $10^{-6}$ and checks that none vanishes.

## The order visible to each return

Use the [Fejér clock protocol and six marginal Landau biases](landau-query-modes.md), adding the common reflection. At fixed smoothing order put $\epsilon=H/N(H)$. The frozen fixed-base Landau limit kills all mixed harmonics in $K/\epsilon$; reflection preserves the surviving one-prime terms. In the ordered limit, the limiting matrices $L/\epsilon$ and $R/\epsilon$ have zero diagonal, and each off-diagonal pair equals half the bias $b_p(m)$ for the corresponding even mask $m=3,5,6$. Thus
$$
\lim_{M\to\infty}\lim_{H\to\infty}\epsilon^{-2}
  (T_{\rm Bell}(2)-T_{\rm Bell}(1))
 =\frac1{32}\sum_{p=2,3}\sum_{m=3,5,6} b_p(m)^2
 \in(0.00130358793732373,0.00130358793732374).
$$
The corresponding ordered limit for the twelve-ray return is zero. These are differences in probabilities of two specified terminal measurements. The formulas require neither identification of a physical proper time nor recovery of the actual walk from a single return.

Run <code>python3 paired_ordinate_spectrum.py zeros1</code> with python-flint to reproduce the bin certificates, signed spectra, and returns. The experiment uses the versioned calibration and exact input checksum in [the two-prime gate data](prime-phase-depth.md).
