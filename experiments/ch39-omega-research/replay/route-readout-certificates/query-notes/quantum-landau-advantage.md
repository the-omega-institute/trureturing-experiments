# Quantum depth discrimination at the first Landau scale

Consider the two prime clocks on positive zeta ordinates through height $H$. Replace each hard bin indicator by its degree-$M$ Fejér sum. The Fejér kernel is positive and preserves constants, so the eight values are nonnegative and sum to one. Conditional on the sampled ordinate, draw the two labels independently from their respective smoothed bin probabilities. Each gate step redraws an ordinate with replacement. Distinguish equally likely depths one and a fixed $d\ge2$ using one ordinary channel call with any reference. The quantity $P(H,M,d)$ denotes its optimal success. Write $N(H)$ for the number of positive ordinates through $H$, counting multiplicity.

The scaled advantage has a finite nonzero ordered limit independent of $d$:
$$
\lim_{M\to\infty}\lim_{H\to\infty}\frac{N(H)}H\left(P(H,M,d)-\frac12\right)
 =\frac1{64}\sum_{i,j=0}^3|\lambda_{2,i}+\lambda_{3,j}|
 \ \in (0.03077705753728091,\,0.03077705753728092).
$$
Equivalently the coefficient on multiplication by $\log H$ lies between $0.19337795571646418$ and $0.19337795571646420$. A single maximally entangled signal/reference pair is optimal to first order. The strict suboptimality for the original finite hard-bin table and the leading-order smoothed optimality have different quantifiers. This result does not transfer the coefficient between those two experiments.

## Proof

Let $m=(0,1,2,4)$. For $p=2,3$ form a real symmetric matrix $A_p$ with entries $b_p(m_i\mathbin{\rm xor}m_k)$. Here $b_p(3),b_p(5),b_p(6)$ are the three signed Poisson integrals in the [six-mode Landau calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/4174af4fc38cb200b4ac02b9e2bacf8f67a0695a/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/landau-query-modes.md) and all other $b_p$, including $b_p(0)$, are zero. The $\lambda_{p,i}$ are the four eigenvalues of $A_p$. At fixed smoothing order use the corresponding weighted finite Fourier sums $A_{p,M}$.

Put $\epsilon=H/N(H)$, which tends to zero. From the entry formula for the [normalized trigram Choi state](https://github.com/the-omega-institute/trureturing-experiments/blob/0595cd756736088e8c73814e7850633e213a4541/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/trigram-query-moments.md) and the finite Landau sums, the one-step channel $\Phi$ equals $\mathcal D+\epsilon E_M+o(\epsilon)$, where $\mathcal D$ is completely depolarizing and the normalized Choi matrix of $E_M$ is
$$
B_M=(A_{2,M}\otimes I_4+I_4\otimes A_{3,M})/16.
$$
The expansion holds in diamond norm because the Choi space is fixed and finite dimensional. For every $H,M$, trace preservation and unitality give $\mathcal D(\Phi-\mathcal D)=(\Phi-\mathcal D)\mathcal D=0$. Thus $\Phi^d=\mathcal D+(\Phi-\mathcal D)^d$, and the scaled difference between the two depth channels tends to $E_M$.

In quaternion coordinates each pair of real unit eigenvectors $a,b$ of the two marginal matrices gives an eigenvector of $B_M$. In signal/reference coordinates that line is $\operatorname{vec}(L_aR_{\bar b})/2$, a normalized maximally entangled vector since $L_aR_{\bar b}$ is orthogonal. Take real orthonormal eigenbases including at repeated eigenvalues. The resulting sixteen vectors are an orthonormal Choi eigenbasis. Thus $E_M$ is a signed combination of sixteen unitary channels with coefficients the eigenvalues of $B_M$. Their absolute sum bounds its diamond norm from above by the triangle inequality. A maximally entangled input yields $B_M$ and attains this trace norm by measuring the signs of its eigenvalues. Equal-prior success is one half plus one quarter of the diamond norm. Removing the Fejér multipliers gives operator convergence and therefore convergence of the trace norms. The zero-count asymptotic $N(H)\sim H\log H/(2\pi)$ yields the second normalization.

To reproduce the interval, the coordinate zero is an eigenvector with eigenvalue zero. The other three eigenvalues have cubic polynomial $x^3-(a^2+b^2+c^2)x-2abc$ for $a=b_p(3), b=b_p(5), c=b_p(6)$. Each is enclosed by bisection with Arb signs. A primitive of the Poisson kernel on $0\le t<1/2$ is $\pi^{-1}\arctan((1+r)(1-r)^{-1}\tan(\pi t))$, with value $1/2$ at the endpoint. The script integrates the four sign bins on this half and reflects, then encloses the sum of all sixteen absolute eigenvalue sums. It requires python-flint.

The [external-reference dimension test](reference-dimension.md) determines the least dimension attaining this coefficient and gives explicit upper and lower bounds for a qubit reference.
