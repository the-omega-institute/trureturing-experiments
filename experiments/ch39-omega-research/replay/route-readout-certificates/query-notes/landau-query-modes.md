# First-order Landau bias of the bilateral trigram measurements

Take the eight equal bins on the torus in the lexicographic sign order $(-,-,-),\ldots,(+,+,+)$. Let $h_A(x)$ be the Walsh character of the bin, with bit 1 for the first sign, bit 2 for the second, and bit 4 for the third. Write $h_{A,M}$ for its Fejér sum of order $M$, with multiplier $1-|j|/(M+1)$ on $|j|\le M$. The two clocks on one positive ordinate are $x_p=\gamma\log(p)/(2\pi)$ at $p=2,3$. Count the ordinates with multiplicity.

Use the [fixed-base Landau theorem in Appendix C](https://github.com/the-omega-institute/trureturing-books/blob/6c2ab9cde668c27310f4993d7b18167de1ff56fb/books/omega-unification/en/appendix-c.md#thm-ou-fixed-base-landau-cutoff), frozen as D5/S3/Weil/ZetaExplicit/LandauFixed/Cutoff.actual_fixed_phase_tendsto. For every nonconstant joint character define the ordered limit
$$
D_{AB}=\lim_{M\to\infty}\lim_{H\to\infty}H^{-1}\sum_{0<\gamma\le H} h_{A,M}(x_2)h_{B,M}(x_3).
$$
This is the first correction on the height scale. The experiment first smooths the hard shutters, then takes height to infinity at each fixed resolution.

## The six surviving modes

Every joint coefficient with $A,B\ne0$ vanishes, as do the one-prime marginals with an odd number of selected signs. Exactly six entries survive: the three one-prime masks $3,5,6$ on each of the two clocks. All six have negative sign. Each is visible to the ordinary one-call trigram channel. The 15-dimensional invisible subspace therefore receives zero correction at this ordered scale, even though the raw finite sample has 15 nonzero invisible moments.

For fixed $M$ the Fourier expansion is finite. Each mixed character frequency $(j,k)$, $jk\ne0$, has base $2^j3^k$ or its reciprocal, whichever exceeds 1. It cannot be an integer prime power, so its fixed-base Landau limit is zero. Each nonconstant Walsh shutter has zero constant coefficient. On a single margin the frequencies $j$ and $-j$ are conjugate and have the same real limit, $-(\log p)/(2\pi p^{|j|/2})$. Hence, with $r=p^{-1/2}$ and $P_r(x)=(1-r^2)/(1-2r\cos(2\pi x)+r^2)$,
$$
D_{A0}\ \text{or}\ D_{0A}=-\frac{\log p}{2\pi}\int_0^1 h_A(x)\,P_r(x)\,dx .
$$
The geometric decay justifies removing the Fejér multiplier **after** the height limit. Reflection $x\mapsto1-x$ flips each sign and fixes the Poisson kernel. This annihilates every mask with odd weight. The three even nonzero masks have the following signs and integrals.

* Mask 3 is the square wave $\operatorname{sgn}\cos(2\pi x)$ away from its endpoints. Its Poisson mean is $4\arctan(r)/\pi$.
* Mask 6 is $\operatorname{sgn}\cos(4\pi x)$ away from its endpoints. Its mean is $4\arctan(r^2)/\pi$. Both expressions follow by summing the odd cosine harmonics.
* Mask 5 on the first half-circle takes signs $+,-,+,-$ on four successive eighths. The Poisson kernel decreases strictly there, making each neighboring positive-minus-negative pair have positive integral. Reflection supplies the other half.

In particular for mask 3 on clock 3, $r=1/\sqrt{3}$ gives $D_{03}=-\log(3)/(3\pi)$. In the first 10,000 raw records the corresponding signed count is $-1146$ and the last height is $9877.782654004$, giving about $-0.116018$ after division by height. The ordered smoothed constant is about $-0.116566$. Inferring a convergence rate for the raw shutters, or exchanging the two limits, needs a tail estimate uniform in height. The numerical agreement alone supplies neither. Ford and Zaharescu's [original study of the marginal distributions](https://arxiv.org/abs/math/0405459) gives the analytic context. The argument above only uses the stated fixed-base theorem and finite Fourier expansions.

The accompanying replay integrates each bin's Fourier mode explicitly and checks all fourteen nonconstant marginal coefficients at order 64 with Arb enclosures. Sign conventions, the empirical fraction, and the exact base-3 constant can be checked independently of any fit.
