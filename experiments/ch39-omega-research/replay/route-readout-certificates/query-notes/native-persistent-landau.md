# At which angular resolution does the persistent native-pulse decision stabilize?

Compare the direct and split native routes with one hidden pulse selected by the base-2 and base-3 clocks on the same signed zeta ordinate. Reuse that pulse. Once its terminal label is decoded, the optimal equal-prior decision compares the joint probability $p_{ij}$ with $p_{\pi^{-1}i,\pi^{-1}j}$, where $\pi=(0\,5\,6)(1\,7\,2)$. The [three-call reconstruction](native-pulse-persistence.md) realizes this classical test. Write $d_{ij}$ for direct minus split probability, and $N(H)$ for the number of positive ordinates through height $H$ counted with multiplicity. At fixed Fejér order $M$ the two octant bins are drawn independently conditional on the shared signed ordinate. Each selected joint label is then held fixed for the duration of the experiment.

## Bin probabilities from the explicit formula

Let $I_i=[i/8,(i+1)/8)$, $r_p=p^{-1/2}$, and $m_{p,i}$ be the mass of $I_i$ for the circle Poisson kernel of radius $r_p$. At smoothing order $M$, write $m^M_{p,i}$ for the corresponding integral with the $k$th harmonic multiplied by $(1-|k|/(M+1))_+$. Define
$$
D^M_p(i)=-\frac{\log p}{16\pi}(m^M_{p,i}-m^M_{p,\pi^{-1}i}).
$$
At fixed order the height limit of $(N(H)/H)d_{ij}$ equals $D^M_2(i)+D^M_3(j)$. Indeed each marginal shutter has constant coefficient $1/8$. Every mixed frequency with nonzero exponents has fixed base $2^a3^b$ or its inverse greater than one, which cannot be an integer prime power. Thus the mixed terms vanish by the [frozen fixed-base Landau input](landau-query-modes.md). The one-prime terms have Fourier weights $-(\log p)r_p^{|k|}/(2\pi)$, and the $1/8$ from the opposite margin gives the displayed factor. Reflection of the shared ordinate preserves this height coefficient by the even Poisson kernel. In the ordered limit $H\to\infty$ followed by $M\to\infty$, replace $m^M$ by $m$.

In the first 10,000 positive rows and their common reflections, select the direct route if $j\in\{2,5\}$ or if $i\in\{2,5\}$ and $j\notin\{0,7\}$. Select the split route otherwise, with arbitrary decisions on the four fixed labels. The same sign rule holds for the ordered height/resolution limit at **all 64 addresses**, with 24 positive cells, 36 negative cells and four exact ties. The smallest nonzero absolute limiting difference on the $N(H)/H$ scale exceeds $0.00002348259$. On the same scale the limiting Bayes advantage over guessing is
$$
\frac14\sum_{i,j}|D_2(i)+D_3(j)|\in(0.06375412425294,0.06375412425295).
$$
The elementary antiderivative of the Poisson kernel at the first three eighth-turn endpoints is $\pi^{-1}\arctan(((1+r)/(1-r))\tan(\pi i/8))$ for $i=1,2,3$. Reflection and the half-circle mass $1/2$ supply the other endpoints. These values suffice to enclose all the limiting signs using ball arithmetic.

## Sharp resolution for the limiting decision

Order **102** is the least integer from which every fixed-order height-limit decision agrees with the ordered limit. At order 101 the four cells $(2,0),(2,7),(5,0),(5,7)$ still favor the direct arm, while at order 102 they favor the split arm. For example the scaled difference at $(2,0)$ lies between $2.2406\cdot10^{-8}$ and $2.2408\cdot10^{-8}$ at 101, and between $-2.0580\cdot10^{-7}$ and $-2.0579\cdot10^{-7}$ at 102.

For the certificate, the $k$th harmonic contribution to the probability coefficient of one side is $-(\log p)r_p^k/(16\pi^2 k)$ times a difference of two endpoint sine increments. Its magnitude is bounded by $4(\log p)r_p^k/(16\pi^2 k)$. The Fejér attenuation lost at any frequency is at most $k/(M+1)$, so the raw absolute error of the two-side coefficient is at most
$$
\frac{1}{M+1}\sum_{p=2,3}\frac{\log p}{4\pi^2}\frac{r_p}{1-r_p}
< \frac{0.080402}{M+1}.
$$
This is below the certified sign margin for every $M\ge4096$. Interval arithmetic for orders 1 through 4095 checks the remaining range directly, using the exact eighth-angle sine values $0,\pm1,\pm\sqrt{2}/2$. At the four fixed addresses equality holds by relabelling at every height. Each nonzero fixed-order limit also fixes the sign at sufficiently large height for that order. Quantitative height thresholds and unsmoothed hard-bin estimates require further control.

Run **python3 native_fejer_cutoff.py zeros1** with python-flint to reproduce the finite signed table, the limiting signs and coefficient, and the permanent order.