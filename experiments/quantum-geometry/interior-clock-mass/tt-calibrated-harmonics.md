# Two calibrated fringes of a one-sided radiative packet

A single quantum and an equal-energy mixture of coherent gravitational waves can both give the two-path world matrix with diagonal entries 1/2 and off-diagonal entries 1/4 in §39.13. At the largest one-sided overlap of a bare planar Michelson, doubling its coupling gives bright-port probabilities 0.463157 and 0.491298 respectively. An empty-input reference at each coupling makes these two readings a test of any positive classical drive superposed independently on that reference. [Planar mode and finite-arm transfer](https://github.com/the-omega-institute/trureturing-experiments/pull/1343) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1349)

## What the instrument must do

Assume linearized, freely propagating transverse-traceless metric perturbations. Fix a finite-norm optical response, including arm transit, polarizations, angular and temporal weights. Let $s$ be its squared normalized overlap with the incident packet, with vacuum in all orthogonal modes. Let $r$ be the dimensionless displacement amplitude of the **entire** detector mode. Use fresh preparations to sample its real Weyl fringe at $r$ and $2r$ along the same quadrature. The optical branch occupation difference can in principle scale the coupling from $N$ to $2N$ while holding the filter fixed. Repeating the first measurement twice measures a different quantity. Achieving this coherent optical coupling and preparing the incident single quantum remain physical requirements. [Finite-arm interferometer response](https://arxiv.org/abs/0808.3805) · [Graviton detection and field statistics](https://doi.org/10.1103/PhysRevD.109.044009)

At each setting separately measure the nonzero complex empty-input fringe $V_k$ and the signal fringe $M_k$. Define $c_k=\operatorname{Re}(M_k/V_k)$ for $k=1,2$. For an independent classical drive on the same background, linear superposition gives $c_k=E[\cos(krY)]$ for a single positive probability law of the drive quadrature $Y$. Hence

$$c_2-2c_1^2+1=2\operatorname{Var}[\cos(rY)]\ge0.$$

For these two real readings the condition is sharp together with $|c_1|\le1$ and $c_2\le1$. Write $X=\cos(rY)$. The constant $X=c_1$ minimizes $E[X^2]$. A random sign with mean $c_1$ maximizes it at one. Mixing these two laws realizes every intermediate second moment, and $Y=\arccos(X)/r$ realizes the required cosine. This construction permits any drive energy. The reference assumption is the same convolution property satisfied by a positive mixture of coherent displacements on a fixed vacuum. Characteristic-function criteria for this class have a general quantum-optical formulation. [Richter and Vogel](https://doi.org/10.1103/PhysRevLett.89.283601)

## Match the first world matrix and change the second reading

In the ideal phase-calibrated model $V_k=\exp[-(kr)^2/2]$. Loss reduces an incoming single quantum to vacuum and one-quantum weights $1-s,s$. Its normalized real fringes are $c_k=1-s(kr)^2$, giving a residual of $-2s^2r^4$ for every $s,r>0$. In the incoming normalized wavepacket take the equal mixture of coherent states with amplitudes $\pm e^{i\phi}$. It has the same mean energy above vacuum. Its normalized real fringe is $\cos(k r d)$ where $d=2\sqrt{s}\sin\phi$.

Choose $r>0$ as the first root of $(1-sr^2)e^{-r^2/2}=1/2$. Set $d=\arccos(1-sr^2)/r$. Such a phase exists: $t=sr^2<1/2$ and $\sin\sqrt t\ge\sqrt{t/2}$ on this interval, hence $\arccos(1-t)\le2\sqrt t$. Both first fringes are real and equal to 1/2, including the vacuum factor. This realizes the book's two occupied paths with dephasing parameter 1/2. With the same preparations and doubled coupling, the coherent pair saturates the variance bound. The difference in raw bright-port probabilities $(1+M_2)/2$ is

$$P_{\rm pair}-P_{\rm one}=e^{-2r^2}s^2r^4.$$

| Squared overlap $s$ | First coupling $r$ | Single-quantum click at $2r$ | Coherent-pair click at $2r$ | Probability gap |
|---:|---:|---:|---:|---:|
| 0.5 | 0.793628 | 0.46315729 | 0.49129777 | 0.02814048 |
| 0.1 | 1.069318 | 0.52756060 | 0.52888875 | 0.00132815 |
| 0.01 | 1.165731 | 0.53121376 | 0.53122595 | 0.00001219 |
| 0.000167 | 1.177213 | 0.531249989949 | 0.531249993300 | 0.000000003351 |

The first row requires an upper-hemisphere packet proportional to the upper-half response of the plane. The last row illustrates a small overlap. A specified source and apparatus need an independently computed or measured $s$ and single-photon coupling. As $s\to0$, $r^2\to2\log2$ and the gap tends to zero as $s^2(2\log2)^2/16$.

## What an observed violation would exclude

The ideal signal has the **positive** one-quadrature probability density $(1-s+s y^2)\exp(-y^2/2)/\sqrt{2\pi}$. A classical source allowed to change the total noise law can use exactly this density when the source is on and a standard normal when it is off. This reproduces all raw same-quadrature fringes, including the violation after dividing by the blank. For $s\le1/2$ even the joint Wigner density of the reduced one-quantum mixture is nonnegative. The exclusion concerns independent positive drives on a common baseline. Reference runs establish its marginal distribution. Additional physical evidence must justify independence, stationary instrument response, packet preparation, exclusions of backreaction or setting-dependent noise, and coherent scaling of the full filter.

For the ideal real settings, each bright/dark shot yields $+1$ or $-1$. Four independent blocks measure $M_1,V_1,M_2,V_2$. At confidence $1-\delta$, Hoeffding's inequality and a union bound give simultaneous half-width $\epsilon=\sqrt{2\log(8/\delta)/n}$ for $n$ shots per block. Form interval ratios only for positive denominator bounds. Reject the common-background model when $1+\sup c_2-2\min|c_1|^2<0$, with the extrema taken over the ratio intervals. In the replay a box of radius $2\epsilon$ around the predicted readings accounts for sampling variation and the confidence interval around the observed readings. At $s=0.5$ about $1.08\times10^5$ shots per block suffice for this conservative 95% construction. At $s=0.000167$ the same construction requires about $8.30\times10^{18}$. These are design bounds for ideal, independently repeated binary measurements with the phase fixed. Complex or drifting baselines require measurement and uncertainty propagation of both fringe quadratures.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_calibrated_harmonics.py` from the repository root. The script integrates the single-quantum quadrature density and both shifted Gaussian densities on two grid resolutions, compares the raw results with the characteristic functions, and computes the confidence bounds.
