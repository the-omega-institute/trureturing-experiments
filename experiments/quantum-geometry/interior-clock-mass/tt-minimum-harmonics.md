# How many weak-gain optical harmonics distinguish the preparations?

For two incoming transverse-traceless packets with the same free-energy counts and tidal covariance, the smallest sufficient number of **consecutive complex harmonics at one fixed delay** is different. The specified vacuum–three-quantum state requires three. The ideal three-branch herald with visibility one requires four. These statements hold for all sufficiently small positive gain steps with nonzero receiver overlap and $\sin(3\arg g)=1$. Each lower-order data set admits an actual positive random phase law. The matching distribution may depend on the step. [Specified preparation](tt-delayed-packet.md) · [Heralded source](tt-qutrit-source.md) · [Experiment #1380](https://github.com/the-omega-institute/trureturing-experiments/issues/1380)

## Which lower-order data can a positive drive fit?

Normalize every complex fringe by its nonzero independently measured blank. Let $m_k=M(kd)/V(kd)$, $m_0=1$, $m_{-k}=\bar m_k$, and $A=2d|g|$. A positive drive independent of the stationary blank gives the same phase variable $z=e^{iy}$ at all gains, with $m_k=E[z^k]$. The finite circle moment theorem says that this condition at orders $1,\ldots,N$ is equivalent to the positive semidefiniteness of the Toeplitz matrix $(m_{j-i})_{i,j=0}^N$. Positive definite data therefore have a positive discrete realization. This test uses the full complex data at those gains and imposes no support or number-count condition on the drive. [Finite Toeplitz moment representation, Theorem 1](https://arxiv.org/pdf/1605.02431)

Introduce the polynomial $X_A=(z-1)/(iA)$. For each positive $A$, the degree-$N$ bases $1,z,\dots,z^N$ and $1,X_A,\ldots,X_A^N$ are related by an invertible triangular transformation. For either entire model characteristic function let $\mu_b$ be defined by $m_k=\sum_{b\ge0}(ikA)^b\mu_b/b!$. Expanding powers of the finite differences shows that the Gram matrix for the second basis tends to $(\mu_{i+j})$. In detail, its entry of indices $p,q$ is the functional applied to $(z^{-1}-1)^p(z-1)^q/[(-iA)^p(iA)^q]$. Substitution of $z=\exp(iAx)$ into its Taylor series annihilates orders below $p+q$ and leaves $x^{p+q}$ at leading order. The finite set of samples is analytic, so the remainder tends to zero. Strict positivity of the limiting Gram matrix persists at small nonzero steps.

The even moments of both packets are $\mu_{2j}=\binom{2j}{j}/4^j$, the moments of the arcsine law on $[-1,1]$. Both have $\mu_1=0$. For the specified state, the imaginary correction to $m_k$ is $i e^{-1}(kA)^3/24$. Thus $\mu_3=-1/(4e)$ and the higher odd moments vanish. Through degree two the leading Gram minors in the monomial basis are $1$, $1/2$ and $(1-e^{-2})/16$, all positive. Both complex harmonics can be matched.

For the herald put $P_j=\Pr[\operatorname{Poisson}(1)\equiv j\bmod3]$. In the Laguerre series for the surviving coherences, the coefficient of order $2j+3$ sums occupations over the residue $-j\bmod3$. It gives

$$\mu_{2j+3}=-\frac{(2j+3)!}{2^{2j+3}j!(j+3)!}P_{-j\bmod3}.$$

In the Chebyshev basis $T_0,T_1,T_2,T_3$ the limiting Gram matrix is

$$
\begin{pmatrix}
1&0&0&-P_0/2\\
0&1/2&-P_0/4&0\\
0&-P_0/4&1/2&5(P_0-P_2)/4\\
-P_0/2&0&5(P_0-P_2)/4&1/2
\end{pmatrix}.
$$

For example $0.4297<P_0<0.4298$, $0.3832<P_1<0.3834$, $0.1870<P_2<0.1871$ by the exponential series (tail after $n=12$ is below $2/13!$). Eliminating the first two diagonal pivots gives diagonals greater than 0.47 and 0.45 and off-diagonal magnitude below 0.31. Its determinant is positive. All three lower complex harmonics of the herald admit a classical law at sufficiently small steps.

## The first negative squares

For the specified state set $P=A^3[T_2(X_A)-T_3(X_A)]$. For the herald set $P=A^4[T_4(X_A)+T_3(X_A)]$. Each is a polynomial of degree $N$ in $z$, and on the unit circle $|P|^2$ uses only harmonics from $-N$ to $N$. The data score it by linearity. Every positive common phase law gives a nonnegative score.

After dividing the scores by $A^{2N}$, the limits follow from the arcsine even moments and $T_j T_k=(T_{j+k}+T_{|j-k|})/2$. For the specified model the limit is $1-5/e<0$. For the herald it is

$$1+E[T_7]=1-\tfrac{21}{2}P_1+\tfrac{35}{2}P_2-7P_0<0,$$

where $E$ denotes evaluation by the model moments. Thus these $N$ harmonics exclude the positive-drive model at small positive steps, while the previous section proves feasibility at the preceding order.

At $g=\sqrt{1/2}\,e^{i\pi/6}\operatorname{sinc}(\pi/600)$ the following are finite-setting predictions. Each row also passes the lower-order Toeplitz positive-definiteness check at its displayed step. With accurately known blank $V_k=\exp[-(kd)^2/2]$, write $c_k$ for the Fourier coefficients of $|P|^2$. The error multiplier is $2\sum_{k>0}|c_k|/V_k$. Multiply by a simultaneous absolute complex error bound per raw fringe. Uncertain blanks require bounds on each measured complex ratio.

| Preparation | Step | Harmonics | Score | Raw error multiplier | Required raw error below |
|---|---:|---:|---:|---:|---:|
| Specified | 0.25 | 3 | −0.0006404511 | 803.1564 | $7.97\times10^{-7}$ |
| Heralded | 0.30 | 4 | −0.0008270958 | 15153.15 | $5.45\times10^{-8}$ |

At weak enough gain the raw score vanishes as $d^{2N}$. A smaller harmonic count can require finer precision than the six- or eight-setting alternatives. The bounds require a shared stationary drive and calibrations of signal, blank, gain and phase at the fixed delay. The source collection and recombination requirements remain those of the specified preparations. Run the [standard-library replay](tt_minimum_harmonics.py) from the repository root with `python3 experiments/quantum-geometry/interior-clock-mass/tt_minimum_harmonics.py`.
