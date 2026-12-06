# Can a noisy radiative link transmit one qubit of coherence?

Keep a reference qubit $R$ at the source and send the other half of $(|00\rangle+|11\rangle)/\sqrt2$ to the receiver $B$. The transmitted mode encodes the qubit in its vacuum and one-quantum states. Let $\eta$ be the power transmission, $n$ the received occupation with a vacuum input, and $0\le\lambda\le1$ the retained source coherence. The phase of a complex coherence factor can be absorbed into the reference measurement axis. For the single-mode thermal attenuator defined below, the output retains entanglement exactly when
$$
\lambda^2\eta>n(1+n-\eta).
$$
At equality and beyond, the whole channel on this two-level input has a measure-and-prepare realization. At $\lambda=1$ the threshold reduces to $n<\eta$, the familiar phase-insensitive Gaussian limit. Partial source dephasing constrains the two input levels considered here. [Gaussian entanglement-breaking criterion](https://arxiv.org/abs/0802.0235)

## Independent vacuum environments

Use the attenuation and independent circular Gaussian displacement model of the thermal packet experiment. A realization of the same channel is pure loss of survival $t=\eta/g$, followed by a quantum-limited amplifier of gain $g=1+n$. The amplifier's second mode and the loss port start in independent vacuum. If $r=n/g$, the vacuum of the amplifier gives the coefficient $r^{m/2}/\sqrt g$ on $|m,m\rangle$. The one-quantum input gives $\sqrt{m+1}r^{m/2}/g$ on $|m+1,m\rangle$. They follow from the two-mode squeezing isometry, or by normalizing the vacuum geometric series and applying the transformed creation operator. Their environment occupation is the second index. The beam splitter sends $|1,0\rangle$ to $\sqrt t|1,0\rangle+\sqrt{1-t}|0,1\rangle$ and fixes $|0,0\rangle$. Thus the net field amplitude is $\sqrt{gt}=\sqrt\eta$ and the output of vacuum has occupation $g-1=n$. The unused ports are traced out. The source multiplies the $R=0$ to $R=1$ coherence by $\lambda$. [Thermal packet experiment](tt-thermal-packet.md) · [Bosonic Gaussian Kraus representations](https://doi.org/10.1103/PhysRevA.84.042311)

For $n>0$, write $p_m=r^m/g$. Apart from normalization $1/2$, the populated entries of the reference–receiver state are

| Reference entries | Receiver entries |
| --- | --- |
| $00$ | Diagonal $p_m$ |
| $11$ | Diagonal $p_m(1-t+tm/n)$ |
| $01$ | Matrix element $(m,m+1)$ equal to $p_m\lambda\sqrt{t(m+1)/g}$ |

Take the adjoint for $10$. The partial transpose on the reference leaves $|0,0\rangle$ as a singleton and couples $|0,m+1\rangle$ with $|1,m\rangle$. The determinant of this $2\times2$ block is
$$
\frac{r^{2m}}{4g^3}\left[(1-t)n-\lambda^2 t+tm(1-\lambda^2)\right].
$$
The diagonals are nonnegative. The bracket is nondecreasing in $m$, so a negative block exists exactly when the $m=0$ block is negative. The base block also has the most negative eigenvalue. For $n>0$, factor $p_m/2$ out of block $m$ and write $-q_0<0$ for the negative eigenvalue of the resulting base block. At $-q_0$ the characteristic polynomial of the rescaled block $m$ exceeds the base polynomial by $tm[(r+q_0)/n-\lambda^2/g]$. This is strictly positive for $m>0$ because $r/n=1/g$. Since the rescaled blocks have nonnegative trace, any negative eigenvalue in a higher block then has smaller magnitude, even before multiplying by the decreasing factor $p_m/2$.

For $n=0$ the amplifier is the identity and only the base block can be negative. Its determinant is $-\lambda^2\eta/4$. In measured quantities the criterion is $|\rho_{00,11}|^2>\rho_{01,01}\rho_{10,10}$. The populations use local number readout. The coherence uses phase-calibrated measurements in superposition bases on the reference and the receiver's two levels. The underlying witness can be implemented as a fixed linear observable by using the negative eigenvector of the transposed block determined on calibration trials.

## Measure and prepare at the boundary

For $n>0$ let $d\gamma_n(z)=\exp(-|z|^2/n)d^2z/(\pi n)$ and $b=\lambda\sqrt{t/g}/r$. Form the separable positive operator
$$
S=\frac12\int
  \left(|0\rangle+b\bar z|1\rangle\right)
  \left(\langle 0|+bz\langle 1|\right)\otimes |z\rangle\langle z|
  \,d\gamma_n(z).
$$
The vectors multiplying the coherent states are unnormalized. Inserting the coherent-state number coefficients gives the following diagonal and off-diagonal moments:
$$
\begin{aligned}
\int|\langle m\mid z\rangle|^2\,d\gamma_n(z)&=p_m,\\
\int z\langle m\mid z\rangle\langle z\mid m+1\rangle\,d\gamma_n(z)&=r\sqrt{m+1}\,p_m,\\
\int |z|^2|\langle m\mid z\rangle|^2\,d\gamma_n(z)&=r(m+1)p_m .
\end{aligned}
$$
Every other number difference vanishes by the angular integral. Thus $\rho-S$ has support on reference $|1\rangle$ with receiver diagonal
$$
\frac{p_m}{2n}\left[n(1-t)+tm-\lambda^2t(m+1)\right].
$$
When $\lambda^2\eta\le n(1+n-\eta)$ every remainder is nonnegative. Both operators have finite trace, so the full state is a mixture of products. With $u_z=|0\rangle+b\bar z|1\rangle$, use qubit measurement density $|\bar u_z\rangle\langle\bar u_z|\,d\gamma_n(z)$, then prepare $|z\rangle$. Put the remaining effect on $|1\rangle$ and prepare the normalized diagonal remainder whenever it has nonzero trace. The qubit effects sum to the identity by the reference marginal. At $n=0$ with $\lambda^2\eta=0$, the same measure-and-prepare conclusion follows from a number readout followed by the appropriate pure-loss number distribution. When $\lambda^2\eta>n(1+n-\eta)$, the Bell input itself rules out a measure-and-prepare map. This gives an exact test for the single-rail input class.

## Counting weak-link trials

Let $n=\kappa\eta$ with fixed $0\le\kappa<\lambda^2$ and let $\eta$ become small. The number of original Bell preparations needed for a fixed discrimination error is of order $1/\eta$. For the upper bound the receiver applies the successful Kraus operator
$$
K=\sqrt\eta\,|0\rangle\langle0|+|1\rangle\langle1|.
$$
This filter discards outcomes with two or more quanta and attenuates the vacuum amplitude while preserving the coherence of the two accepted levels. Record successes separately. It accepts with probability $\eta(3+2\kappa)/2+O(\eta^2)$. The normalized transposed block converges to
$$
\frac1{3+2\kappa}
\begin{pmatrix}\kappa&\lambda\\\lambda&1\end{pmatrix}.
$$
It has a strictly negative minimum eigenvalue at fixed $\kappa,\lambda$. A bounded witness then needs a constant number of successful preparations at fixed error. The filter preserves separability under the null hypothesis. One can withhold rejection if too few successes occur. The filter requires coherent control in the number basis, with an acceptance flag available before choosing measurement settings. Projective photon number followed by a classical acceptance rule would lose the required off-diagonal element.

For the lower bound, the class of measure-and-prepare maps includes the vacuum replacement with output state $\sigma=I_R/2\otimes|0\rangle\langle0|$. Its squared root fidelity to $\rho$ is
$$
f^2=\frac{(1+\sqrt{1-t})^2}{4g}=1-(\kappa+1/2)\eta+O(\eta^2).
$$
The expression uses the two diagonal entries of $\rho$ on the receiver vacuum subspace. For $M$ independent uses with the specified Bell source, trace distance is at most $\sqrt{1-f^{2M}}$ by fidelity multiplicativity. A joint measurement with both decision error probabilities at most $\delta<1/2$ requires distance at least $1-2\delta$. This gives $\Omega(1/\eta)$ uses against the full measure-and-prepare class. For $\lambda=0.8$ and $\kappa=0.25$ the numerical replay gives an acceptance ratio tending to $1.75$ and a filtered minimum partial-transpose eigenvalue tending to $-0.07386567$.

## What must be calibrated for a tidal link

The independent delayed tidal readout supplies a transient local response with two polarizations. To apply this quantum channel test, the source must coherently encode zero and one excitation into a normalized outgoing mode and the receiver must transfer the corresponding arriving mode into a locally accessible quantum memory. The effective power transmission includes emission, angular and temporal overlap, absorption, and any loss before the filter. A coherent tidal response or the geometric overlap of free test modes alone cannot calibrate that power transmission. The parameter $n$ counts noise in the received mode before readout and is measured with the source input in vacuum. Detector dark events and phase drift need separate calibration. The assumption of independent thermal Gaussian noise excludes arbitrary correlated or non-Gaussian errors. Entanglement between the held reference and receiver under trusted loading, local readouts, no initially shared entanglement, and independent repetitions excludes every measure-and-prepare map on this input. Attribution to gravity also requires independent bounds on other coherent routes between the stations. [Delayed tidal readout](tt-delayed-memory.md) · [Finite current source budget](tt-torsional-source.md) · [Resonant gravitational absorption model](https://doi.org/10.1038/s41467-024-51420-8)

## Replay

Run `python experiments/quantum-geometry/interior-clock-mass/tt_single_rail_thermal.py` from the repository root with NumPy and SciPy. The numerical replay traces the two vacuum environments directly, checks the block entries, determinants and exact omitted trace weight for several Fock windows, and reconstructs the full restricted matrix from Gaussian polar quadrature and the positive remainder. It tests equality, both sides of the threshold, perfect transmission, zero phase coherence and zero thermal population. A separate calculation applies the successful filter and checks its asymptotic probability, partial transpose spectrum and fidelity budget.
