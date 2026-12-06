# A delayed optical distinction at identical tidal covariance

Two free radiative preparations give identical means and two-point functions of the linearized tidal tensor, identical free energy statistics, and the same optical world matrix over an entire initial coupling axis. The half-coherence setting realizes the two occupied paths of §39.13. Moving the optical sampling window by one twelfth of a carrier period gives phase-sensitive click probabilities **0.5 and 0.50837075** at the maximal one-sided receiver overlap. A positive classical phase law also fits this particular delayed click. Six delayed coupling settings separately test the whole class of independent positive drives. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1364) · [Finite-arm response and overlap](tt-wave-fringe.md)

## Two incident packets in the same geometry

In linearized gravity about Minkowski spacetime, fix a normalized transverse-traceless radiative packet $F$ and put the orthogonal modes in vacuum. In its number basis take the uniform phase mixture of coherent states of modulus one. Its diagonal probabilities are $p_n=e^{-1}/n!$. Compare the two input states

$$\rho_C=\sum_n p_n|n\rangle\langle n|,\qquad
\rho_Q=\rho_C+\kappa(|0\rangle\langle3|+|3\rangle\langle0|),
\qquad \kappa=\sqrt{p_0p_3}=e^{-1}/\sqrt6.$$

The vacuum–three-quantum block is positive and has determinant zero. One preparation recipe at the state-vector level mixes a coherent superposition proportional to $\sqrt{p_0}|0\rangle+\sqrt{p_3}|3\rangle$ with the other number sectors at their original probabilities. Preparing such a propagating gravitational packet and preserving its phase relative to the optical clock are independent physical requirements. Randomizing that relative phase can erase the distinction.

In the free theory the energy and its spectral projections preserve total particle number, including for a finite-band packet. The added matrix element therefore changes no probability of a free energy measurement. A smeared linearized Riemann component is linear in field creation and annihilation operators. The product of any two such components changes particle number by at most two. Their means and both orderings of all two-point functions agree at arbitrary smearing windows and times. For a freely falling frame with $c=1$, $R^{(1)}_{0i0j}=-\ddot h^{\rm TT}_{ij}/2$. On flat background the linearized curvature is gauge invariant. For radiative data, smear the curvature observables and use the beam-splitter proper-time response to the same free field. These equalities also hold for both preparations on a common independent vacuum background. They concern linearized propagation and quadratic field observables. Nonlinear evolution, self-gravity of the probe, phase locking of the source and relaxation remain separate inputs. [Curvature description of light-time detectors](https://doi.org/10.1103/PhysRevD.90.062002)

## Translate the optical sampling window

Let $r$ be the real dimensionless strength of the complete finite-norm detector response. At delay $\tau$ its complex overlap with $F$ is $g(\tau)$ in the convention where a frequency $\omega$ acquires phase $e^{i\omega\tau}$. Take $g(0)=\sqrt{s}$ real by a fixed phase convention. The signal-mode displacement is $z=r g(\tau)$, and the empty-input fringe is $V=e^{-r^2/2}$. Tracing the displaced state, including the orthogonal vacuum modes, gives the complex optical fringes

$$M_C=V J_0(2|z|),\qquad M_Q=M_C+iV\frac{\operatorname{Im}(z^3)}{3e}.$$

Indeed $\langle3|D(z)|0\rangle=e^{-|z|^2/2}z^3/\sqrt6$ while $\langle0|D(z)|3\rangle=-e^{-|z|^2/2}\bar z^3/\sqrt6$. All real initial displacements have the same full complex fringe. At the root of $e^{-r^2/2}J_0(2r\sqrt{s})=1/2$ both initial two-path matrices have diagonals 1/2 and off-diagonals 1/4.

Assume the source packet is phase matched to the restricted detector response so its normalized cross-spectral weight is nonnegative, with frequencies within 1% of $\omega_0$. The planar upper limit $s=1/2$ additionally requires matching the entire illuminated hemisphere. A nearly normal narrow cone has much smaller overlap. The common temporal filter can weight the in-band response. For a flat normalized cross-spectral density and $\omega_0\tau=\pi/6$,

$$g(\tau)=\sqrt{s}\,e^{i\pi/6}\operatorname{sinc}(\pi/600).$$

More generally any nonnegative normalized cross-spectral weight within that band gives $\operatorname{Im}(g^3)\ge s^{3/2}\cos^3(\pi/600)\cos(3\pi/600)$. After removing the central phase the spectral average lies in the sector of half-angle $\pi/600$ and has real part at least its cosine. The corresponding delay at 18.74 kHz is 4.45 microseconds. The two windows can overlap in time. Compare shifted windows on fresh identically prepared packets with the same phase reference. Finite-duration filters with spectral leakage require the measured complex overlap of the actual source and instrument. An ideal sharp frequency band requires a temporally extended filter.

The calibrated phase-sensitive port has probability $(1+\operatorname{Im}M)/2$. At the half-coherence coupling the flat-band replay gives the following delayed probabilities.

| Squared initial overlap $s$ | Coupling $r$ | Uniform coherent mixture | Vacuum–three-quantum coherence |
|---:|---:|---:|---:|
| 0.5 | 0.81301373 | 0.5 | 0.508370753 |
| 0.1 | 1.07211996 | 0.5 | 0.501344871 |
| 0.000167 | 1.17721343 | 0.5 | 0.500000108 |

A second positive coherent mixture can fit both readings exactly. Put angular weight $[1+2a\cos(3\phi)]/(2\pi)$ on the unit-amplitude circle. This preserves the radiative occupation-number law, its two-point data and the entire first optical axis. Its normalized imaginary fringe is $2a J_3(2|z|)\sin(3\arg z)$. Choosing $a=e^{-1}|z|^3/[6J_3(2|z|)]$ matches the delayed datum. The three rows require $a=0.39984,0.37864,0.36790$, all within the positivity limit of one half.

## An exclusion with six bounded harmonics

Fix the delayed quadrature, take $d=0.35$ and use $k d$ for $k=1,\ldots,6$ with the same temporal window. Write $u=d|g|$, $A=2u$, $V_k=e^{-(kd)^2/2}$ and $m_k=M_k/V_k$. A positive drive independent of the common calibrated blank has $m_k=E[e^{iky}]$ for one real random phase $y$. This imposes no support, energy or number-count restriction on the drive. Consider the square of the real trigonometric polynomial

$$F(y)=-4\sin^3y+2A\sin^2y+3A^2\sin y-A^3.$$

Writing $F^2=\sum_{k=-6}^{6}c_k e^{iky}$, the score $B=c_0+2\operatorname{Re}\sum_{k=1}^6 c_km_k$ equals $E[F^2]$ under this hypothesis and must be nonnegative. Each harmonic uses a fresh packet and two optical analysis phases as needed. The source phase, detector response and phase of each blank must be calibrated across all six strengths. Calibration on empty-input trials measures the blank marginal. Source-dependent changes of the background require a different model. [Characteristic-function tests with a common vacuum](tt-calibrated-harmonics.md) · [Nonclassicality criteria in terms of moments](https://doi.org/10.1103/PhysRevA.71.011802)

The polynomial comes from the difference of the Chebyshev polynomials $T_2(x)-T_3(x)$ with $x=\sin y/A$. For $p=(T_2-T_3)^2$ we have $p'(0)=-6$ and $p'''(0)=120$. The term added to $m_k$ is $i k^3 u^3\sin(3\arg g)/(3e)$. Evaluating the third derivative of $p(\sin y/A)$ at zero gives an independent score formula,

$$\frac{B_Q}{A^6}=
\int_0^{2\pi} p\!\left(\frac{\sin(A\sin\phi)}{A}\right)\frac{d\phi}{2\pi}
-\frac{5+u^2}{e}\sin(3\arg g).$$

The integral alone is the scaled score of the uniform coherent mixture. For small $s$ it tends to one by Chebyshev orthogonality. In the flat-band example $B_Q/A^6$ tends to $1-5/e<0$. The raw signal becomes small with mode overlap.

| $s$ | $B_C$ | $B_Q$ | Equal absolute fringe error that reaches zero score, ideal known blank |
|---:|---:|---:|---:|
| 0.5 | 0.01235647 | −0.01502455 | 0.00056505 |
| 0.1 | 0.00011307 | −0.00010386 | 0.0000039641 |
| 0.000167 | $5.479\times10^{-13}$ | $-4.600\times10^{-13}$ | $2.060\times10^{-14}$ |

The last column is $|B_Q|/(2\sum_{k>0}|c_k|/V_k)$. Uncertainty in each complex blank must also be propagated through its ratio before claiming exclusion. These are predicted fringes of a specified linear quantum field and detector, with no observed gravitational detections.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_delayed_packet.py` for the wavefunction integration and classical counterexample. Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_delayed_score.py` for the independent Fourier-coefficient and angular-integral score calculations.
