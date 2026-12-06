# A four-visibility test for three concentric shell loads

Two controls set the central mass and the proper mass of the outer shell. Four branch visibilities suffice to test a passive thermal response that acts independently on the three areal radii. The sign test below assumes the same nonzero response for all four branches during one common hold. It applies to the visibility magnitudes. Complex phase calibration is a separate measurement. [Multishell energy constraint and the four-level convention](shell-transfer-overlap.md)

## Fixed proper-mass loads

Measure masses and radii as lengths in a common unit $L$, with $G=c=1$. Use $R=(8,12,20)$, central mass $m_0=1$ or $2$ selected by bit $a$, and proper masses $\mu=(1/2,4/5,2/5)$ or $(1/2,4/5,9/10)$ selected by bit $b$. For ordered, momentarily stationary shells on the ordinary branch put $f_k=\sqrt{1-2m_{k-1}/R_k}$, $z_k=f_k-\mu_k/R_k>0$ and $m_k=R_k(1-z_k^2)/2$. At fixed proper masses the radial load, normalized by $c^4/G$, is

$$
F_k=-\partial_{R_k}m_3
=-\left(\prod_{j>k}\frac{z_j}{f_j}\right)
  \frac{\mu_k m_{k-1}/f_k+\mu_k^2/2}{R_k^2}.
$$

| Branch | $F_1$ | $F_2$ | $F_3$ |
|---|---:|---:|---:|
| 00 | −0.0099091203 | −0.0109798509 | −0.0025497839 |
| 10 | −0.0214744437 | −0.0183990707 | −0.0036936298 |
| 01 | −0.0096241753 | −0.0106641162 | −0.0062995137 |
| 11 | −0.0208201027 | −0.0178384383 | −0.0088731671 |

The first index labels the center and the second the outer shell. In SI an entry $F_k$ corresponds to force $(c^4/G)F_k$. Rescaling all geometric lengths together preserves these dimensionless loads. The replay checks all twelve against direct central differences of the exterior mass at 70 decimal digits.

## The visibility product

Let $\Gamma_{ij}=-\log V_{ij}=\tfrac12(F_i-F_j)^\top B(F_i-F_j)$, where $V_{ij}$ is the normalized visibility of a superposition of labels $i,j$. The shared positive semidefinite response $B$ includes the force-unit conversion, pulse and hold time, calibrated masses, frequencies and initial thermal variances. For a conditional constant load suddenly applied to independent harmonic modes, the physical-force diagonal weight of mode $k$ is $2(2\bar n_k+1)\sin^2(\omega_k T/2)/(I_k\hbar\omega_k^3)$. A branch-independent baseline force drops out. This single quadratic form assumes a common initial state and the same linear dynamics across all branches.

Put $u=F_{01}-F_{00}$ and $v=F_{11}-F_{10}$. An increase in outer proper mass at fixed center reduces $z_3/f_3$, which weakens the first two inward loads, and increases the magnitude of the third inward load. Both opposite edges therefore have signs $(+,+,-)$ throughout the positive-mass ordinary branch considered here. Their Euclidean cosine in the given radius coordinates is $0.99850119$. Expanding the four squared distances gives

$$
\log\frac{V_{01,11}V_{00,10}}{V_{01,10}V_{00,11}}
=\Gamma_{01,10}+\Gamma_{00,11}-\Gamma_{01,11}-\Gamma_{00,10}
=u^\top Bv .
$$

For $B=\operatorname{diag}(b_1,b_2,b_3)$ this equals $1.86451\times10^{-7}b_1+1.77011\times10^{-7}b_2+1.94219\times10^{-5}b_3$ to the precision shown. Any nonnegative diagonal response with at least one nonzero weight predicts a strictly larger numerator product. Four equal normalized visibilities violate this prediction. A simultaneous confidence interval for the measured log ratio tests the sign. Excluding a signal arbitrarily close to zero additionally requires a calibrated lower limit on at least one weight. At complete motional revival all three weights can vanish.

The two remaining fringes give a sharp test independent of the overall response scale. Divide the log ratio by $2\sqrt{\Gamma_{00,01}\Gamma_{10,11}}$. The result is the cosine of $u,v$ in the response metric. Let $r_i=v_i/u_i$, $L=\min_i r_i$ and $H=\max_i r_i$. Weight $r_i$ by probabilities proportional to $b_i u_i^2$. The measured cosine is then $\mathbb E[r]/\sqrt{\mathbb E[r^2]}$. Since $r^2\le(L+H)r-LH$, minimizing over the mean gives the sharp lower bound $2\sqrt{LH}/(L+H)=0.96855$ to five decimals. Putting probabilities $H/(L+H)$ and $L/(L+H)$ on the two endpoint ratios attains it. A joint upper confidence limit below this floor rejects every such diagonal response when both normalizing losses are resolved.

## Coupled radial response and support

The matrix $E=(F_{10}-F_{00},F_{01}-F_{00},F_{11}-F_{00})$ with edges as columns has determinant $1.908113078664\times10^{-9}$. Thus the four loads are affinely independent. Requiring unit squared distances for every pair fixes $B=E^{-\top}(I+\mathbf1\mathbf1^\top)E^{-1}/2$, which is positive definite. Multiplying $B$ by a positive scalar changes the common visibility. In the three given areal-radius coordinates its spectral condition number is $795975.47$, and that of its square root is $892.17$. The replay verifies all six distances. Implementing this coupled response needs measured mode mixing, inertias and thermal spectra. These quantities are unassigned in the example. Changing the mechanical coordinate scales changes the reported condition number.

Pressure provides a physical counterexample to the fixed-proper-mass force assumption. For a shell in static equilibrium without flux, $p/\sigma=[1/(f_k z_k)-1]/4$ and $d\mu_k/dR_k=-8\pi R_kp$. The additional term $z_k\,d\mu_k/dR_k$ cancels the shell's local radius slope before it propagates to the exterior. This cancellation holds separately in each static branch. At fixed $R_k,\mu_k$, the surface density $\sigma=\mu_k/(4\pi R_k^2)$ is fixed while the required pressure increases strictly with enclosed mass. One barotropic relation $p=p(\sigma)$ cannot support both enclosed masses at that radius with the same proper mass. Branch-dependent material states, active support or external stresses would need to be included in the energy and load calibration. A dwell experiment also requires coherent preparation, branch-conditioned force measurements, a common exterior-time reference and a small enough radial motion for the calibrated response to hold. No measured shell parameters or fringe data enter this replay. [Static shell stress and junction equations](https://arxiv.org/abs/gr-qc/0212124)

Run `python3 experiments/quantum-geometry/interior-clock-mass/three_shell_visibility.py`. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1115)

After static pressure balances the linear force, a sudden internal transition can still change the radial width and Ramsey visibility through the local pressure slope. [Radial squeezing and matched control](pressure-quench.md)
