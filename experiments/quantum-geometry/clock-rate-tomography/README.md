# How flight times can determine a gravitational clock rate

Measuring a proper-time phase in §39.13 requires an independent calibration of the lapse, the ratio of a static local clock rate to the chosen reference time. Radial light echoes can agree for distinct interiors. In four dimensions a conformal change supported away from emitter and detector can preserve all vacuum light arrival times. This experiment adds timed massive probes and gives conditions under which the clock rate becomes identifiable. [Shell clock and radar](https://github.com/the-omega-institute/trureturing-experiments/pull/1010) · [Conformal ambiguity of light observations](https://arxiv.org/abs/1405.3386) · [Jacobi metric for massive particles](https://arxiv.org/abs/1508.06755)

Use units $c=1$. Assume a static spherical spacetime with metric
$$
ds^2=N(\ell)^2[-dt^2+d\ell^2+C(\ell)^2d\Omega^2].
$$
Light determines the optical geometry under suitable inverse-data conditions. Here the optical distance $\ell$, optical angular radius $C(\ell)$ and normalization of $t$ at the detector are calibrated inputs. The areal radius is $N C$. Massive probes follow timelike geodesics through transparent matter with negligible scattering or backreaction. A fixed exterior clock converts its proper time to $t$. These assumptions can themselves fail in an instrument. The unknown quantity is $V=N^2$.

## All energies on one radial path

Let $L$ be the one-way optical length, $E$ the conserved energy and $\mu$ the rest mass. Put $z=\mu^2/E^2$. For a radial out-and-back path with $z\sup V<1$, the ratio of its flight time to its light flight time is
$$
F(z)=\frac{1}{L}\int_0^L(1-zV(\ell))^{-1/2}\,d\ell .
$$
The Taylor coefficient of $z^n$ is $4^{-n}\binom{2n}{n}$ times the optical-length mean of $V^n$. Exact data on an open energy interval determine all moments by analyticity. Polynomial approximation on the compact range of $V$ then determines its distribution. This data type loses the ordering of path segments. Under an independently justified nondecreasing continuous lapse, the distribution's quantile reconstructs $V$ in its original optical coordinate (with continuous limits at the endpoints). The repository already proves the quantile transport identity. The physical interpretation and reduction here are written arguments. [Frozen quantile identity](https://github.com/the-omega-institute/trureturing/blob/5137ad75c26070e15da3cbae2698d619d6785b8f/D5/S3/Analytic/Probability/CompactQuantile.lean#L253)

## A family of paths between labelled detectors

Suppose $C$ increases smoothly from zero to $C_b$ and $dC/d\ell>0$. At boundary radius $C_b$, use tagged emitter and receiver positions and a smoothly identifiable ray with one simple turning point. Data must cover the depths to be reconstructed. For each ray let $\beta=J/E$ be its angular momentum per energy. The radial abbreviated action divided by energy for the inward and outward legs is
$$
w(\beta,z)=2\int_{\ell_{\rm turn}}^{\ell_b}\sqrt{1-\beta^2/C^2-zV}\,d\ell .
$$
In a matter-wave protocol $Ew/\hbar$ is a radial phase in the eikonal approximation. At $z=0$ the integrand vanishes at the lower endpoint. Differentiating at fixed $\beta$ gives
$$
H(\beta)=-w_z(\beta,0)=\int_\beta^{C_b}\frac{V(C)\,\ell'(C)\,C}{\sqrt{C^2-\beta^2}}\,dC .
$$

Timing can supply this derivative without an absolute wave phase. Write $\Theta=-w_\beta$ for the angular separation traversed by the chosen ray. The fixed-endpoint reduced action is $S=E[w(\beta,z)+\beta\Theta]$. Stationarity in $\beta$ removes the first-order change of impact parameter when $\Theta$ is held fixed. Since $\partial_E S$ at fixed rest mass and endpoints is flight time, one obtains
$$
T(\Theta,z)=T_0(\Theta)+zH(\beta_0)+o(z),
\qquad \beta_0=dT_0/d\Theta .
$$
This expansion assumes a smoothly varying nondegenerate endpoint branch and adequate regularity of its action. In an experiment vary the measured specific energy and re-aim the ray at the same receiver. A constant offset in the time difference of those two receivers cancels in the slope. Tagging the endpoints or tracking a specific image matters if multiple rays are present. Holding $\beta$ fixed and allowing the arrival position to move gives the distinct slope $H+\beta H'$. A mass- or energy-dependent detection delay can mimic either slope. It must be independently calibrated. The radial limit has $H(0)=\int V\,d\ell$, in agreement with the radial round-trip derivative.

## Recovering the clock profile and bounding cell errors

Set $x=\beta^2$, $B=C_b^2$, and $g(y)=V(\sqrt y)\ell'(\sqrt y)$. Then $2H(\sqrt{x})=\int_x^B g(y)/\sqrt{y-x}\,dy$. Integrating twice uses $\int_t^y dx/\sqrt{(x-t)(y-x)}=\pi$, giving
$$
J(t)=\frac{2}{\pi}\int_t^B\frac{H(\sqrt x)}{\sqrt{x-t}}\,dx=\int_t^B g(y)\,dy.
$$
Thus $-J'=g$ almost everywhere. Dividing by the known $\ell'>0$ gives $V$ even when the clock rate rises and falls along the path. This is a spherical Abel inversion of time-of-flight data. It calibrates a static metric within the specified class. Inferring shell–clock entanglement still requires independent joint measurements. Extra nonmetric interactions of the massive probes would change the forward equation.

For data with a simultaneous uniform error bound $\epsilon$ on $H$, the uncertainty in $J(t)$ is at most $4\epsilon\sqrt{B-t}/\pi$. The average of $g$ on a finite cell $[a,b]$ is $(J(a)-J(b))/(b-a)$. Its error is bounded by $4\epsilon(\sqrt{B-a}+\sqrt{B-b})/[\pi(b-a)]$. This bound assumes coverage of the interval rather than a handful of measured angles. Interpolation, finite-energy extrapolation, unknown optical geometry and apparatus biases need their own uncertainties. For the radial data alone the estimate $2(F(z)-1)/z$ of the first moment has error at most $2e/z+(3/4)zV_{\max}^2/(1-zV_{\max})^{5/2}$ when the error on $F(z)$ is bounded by $e$.

The replay integrates timelike rays at two nonzero $z$ values, shooting for fixed endpoints. It compares the extrapolated slopes to the analytic Abel transform for $C=\ell$, $C_b=1$ and $V=1-C^2/2+C^4/2$. It then reconstructs the mean in four squared-radius cells from that transform. This nonmonotone fixture tests the inverse calculation and has no assigned Einstein matter source or observational data. Run `python3 experiments/quantum-geometry/clock-rate-tomography/replay.py`. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1014)
