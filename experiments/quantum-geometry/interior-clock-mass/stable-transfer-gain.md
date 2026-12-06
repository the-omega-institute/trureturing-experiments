# How much shell-clock coupling survives causal radial stability?

Consider uncharged, noncrossing spherical shells in vacuum, with positive proper masses, ordinary untrapped junctions and nonnegative enclosed Schwarzschild masses. Each surface has its own conserved barotropic material. We ask how large the mixed ADM energy of two infinitesimal compensated transfers can be when **each** shell is a stable radial equilibrium with causal material response. Units are $G=c=1$ until the final rate comparison.

## Radial stability on either side of a Schwarzschild mass

At shell radius $R$, let $a=\sqrt{1-2m_-/R}$ and $b=\sqrt{1-2m_+/R}$, so $0<b<a\le1$. The shell rest mass is $\mu=4\pi R^2\sigma$. For a spherical perturbation with no flux and no shell crossing, the adjacent Schwarzschild masses are conserved. The ordinary moving-shell equation gives

$$
m_+=m_-+\mu(R)\sqrt{a(R)^2+\dot R^2}-\frac{\mu(R)^2}{2R}.
$$

Here $\dot R$ is the derivative with respect to shell proper time. The coefficient of $\dot R^2$ at rest is $\mu/(2a)>0$. Write $E(R)$ for this right side at rest. Conservation of surface energy gives $\mu'=-8\pi R p$. At equilibrium $w=p/\sigma=(1/(ab)-1)/4$. For a local equation of state $v=dp/d\sigma$, linear radial stability requires $E''>0$, and direct differentiation at equilibrium gives

$$
\frac{R^2E''}{\mu}=4b(1+w)(v-v_*),\qquad
v_*=\frac{1/(ab)-1}{4}
+\frac{a^{-2}+b^{-2}-2}{4(1+3ab)}.
$$

For example, $E'=(2b\mu/R)(w_{\rm stat}-p/\sigma)$, using the outgoing root at the instantaneous turning point. At an equilibrium $E'=0$, the derivative of $w_{\rm stat}$ can be taken at fixed $m_\pm$. Differentiating $w_{\rm stat}$ and using $\sigma'=-2\sigma(1+w)/R$ gives the displayed threshold. Each vacuum region remains Schwarzschild in a radial motion. Fixing its mass selects the corresponding conserved energy, and linearizing the shell equation gives squared radial frequency $aE''/\mu$. Other modes and external elastic attachments require separate dynamics. [Static shell energy conditions and radial perturbations](https://arxiv.org/abs/0707.1636) · [Flat-interior critical sound speed and cubic](https://arxiv.org/abs/2610.17629)

Both terms in $v_*$ decrease as either root increases on this domain. Enforcing $v_*<v\le1$ gives two constraints.

- Since $a\le1$, $v_*(1,b)<1$, which requires $b>f_*$, where $15 f_*^3+3f_*^2-f_*-1=0$ and $f_*=0.395294962491\ldots$. The expression $v_*(1,b)$ decreases strictly from infinity to zero and crosses one at this root. At the static dominant-energy endpoint $a=1$, $b=1/5$, stability instead demands $v>4.75$.
- Since $b<a$, $v_*(a,a)<1$. Substitution gives $v_*(a,a)=3(1-a^4)/(4a^2(1+3a^2))$. Thus $a^2>1/3$, or $R>3m_-$. This is a constraint on the **interior** mass at each surface.

## Consequences for clock transfer

In the [fixed-radius transfer Hessian](shell-transfer-overlap.md), shell $i$ has roots $a_i,b_i$, downstream factor $P_i=\prod_{j>i}b_j/a_j$, and exterior clock rate $z_i=P_i b_i$. Two outward transfers on $[h,k)$ and $[j,l)$ have cross coefficient $-\sum q_i$ on their overlap for unit exterior-energy contrasts. Here $q_i=P_i^{-1}[(R_i-2m_i)^{-1}-(R_{i+1}-2m_i)^{-1}]$. Denote the positive inverse-length difference by $K_i=1/R_i-1/R_{i+1}$. The lapse increases outwards because $z_i/z_{i+1}=b_i/a_{i+1}\le1$. In particular, matching the transfer energies at infinity limits the available exterior contrasts to $z_h\epsilon_A,z_j\epsilon_B$ when their maximum local contrasts are $\epsilon_A,\epsilon_B$ at the inner endpoints.

The exact identities and stability bounds on each overlap interval are

$$
\frac{z_i^2q_i}{K_i}=\frac{P_i}{a_{i+1}^2}<3,\qquad
\frac{z_iq_i}{K_i}=\frac{1}{b_i a_{i+1}^2}<\frac{3}{f_*}=7.589269494\ldots.
$$

Since both transfer starting indices precede or equal every overlap index, $z_hz_j\le z_i^2$ and $\sqrt{z_hz_j}\le z_i$. Summing the positive weights gives the same bounds for an arbitrary nonempty overlap. Reversing a transfer changes its sign. Thus, at fixed endpoint energy contrasts and radii, the exterior mixed energy grows by less than **3** times the weak-field value. For a phase rate divided by the geometric mean of two linewidths, the factor is below **7.590** if the independent proper-time decay rates are attached to the inner endpoints and redshift as $\Gamma_{A,\infty}=z_h\Gamma_{A,\rm loc}$ and $\Gamma_{B,\infty}=z_j\Gamma_{B,\rm loc}$. The weak-field rate used for this comparison is $G|\epsilon_A\epsilon_B|\sum_i K_i/(\hbar c^4)$. If the noise is distributed over multiple shells or referenced to external lab time, its conversion needs to be measured. [Single-hold readout and its linewidth criterion](one-hold-herald.md)

## Approaching both bounds

Take a flat center, $R_1=1$, $b_1=f_*+\epsilon$, $a_2^2=1/3+\epsilon$, $b_2=a_2-\epsilon^2$, and $R_2=(1-b_1^2)/(1-a_2^2)$. The shells have positive mass and strictly satisfy the dominant energy condition for small positive $\epsilon$. For the first shell, $v_*(1,b_1)<1$ by strict monotonicity. For the second, the deficit $1-v_*(a_2,a_2)$ grows linearly with $\epsilon$ at zero (the derivative of $v_*(\sqrt u,\sqrt u)$ at $u=1/3$ is $-21/4$). Changing $b_2$ by $\epsilon^2$ changes the smooth threshold by $O(\epsilon^2)$. An affine local equation of state with $v=1$ therefore stabilizes both. The limiting geometry has a marginal inner shell and zero outer material. Both suprema are approached by positive-mass stable configurations.

Use two independent logical energy changes along the same $1\to2$ transfer direction, and take their infinitesimal limits at each positive $\epsilon$. The replay recomputes the complete nested junction masses of the four branches. It also compares 24 restoring or destabilizing radial curvatures with second differences of the conserved energy, integrating the affine equation of state for each perturbation.

| $\epsilon$ | $R_2/R_1$ | Exterior energy gain | Proper linewidth-normalized gain |
| ---: | ---: | ---: | ---: |
| $10^{-2}$ | 1.27269441 | 2.912124 | 7.186424 |
| $10^{-4}$ | 1.26568409 | 2.999100 | 7.585075 |
| $10^{-6}$ | 1.26561355 | 2.999991 | 7.589228 |

The result bounds the local second derivative evaluated on static, stable backgrounds. Finite energy transfers change the material equilibria. Treating those branch energies as a coherent interaction additionally requires preparation, recombination, and an energy budget for all supports and drives. These conditions are particularly relevant near a limit where the radial restoring force tends to zero.

Run `python3 experiments/quantum-geometry/interior-clock-mass/stable_transfer_gain.py` from the repository root. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1233)

The [released-shell clock experiment](released-shell-clock.md) follows the radial degrees of freedom after a sudden transfer and tests whether their finite-time phase and residual records allow entanglement to reach a fresh clock.
