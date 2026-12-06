# Where two compensated clock transfers have a direct cross energy

Consider $N$ concentric spherical shells with fixed ordered areal radii $R_1<\cdots<R_N$ and proper masses $\mu_i$, enclosing fixed central mass $m_0$. In units $G=c=1$, take the ordinary untrapped junction at zero radial velocity. Define $F_i^-=\sqrt{1-2m_{i-1}/R_i}$ and $F_i^+=F_i^- -\mu_i/R_i>0$. Then $m_i=R_i[1-(F_i^+)^2]/2$ is the mass in the next vacuum region and $M=m_N$ is the exterior ADM mass. This energy constraint applies on a momentarily stationary slice. Holding it for a common exterior time also requires surface stresses satisfying the static junction equations. [Multi-shell junction, Eqs. 3.16–4.1](https://pure.mpg.de/rest/items/item_153136/component/file_153135/content#page=9)

## Fixed-radius mass response

Put $L_i=F_i^+/F_i^-$, $P_i=\prod_{j>i}L_j$, and $z_a=\partial_{\mu_a}M=P_a F_a^+$. For an affine change of proper masses, $v_i=\dot m_i=L_i v_{i-1}+F_i^+\dot\mu_i$, with $v_0=0$. Differentiating once more and completing the square gives

$$
\ddot m_i=L_i\ddot m_{i-1}-\frac{v_i^2}{R_i-2m_i}
            +L_i\frac{v_{i-1}^2}{R_i-2m_{i-1}}.
$$

Define $q_i=[1/(R_i-2m_i)-1/(R_{i+1}-2m_i)]/P_i$ for $i<N$, and $q_N=1/(R_N-2m_N)$. All $q_i$ are positive. Multiplying the derivative identity by $P_i$ and summing telescopes. Since $P_i v_i=\sum_{a\le i} z_a\dot\mu_a$, the full Hessian $H$ obeys

$$
-\dot\mu^\top H\dot\mu
=\sum_{i=1}^N q_i\left(\sum_{a\le i}z_a\dot\mu_a\right)^2,\qquad
-\frac{H_{ab}}{z_a z_b}=\sum_{i\ge\max(a,b)}q_i .
$$

The weighted prefix sums are an invertible triangular change of variables, so $H$ is strictly negative definite. [Original Hessian derivation](https://github.com/the-omega-institute/trureturing-experiments/issues/1030#issuecomment-7452860859)

For an outward transfer $a\to b$, $a<b$, decrease $\mu_a$ by $h/z_a$ and increase $\mu_b$ by $h/z_b$, using the baseline rates. The first-order exterior mass shift is zero. Its weighted prefix is $-h$ on $[a,b)$ and zero elsewhere. Reversing the transfer flips the sign. For unit transfer directions $A,B$ with orientation $\sigma_i=+1$ outward and $-1$ inward and half-open index intervals $I_A,I_B$, the cross coefficient is

$$
H(A,B)=-\sigma_A\sigma_B\sum_{i\in I_A\cap I_B}q_i .
$$

Two transfers that share only an endpoint have zero quadratic cross coefficient. A single nonzero transfer has a negative self shift $-h^2\sum_{i\in I_A}q_i/2+O(h^3)$. If the inner block is compensated *exactly* so its outer enclosed mass agrees, every strictly exterior shell receives the same input and propagates the equality. At a shared boundary, adding the same additional proper mass $b$ shifts the outgoing mass by $F^+b-b^2/(2R)$, with $F^+$ already fixed by that enclosed mass.

## Four logical levels

Use a flat center with $R=(5,8,12,18)$ and $\mu=(0.35,0.6,0.75,1)$ in one geometric mass unit. The replay uses 80 decimal digits and recomputes all four masses $M_{xy}=M(\mu+h x A+h y B)$ for $x,y\in\{0,1\}$. Their conditional mass difference is $D=M_{11}-M_{10}-M_{01}+M_{00}$. This forward four-level experiment gives $D/h^2=H(A,B)+O(h)$.

| Transfers | $D/h^2$ at $h=10^{-5}$ | $D/h^2$ at $h=10^{-10}$ | Hessian |
|---|---:|---:|---:|
| $1\to2$, $2\to4$ | $-7.05568\,10^{-8}$ | $-7.05569\,10^{-13}$ | 0 |
| $1\to3$, $2\to4$ | $-0.07186318058$ | $-0.07186329889$ | $-0.07186329889$ |
| $1\to3$, $4\to2$ | $+0.07186335208$ | $+0.07186329889$ | $+0.07186329889$ |

One $1\to3$ transfer alone gives $(M_{10}-M_{00})/h^2=-0.09463442769$ at $h=10^{-15}$. For the adjacent pair, the remaining finite-step signal scales cubically. All ten independent elementary Hessian entries agree with direct four-level differences to $6.6\times10^{-18}$ at $h=10^{-15}$. The replay also checks the static surface pressure of these configurations, $p/\sigma=[1/(F^-F^+)-1]/4$, against the dominant energy condition. Maintaining the configurations through a coherent transfer still requires a material or support model and a consistent accounting of the support and drive energies.

If the branches are stationary energy eigenstates of a coherent Hamiltonian with these complete ADM energies, a common hold time $t_\infty$ gives a conditional phase $-t_\infty D_E/\hbar$, where $D_E$ is the same four-level difference in energy units. For geometric mass in metres $D_E=c^4 D/G$. Adding independent one-clock detunings cancels from this mixed difference. If all four complete branches including the work store and supports have exactly the same total ADM energy, free evolution under that Hamiltonian gives zero conditional phase. A clock interference experiment would additionally need coherent preparation, a shared exterior time reference and joint readout. The table evaluates classical junction masses.

Run `python3 experiments/quantum-geometry/interior-clock-mass/shell_transfer_overlap.py` for the four raw levels and their differences. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1076)

Varying three shell radii at fixed proper masses predicts a signed product of four Ramsey visibilities for independent radial modes. [Three-shell visibility test](three-shell-visibility.md)

A [two-pulse source-to-clock experiment](late-clock-transfer.md) uses two such conditional phases to test what a fresh receiver can learn coherently from a late-prepared input. It gives the exact thermal threshold for the proposed channel.

A [relational shell-clock calibration](relational-adm.md) keeps all four complete ADM masses identical and reconstructs the inner mixed energy from the conditional clock spectrum.
