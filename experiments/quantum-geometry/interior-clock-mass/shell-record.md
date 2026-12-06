# Can a calibrated shell record explain four equal clock fringes?

Preparing four clock branches individually allows the displacement and temperature of a mechanical mode to be measured before clock interference is tested. A linear radial mode then predicts six fringe magnitudes, one per pair of branches. The same data can test whether unobserved modes could bring all six to the value $s=1-\eta$ used in §39.13. The shell parameters below are illustrative. Laboratory measurements remain open. [Four-branch clock preparation and chapter reference](four-branch-pinching.md) An [escaping energy record](null-shell-scattering.md) gives a visibility test using measured energy bins. For eight individually preserved modes, a [single return probability](eight-mode-return.md) bounds errors on subsequent ports.

## From a gravitational energy to a calibrated force

At areal radius $R$ let $m_a$ be the interior Schwarzschild mass in length units, $\mu_b$ the shell proper mass in the same units and $f_a=\sqrt{1-2m_a/R}$. The exterior energy on the ordinary static branch is $E_{ab}=(c^4/G)(m_a+\mu_b f_a-\mu_b^2/(2R))$, with exterior clock rate $z_{ab}=f_a-\mu_b/R>0$. A virtual outward displacement at fixed $m_a,\mu_b$ gives the generalized force
$$
F_{ab}=-\partial_R E_{ab}=-\frac{c^4}{G R^2}
       \left(\frac{\mu_b m_a}{f_a}+\frac{\mu_b^2}{2}\right).
$$

This partial derivative specifies a loading protocol. A transparent static shell held by its own surface pressure $p$ has $d\mu/dR=-8\pi R p$, where $\mu=4\pi R^2\sigma$ in geometrized units. The static junction pressure is $p/\sigma=(1/(f_a z_{ab})-1)/4$. Substitution gives $z_{ab}\,d\mu/dR=-(\mu_b m_a/f_a+\mu_b^2/2)/R^2$. The total energy slope vanishes at equilibrium for every branch. Independent force calibration must therefore include the work of the support, controls and any energy store under the actual radial variation. [Lobo and Crawford, thin-shell junction and conservation equations](https://arxiv.org/abs/gr-qc/0507063)

For a suddenly applied constant load, assume a common small radial displacement coordinate, effective inertia $I$, angular frequency $\omega$ and external holding time $T$ referred to infinity. Prepare the mode in the same thermal state independent of the clock, with mean occupation $\bar n$. The Hamiltonian adds $\hbar\omega b^\dagger b-F_{ab}x_0(b+b^\dagger)$ to the static energy, with $x_0=\sqrt{\hbar/(2I\omega)}$. The conditional mean displacement and the normalized fringe obey
$$
\alpha_i=\frac{F_i x_0}{\hbar\omega}(1-e^{-i\omega T}),\qquad
-\log V_{ij}=\tfrac12(2\bar n+1)|\alpha_i-\alpha_j|^2
=\frac{(2\bar n+1)\sin^2(\omega T/2)}{I\hbar\omega^3}(F_i-F_j)^2.
$$

With each clock branch held fixed, read $\langle x\rangle/(2x_0)$ and $\langle p\rangle/(2p_0)$, where $p_0=\hbar/(2x_0)$, as the real and imaginary parts of $\alpha$. A common shift cancels. Measure the thermal covariance independently. In separate coherent preparations normalize each two-branch Ramsey visibility to its reference contrast, using a shared phase convention for complex tomography. All six radial contributions revive at an integer number of periods. Spectator modes can retain records through a revival. [Thermal visibility and multiple frequencies](broadband-visibility.md)

At $R=10$, with $m_a=1.3875,1.472$ and $\mu_b=0.5,0.7$, the fixed-mass loads in units of $c^4/G$ in the order $00,10,01,11$ are $-4/425,-841/84000,-2359/170000,-883/60000$. Away from a revival the ratio $(-\log V_{00,11})/(-\log V_{00,10})$ is $1434667129/18361225\simeq78.136$. For example, if *mechanical quadratures and thermometry* give $-\log V_{00,11}=-\log(0.80)$, the predicted $V_{00,10}$ is $0.997148$. Both clock fringes remain available for testing. A discrepancy beyond calibration uncertainty would exclude this specified single-mode account.

## What could hidden thermal modes add?

For $d$ branches assemble one row $x_i$ per branch. For each independent observed mode include $\sqrt{2\bar n+1}\,(\Re\alpha_i,\Im\alpha_i)$. Let $J=I_d-\mathbf 1\mathbf 1^\top/d$ and $X_c=JX$. For $0<s\le1$, put $\Gamma=-\log s$. Independent thermal modes with freely selectable conditional displacements can complete the observed record to $|C_{ij}|=s$ on every distinct pair if and only if
$$
B=\Gamma J-X_cX_c^\top\succeq 0
\quad\Longleftrightarrow\quad
\Gamma\ge\lambda_{\max}(X_cX_c^\top).
$$

The required total squared distance between distinct rows is $2\Gamma$. Double centering the squared-distance matrix by $-J(\cdot)J/2$ gives $\Gamma J$. The extra centered rows must have Gram matrix $B$. Conversely factor a positive semidefinite $B=YY^\top$ and use its rows as additional displacements. The resulting centered Gram fixes all distances. Exactly $\operatorname{rank} B$ extra real coordinates suffice, or $\lceil\operatorname{rank}B/2\rceil$ oscillators when both quadratures are freely controllable and only magnitudes are specified. For four branches the complete record is a regular tetrahedron when $s<1$. Additive local forces give a parallelogram $x_{00}+x_{11}=x_{10}+x_{01}$ in every linear mode, which precludes such a tetrahedron if all modes obey that restriction. A single common impulse under the fixed-mass shell loads gives four collinear points. [Multimode coherent-state Gram matrices](https://arxiv.org/abs/1809.05187)

## How phase measurements change the test

Consider a separate calibration in which one measured mode records just bit $A$. The two groups of two branches have whitened records $+u,-u$ along one real axis. Its Gram multiplier is one within groups and $r=e^{-2u^2}$ across groups after correcting known branch phases. Take $0<r<1$. All three ceilings below are attainable under the indicated independent-environment assumptions.

| Additional record and target | Largest uniform $s$ | At $r=3/4$ |
|---|---:|---:|
| Freely displaced independent thermal modes, six magnitudes | $r^2$ | $9/16$ |
| Arbitrary independent dephasing channel, six complex multipliers all $+s$ | $r/(2-r)$ | $3/5$ |
| Arbitrary independent dephasing channel, six magnitudes | $r/\sqrt{2-r^2}$ | $3/\sqrt{23}$ |

1. The centered observed column has squared length $4u^2$, so the thermal ceiling follows from $B$. At equality $B$ has rank two. Using separate real displacement axes for the two extra coordinates also gives real positive multipliers in this split example.
2. Independent dephasing multiplies entries by a correlation matrix $H$, the Gram matrix of unit environmental records. With every observed $G_{ij}\ne0$, complex tomography fixes $H_{ij}=C_{ij}/G_{ij}$. For $C_{ij}=s$ at $i\ne j$ the required hidden overlaps are $s$ within each group and $t=s/r$ across groups. The real matrix has eigenvalues $1-s,1-s,1+s-2t,1+s+2t$. A positive semidefinite matrix with unit diagonal supplies normalized records by Gram factorization. [Chefles, Jozsa and Winter, Gram criterion](https://arxiv.org/abs/quant-ph/0307227)
3. When only absolute values are prescribed, let $S_A,S_B$ be the sums of the two unit-record projectors in each group. Then $4t^2=\operatorname{tr}(S_A S_B)\le\sqrt{\operatorname{tr}S_A^2\,\operatorname{tr}S_B^2}=2+2s^2$. To attain equality choose $(a,\pm b)$ and $(a,\pm ib)$, where $a^2=(1+s)/2$ and $b^2=(1-s)/2$. Each within-group overlap equals $s$, and each cross-group overlap has magnitude $t_{\max}=\sqrt{(1+s^2)/2}$. Tensor each pair with its own unit label. Choosing mutual label overlap $t/t_{\max}$ realizes any $0\le t\le t_{\max}$.

For example, $s=2/3$ passes all six two-branch magnitude checks at $r=0.75$ and exceeds even the most permissive joint ceiling. At $s=0.61$ an independent environment can reproduce the six magnitudes, while complex tomography fixing all multipliers to $+0.61$ excludes that explanation.

There is also a phase test at saturated thermal distances. Take the four sign triples $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$ divided by two. Pack the first two coordinates as one complex vacuum displacement and the third as a real displacement in a second vacuum mode. Every overlap magnitude is $e^{-1}$. The cyclic product of overlaps on the first three vertices has principal phase of absolute value one radian. Branch rephasing cancels from that product. An independent residual record preserving all six magnitudes must have every overlap of modulus one, so its records are parallel and its triangle phase vanishes. The original triangle phase can therefore be observed even at exactly equal visibility magnitudes.

These predictions compare a specified shell response to a clock channel. Assigning a residual effect to gravity requires independent measurements of environmental coupling, phase references and support mechanics. The world-operator construction supplies the uniform channel under test. Its algebra alone leaves the force protocol, temperature and holding time undetermined.

Run `python3 experiments/quantum-geometry/interior-clock-mass/shell_record.py` from the repository root. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1103)
