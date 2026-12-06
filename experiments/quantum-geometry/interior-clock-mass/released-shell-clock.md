# Releasing the radial supports during a clock transfer

Keep the same positive-mass two-shell equilibrium in all four logical branches. Allow both radii to move, and ask whether the relaxed ADM mass splitting predicts the finite-hold phase measured by a clock. Each occupied logical bit transfers the same small **fixed local** comoving rest energy $h$ off shell 1 and $\eta h$ onto shell 2. A positive baseline population supplies the removed energy. Choosing $\eta=z_1/z_2$ at the initial equilibrium cancels the first-order ADM shift. The transferred energy follows the material and contributes no additional surface pressure. This specifies a branch loading law. Coherent switching, energy reservoirs outside the two-shell system and their phases require a separate implementation.

## Forces and inertia at infinity

Write $a_i,b_i$ for the inner and outer lapse roots and $P_1=b_2/a_2$, $P_2=1$, $z_i=P_i b_i$. Set $m=m_1$ and take a flat center. At a turning point $\partial_h M=-z_1+\eta z_2=z_2(\eta-b_1/a_2)$. The density of the elastic material obeys its own surface conservation law as the radius varies. At the unloaded equilibrium $\partial_{R_1}m_1=0$. Differentiating the ratio then gives the outward force per unit transfer, $F_i=-\partial_{R_i}\partial_h M$,

$$
 F_1=\frac{z_2 m}{a_2 b_1 R_1^2},\qquad
 F_2=-\frac{z_2 b_1 m}{a_2^3 R_2^2}.
$$

At equilibrium the radial stiffness matrix is diagonal. Each local radial derivative of the stationary enclosed mass vanishes, so propagating to the next junction introduces no mixed radial curvature. A local quadratic kinetic energy $\mu_i(dR_i/d\tau_i)^2/(2a_i)$ contributes to the exterior energy with factor $P_i$. Since $d\tau_i=z_i\,dt_\infty$ at the reference point, the exterior inertia and stiffness are

$$
 I_i=\frac{P_i\mu_i}{a_i z_i^2},\qquad
 K_i=\frac{4P_i\mu_i b_i(1+w_i)(v_i-v_{*,i})}{R_i^2},\qquad
 \omega_i^2=K_i/I_i .
$$

Here $w_i=p_i/\sigma_i$, $v_i=dp_i/d\sigma_i$ and $v_{*,i}$ is the marginal radial slope. Take a stable shell with $v_{*,i}<v_i\le1$. For the two parallel transfers the frozen-radius mixed coefficient is $H_0=-z_1^2[(R_1-2m)^{-1}-(R_2-2m)^{-1}]/P_1$. Minimizing the quadratic energy over the displacements gives $H_{\rm rel}=H_0-\sum F_i^2/K_i$. The numerical replay checks all six independent entries of the joint Hessian in $(R_1,R_2,h)$ and both inertias from the nonlinear moving-shell energy. It uses an affine local pressure law integrated through each radial perturbation. [Static stability and redshifts](stable-transfer-gain.md) · [Compensated energy Hessian](shell-transfer-overlap.md)

The physical choice of work store matters already at this order. If a controller continually resets the increments to $-h/z_1(R)$ and $h/z_2(R)$, their first-order exterior energy is identically zero as a function of both radii. That controller has position-dependent work and gives zero linear radial forces **for that loading term**. Combining the fixed-load forces with this different prescription would count incompatible controls.

## Finite hold and the radial record

Model the two radial modes as independent quantized harmonic oscillators initially in their common unloaded ground state. Suddenly apply the chosen logical loads, hold for exterior time $T$, then read out without observing the modes. A branch with bit sum $n$ exerts radial forces $nh F_i$. Put $u_i=\omega_i T$ and $\lambda=h^2/\hbar$ in consistent energy, length and time units. The driven oscillator leaves a coherent displacement proportional to $n(1-e^{-iu_i})$. Its evolution phase is quadratic in $n$. After removing local phases the mixed phase $\Theta$ and radial visibility $V$ between branches differing by one occupation are

$$
 \Theta=-\lambda H_0 T+
 \lambda\sum_i\frac{F_i^2}{I_i\omega_i^3}(u_i-\sin u_i),\qquad
 -\log V=\lambda\sum_i\frac{F_i^2}{2I_i\omega_i^3}(1-\cos u_i).
$$

The radial overlap between bit sums $n,n'$ is $V^{(n-n')^2}$. A ground-state displacement mechanism gives the same result if each force is reversed in sign. At simultaneous revivals $V=1$ and $\Theta=-\lambda H_{\rm rel}T$. For a soft mode at fixed $T$ its finite phase tends to $\lambda F_i^2 T^3/(6I_i)$ even as its static susceptibility diverges. The factor $1-\sin u_i/u_i$ multiplying the static radial phase can exceed one at intermediate times. Each bounded-time experiment uses a stable positive frequency. Near a soft mode, packet width and available harmonic range must be checked again. [Sudden-loading Ramsey evolution](sudden-ramsey.md) · [Recombined force bounds](closed-force.md) · [Experimental state-dependent-force gate in ions](https://pubmed.ncbi.nlm.nih.gov/12660778/)

## How much of this phase can a clock detect?

Use the one-hold protocol, with a Bell reference R on the source side, an equatorially prepared receiver, and the prespecified source-X herald. Let $p$ and $q$ be the independent equatorial contrasts on R and B before adding the radial record. For example one source pinching layer can give $p=s$. Diagonal thermal preparation followed by a Hadamard gives $q=1-2b$. For logical indices $(a,b),(c,d)$ the normalized heralded density matrix has entries
$p^{[a\ne c]}q^{[b\ne d]} V^{(a+b-c-d)^2}e^{i\Theta(ab-cd)}/4$.
The herald probability is $1/2$ for the stated Bell input. Its time and retention rule precede analyzer choices.

Remove local phases to write the coherent part as $e^{i\Theta Z_RZ_B/4}$. The partial transpose commutes with $X_RX_B$. In the two eigenspaces the determinants of the blocks of four times the partial transpose are
$$
 D_\pm=(1\pm pq)(1\pm pqV^4)
      -V^2(p^2+q^2\pm2pq\cos\Theta).
$$
Both diagonal entries of each block are nonnegative. The plus determinant is smallest at $\Theta=0$. There the state is a mixture of product states under a common Gaussian phase, so $D_+\ge0$. It follows that the heralded receiver is entangled with the reference **exactly when $D_-<0$**. In particular at $p=3/8,q=1/2$, even the best phase requires $V>0.948703\ldots$. Measuring the independent contrasts and the loss of visibility during the hold tests this condition. A direct nongravitational conditional phase with the same records would pass the same test. [Heralded transfer protocol](one-hold-herald.md)

## Fixed-time comparison at the same radii

Take $R=(1,2)$, $b_1=0.7$, $b_2=0.8$, and the corresponding junction value of $a_2$. Choose the material slopes so $\omega_2=0.15$ and vary $\omega_1$. All four materials have causal slopes and strictly positive local radial curvature. Fix $T=2\pi/0.15$ and choose $\lambda=0.008434874110\ldots$ so that both modes at $\omega_1=\omega_2$ return to the ground state with total phase $\pi$. This is a dimensionless signal comparison. Length is measured in $R_1$, time in $R_1/c$ and energy in $c^4R_1/G$. The normalized Planck constant is $\hbar G/(c^3R_1^2)$. For each fixed stable geometry the harmonic small-load limit can be taken with $h^2/\hbar$ fixed and with small displacements and packets. Extending the table to a given macroscopic system requires actual $h$, linewidths, stiffnesses and state preparation.

| $\omega_1/\omega_2$ | Relaxed prediction $-\lambda H_{\rm rel}T/\pi$ | Finite phase $\Theta/\pi$ | Single-transfer $V$ | $D_-$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | −0.105469 |
| 0.5 | 3.587919 | 3.587919 | 0.0317279 | 0.812210 |
| 0.1 | 86.401338 | 5.702311 | $1.30\times10^{-18}$ | 0.812500 |
| 0.01 | 8626.535164 | 5.812182 | $1.53\times10^{-185}$ | 0.812500 |

The half-frequency example has the correct static phase prediction and still loses entanglement because the radii carry distinguishing information. Detecting this mechanism in an apparatus needs the radial and clock measurements at the same hold time, together with an independent account of any source and supports outside the model.

Run `python3 experiments/quantum-geometry/interior-clock-mass/released_shell_clock.py` from the repository root. The replay also compares the analytic separability condition with all principal minors of the partial transpose for 144 contrast, visibility and phase combinations. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1243)
