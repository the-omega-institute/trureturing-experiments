# Read a single conditional shell phase with a source herald

If the supports carry a coherent radial record during the hold, [a quadrature measurement and classical phase correction](radial-quadrature-eraser.md) can restore this heralded witness.

A reference R can end up entangled with a fresh clock B after one interaction between source A and B. Measure $X_A$ after the hold and announce the result before choosing the R and B analyzer settings. At a conditional phase of $\pi$, source retention $3/8$ and receiver contrast $1/2$, the normalized heralded state has graph-state fidelity **$33/64$**, above the separable ceiling $1/2$. The second shell pulse in the transfer protocol is unnecessary for this observable. [Source measurement and classical feedback](https://github.com/the-omega-institute/trureturing-experiments/pull/1222)

## What enters the two clock records

Start RA in $(|00\rangle+|11\rangle)/\sqrt2$ independently of B and the mediator. Rotate the energy-diagonal B state with populations $(1-b,b)$ by a Hadamard, giving $(I+zX)/2$ with $z=1-2b\ge0$. During a hold of length $T$, the two-body phase in the energy basis is $U=\operatorname{diag}(1,1,1,e^{igT})$ after calibrated local phases are removed. Independent local dephasing in this **bare hold basis** multiplies the two single-qubit off-diagonals by $r_A,r_B\in[0,1]$. Allow additional source energy-basis pinching with multiplier $s_0$. Put $p=s_0r_A,\ q=zr_B$.

For this Bell preparation each $X_A$ outcome has probability $1/2$. The normalized $+$ outcome on R,B is
$$
\rho_+= U\left[\frac{I+pX}{2}\otimes\frac{I+qX}{2}\right]U^\dagger .
$$
Indeed, the source bit equals its reference bit before projection, and both source basis states have overlap $1/\sqrt2$ with $|+\rangle$. A minus outcome multiplies terms with reference bit one by $-1$, giving $\rho_-=Z_R\rho_+Z_R$. Thus both flags can be used by relabeling the R measurements. Forgetting the flag removes every off-diagonal R block and gives a separable mixture. Other source inputs can change the success probability of a selected flag. The earlier setting-independent receiver marginal at two $\pi$ pulses assumes the source marginal $I/2$.

With $\theta=gT$, the eigenvalues of $\rho_+^{T_B}$ are
$$
\frac{1-pq\ \pm\sqrt{(p-q)^2+4pq\sin^2(\theta/2)}}4,\qquad
\frac{1+pq\ \pm\sqrt{(p-q)^2+4pq\cos^2(\theta/2)}}4 .
$$
One way to diagonalize is to remove local $Z$ phases so $U$ is $e^{i\theta ZZ/4}$ up to a constant. The partial transpose then commutes with $XX$ and splits into two two-dimensional blocks. The second pair is nonnegative since $p+q\le1+pq$. The two-qubit positive-partial-transpose criterion gives the exact detection condition
$$
4pq\sin^2(\theta/2)>(1-p^2)(1-q^2).
$$
The partial-transpose spectrum for independent asymmetric interferometer dephasing already appears in Eqs. (28–29) of the cited study. Here the source herald selects this state in a reference and a separate receiver, and the input contrasts enter explicitly. [Asymmetric dephasing spectrum](https://arxiv.org/html/2609.10697v1#S2.SS2) · [Two-qubit separability criterion](https://arxiv.org/abs/quant-ph/9605038)

## Which hold time can work?

For a cold B and $s_0=1$, take independently calibrated exponential retentions $r_i=e^{-\Gamma_i T}$. A negative eigenvalue occurs precisely when
$$
\sin^2(gT/2)>\sinh(\Gamma_A T)\sinh(\Gamma_B T).
$$
There exists a positive hold time satisfying this inequality **if and only if $|g|>2\sqrt{\Gamma_A\Gamma_B}$**. The left side is at most $g^2T^2/4$ and each hyperbolic sine is at least its nonnegative argument. Above threshold the strict inequality follows at sufficiently short times by expansion. This also covers a zero linewidth. Close to threshold the negative eigenvalue can be too small to resolve. A minimum gate duration also restricts the available interval. [Related symmetric dephasing calculation](https://arxiv.org/abs/2611.05044)

For $0<s_0,z<1$, write $a=-\log s_0,\ c=-\log z$, and replace the two hyperbolic-sine arguments by $a+\Gamma_A T,c+\Gamma_B T$. For positive linewidths and $g>0$, maximize the ratio of the sine squared to this increasing denominator in the first half-lobe $0<T\le\pi/g$. All later lobes repeat smaller-time numerator values. The logarithmic derivative is
$$
g\cot(gT/2)-\Gamma_A\coth(a+\Gamma_A T)-\Gamma_B\coth(c+\Gamma_B T).
$$
It decreases strictly from positive infinity to a negative value. Its derivative is less than zero because $(g^2/2)\csc^2(gT/2)>2/T^2$ and each positive $\Gamma_i^2/\sinh^2$ term is at most $1/T^2$. The unique root optimizes the **detection inequality**. For $s_0=3/8,\ z=1/2,\ \Gamma_A=0.1,\ \Gamma_B=0.2$ in one time unit, $g=5$ permits no detectable time (maximum ratio $0.886651169$). At $g=10$, $T=0.305282200$ gives ratio $1.010805700$ and partial-transpose eigenvalue $-0.001098170$. All four rates use the same external time. These are model parameters.

## Which gate does the test classify?

For the ideal equatorial inputs, set $p=r_A,\ q=r_B$. In the four-path basis the physical hold and its two dephasers act by entrywise multiplication with $M=4\rho_+$. When the ideal-input detection inequality fails, $M/4$ is separable. Expand $M=\sum_j |u_j\otimes v_j\rangle\langle u_j\otimes v_j|$, absorbing positive weights into the vectors. The physical channel has product Kraus operators $\operatorname{diag}(u_j)\otimes\operatorname{diag}(v_j)$. The unit diagonal of $M$ gives trace preservation. Tensoring identity operations on arbitrary local ancillas preserves separability across the two sites. A subsequent local herald also preserves it in each branch. When the inequality holds, $|++\rangle$ already shows that the channel creates entanglement. This is the population-preserving channel characterization applied to this hold. A product Kraus representation by itself specifies no particular classical communication protocol. [Matsumura, *Path-entangling evolution and quantum gravitational interaction*](https://doi.org/10.1103/PhysRevA.105.042425)

An imperfect-input null result has a different implication. For a $\pi$ hold with $r_A=r_B=0.8$, the physically specified gate yields partial-transpose minimum $-0.31$ on ideal equatorial inputs. With $s_0=z=1/2$, the minimum becomes $+0.01$. Input preparation and a noise channel that genuinely acts on **every** input have to be calibrated separately. Correlated noise also requires the measured two-body noise map. Separate single-clock visibilities alone cannot establish independence.

## Measuring the witness

At $\theta=\pi$ the target graph-state projector is $(I+X_RZ_B+Z_RX_B+Y_RY_B)/4$. Three trusted randomized local settings give its fidelity, $(1+p)(1+q)/4$ in the model. At $p=3/8,q=1/2$ the fidelity margin is $1/64$, which tolerates simultaneous absolute correlation errors below $1/48$. For a single retained flag compare the three signed, success-weighted correlations with the flag's success probability on all trials. With both flags use the announced $Z_R$ frame in computing each correlation. Basis-dependent discards, a hidden quantum bypass, or a preparation label reaching the controller invalidate the classical benchmark. For a general phase a preregistered witness is the partial transpose of the projector onto the predicted negative eigenvector, measurable by local Pauli settings. Use independently bounded readout errors.

Obtain $g$ from the conditional difference of the **complete** four joint branch energies divided by $\hbar$, including material supports and work stores. The shell's overlapping transfers give a finite candidate interaction, and adjacent transfers suppress the quadratic term. Check local phases, dephasing axes, both linewidths during the same hold, visibility of the herald and return of any mediator. A coherent electromagnetic conditional phase gives the same result. No shell measurement enters these numbers. [Four-branch shell energies](shell-transfer-overlap.md) · [Interaction scale and linewidths](https://github.com/the-omega-institute/trureturing-experiments/pull/1214)

Run *python3 experiments/quantum-geometry/interior-clock-mass/one_hold_herald.py*. It projects both source outcomes in 180 three-qubit preparations and compares all reduced-state entries and all four partial-transpose spectral moments. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1224)
