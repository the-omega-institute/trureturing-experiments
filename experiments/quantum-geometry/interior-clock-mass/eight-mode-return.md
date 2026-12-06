# What does one return counter certify on an eight-mode clock?

Choose eight orthogonal, individually resolved modes. Independently establish that the channel preserves each basis state in the same output mode. Undo the target diagonal phase, prepare $|+\rangle=\sum_{j=1}^8|j\rangle/\sqrt8$, and measure the projector $|+\rangle\langle+|$ on every trial. Let $p$ be the probability of return. The largest possible change of any later port probability, maximized over compatible channels, inputs, joint measurements and untouched auxiliary systems, is

$$
H(p)=\sqrt{1-[\,4\sqrt p-3\,]_+^2},\qquad [x]_+=\max(0,x).
$$

This is the worst half-diamond distance from the compensated channel to identity. At or below $p=9/16$ the same measured return allows a perfectly distinguishing test. The certificate applies to the span of the eight calibrated modes. An orthogonal state inside the frequency window of a finite-width packet is outside that span. A shell interpretation also requires an independently specified target phase, coherent preparation and a calibrated common return analyzer. [General gate fidelity and worst-case errors](https://arxiv.org/abs/1501.04932)

## Why arbitrary hidden mode records obey the bound

Pure output on each basis input makes a common Stinespring isometry take $|j\rangle$ to $|j\rangle w_j$ with a unit environment vector $w_j$. A direct projection of the flat superposition gives $p=\|\sum_j w_j/8\|^2$. On this class it also equals the entanglement fidelity for the maximally mixed input, as seen by projecting the output of half a maximally entangled state back onto that state. The physical return test uses a single clock.

View the complex environment as a real inner product space with inner product $\Re\langle\cdot,\cdot\rangle$. Let $z$ be the nearest point of the convex hull of the eight vectors to the origin and $r=\|z\|$. Write $z=\sum_j q_j w_j$. Projection onto a closed convex set gives $\Re\langle z,w_j\rangle\ge r^2$, with equality for every positive $q_j$. Thus all active $w_j-z$ have length $\sqrt{1-r^2}$. If $r<1$, isolating each term in $\sum q_j(w_j-z)=0$ and taking norms gives $q_j\le1/2$. Consequently

$$
8\sqrt p=\left\|2z+\sum_j(1-2q_j)w_j\right\|\le2r+6 .
$$

For $r>0$, take $z/r$ as a fixed environment purification for the ideal output. For every pure clock–reference input, its overlap with the actual output purification has real part at least $r$. The half trace distance of the purifications is at most $\sqrt{1-r^2}$, and tracing out the environment preserves the bound. Purifying mixed inputs covers them too. If $r=1$ all records coincide, and $r=0$ permits the trivial bound 1. This proves the claimed envelope with no assumption about the dimension or accessibility of the record.

For a given channel there is also a direct numerical check. Write an arbitrary pure input as $\sum_j\sqrt{t_j}|j\rangle|e_j\rangle$ for a probability vector $t$. Its nonzero vectors $|j\rangle|e_j\rangle$ are orthonormal even when the reference states overlap. The half trace distance reduces to $\|\operatorname{diag}(\sqrt t)(G-\mathbf1\mathbf1^\dagger)\operatorname{diag}(\sqrt t)\|_1/2$, where $G_{jk}=\langle w_k|w_j\rangle$. Every $t$ is accessible with the clock alone.

## Saturating gates and the chapter's retention

Above the threshold, put $r=4\sqrt p-3$. A diagonal unitary with phases $+\arccos r,-\arccos r,0,\ldots,0$ has flat return $p$. An equal superposition of the first two modes leaves an overlap $r$ with its ideal output, achieving half trace distance $H(p)$. At or below threshold take opposite phasors $1,-1$ in the first two positions. Choose three conjugate pairs $e^{\pm i\theta}$ on the other six with $\cos\theta=8\sqrt p/6$. The same two-mode superposition now has orthogonal output. Its projector onto the unperturbed pair is an explicit distinguishing port.

The eight-label pinching law $s\rho+(1-s)\operatorname{diag}\rho$ has return $(1+7s)/8$. At $s=3/8$ that is $29/64$. Its own half-diamond distance is $35/64$. To see this, write complete pinching as the uniform mixture of eight powers of the diagonal cyclic phase gate. The identity has weight $1/8$, which bounds the error from above. The flat input and its return port attain it. The coherent phase example gives the same $29/64$ return and has worst port error 1. A single count can bound agreement at high return, but this particular count leaves both mechanisms compatible. [Clock pinching and its physical records](shell-record.md)

## A finite-shot measurement

For a prespecified sample of $n$ independent repetitions of the same channel, build a one-sided binomial lower confidence limit $p_L$ from the observed successes and use $H(p_L)$. When all trials return, the exact 95% one-sided lower limit is $0.05^{1/n}$. With 4,790 returns in 4,790 trials this gives $p_L=0.999374782$ and certifies a worst port change of at most 0.05 under exact mode preservation. At 4,789 trials the all-return calculation still falls short. This is a prospective count design. Misses belong in the original denominator, and preparation, phase correction, detector errors and drift require their own calibrations.

If separate tests give only upper bounds $\epsilon_j$ on loss of the *entire prepared mode* for each basis input, a conservative correction is possible. In the common dilation project the output of each basis state back onto its designated pure system mode and normalize it to $|j\rangle w_j$. The operator norm difference from this mode-preserving dilation is at most its column Hilbert–Schmidt norm $\kappa=\sqrt{\sum_j 2(1-\sqrt{1-\epsilon_j})}$. When some $\epsilon_j=1$ a unit record may be chosen arbitrarily for that column. The half-diamond difference is at most $\min(1,\kappa)$, so the actual channel has worst port error at most $\min(1,\kappa+H([p_L-\kappa]_+))$. Apply simultaneous confidence budgets when estimating both the mode losses and the return. Exact preservation of coarse frequency bins with unresolved internal states is a different assumption.

Run the NumPy replay with `python3 experiments/quantum-geometry/interior-clock-mass/eight_mode_return.py`. It constructs 67 extremal gates, diagonalizes the output differences on 256 inputs with hidden complex records, and checks the all-return trial count. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1288)

For a stationary clock sampled at equally spaced proper times, seven calibrated complex harmonics also constrain the number of occupied phases needed at the eighth hold. [Eighth-hold moment and spectral count](eighth-clock-moment.md)
