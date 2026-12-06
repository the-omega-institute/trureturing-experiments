# A four-path endpoint test of random phase shifts

Split a trusted source coherently into four equal paths. Leave one path quiet. In the other three paths drive the same normalized radiative mode with complex amplitudes $\sqrt\lambda(1,\omega,\omega^2)$, $\omega=e^{2\pi i/3}$. Recombine the source paths after the interaction and record every analyzer port. At mean occupation $\lambda=0.18$ on each active branch the predicted signed score is $-0.063845855$. Every classical distribution of four unit phases on the same input gives a nonnegative score, even when the phase shifts are arbitrarily correlated. Four-dimensional phase damping outside the random-unitary class and coherent-state representations of dephasing channels have established precedents. This experiment gives one pulse geometry, one analyzer and its numerical tolerances. [Helm and Strunz, two-qubit decoherence](https://arxiv.org/abs/0910.5364) · [Helm et al., environment representations](https://arxiv.org/abs/1012.4685)

## A complete analyzer for arbitrary phase mixtures

Order paths as the silent reference followed by $j=0,1,2$. On a pure realization the reference phase is $z_R$, and the three unit outer phases have inverse DFT $z_j=m+c_1\omega^j+c_2\omega^{2j}$. Parseval gives $|m|^2+|c_1|^2+|c_2|^2=1$. The nonconstant Fourier coefficient of $|z_j|^2=1$ vanishes, giving $|c_1||m|\le |c_2|(|c_1|+|m|)\le\sqrt2|c_2|$. Since $|z_R|=1$, it follows that

$$ |m-z_R|^2+|c_2|^2
\ge |c_1|^2[(1-|m|)^2+|m|^2/2]\ge |c_1|^2/3. $$

Project onto the normalized columns $U=(1,1,1,1)/2$, $B=(-3,1,1,1)/\sqrt{12}$, $F_1=(0,1,\omega,\omega^2)/\sqrt3$ and $F_2=\bar F_1$. These four orthogonal outcomes exhaust the paths. The probabilities on an equal-amplitude phase realization are $p_B=3|m-z_R|^2/16$ and $p_k=3|c_k|^2/4$ for $k=1,2$. Averaging the inequality over any joint law of phases yields

$$S=12p_B+3p_2-p_1\ge0.$$

The null includes unknown deterministic path phases, which can change the observed margin. For a **channel** claim, check independently that each path basis projector is preserved. In a mixture of unitaries fixing a pure basis state, each unitary of nonzero weight must fix its ray, by positivity of the undesired output populations. Applying this to all four rays forces diagonal unitaries almost surely. A single output on the flat input alone tests the equal-amplitude phase-mixture model. Other unitaries can change the path amplitudes and produce a wider class of outputs.

## Conditional radiation and physical controls

With an initially empty linear mode the conditional currents leave pure tags $v_R=|0\rangle$, $v_j=|\sqrt\lambda\,\omega^j\rangle$. The path density is $\rho_{ij}=\langle v_j|v_i\rangle/4$ after known deterministic source and displacement phases have been removed. An explicit source model is a common conserved transverse-traceless quadrupole pulse whose phase is controlled by the source path. The reference has zero radiative drive; the other branches have one common complex positive-frequency packet up to their three phase factors. A real narrowband pulse includes its negative-frequency partner. Verify this common-mode approximation, the support motion, the source phase reference, and the relative dynamical phases before using the ideal four-tag model. The emitted mean occupation averaged over the four paths is $3\lambda/4$. [Conserved radiative source and packet normalization](tt-conserved-emitter.md) · [Three-phase source control](tt-qutrit-source.md)

Use the same DFT on the outer tag **vectors**. Its $k$th component contains number states with $n=k\bmod3$ only, with squared norm $P_k$ equal to that residue's Poisson probability at mean $\lambda$. The reference inner product with the zero component is $e^{-\lambda/2}$. The port score becomes

$$S=\tfrac34\{6(1-e^{-\lambda/2})-4P_1\},\qquad
P_1=\tfrac13[1+2\operatorname{Re}(\bar\omega e^{\lambda(\omega-1)})].$$

Its leading term is $-3\lambda/4$ at small positive $\lambda$. At $\lambda=0.18$ the four probabilities in the stated order are $0.87552039,\ 0.00154121,\ 0.11278888,\ 0.01014952$. The zero-drive control has unit probability in $U$. At $\lambda=0.5$ the score is positive; the inequality is a sufficient test for exclusion. The [replay](tt_four_path_phases.py) contracts the complete complex coherent-state overlap matrix and independently projects the joint source–oscillator state in its number basis. The Fourier-port labels are sensitive to the complex phase convention.

## Error and attribution

Use one fixed four-port measurement, scoring $0,12,-1,3$ respectively. With $N$ independent trials its empirical mean has one-sided statistical radius $13\sqrt{\log(1/\delta)/(2N)}$. A calibrated total-variation error $\epsilon$ in the ports contributes at most $13\epsilon$. The ideal margin at $\lambda=0.18$ permits total systematic error below $0.00491122$ before allocating any statistical budget. With ideal calibrations, a decision threshold halfway to zero and 248,402 trials bound both errors by 5% against the stated alternatives. Count all attempted preparations; for an unclassified analyzer event, assigning score $12$ gives a conservative upper estimate if the remaining events have their intended labels. Path-dependent preparation, filtering or misclassification require their own error budgets.

No collection of the outgoing radiation is required for the path score. Splitting a coherent tag into transmitted and lost vacuum ports is an isometry preserving its full inner products when both ports are traced. Distinct records in source actuators, supports or material baths instead multiply those inner products by additional Gram factors. A nongravitational oscillator with the same conditional displacements gives the same negative value. The exclusion concerns classical phase-only explanations of this endpoint. Attribution to TT radiation needs calibrated branch histories and bounds on those alternative physical couplings. The device, its controls and its predicted readout are a proposed experiment.
