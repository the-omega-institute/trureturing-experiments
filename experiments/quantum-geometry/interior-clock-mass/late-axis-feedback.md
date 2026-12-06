# Changing the measurement axis after the source and receiver interact

Prepare the same source A and independent energy-diagonal clock B on each trial. Use the first $\pi$ pulse of the [transfer experiment](late-clock-transfer.md). Only then choose a unit vector $n$ locally at A and apply a nonselective measurement with coherence factor $s$. In this model it acts as
$\mathcal D_n(\rho)=[(1+s)\rho+(1-s)N\rho N]/2$ with $N=n_xX+n_yY+n_zZ$. Rotating the chapter's fixed-basis pinching to $n$ requires specified local controls. The result of that measurement is discarded. The apparatus subsequently performs the same return pulse and reads B. All comparisons use the same initial preparation.

## What changes in the clock

For the two $\pi$ pulses let $z=1-2b$ where $b$ is the initial excited population of B. Write $a=s+(1-s)n_x^2$ and $c=(1-s)n_xn_y$. The receiver's Heisenberg observables give the following source observables after tracing against that initial B:

$$
 X_B\mapsto aX_A+cY_A,\quad
 Y_B\mapsto z(aY_A-cX_A),\quad
 Z_B\mapsto zZ_A .
$$

Indeed the return CNOT first pulls $(X_B,Y_B,Z_B)$ back to $(X_AX_B,X_AY_B,Z_B)$. The intermediate channel takes $X_A$ to $aX_A+cY_A+(1-s)n_xn_zZ_A$. Conjugation by the first CNOT and the trace over the initially diagonal receiver eliminate the last term. Before the return pulse the receiver Bloch vector is $(0,0,z\langle Z_A\rangle)$ for every choice of axis. A local trace-preserving operation on A cannot change the existing B marginal.

For A prepared in $|+\rangle$, choosing the energy axis gives $P_B(+X)=(1+s)/2$, whereas choosing the X axis gives 1. At $s=3/8$ the difference is $5/16$ and becomes readable only after the return interaction or a causal classical message. With maximally mixed A and this first $\pi$ pulse, B stays maximally mixed for every choice. The pulse angle matters. With a first $\pi/2$ pulse, a final $\pi$ pulse, $b=1/4$ and $s=3/8$, switching from Z to $(X+Z)/\sqrt2$ changes the final $\langle Y_B\rangle$ from zero to $5/64$ even for maximally mixed A. This active change of the local instrument can propagate causally through the return step. A single prepared-input contrast admits a classical explanation. A controller receiving the chosen basis draws the corresponding biased bit for B.

For a trusted Bell input RA, the Bloch matrix of the transfer has singular values $\kappa,z\kappa,z$ with $\kappa=\sqrt{a^2+c^2}$. A calibrated local rotation of A's input axes (equivalently of the stored reference analyzer) brings it to the dephasing and bit-flip form. Its best Bell fidelity is $(1-b)(1+\kappa)/2$. The received Choi state has negative partial transpose exactly when $\kappa>b/(1-b)$. For $n=(\sin\alpha,0,\cos\alpha)$, $s=3/8$, $b=1/3$, that requires $\sin^2\alpha>1/5$. The critical angle in $[0,\pi/2]$ is $\arctan(1/2)$, about $26.565^\circ$. A fresh independent receiver, isolated quantum transmission paths and a common trial ensemble are needed to interpret this test. The three measured correlations can be compared with those of the base protocol after the calibrated rotation.

## What a return pulse can establish

For **any** return angle $\phi$, the Hadamard-dressed controlled phase has the form

$$
 U_2=P_+^X\otimes I_B+P_-^X\otimes V_B,\qquad
 V_B=\operatorname{diag}(1,e^{i\phi}).
$$

For every correlated input $\rho_{RAB}$, tracing A after $U_2$ gives
$\rho_{RB}^{+}+(I_R\otimes V_B)\rho_{RB}^{-}(I_R\otimes V_B^\dagger)$,
where $\rho_{RB}^{\pm}=\langle\pm|_A\rho_{RAB}|\pm\rangle_A$ are unnormalized. This is exactly implementable by measuring X locally at A, sending one classical bit to B and applying the indicated phase there. This readout cannot distinguish the two implementations, even with full reference–clock tomography. The classical bit in this construction comes from a new X measurement at the return step.

This identity localizes the evidence. With a separable initial state across $(RA)|B$, an isolated first interaction and verified local operations plus a classical return, reference–receiver entanglement implies the first interaction created entanglement across that cut. The protocol therefore admits a design with a single candidate gravitational interaction and an explicitly classical return. An uncontrolled electromagnetic interaction in the first window can also create that entanglement. The shell energy model must still predict the rate and exclude such paths. A measurement of the late-setting response alone supplies neither a Born-rule derivation nor a field equation for the metric. The separate calibration of a fixed-basis $s$ and the late measurement orientation are independently testable inputs.

Run `python3 experiments/quantum-geometry/interior-clock-mass/late_axis_feedback.py` from the repository root. The replay compares the return channels on all 64 matrix units of RAB at four angles and checks the probabilities before and after the return on six source states, five axes, three initial populations and three dephasing factors. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1220)
