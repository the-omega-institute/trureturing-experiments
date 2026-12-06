# How quickly must a shell clock acquire a conditional phase?

The [late-source transfer experiment](late-clock-transfer.md) has a fresh receiver B with excited-state probability $b$, a source A entangled with a reference R, and a separate intermediate pinching step with coherence multiplier $s_0$. Both clocks can also lose coherence while accumulating the conditional phase. The noise basis during a hold matters because local rotations surround each hold.

## A channel calibrated in the physical energy basis

Assume independent Markov dephasing of A and B in their bare energy bases with respective coherence decay rates $\Gamma_A,\Gamma_B$. During hold $j$ the unitary is diagonal with angle $\theta_j=g_jT_j$ and duration $T_j$. Take instantaneous, calibrated local Hadamards and an initially independent energy-diagonal receiver. The noise commutes with each bare diagonal unitary. The first hold's dephasing on B becomes bit-flip noise after conjugation by its Hadamard. This commutes with the first dressed pulse and can be moved to the initial B. The second hold's dephasing on A becomes local bit-flip noise after its last Hadamard and disappears when A is traced out. Thus the full Choi state follows from the earlier experiment as follows.

1. Replace $b$ by $b_1=[1-(1-2b)e^{-\Gamma_BT_1}]/2$.
2. Replace $s$ by $s_0e^{-\Gamma_AT_1}$.
3. Dephase the output B with coherence factor $d_2=e^{-\Gamma_B T_2}$, multiplying each Choi entry with unequal output bits by $d_2$.

In particular one cannot charge the entire elapsed time to the source alone. Inhomogeneous frequency noise, population relaxation, field memory and noise correlated across clocks require their own channels.

## A rate bound valid for every pair of holds

Write $s_e=s_0e^{-\Gamma_AT_1-\Gamma_BT_2}$, $x=\sin^2(\theta_1/2)$ and $y=\sin^2(\theta_2/2)$. The two diagonal entries in the earlier Schur test coincide with those for the static parameters $(s_e,b_1)$. The squared off-diagonal is $d_2^2(1-2b_1)^2x(1-x)(1-y)$, at most its static value. Entanglement transmission therefore requires $s_e\sqrt{xy}> b_1/(1-b_1)\ge b/(1-b)$ for $0<b<1/2$. To bound the left side independently of the durations, maximize $e^{-a v}|\sin v|$ over $v\ge0$. Its first peak is the largest and satisfies $\cot v=a$. Define

$$
M(q)=\frac{\exp[-(2/q)\arctan(q/2)]}{\sqrt{1+(2/q)^2}},
\qquad q=\frac{|g|}{\Gamma}.
$$

A necessary condition for **any** two holds is $s_0M(|g_1|/\Gamma_A)M(|g_2|/\Gamma_B)>b/(1-b)$. Use $M(\infty)=1$ for nonzero rate $g$ and zero dephasing. The bound uses the weaker initial thermal ratio, so passing it alone leaves feasibility open.

Cooling B perfectly does not remove the first hold's bit-flip noise. For any initial $0\le b\le1/2$, $b_1/(1-b_1)\ge\tanh(\Gamma_BT_1/2)$. Suppose $\Gamma_B>0$ and $\Gamma_A\ge\Gamma_B/2$. Put $v=\Gamma_BT_1/2$. Then $e^{-\Gamma_A T_1}|\sin(g_1T_1/2)|\le (|g_1|/\Gamma_B)v e^{-v}\le (|g_1|/\Gamma_B)\tanh v$, since $\sinh v\ge v$ and $e^{-v}\cosh v\le1$. Every positive-duration entangling protocol therefore also requires $s_0(|g_1|/\Gamma_B) M(|g_2|/\Gamma_B)>1$. At equal rates and $s_0=3/8$ this gives $g/\Gamma>4.743261$ (rounded) even for $b=0$. This bound uses the specified independent noise during the bare holds.

For two holds of length $\pi/|g_j|$ the channel has Pauli multipliers $(v,vw,w)$ with $v=s_e$ and $w=(1-2b)e^{-\Gamma_B T_1}$. Its Bell fidelity is $(1+v)(1+w)/4$. It transmits entanglement exactly when $(1+v)(1+w)>2$. For equal rates $|g_1|=|g_2|=g$ and $\Gamma_A=\Gamma_B=\Gamma$, put $\delta=e^{-\pi\Gamma/g}$. At $s_0=3/8,\ b=1/4$ the comparison is

| Protocol | Coupling-to-decay ratio $g/\Gamma$ |
| --- | ---: |
| Necessary for every two-hold protocol in this family | greater than 52.701171 (rounded) |
| Exact critical ratio for two $\pi$ pulses | 87.882847 (rounded), transmission strictly above |

The intermediate factor $s_0$ refers to the separate pinching event. If a calibration already includes decay during the holds, the data must be fitted with that timing before using these formulas.

## Scale for transferring one optical excitation

For a compact stack at the same local energy contrasts, the [static dominant-energy bounds](compact-shell-envelope.md) limit the phase gain and its ratio to proper-clock linewidths.

For a weakly compact family of compensated spherical shells the normalized ADM cross energy of two outward transfers is proportional to minus the overlap of their radial intervals. For overlap from $r$ to $R$, the leading inverse length is $K=1/r-1/R$. Each transfer moves a redshift-matched logical energy contrast $\epsilon_i$. The geometric mass length for this contrast is $G\epsilon_i/c^4$ and conversion back to energy multiplies by $c^4/G$. The conditional phase rate, if the four complete branch energies evolve coherently, is therefore

$$
g=\frac{G K|\epsilon_A\epsilon_B|}{\hbar c^4}.
$$

Take $r=1$ mm, $R=2$ mm and $\epsilon_A=\epsilon_B=h(429.228\,\mathrm{THz})$, about one strontium clock excitation per transfer. For transfers between radii $(0.5,2)$ mm and $(1,3)$ mm the replay independently sums the four signed Newtonian shell potentials $1/\max(r_i,r_j)$ and finds $K=500\,\mathrm{m}^{-1}$. The leading rate is $3.17\times10^{-45}\,\mathrm{s}^{-1}$. In a strontium lattice experiment Bothwell and colleagues measured a 37 s contrast decay constant between regions of a millimetre-scale sample. Assigning 37 s as the lifetime of **each** modeled clock gives only $1.17\times10^{-43}$ radians per lifetime. With this same Markov surrogate, overlap and initial populations, the necessary rate bound implies equal coherent energy contrasts exceeding about $6.03\times10^3$ J each, or $6.71\times10^{-14}$ kg in mass units. This is a difference between logical branches. At a perfectly cold receiver the additional necessary bound still gives approximately $1.81\times10^3$ J per equal transfer under these noise assumptions. The full resting energy of an unchanged apparatus cancels. The inequality omits drive and preparation costs and gives no method to prepare that superposition. [Shell cross-energy derivation](shell-transfer-overlap.md) · [Optical frequency measurement](https://tf.nist.gov/general/pdf/3014.pdf) · [Measured redshift and contrast decay, Fig. 2 and accompanying text](https://doi.org/10.1038/s41586-021-04349-7) · [CODATA constants](https://www.nist.gov/publications/codata-recommended-values-fundamental-physical-constants-2022)

The reported strontium experiment measured the Earth's redshift and clock contrast. It did not prepare the shell superpositions or measure this gravitational channel. Energy shifts of the supports, local batteries and control forces also enter the *complete* four-branch energy. If those shifts cancel the mixed energy, the stationary-hold rate vanishes. Shortening the overlap or changing carrier type requires recalculating $K$, the energy contrasts and both noise rates. [Related weak-field interaction between clock energies](https://doi.org/10.1073/pnas.1616427114)

Run `python3 experiments/quantum-geometry/interior-clock-mass/shell_hold_linewidth.py` from the repository root. The replay applies both bare holds directly to the three-qubit density matrix, compares the frame reduction on 216 circuits with independent decay rates, and checks the $\pi$ fidelity and the SI limits. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1208)

For fixed local clock energy contrasts, [causally stable shells](stable-transfer-gain.md) bound the enhancement from gravitational compactness, including the redshift of local decay rates.
