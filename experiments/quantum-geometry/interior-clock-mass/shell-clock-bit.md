# Which shell information can the interior clock read?

Prepare the eight shell radii with equal amplitudes and the interior clock in the pure state of the [equal-ADM shell experiment](../world-operator-shell-clock.md). With the same clock held for four calibration intervals, a measurement on that clock alone guesses whether the shell index was odd or even with probability **0.933013**. At the same instant every clock measurement is at chance for distinguishing the first four radii from the last four. Record the shell index in separate output data to score each guess. The time dependence comes from the specified gravitational lapses, clock spectrum and preparation.

## A receiver for each hold

Index the radii by $j=0,\ldots,7$. Their center-to-infinity lapse rates are $k_j=1/2+j/28$. The eight energies are $n\Delta E$, with initial amplitudes $\sqrt{w_n}$, where $w_0=9/16$ and $w_1=\cdots=w_7=1/16$. Use exterior hold time $aT$ with $T\Delta E/(28\hbar)=2\pi/8$. In a receiver phase frame that removes the known evolution at $k_0$, branch $j$ leaves the clock in
$$
 |e_j(a)\rangle=\sum_{n=0}^7\sqrt{w_n}\,e^{-2\pi i a j n/8}|n\rangle .
$$
At $a=1,2,4,8$ write $L=8/a$. For $r=0,\ldots,L-1$ define $W_r=\sum_{n\equiv r\, (L)}w_n$ and $|r;a\rangle=\sum_{n\equiv r\, (L)}\sqrt{w_n/W_r}|n\rangle$. These $L$ orthonormal states collect energies with identical branch phases. The receiver measures the Fourier basis of these states. It retains a separate outcome for the orthogonal complement, whose probability is zero in the ideal model.

For $L\ge2$ put $A=W_0=(L+1)/(2L)$ and $B=W_{r\ne0}=1/(2L)$. In branch $j$, Fourier bin $j\bmod L$ has probability $(\sqrt A+(L-1)\sqrt B)^2/L$. Each other bin has probability $(\sqrt A-\sqrt B)^2/L$. Guess parity from the bin. With equal prior odds, the total variation distance $D$ between the two conditional output distributions is twice the optimal success probability for these outputs minus one. The receiver attains $D=(L-2)B+2\sqrt{AB}$.

| Hold | Best parity guess | Fixed eight-bin parity guess | Best first-four / last-four guess |
| --- | ---: | ---: | ---: |
| $T$ | $7/8$ | $7/8$ | $7/8$ |
| $2T$ | $(5+\sqrt5)/8$ | $7/8$ | $1/2$ |
| $4T$ | $(2+\sqrt3)/4$ | $7/8$ | $1/2$ |
| $8T$ | $1/2$ | $1/2$ | $1/2$ |

The fixed eight-bin receiver uses the full energy Fourier basis in the common phase frame. The table gives its best classical decoding for each hold. Its output probabilities for branch $j$ are $1/32+(3/4)\mathbf1_{k=aj\bmod8}$. The gains at $2T$ and $4T$ require coherent operations on energies within each residue class. At these holds $|e_{j+4}\rangle=|e_j\rangle$, so averaging the first four clock states gives exactly the same density operator as averaging the last four. At $8T$ all eight clock states coincide.

## What certifies optimality?

In the uniform coherent shell preparation, let $u$ be the equal-amplitude shell superposition. For a balanced diagonal sign $X$, let $p,q$ be the probabilities of the two shell interference outcomes $u,Xu$. The separate-meter bound gives $D\le 1-(\sqrt p-\sqrt q)^2$. For parity and $L\ge2$, the two shell modes select clock-energy residues $0$ and $L/2$, giving $p=A$ and $q=B$. The measured bound equals the clock receiver's attained distance. At $T$ every balanced sign has the same two probabilities because every shell mode orthogonal to $u$ has eigenvalue $1/16$. At $2T$ the first-four sign has $q=0$ and $p=5/8$. Its interference-only bound permits $D$ up to $3/8$, whereas the specified dynamics forces $D=0$. A center-clock record with positive discrimination for this sign would therefore test the dynamics more stringently than the two measured probabilities alone. [Two-projection certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/1320#issuecomment-7460186375)

Calibrate the central lapses against the same stationary reference, the initial energy coherences, detector basis, elapsed times, and any applied path phases. A clock diagonal in energy with the same populations gives exactly the same shell interference statistics at every hold. Its own conditional state is independent of the radius and every binary clock guess is at chance. Randomizing the radius classically with the stated prior can reproduce the binary guesses of a coherent clock. Shell interference in a second measurement setting then checks the preparation of the shell. The model specifies stationary branches at equal exterior mass, negligible clock loading and coherent control. It gives no exterior ADM mass contrast. A direct path-dependent clock drive can imitate the phases, so independent rate and interaction calibrations are needed for a gravitational interpretation.

Run the standard-library replay with `python3 experiments/quantum-geometry/replay/shell-clock-bit.py`. It evolves amplitudes from the registered lapse table, calculates both receivers' output distributions, and projects the joint state independently onto the two shell modes. The values above are model predictions. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1323) · [Proper-time interference](https://arxiv.org/abs/1105.4531)

## How the clock's own mass shifts the binary null

A real energy transition can also gravitate. Use the [loaded-shell junction](README.md) and let the central mass at energy level $n$ be $n\mu$, as a fraction of the empty-shell ADM mass $M_0$. Compare a shell supported at its original radius with an adiabatic experiment in which each branch is held at its loaded equilibrium. Assume that the controlled accumulated phase is its total stationary ADM energy times the common exterior hold divided by $\hbar$, that preparation and return phases have been calibrated, and that the clock amplitudes return with the same radial and control states for both levels within each shell branch. A finite overlap or an uncontrolled support phase modifies this observable. A nonzero central ground-state mass requires recalibrating the junction and the proper-time rates.

At $4T$ measure the two-outcome clock effect $(I+Y)/2$, where $Y$ equals the Pauli $y$ matrix on levels $(0,6)$ in this order and vanishes on the remaining six. The sign convention is $Y_{06}=-i$. This assigns the complementary subspace a fair random bit. The ideal $0$-to-$6$ phases are integer turns in all eight branches. For the loaded model write $E_j(z)$ for the dimensionless energy, and $\chi_j=E_j''(0)$. The exact first-effect probability in branch $j$ and its expansion are
$$
 P_j=\tfrac12-\tfrac{3}{16}\sin\!\left(28\pi\left[(E_j(6\mu)-1)/\mu-6k_j\right]\right)
 =\tfrac12-\tfrac{189\pi}{2}\chi_j\mu+O(\mu^2).
$$
The $3/16$ is the initial product of the two level amplitudes. The hold is retuned inversely with $\mu$ to keep the calibrated $T\Delta E/(28\hbar)$ fixed. Thus the first-four minus last-four difference of the click probabilities has slope $(189\pi/2)(\bar\chi_{\rm high}-\bar\chi_{\rm low})$ with respect to $\mu$. This difference concerns one specified clock receiver. Its magnitude gives a lower bound on the optimal total variation once loading is included.

At fixed radius the junction gives $\chi_j=-m_j/R_j^2$ and $\bar\chi_{\rm high}-\bar\chi_{\rm low}=1675/21952$. The resulting slope is $22.65282649$. At $\mu=10^{-4}$, evaluating the full junction gives a click-probability difference of **0.00226545**. For a freely equilibrated shell $\chi_j$ contains the extra term $-1/C_j$, with $C_j$ the measured or calculated stiffness in the registered radial coordinate. The shallow wells of this particular material give a difference **0.00000683966** at $\mu=10^{-22}$. These two examples use different load scales. The replay uses separate stationary-energy and curvature calculations for each. Observing a nonzero contrast tests the massless-clock approximation only after accounting for clock loading, detector phases and the shell's mechanical preparation.
