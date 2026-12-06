# Joint shell and clock readout at four hold intervals

The eight-branch interior clock can guess shell parity with probability $0.933013$ at time $4T$. A classical mixture of the two parities gives exactly the same guessing probability. Four joint measurements test the coherence between the groups. In the ideal model their CHSH score can reach $\sqrt7$. [Clock-only readout](https://github.com/the-omega-institute/trureturing-experiments/issues/1323) · [Eight-branch dynamics](../world-operator-shell-clock.md)

## The two marker states

Take the registered lapse sequence $k_j=1/2+j/28$ and the clock amplitudes $\sqrt{w_n}$ with $w_0=9/16$ and $w_1=\cdots=w_7=1/16$. Prepare all eight radii with common phases and equal amplitudes. After subtracting the known common clock rotation, at $4T$ the $j,n$ amplitude is $\sqrt{w_n/8}(-1)^{jn}$. Write $|e\rangle,|o\rangle$ for the normalized uniform sums of the four even and the four odd radii. The pure joint state is $(|e\rangle|\alpha\rangle+|o\rangle|\beta\rangle)/\sqrt2$, where $\alpha_n=\sqrt{w_n}$ and $\beta_n=(-1)^n\sqrt{w_n}$. Their real overlap is $s=1/2$. Define $C=\sqrt{1-s^2}=\sqrt3/2$.

Multiply only the $e,o$ intergroup off-diagonal blocks by $0\le\lambda\le1$. This operation can be implemented by an independently sampled, unrecorded shell parity phase flip with probability $(1-\lambda)/2$. The model retains both within-group superpositions. The two conditional clock densities are still $|\alpha\rangle\langle\alpha|$ and $|\beta\rangle\langle\beta|$, with equal priors. The optimal clock-only accuracy is $(1+C)/2$ even at $\lambda=0$.

Use shell basis $|u\rangle=(|e\rangle+|o\rangle)/\sqrt2$, $|v\rangle=(|e\rangle-|o\rangle)/\sqrt2$ and clock basis $|c_\pm\rangle=(|\alpha\rangle\pm|\beta\rangle)/\sqrt{2(1\pm s)}$. In these bases the unattenuated state has Schmidt amplitudes $\sqrt{(1\pm s)/2}$. The parity flip exchanges $u,v$ while leaving the clock untouched. Thus the matrix of shell-clock Pauli correlations is $\operatorname{diag}(C,-\lambda C,\lambda)$. A shell-only measurement in the $u,v$ basis gives $p_u-p_v=\lambda s$. A constant relative phase requires alignment of the interference analyzer or recording both quadratures. The two probabilities alone verify $\lambda$ only within the specified dephasing model.

## Four settings with binary outcomes

For $D=\sqrt{C^2+\lambda^2}$ choose the shell axes $A_0=X$, $A_1=Z$ in its $u,v$ basis. The first is the parity measurement, and the second interferes even and odd shell packets. On the clock choose $B_0=(CX+\lambda Z)/D$ and $B_1=(CX-\lambda Z)/D$ in its $c_+,c_-$ basis. For $E_{ab}=\langle A_a\otimes B_b\rangle$, the sum $E_{00}+E_{01}+E_{10}-E_{11}$ equals $2D$. The two largest squared singular values of the correlation matrix are $C^2,\lambda^2$. The two-qubit CHSH criterion proves optimality for nontrivial binary projective measurements on the two occupied subspaces. If deterministic answers are also available, the maximum is $\max(2,2D)$. [Horodecki et al., necessary and sufficient CHSH criterion](https://doi.org/10.1016/0375-9601(95)00214-N)

| $\lambda$ | $p_u-p_v$ | Clock parity accuracy | Four-setting score |
|---:|---:|---:|---:|
| 0 | 0 | 0.933013 | 1.732051 |
| 1/2 | 1/4 | 0.933013 | 2 |
| 3/4 | 3/8 | 0.933013 | 2.291288 |
| 1 | 1/2 | 0.933013 | 2.645751 |

A violation requires $\lambda>s=1/2$. The numerical replay constructs the full $8\times8$ shell-clock vector and its dephased density, extends each observable as $+1$ on its full complementary space, and computes all four joint outcome probabilities for each setting. Each trial supplies two answers. Set the axes using separate calibration data, choose the two local settings independently, and preassign binary outcomes to losses or out-of-code events. Imperfect detection, leakage or fluctuations in the hold alter the observed score and must be included in it.

Measuring shell parity alone needs only a radial record. Interfering the two shell packets needs coherent control across distinct radii and coherent removal of any supporting-apparatus record. The clock rotations need a phase and energy reference capable of mixing its even and odd energy components. All four modeled settings assume distinct shell and clock devices acting on a common preparation. A clock inside a surrounding shell does not, by construction, give two spacelike separated measurements. To claim Bell nonlocality would require independent settings and spatially separated readouts, for example validated local transfers to separated registers, along with accounting for all trials and communication. The proposed numbers are predictions for an ideal test clock. Its own energy, support phases and radial motion can change the four-hold state. A nongravitational controlled phase can prepare the same correlations.

Run the NumPy replay with `python3 experiments/quantum-geometry/interior-clock-mass/parity_clock_bell.py`. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1326)
