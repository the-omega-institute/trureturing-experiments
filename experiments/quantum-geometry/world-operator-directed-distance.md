# Fixed-direction classical simulation of a two-clock phase gate

Two two-level clocks acquire $U_\theta=\exp(i\theta Z_A Z_B)$. Independent phase noise retains a fraction $r_j$ of the single-clock coherence on side $j$. A simulator may use shared randomness, arbitrary local operations and classical messages from Alice to Bob. Its output must pass through the same calibrated final local dephasing with retention $s_j$, where $0\le r_j\le s_j\le1$. The target contains all noise, including the trusted final stage. Compare one use on any input and reference system by half the diamond norm. Proposition 6 of the December 3, 2026 research manuscript gives the lower bound $r_A|\sin 2\theta|/2$ and leaves its optimality open. The construction below determines the optimum as an attained four-real-variable convex program. It proves that the proposed bound can be strict. [Fixed source, Proposition 6](https://github.com/ipitchford/classical-feedback-gravity-phase-gate/blob/e570cbe5987db8bda52ea1996102e8c0675aac6f/manuscript.tex#L162) · [Experimental question](https://github.com/the-omega-institute/trureturing-experiments/issues/973)

## Reduction to a directed operation on matrix entries

A Schur channel multiplies each matrix entry $ij$ by its symbol $R_{ij}$. Positive semidefinite symbols with unit diagonal are precisely the trace-preserving Schur channels. One can restrict the search to these channels without increasing the distance. At each site copy the computational label to an auxiliary qubit by a controlled NOT, run the proposed simulator on the auxiliary registers, undo the local controlled NOTs, and discard the auxiliaries. The symbol of the resulting channel is
$$
R'_{ij}=\sum_e \langle i\mathbin{\oplus} e|\Lambda(|i\rangle\langle j|)|j\mathbin{\oplus} e\rangle .
$$
The correction uses two local circuits and preserves the available communication direction. This transformation fixes the target. It commutes with the trusted output noise because $i\oplus e$ and $j\oplus e$ differ in exactly the positions where $i$ and $j$ differ. Contractivity under encoding and decoding bounds the distance including an arbitrary reference.

Order path labels by Bob's bit. A directed Schur channel has a symbol of the form
$$
M=\begin{pmatrix}C&D\\D^\dagger&C\end{pmatrix}\succeq0,\qquad \operatorname{diag}C=1 .
$$
Indeed Alice's marginal must be the same for Bob's two computational inputs. Conversely each such symbol has a finite directed protocol. Positivity forces $D$ to live on the support of $C$ on both sides. Conjugating on that support by $C^{-1/2}$ gives $D=C^{1/2}KC^{1/2}$ with $\|K\|\le1$, by the Schur complement. The unitary dilation with top row $(K,\sqrt{I-KK^\dagger})$ and bottom row $(\sqrt{I-K^\dagger K},-K^\dagger)$ has dimension at most four. Compress its spectral projections back to the original subspace to obtain positive $E_m$ summing to the identity there and $K=\sum_m z_m E_m$ for unit phases $z_m$. Alice applies the Schur instrument with outcome symbols $Q_m=C^{1/2}E_m C^{1/2}$. Each $Q_m$ is positive and $\sum_m Q_m=C$ has diagonal one, so the instrument is complete. She sends $m$ and Bob applies $\operatorname{diag}(z_m,1)$. The upper-right block of the resulting symbol is $\sum_m z_mQ_m=D$, and both diagonal blocks equal $C$. This construction needs at most four message values. A signal in the forbidden direction excludes every such implementation, including protocols with local auxiliary systems.

## Distance for all allowed retentions

In the usual order $00,01,10,11$, write the invariant symbol as
$$
M(\alpha,\beta,m)=
\begin{pmatrix}1&\beta&\alpha&m\\\bar\beta&1&m&\bar\alpha\\
\bar\alpha&m&1&\bar\beta\\m&\alpha&\beta&1\end{pmatrix}.
$$
It suffices to average directed protocols over the two local bit flips, applying complex conjugation to the Kraus matrices when exactly one bit is flipped. These four transformations fix the target and final noise, preserve the protocol class, and permute the path labels transitively. Choosing conjugate Kraus matrices is a choice of a different physical protocol. The resulting directed symbol has $\alpha=x$ real, $\beta=y+id$, and $m$ real. The target symbol has $\alpha_0=r_A e^{2i\theta}$, $\beta_0=r_B e^{2i\theta}$, $m_0=r_A r_B$. Final noise maps the three entries of the simulator to $s_A x,\ s_B(y+id),\ s_A s_B m$.

Let $H$ be the target symbol minus that final symbol. Its Schur multiplier has diamond norm $\|H\|_1/4$. For a pure input with reference, expand it as $\sum_i |i\rangle|v_i\rangle$ and put $P_{ii}=\|v_i\|^2$. Orthogonality of the different path labels gives output trace norm $\|\sqrt P H\sqrt P\|_1\le\operatorname{tr}(P|H|)$ by the positive and negative parts of $H$. The diagonal of $|H|$ is constant under the four symmetries. The balanced product input has $P=I/4$ and achieves the upper bound. The channel discrimination formula permits a pure input with reference for a difference of channels. This specializes the symmetric Schur norm argument in the source manuscript.

For each $\sigma=\pm1$ the CP constraint is $|\beta+\sigma x|\le1+\sigma m$ by the two eigenspaces of $X_AX_B$. Set $k=m_0-s_As_Bm$, $A=\alpha_0-s_Ax$, $B=\beta_0-s_B(y+id)$. The same two-by-two blocks of $H$ have eigenvalues $\sigma k\pm|B+\sigma A|$. Thus the exact half-diamond optimum is
$$
\min_{x,y,d,m}\ \frac14\sum_{\sigma=\pm1}\max\{|k|,\,|B+\sigma A|\}
\quad\text{subject to}\quad |y+id+\sigma x|\le1+\sigma m .
$$
The feasible set is compact. The proof above constructs a finite-message instrument from a minimizer. The formulas stay defined when a retention is zero.

## A strict counterexample to universal saturation

Take $r_A=s_A=a$ with $0<a<1$, $r_B=s_B=1$ and $0<S=\sin(2\theta)<1$. Write $C_0=\cos(2\theta)$, $u=aS$, $v=S-d$. The two terms in the objective are at least $|v+u|$ and $|v-u|$, with sum at least $2u$. Equality would require $|v|\le u$, both real parts of $B\pm A$ zero, and $|k|\le u-|v|$. This forces $x=y=C_0$. Writing $w=1-m$, we obtain $aw+|S-d|\le aS$ and $|d|\le w$ from the negative block. Consequently $w\le S$, while $aw+S-w\le aS$ implies $w\ge S$. Hence $w=d=S$. The positive block would require $(2-S)^2\ge4C_0^2+S^2$, or $0\ge4S(1-S)$, a contradiction. Compactness makes the inequality strict for the optimum itself.

At $a=1/2$ and $\theta=\pi/12$ the lower bound is $1/8$ and the optimum is approximately $0.1431190$. With equal arms $r_A=r_B=0.4$, $s_A=s_B=0.6$, and $\theta=\pi/8$, the same program returns $0.1414214$, agreeing with the lower bound there. These distances describe simulated clock interactions at prescribed couplings. A physical inference about gravity would also need a characterized interaction, noise ordering and exclusion of other carriers.

## A three-setting measurement of the strict gap

At the strict example above prepare $|+\rangle_A|+\rangle_B$ and use the local copy and discard circuits described above. The circuits fix the target and make the test applicable to arbitrary devices in the specified directed class. On the two retained paths use the effect $E=|\psi\rangle\langle\psi|$, where $z=(5+12i)/13$ and $|\psi\rangle=(1,\bar z,\bar z,1)^T/2$. Each local bit flip followed by complex conjugation fixes this effect and the balanced input. Its probability is therefore the same before and after averaging the simulator over the four symmetries.

For the target, $p_T=(114+15\sqrt3)/208$. For a directed simulator the probability reads
$$
p=\frac14\left(1+\frac m2+\frac5{13}(y+x/2)+\frac{12}{13}d\right).
$$
The last two terms in parentheses equal $[(60,25)\cdot(y+x,d)+(20,167)\cdot(y-x,d)]/208$. The vector lengths are $65$ and $\sqrt{28289}<169$. The two cone constraints and Cauchy–Schwarz bound these terms by $[65(1+m)+169(1-m)]/208=9/8-m/2$. Hence $p\le17/32$. This explicit test witnesses a half-diamond distance of at least $(7+30\sqrt3)/416\simeq0.1417344$, already above $1/8$.

The probability is accessible through three local Pauli setting pairs. With $Y|0\rangle=i|1\rangle$,
$$
4E=II+XX+\frac5{13}(XI+IX)-\frac{12}{13}(YZ+ZY).
$$
Estimate $XX$ and the two single-site means from the same setting. Use separate trials for $YZ$ and $ZY$. If all five means are simultaneously within $\epsilon$ of their values, the reconstructed probability is within $47\epsilon/52$. At the predicted target value, $\epsilon<(30\sqrt3-45)/376$ preserves the gap above $1/8$. For measured data a lower confidence bound on $p$ above $21/32$ suffices to certify that gap, conditional on the stated device model, calibrated noise and trusted test circuits. No measurement counts enter this replay.

### Allowing messages in both directions

There is a sharper bound for the same measurement. A product input and initially unentangled laboratories give a separable state before the trusted final noise under any number of rounds of local operations and classical communication. This also holds when the laboratories use the local copy circuits. The support of $E$ on all such separable outputs can be calculated directly.

Write $c=5/13$, $d_0=12/13$ and allow a calibrated final retention $k$ on Alice and unit retention on Bob. For pure product inputs to that noise let $u$ be Alice's $X$ component. At fixed $u$ and Bob $X$ component $v$, the largest transverse contribution to $4p$ is $d_0\sqrt{1-u^2}\sqrt{1-v^2}$: Alice can point along $Z$ and Bob along the opposite $Y$ direction. Maximizing over $v$ gives
$$
4p_{\max}(u)=1+bu+\sqrt{1+2bu-hu^2},\qquad b=ck,\quad h=d_0^2-k^2 .
$$
The maximum over separable states equals the pure-product maximum by linearity. For $k\le1-c$, completing the square gives the maximum at $u=2b/h$ and $p_{\rm sep}(k)=(1+b^2/h)/2$. For $k>1-c$, the maximum is at $u=1$ and $p_{\rm sep}(k)=(1+c)(1+k)/4$. To see the boundary, the second derivative of the square-root term has sign $-(h+b^2)=-d_0^2(1-k^2)$. At $u=1$ the first derivative of $4p_{\max}$ has the sign of $k+c-1$. Each value can be attained by preparing a product state just before the calibrated noise.

Thus $p_{\rm sep}(1/2)=216/407\simeq0.5307125$. At the specified target the same three settings witness a distance of at least $p_T-216/407\simeq0.1422719$ against even two-way classical communication. With no guaranteed final damping the admissible cap reaches $p_{\rm sep}(1)=9/13$, larger than the target probability. The conclusion depends on independently bounding the final retention and on excluding initially shared entanglement. The three measurements estimate a channel property. For example, attributing the chosen angle to the [two-clock gravitational Hamiltonian](https://doi.org/10.1073/pnas.1616427114) at the [previously studied clock gaps and separation](README.md#reciprocal-two-clock-coupling-with-the-same-single-clock-fringe) would require about $1.65\times10^{45}$ seconds of coherent interaction.

The replay solves the unrestricted directed-symbol trace-norm program using SCS, solves the real cone formula with Clarabel, checks the objective by diagonalization, and reconstructs the four-message instrument for the strict example. Run it from the repository root with Python and CVXPY 1.9.4, NumPy 2.5.5, and SciPy 1.18.1. The strict inequality is analytic. Numerical agreement uses an absolute tolerance of $2\times10^{-6}$.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-directed-distance.py
~~~
