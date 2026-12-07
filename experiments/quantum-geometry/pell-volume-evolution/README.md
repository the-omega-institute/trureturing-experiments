# Finite-interval tensor conversion in the reduced volume clock

On a fixed log-volume interval the high-wave-number Pell triads have a finite conversion amplitude in the reduced square-root Schrödinger equation. In a specified 17-dimensional moving occupation compression, the interaction-picture propagator converges in operator norm to a resonant matrix exponential. For the tensor-pair input the limiting block consists of two independent conversions with coupling \(9\sqrt7/64\). [Fixed-mass Pell resonance](https://github.com/the-omega-institute/trureturing-experiments/pull/1771) · [Instantaneous volume detuning](https://github.com/the-omega-institute/trureturing-experiments/pull/1773)

## The moving occupation space

Use the marked flat \(4\pi\) torus, expanding log-volume \(a\), and the canonical logarithmic spatial metric chart of the preceding experiments. Take \(c_{13}=0\), \(c_2=13/12\), and one covariant mediator with zero acceleration coupling, squared speed \(1/4\), and squared mass \(D^2/2\) at fixed integer \(D>0\). Other modes and homogeneous shapes are omitted in this compression. A common nonnegative \(C^1\) energy offset \(R(a)\) bounded with its first derivative on the interval can be included.

Let \(x+y\sqrt3=(1+\sqrt3)(2+\sqrt3)^j\) and \(w=Dy\). Retain one tensor plus polarization at \(K=(0,0,2w)\) and at \(-K\). Retain the \(dy\) mediator polarization at \(p=(Dx,0,w)\), \(q=(-Dx,0,w)\), and their negatives. Order the six occupations as \(K,-K,p,-p,q,-q\). With \(\nu=n_K-n_{-K}\), the two conditions for zero spatial momentum are
\[
\nu+n_p-n_{-p}=0,\qquad \nu+n_q-n_{-q}=0.
\]
Indeed \(K=p+q\) and \(p,q\) are linearly independent. Restrict total occupation to one through five. This prescription gives the same 17 labels for every Pell triad. The counts by weight \(W_n=2(n_K+n_{-K})+n_p+n_{-p}+n_q+n_{-q}\) are
\[
(W,\text{number of labels})=(2,2),(4,6),(6,6),(8,3).
\]

At fixed \(a\), take instantaneous Fock states of the quadratic Hamiltonian, with real polarization and standard oscillator squeeze conventions. Compress the normally ordered quadratic and cubic constraint energies to the listed states. The reduced clock generator is the positive matrix square root \(G_w(a,\lambda)=b^{-1/2}(H_{2,w}(a)+\lambda H_{3,w}(a))^{1/2}\) **after** this compression, with real \(\lambda\) and \(b=[18M_P^2V_0(2/3+c_2)]^{-1}\). Its moving-basis Schrödinger equation includes the Hermitian connection \(\mathcal A_w=-i[\mathcal U_w^\dagger\partial_a\mathcal U_w]_{\rm comp}\), where \(\mathcal U_w\) maps fixed occupation labels to their instantaneous oscillator states. The brackets here designate matrix compression in those labels. Equivalently the instantaneous Schrödinger residual is required to vanish after projection to the moving space. The vacuum is excluded and its energy is removed by instantaneous normal ordering. The compressed equation is a prescribed first-order evolution in volume. The original second-order constraint and evolution with the discarded modes remain separate problems. [Periodic clock and branch normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1742)

## The square root and the limiting matrix

Write \(s=e^{2a}\) and \(r=\sqrt{w^2+M^2(s-1)}\). The tensor and mediator frequencies in the rescaled constraint are \(2sw\) and \(sr\). Therefore
\[
E_n(a)=sw\,W_n+s(r-w)(n_p+n_{-p}+n_q+n_{-q})+R(a).
\]
Uniformly on a fixed compact interval \(E_n\) is bounded above and below by positive constants times \(w\) for large \(w\), and \(r-w=O(w^{-1})\). In this compression the retained cubic comes from
\[
\int Q[-s\Pi_Y^2+c^2sY_z^2+M^2s^2Y^2]\,d^3x .
\]
The pure tensor cubic has no momentum-conserving triple among \(\pm K\). The mediator is even under \(Y\mapsto-Y\), so its cubic uses one tensor and two mediator legs. The linear lapse and shift corrections vanish on the retained fields. Their next corrections pair to zero with the linear auxiliary Euler rows in the cubic calculation. The configuration factors of \(Q,Y\) are \(O(w^{-1/2})\), and those of \(\Pi_Y,\partial_zY\) are \(O(w^{1/2})\). This gives \(\|H_{3,w}\|+\|\partial_a H_{3,w}\|=O(w^{1/2})\) on the fixed-dimensional occupation space. The finite ladder factors are bounded uniformly.

For \(|\lambda|\le\Lambda\) with any fixed \(\Lambda\), \(H_{2,w}+\lambda H_{3,w}\) is positive for large \(w\). Set \(G_{0,w}=b^{-1/2}H_{2,w}^{1/2}\), and let \(V_w\) be the derivative at \(\lambda=0\). Its matrix entries are
\[
(V_w)_{fi}=\frac{(H_{3,w})_{fi}}{\sqrt b(\sqrt{E_f}+\sqrt{E_i})}.
\]
They and their \(a\) derivatives are \(O(1)\). The full square root satisfies
\[
\|G_w(a,\lambda)-G_{0,w}(a)-\lambda V_w(a)\|=O(\lambda^2w^{-1/2}).
\]
To see this, use \(\sqrt A=\pi^{-1}\int_0^\infty t^{-1/2}A(A+t)^{-1}\,dt\) for positive matrices. The two-term resolvent identity bounds the remainder by a constant times
\(\lambda^2\|H_{3,w}\|^2\int_0^\infty t^{1/2}(cw+t)^{-3}\,dt\)
for a uniform \(c>0\). The integral is \(O(w^{-3/2})\).

Let \(V_\infty\) retain only equal-weight transitions in \(V_w\) and take their limits. Momentum and weight conservation retain the conversion \(b_p^\dagger b_q^\dagger a_K\), its opposite-momentum version and their adjoints, with the occupation cutoff applied. For each resulting transition of common weight \(W\), the coefficient before its ladder factor is
\[
\frac{3}{16\sqrt{2b}\,M_P\sqrt{V_0}\sqrt W}.
\]
For example, the tensor-to-two-mediator energy coefficient is
\(\sqrt{s}[\frac34w^2+M^2(2s-1)]/(2\sqrt2\,M_P\sqrt{V_0}\,r\sqrt w)\)
before the square root. Dividing by \(\sqrt b(\sqrt{E_f}+\sqrt{E_i})\) yields the expression above with an \(O(w^{-1})\) error, uniform on the interval.

## Operator norm averaging on the volume interval

Remove \(G_{0,w}\) by the diagonal unitary \(D_w(a)\) solving \(i\partial_aD_w=G_{0,w}D_w\) and \(D_w(a_0)=I\). For any matrix \(B\), its interaction-picture entry is multiplied by \(\exp(i\theta_{fi})\), with \(\theta_{fi}'=(\sqrt{E_f}-\sqrt{E_i})/\sqrt b\). If \(W_f\ne W_i\), then \(|\theta_{fi}'|\) is bounded below by a positive constant times \(\sqrt w\), and \(\theta_{fi}''=O(\sqrt w)\). If \(W_f=W_i\), then \(\theta_{fi}'=O(w^{-3/2})\) since the energy difference is \(O(w^{-1})\). The common \(R(a)\) cancels from that energy difference.

The moving-basis connection changes an occupation only by creating or annihilating an opposite-momentum pair. Its coefficients and their first derivatives are \(O(1)\) on the fixed compression. In fact the single-oscillator squeeze factors are \(\frac12\partial_a\log(\Omega/A)\) for \(H_2=(A p^2+B q^2)/2\), so they are \(1\) for the tensor and \(M^2s/(2r^2)\) for the mediator. A tensor pair changes \(W\) by four and a mediator pair by two, up to the common sign of creation or annihilation. The connection preserves total occupation parity.

For a bounded \(C^1\) amplitude \(v\) in an entry with unequal weights, integration by parts using \(\theta_{fi}'\) bounds
\(\int_{a_0}^a e^{i\theta_{fi}(u)}v(u)\,du\)
by \(O(w^{-1/2})\), uniformly up to the endpoints. The dimension is fixed, so the same bound holds in operator norm for the entrywise integrals of the connection and the unequal-weight part of \(V_w\). Equal-weight phases approach one uniformly. The square-root remainder is uniformly \(O(\lambda^2/\sqrt w)\) and needs no oscillatory estimate.

Let \(U_w^I\) be the interaction-picture propagator including the connection and the full compressed square root. Its generator equals \(\lambda V_\infty+B_w\), where \(\|B_w\|=O(1)\) and \(\sup_a\|\int_{a_0}^a B_w(u)\,du\|=O(w^{-1/2})\) for bounded \(\lambda\). Duhamel's formula for \(U_w^I-e^{-i\lambda(a-a_0)V_\infty}\) contains \(B_w\) between two propagators of uniformly bounded generators. Integrate by parts using the primitive of \(B_w\). Both endpoint terms and the terms differentiated onto either propagator are \(O(w^{-1/2})\). This proves
\[
\sup_{a_0\le a\le a_1}
\|U_w^I(a,\lambda)-e^{-i\lambda(a-a_0)V_\infty}\|=O(w^{-1/2})
\]
uniformly for \(|\lambda|\le\Lambda\).

## Conversion block and first derivative

The \(W=4\) block has six states. Two contain only one kind of mediator pair and have no resonant edges. The four others are the tensor pair, either single conversion, and both conversions. In order of the two binary conversion labels, their matrix is \(g(\sigma_x\otimes I+I\otimes\sigma_x)\) with \(g=9\sqrt7/64\). Every edge has occupation factor one. On a hold of length \(L=a_1-a_0\) the amplitude from the tensor pair to a specified single-conversion state approaches \(-i\sin(\lambda gL)\cos(\lambda gL)\).

**First-derivative corollary.** The derivative at \(\lambda=0\) of the same amplitude is \(-igL+O(w^{-1/2})\). To prove the derivative estimate, at \(\lambda=0\) the quadratic interaction-picture propagator is \(I+O(w^{-1/2})\) by the connection primitive argument alone. The derivative Duhamel integral inserts \(V_w^I\) between two such propagators. Its error from \(-i\int V_w^I\) is \(O(w^{-1/2})\), since \(V_w^I\) is uniformly bounded. The selected entry of that integral is \(gL+O(w^{-1})\). The zero-coupling amplitude vanishes exactly because the tensor input has even occupation parity and the single-conversion state has odd parity.

## Replay

The standard-library replay enumerates all 17 occupations and their weights, checks every retained squeeze edge against the parity and weight rules, and enumerates the normal-ordered cubic ladders in the \(W=4\) block. It checks the four-state exponential by exact Taylor path counts and verifies the squared limiting unit edge coefficient \(567/4096\).

~~~sh
python3 -B ch39-pell-volume-evolution.py
~~~
