# A minimal quantum record for reversible partial pinching

Let $S=\mathbb C^8$ and let $\Delta$ erase the off-diagonal entries in the computational basis. For $0\leq\eta\leq1$, consider $\Phi_\eta(\rho)=(1-\eta)\rho+\eta\Delta(\rho)$. An encoder sends $S$ and an $m$-dimensional quantum record $R$. Its channel $\mathcal E:S\to S\otimes R$ must have system marginal $\operatorname{Tr}_R\mathcal E=\Phi_\eta$. The receiver gets both outputs and may apply any joint quantum channel that recovers the input exactly, including its correlations with a reference. A fixed mixed state independent of the input is allowed at the encoder. The minimum $m$ is three for $0<\eta\leq1$ and one at $\eta=0$. [Research issue #962](https://github.com/the-omega-institute/trureturing-experiments/issues/962)

## Construction

Use the first eight rank-one projectors $P_i$ of the nine-vector Hesse SIC in the frozen certificate. Each has trace one and $\operatorname{Tr}(P_iP_j)=1/4$ for $i\ne j$, since the trace is the squared inner-product modulus. Choose $z=1-2\eta+2i\sqrt{\eta(1-\eta)}$, so $|z|=1$, and set $U_i=(I_3-P_i)+zP_i$. Each $U_i$ is unitary since its two terms act on orthogonal subspaces. Use the controlled unitary $U=\sum_i|i\rangle\langle i|\otimes U_i$ with the record initially in $I_3/3$. [Hesse certificate](https://github.com/the-omega-institute/trureturing/blob/19fcd138107af9584a0cdf767088e51aa4f58019/D5/S3/QuantumContext/HesseSicCertificate.lean#L160-L185) · [Frozen state](https://github.com/the-omega-institute/trureturing/blob/19fcd138107af9584a0cdf767088e51aa4f58019/Golden/Frozen/state/D5/S3/QuantumContext/HesseSicCertificate.lean.json) · [Stacey, Eq. (14)](https://arxiv.org/abs/1404.3774)

On the system matrix unit $|i\rangle\langle j|$, the joint encoder attaches the block $U_iU_j^\dagger/3$. Its record trace is one when $i=j$. For $i\ne j$, expanding the product gives

$$
\frac{\operatorname{Tr}(U_i U_j^\dagger)}{3}
=\frac{3+(z-1)+(\overline z-1)+|z-1|^2/4}{3}
=\frac{1+\operatorname{Re}z}{2}
=1-\eta .
$$

These coefficients give $\Phi_\eta$ on all operators. The record marginal is $I_3/3$ for every normalized input, since tracing out $S$ leaves only the diagonal blocks. Recovery uses correlations between the outputs. The receiver applies $U^\dagger$ to $S\otimes R$ and discards $R$. This recovers the input and decouples $R$, even if the input is entangled with an arbitrary reference. A preparation system purifying $I_3/3$ can stay with the encoder.

## Lower bound for arbitrary reversible encoders

By the reversible channel theorem, any CPTP encoder with a CPTP left inverse into dimension $8m$ acts by adjoining a state of rank $r\leq m$ and applying a joint unitary. Diagonalizing that state gives $\mathcal E(X)=\sum_{k=1}^r p_k V_k X V_k^\dagger$, where $p_k>0$, $\sum_k p_k=1$, and $V_k^\dagger V_\ell=\delta_{k\ell}I_8$. [Nayak and Sen, Theorem 2.1](https://arxiv.org/abs/quant-ph/0605041)

For each computational basis vector $|i\rangle$, the reduced channel returns the pure state $|i\rangle\langle i|$. The orthogonal complement of $|i\rangle\otimes R$ therefore has zero weight in every term of the positive mixture. This gives $V_k|i\rangle=|i\rangle\otimes v_{ik}$ with $v_{ik}\in\mathbb C^m$. The coefficient of $|i\rangle\langle j|$ is then $\sum_k p_k\langle v_{jk},v_{ik}\rangle$. These coefficients form a Gram matrix of the eight vectors $\bigoplus_k\sqrt{p_k}\,v_{ik}\in\mathbb C^{mr}$, with the displayed order for the inner product. Its rank is at most $mr\leq m^2$.

For the target channel the matrix of coefficients is $G_\eta=\eta I_8+(1-\eta)J_8$, where $J_8$ is the all-ones matrix. Its eigenvalues are $\eta$ on the seven-dimensional zero-sum subspace and $8-7\eta$ on the all-ones line. Both are positive whenever $0<\eta\leq1$, so $8\leq m^2$ and $m\geq3$. At $\eta=0$ the system channel is already the identity and a one-dimensional record suffices.

For complete dephasing the dimension-three result is also a case of catalytic quantum dephasing. Here a single Hesse-projector family gives all strengths, and the rank bound applies for arbitrarily small positive $\eta$. The eight classical values from the earlier phase-record calculation refer to the specified Walsh random-conjugation instrument and classical access to its error label. [Boes et al., Lemma 1](https://arxiv.org/abs/1804.03027) · [Classical phase record](../world-operator-phase-record/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/world-operator-qutrit-record/qutrit_record.py
~~~

The replay uses rational coefficients in $\mathbb Q(\omega)[z,z^{-1}]$, with $\omega^2=-1-\omega$, $\overline\omega=\omega^{-1}$, and $\overline z=z^{-1}$ for a unit phase. It checks all nine Hesse projectors, their 81 overlaps, the eight unitary blocks, and the reduced-channel and decoder identities on all 64 system matrix units for symbolic $z$. Any system-reference operator is a linear combination of those matrix units with operator coefficients on the reference. The same decoder identity therefore preserves the reference.
