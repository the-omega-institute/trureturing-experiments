# Occupation and energy thresholds for massive reference locality

On the curved LRS torus, the inverse-mass spacelike commutator estimate for the free relative curl extends to states with bounded expected field occupation and bounded expected reference kinetic energy. Sublinear growth of both budgets suffices. A linear occupation budget fails even at zero kinetic energy. A linear kinetic-energy budget fails when the occupation budget stays bounded away from zero. [Fixed-number estimate](https://github.com/the-omega-institute/trureturing-experiments/tree/682c2e89c16dab51dd14fb9dcfc6bb2504db970d/experiments/quantum-geometry/reference-energy) · [Research issue #1823](https://github.com/the-omega-institute/trureturing-experiments/issues/1823)

## A common form domain

Use the same positive-energy test reference, joint translation constraint and fixed smooth buffered metric-spacelike test windows \(f,g\) as in the fixed-number estimate. Let \(P\) be total field momentum and \(\mathcal N\) field occupation. The kinetic energy at the chosen interior slice is \(K_M(P)=\sqrt{M^2+P^{\mathsf T}G_*P}-M\). The invariant-space description gives reference momentum \(-P\). Both \(\mathcal N\) and \(K_M(P)\) are diagonal on the finite-particle momentum eigenbasis.

For signed transfers \(A_k,B_\ell\), place every momentum multiplier to the right. The exact commutator is the sum of \(A_k B_\ell D_{k,\ell}(P)\) and a scalar canonical commutator times a phase multiplier. The phase difference multiplier \(D_{k,\ell}\) obeys
\[
 \|D_{k,\ell}\|\le C_G|t-t'||k||\ell|/M.
\]
The scalar part differs from the Pauli–Jordan multiplier \(iE_{P/M}(f,g)\) by an operator with norm \(C(f,g)/M\). Here \(E_q\) uses the paired tests translated by the motion of a reference with momentum \(-Mq\). As before it is bounded in \(q\) and vanishes in a ball about \(q=0\).

Write \(h_k(A)\) for the sum of absolute mode coefficients of a transfer, summing the creation and annihilation coefficients and the polarizations. On the finite-mode finite-particle domain,
\[
 \|A_k^*\psi\|\le h_k(A)\|(\mathcal N+1)^{1/2}\psi\|,\qquad
 \|B_\ell D_{k,\ell}(P)\phi\|\le
 h_\ell(B)\|D_{k,\ell}\|\|(\mathcal N+1)^{1/2}\phi\|.
\]
The second estimate uses commutation of the diagonal phase multiplier with occupation. Evaluating the bilinear form by placing \(A_k^*\) on the bra avoids any higher occupation moment. The first transfer moments are summable for smooth spatial tests, uniformly over the time windows. The kinetic tail contributes at most \(C_E(f,g)\|K_M^{1/2}\psi\|\|K_M^{1/2}\phi\|/M\). Indeed the scalar vanishes for \(|P/M|\le\delta\), and on its remaining support \(K_M\ge M(\sqrt{1+\lambda_{\min}(G_*)\delta^2}-1)\). Combining the estimates gives
\[
 |\langle\psi,[A_M(f),B_M(g)]\phi\rangle|
 \le \frac{C_F(f,g)}M
    \|(\mathcal N+1)^{1/2}\psi\|\|(\mathcal N+1)^{1/2}\phi\|
 + \frac{C_E(f,g)}M
    \|K_M^{1/2}\psi\|\|K_M^{1/2}\phi\|.
\]
The scalar Taylor error is included in \(C_F\). At each mass the finite-mode finite-particle vectors are dense in the common form norm by truncating to finite subsets of the joint occupation basis in its weighted square norm. The estimate therefore defines a continuous commutator form on \(\operatorname{Dom}(\mathcal N^{1/2})\cap\operatorname{Dom}(K_M^{1/2})\). Wherever the operator products are defined there, the form agrees with their commutator by writing the products as pairings of one-field applications on the two vectors and approximating. Both one-field applications extend from the common core to \(\operatorname{Dom}(\mathcal N^{1/2})\) by absolute coefficient summation.

For normalized bra and ket, assume each has expected occupation at most \(L_M\) and expected kinetic energy at most \(E_M^{\rm bud}\). The displayed bound gives \([C_F(1+L_M)+C_E E_M^{\rm bud}]/M\). One can improve the energy term for very small \(L_M\). The high-momentum projection is also orthogonal to the vacuum. Its weight in each state is therefore at most \(L_M\) as well as \(E_M^{\rm bud}/(M e_\delta)\). The absolute scalar contribution is bounded by
\[
 \sup_q |E_q(f,g)| \min\!\left(1,L_M,E_M^{\rm bud}/(M e_\delta)\right).
\]
It follows that \(L_M/M\to0\) and \(\min(L_M,E_M^{\rm bud}/M)\to0\) suffice for uniform recovery on this state class for every fixed buffered metric-spacelike pair.

## Occupation of order mass at zero kinetic energy

Take the fixed ordered spacelike windows and the two opposite oscillators \(k,-k\) from the zero-momentum witness in the fixed-number estimate. Denote by \(c_M\) the integrated vacuum-to-opposite-pair commutator amplitude. There is a fixed \(c\ne0\) with \(M c_M\to c\). The identical paths in total field momentum \(0\to\pm k\to0\) also appear between \(|n_k,n_{-k}\rangle\) and \(|(n+1)_k,(n+1)_{-k}\rangle\). Their only additional factor is \(\sqrt{n+1}\sqrt{n+1}=n+1\) from the two distinct creators. Other transfers do not connect this bra and ket. Consequently the amplitude is exactly \((n+1)c_M\). Both states have individually zero reference and field momenta, so their reference kinetic energies vanish exactly.

If \(L_M/M\) has positive limsup, take a subsequence with \(L_M/M\) bounded below, and choose \(n=\lfloor (L_M-2)/2\rfloor\). These states respect the occupation budget and their matrix element stays away from zero.

## Kinetic energy of order mass with one expected quantum

Choose the fixed buffered metric-spacelike windows from the high-momentum timelike-drift construction. For some nonzero rescaled momentum \(q\), a one-particle spectator \(\xi_M\) with \(p_M=Mq+O(1)\) has limiting diagonal commutator \(iE_q(f,g)\ne0\). Its reference kinetic energy is \(K_M(p_M)=M e(q)+O(1)\) with \(e(q)=\sqrt{1+q^{\mathsf T}G_*q}-1>0\). [Shifted acoustic characteristic](https://github.com/the-omega-institute/trureturing-experiments/tree/335550e6965add047ad2b296c52e8fecce32fa82/experiments/quantum-geometry/relativistic-reference)

Let \(\eta_M=\min(1,L_M,E_M^{\rm bud}/K_M(p_M))\) and form unit vectors \(\psi_\pm=\sqrt{1-\eta_M}\Omega\pm\sqrt{\eta_M}\xi_M\), with \(\phi=\psi_+\). They have expected occupation \(\eta_M\le\min(1,L_M)\) and kinetic energy \(\eta_M K_M(p_M)\le E_M^{\rm bud}\). Each linear readout flips field-particle parity, so the commutator preserves it and has no cross matrix element between \(\Omega\) and \(\xi_M\). Subtracting the two bra choices isolates twice \(\eta_M\) times the spectator commutator. The larger of their two absolute matrix elements is at least \(\eta_M|\langle\xi_M,[A_M(f),B_M(g)]\xi_M\rangle|\). If \(\min(L_M,E_M^{\rm bud}/M)\) has positive limsup, \(\eta_M\) stays bounded away from zero along a subsequence and prevents uniform convergence.

The two counterexamples show that the two sufficient limit conditions are also necessary for uniform recovery for all fixed buffered spacelike pairs. In particular, when \(L_M\) stays bounded away from zero, both budgets must be sublinear in \(M\).

## Replay

Run the standard-library script from this experiment directory.

    python3 -B ch39-reference-occupation.py

It checks two-mode signed transfer paths and occupation factors, the resulting inverse-mass coefficient and its enhancement at occupations of order \(M\), and an exact spectator budget and parity fixture. The actual nonzero drift pairing follows from the curved local curl kernel as in the independently reviewed relativistic reference experiment.
