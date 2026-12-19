# A deterministic coherent channel beats the entanglement-breaking copy scale

Fix a known \(0<r<1\) and a fixed finite list of distinct positive slopes \(c_1,\ldots,c_m\), with \(m\ge 2\). At a given known \(x>0\), a single device receives copies of one state from the promise
\[
 t_i=c_i x,\qquad
 \rho_i=\frac{1}{1+t_i^2}
 \begin{pmatrix}1&rt_i\\rt_i&t_i^2\end{pmatrix},\qquad
 \sigma_i=\frac{\rho_i^2}{\operatorname{tr}(\rho_i^2)}.
\]
For every sufficiently small \(x\), the channel below maps \(\rho_i^{\otimes k}\) exactly to \(\sigma_i\) for every \(i\), with \(k=O_{r,\{c_i\}}(x^{-2})\). Thus \(k/(x^{-2}\log(1/x))\to0\). The entanglement-breaking lower bound in the supplied deterministic copy proof gives a strict asymptotic separation. This is an upper bound on the unrestricted copy cost.

## A trace-preserving purification on \(n\) copies

Take \(n\) odd. Use the qubit Schur decomposition into spin-\(j\) factors with multiplicities. Write the index as \(\ell=n/2-j\), the symmetric register size as \(s=n-2\ell=2j\), and the multiplicity as
\[
 d_\ell=\binom{n}{\ell}-\binom{n}{\ell-1},
 \qquad 0\le\ell\le (n-1)/2,
 \qquad \binom n{-1}=0.
\]
Measure the spin sector, discard its multiplicity register, embed the spin factor as \(\operatorname{Sym}^{s}(\mathbb C^2)\), and retain one of the \(s\) qubits. Every sector yields one output. The Schur decomposition and the embedding use fixed intertwiners for the rotation action. [Cirac, Ekert and Macchiavello, *Optimal purification of single qubits*, Eqs. (5)–(10)](https://arxiv.org/pdf/quant-ph/9812075)

For an input qubit with eigenvalues \(p=1-q>q\), call the \(q\) eigenstate the excitation. In the spin-\(j\) block, the Dicke state with \(h\) excitations in the symmetric register has total excitation \(\ell+h\) in the original register. This follows from the collective spin component in the eigenbasis, with eigenvalue \(s/2-h\). Hence its weight per multiplicity is \(p^{n-\ell-h}q^{\ell+h}\), and its one-site excitation probability is \(h/s\). Its one-site marginal is diagonal in the input eigenbasis, so the channel preserves that eigenbasis. The joint probabilities for \((\ell,h)\) are
\[
 w_{\ell,h}=d_\ell p^{n-\ell-h}q^{\ell+h},\qquad 0\le h\le s.
\]
In particular \(K=\ell+h\) has the \(\operatorname{Bin}(n,q)\) law, since the same total-excitation measurement on the original product has that law.

Write \(b_n(q)=\sum_{\ell,h} w_{\ell,h}h/s\) for the output excitation probability. Conditional on \(\ell\), the law of \(h\) is a geometric law of ratio \(q/p\) truncated to \(0,\ldots,s\). Its mean is at most \(q/(p-q)\). For \(\ell\le n/4\) we have \(s\ge n/2\), so the conditional output excitation is at most \(4q/n\) when \(q\le 1/4\). For \(\ell>n/4\) the mass is bounded by
\[
 \Pr(K>n/4)\le 2^n q^{n/4}\le 2^{-n}\qquad(q\le 2^{-8}),
\]
by summing the binomial coefficients. The output excitation in this event is at most one. Thus
\[
 b_n(q)\le 4q/n+2^{-n}\qquad(q\le 2^{-8}).
\]

For the promised inputs, set \(a_i=(1-r^2)c_i^2\), \(a_*=\min_i a_i\), and \(a^*=\max_i a_i\). Their smaller eigenvalues satisfy \(q_i=a_i x^2+O(x^4)\), since \(\det(\rho_i)=q_i(1-q_i)=a_i x^2/(1+c_i^2 x^2)^2\). The target excitation is
\[
 u_i=\frac{q_i^2}{(1-q_i)^2+q_i^2}
     =a_i^2 x^4+O(x^6).
\]
Take \(n\) to be the smallest odd integer at least \(32/(a_* x^2)\). For small enough \(x\), every \(q_i\ge a_* x^2/2\) and \(q_i\le 2^{-8}\). Hence \(4q_i/n\le q_i^2/4\), and \(2^{-n}\le q_i^2/4\) uniformly over the promise. Therefore \(0\le b_i:=b_n(q_i)\le u_i/2\).

## Exact calibration on a separate block

The depolarization map \(D_\alpha(A)=(1-\alpha)A+\alpha\,\operatorname{tr}(A)I/2\) is CPTP for \(0\le\alpha\le1\). If the label \(i\) were available, \(\alpha_i=(u_i-b_i)/(1/2-b_i)\) would give the target. For sufficiently small \(x\), \(b_i\le1/4\) and \(u_i\le\alpha_i\le4u_i\). In particular, the fixed constants \(L=a_*^2/2\) and \(U=8(a^*)^2\) obey
\[
 Lx^4\le \alpha_i\le Ux^4.
\]

Let \(\Delta=\min_{i\ne j}|c_i-c_j|\) and choose \(\varepsilon=L/(16U)\). On a disjoint block of \(M=\lceil 4/(\varepsilon r^2\Delta^2 x^2)\rceil\) copies, measure Pauli \(X\) on each qubit. Assign the sample mean to the nearest of the promised means \(\mu_i=2rt_i/(1+t_i^2)\), breaking ties by label order. For small enough \(x\) the means have separation at least \(r\Delta x\). The sample mean has variance at most \(1/M\), so Chebyshev bounds each wrong-label probability by \(4/(M r^2\Delta^2 x^2)\le\varepsilon\).

Define \(P_{ij}=\Pr(\text{reported }j\mid i)\) and precompute the vector \(\beta=P^{-1}\alpha\). With the maximum absolute row sum norm, \(\|P-I\|_\infty\le2\varepsilon\) and \(\|P^{-1}-I\|_\infty\le 2\varepsilon/(1-2\varepsilon)\le4\varepsilon\). Thus
\[
 \|\beta-\alpha\|_\infty\le 4\varepsilon Ux^4=Lx^4/4.
\]
All \(\beta_j\) lie in \((0,2/3)\) for sufficiently small \(x\). Write \(\Gamma_n\) for the spin channel and \(E_j\) for the sum of the \(X\)-outcome projectors assigned to label \(j\). The joint channel is
\[
 \Phi(A)=\sum_j D_{\beta_j}\!\left(
 \Gamma_n\!\left(\operatorname{tr}_{M}\big[(I\otimes E_j)A(I\otimes E_j)\big]\right)
 \right),
\]
where \(\operatorname{tr}_M\) traces out the measurement block. This is completely positive term by term and trace preserving because the \(E_j\) are orthogonal projectors summing to the identity and every branch gives an output. For input \(i\), the blocks are independent and the averaged depolarization strength is \(\sum_jP_{ij}\beta_j=\alpha_i\). The output then has excitation \(u_i\) in the eigenbasis of \(\rho_i\), so it equals \(\sigma_i\). The channel coefficients use the fixed external \(r\), the promised alternatives, and \(x\). The total \(k=n+M\) is \(O(x^{-2})\).

The channel preserves entanglement on a suitable test input. Choose a two-dimensional code in the spin-\(1/2\) sector by fixing a multiplicity vector. On that code the spin channel is the identity after identifying the spin factor with a qubit. Fix the other block to a product of \(X\) eigenvectors that yields a specific reported label \(j\) with certainty. Acting on one half of a Bell state encoded in the code then gives Bell overlap \(1-3\beta_j/4>1/2\), above the separable bound. Thus the constructed channel is genuinely outside the entanglement-breaking class.

## Rational evaluation

For rational \(x,r,c_i\) the promised states and the final channel admit rational matrix formulas. Let \(J_a=\frac12\sum_{v=1}^n \sigma_a^{(v)}\) for \(a\in\{X,Y,Z\}\), and let \(\Pi_j\) be the spin-\(j\) projector, given by the Lagrange interpolation polynomial in \(\sum_a J_a^2\) at the eigenvalues \(j(j+1)\). The spin map on this sector's subnormalized output is
\[
 A\mapsto\frac12\left[\operatorname{tr}(\Pi_j A) I+
 \sum_a\frac{\operatorname{tr}(\Pi_j J_a A)}{j}\sigma_a\right].
\]
This follows from the expectation of a one-site Pauli in a symmetric register, which equals the expectation of \(J_a/j\). The formula gives the entire channel as the sum of the sector maps composed with the conditional depolarization and calibration instrument. The projectors and Pauli factors have entries in \(\mathbb Q[\mathrm i]\). The calibration measurement uses rational \(X\) projectors and rational classification thresholds.

To calculate the exact depolarization coefficients without eigendecomposition, write \(D=pq=\det\rho\) and \(S_v=\sum_{h=0}^v p^{v-h}q^h\). Then \(S_0=S_1=1\), \(S_v=S_{v-1}-D S_{v-2}\). The spin channel maps \(\rho\) to \(I/2+\kappa_n(D)(\rho-I/2)\). Pairing the Dicke weights for \(h\) and \(s-h\) and dividing their difference by \(p-q\) gives
\[
 \kappa_n(D)=
 \sum_{\ell=0}^{(n-1)/2} d_\ell D^\ell
 \sum_{0\le h<s/2} \frac{s-2h}{s}D^h S_{s-2h-1}.
\]
The target multiplier is \(1/(1-2D)\) by the two-dimensional characteristic equation. Consequently \(\alpha_i=1-1/[(1-2D_i)\kappa_n(D_i)]\) is rational, and the rational reporting probabilities give rational \(\beta_j\). The exact replay calculates these quantities, solves the two- and three-label systems, checks \(\beta_j\in(0,2/3)\), and compares every output matrix entry to the normalized square. Thus finite certificates accompany the asymptotic proof.
