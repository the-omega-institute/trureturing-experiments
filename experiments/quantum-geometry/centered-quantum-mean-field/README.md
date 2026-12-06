# A linear quantum realization of the centered Poisson mean field

On the fixed open lattice, an attractive pair interaction built from the centered Poisson Green kernel gives the Schrödinger–Poisson equation in a product-state mean-field limit. Correlated preparations can have identical initial one-body states and identical parity-number distributions while giving different limiting one-body coherence. [Research issue #1356](https://github.com/the-omega-institute/trureturing-experiments/issues/1356) · [Centered Schrödinger–Poisson model](../centered-schrodinger-poisson/README.md)

## The many-particle Hamiltonian

Let \(L=-\sum_iD_i^2\) be the open centered Laplacian of fixed uniform fine spacing \(a>0\). Write \(G_a(x,y)\) for the kernel of its decaying Poisson inverse on counting measure. This bounded, nonnegative, symmetric kernel vanishes between distinct spatial parities. For \(g>0\) let \(W(x,y)=-gG_a(x,y)\) and \(w=\sup |W|\). For \(N\ge2\) bosons on the fine lattice choose the Hamiltonian
\[
 \mathcal H_N=\sum_{i=1}^N L_i+\frac1{N-1}\sum_{i<j}W_{ij}.
\]
It is bounded and self-adjoint at each finite \(N\). Each parity number operator \(\sum_i \mathbf1_{\sigma}(x_i)\) commutes with \(\mathcal H_N\) because the centered kinetic term preserves every spatial parity and the potential is diagonal in position. If the initial state is \(\phi_0^{\otimes N}\) with \(\|\phi_0\|=1\), let \(\phi_t\) solve
\[
 i\partial_t\phi_t=(L+V_{\phi_t})\phi_t,\qquad
 V_\phi(x)=\sum_y W(x,y)|\phi(y)|^2=-g(L^{-1}|\phi|^2)(x).
\]
This is the fixed-norm Poisson mean field.

Let \(p_i\) project particle \(i\) onto \(\phi_t\), \(q_i=1-p_i\), and \(\varepsilon(t)=\langle\Psi_N(t),q_1\Psi_N(t)\rangle\). Differentiating the projection and using bosonic symmetry gives
\[
 \dot\varepsilon=2\,\mathrm{Im}\langle\Psi_N,q_1(W_{12}-V_{\phi_t,1})p_1\Psi_N\rangle .
\]
This is the bounded-potential counting argument. Insert \(p_2+q_2\) on both sides of the operator. The \(p_2,p_2\) term cancels by the definition of \(V_{\phi_t}\). Group the terms with \(q_2\) on the right. Their absolute value is bounded by \(w\varepsilon\), using \(\|q_1\Psi_N\|=\|q_2\Psi_N\|=\sqrt\varepsilon\) and \(\|W_{12}-V_{\phi_t,1}\|\le w\) because both operators lie between \(-wI\) and zero.

The remaining term has \(q_2\) on the left and \(p_2\) on the right. Its \(V_{\phi_t,1}\) contribution vanishes. Use symmetry to replace \(q_2W_{12}p_2\) by the average of \(A_j=q_jW_{1j}p_j\) over \(2\le j\le N\). Set \(z=p_1\Psi_N\). In the squared norm of this average applied to \(z\), each diagonal term is bounded by \(w^2\). For \(j\ne k\),
\[
 \langle A_j z,A_k z\rangle
 =\langle W_{1j}p_jq_k z,W_{1k}p_kq_j z\rangle ,
\]
since \(q_k\) commutes with \(W_{1j}p_j\) and \(q_j\) commutes with \(W_{1k}p_k\). The cross term is bounded by \(w^2\varepsilon\). Cauchy–Schwarz with \(q_1\Psi_N\) therefore bounds the remaining term by \(w\sqrt{\varepsilon(\varepsilon+1/(N-1))}\). Since \(\sqrt{u(u+b)}\le u+b/2\) for nonnegative \(u,b\), this gives \(|\dot\varepsilon|\le4w\varepsilon+w/(N-1)\).

The normalized \(k\)-particle reduced state \(\gamma^{(k)}_{N,t}\) has overlap at least \(1-k\varepsilon\) with \(\phi_t^{\otimes k}\), by the bound \(1-\prod_{i=1}^k p_i\le\sum_{i=1}^k q_i\) for commuting projections. For trace distance \(D(\rho,\sigma)=\tfrac12\|\rho-\sigma\|_1\), comparison with a pure state gives
\[
 D\bigl(\gamma^{(k)}_{N,t},|\phi_t^{\otimes k}\rangle\langle\phi_t^{\otimes k}|\bigr)
 \le \min\left(1,\sqrt{\frac{k(e^{4w|t|}-1)}{4(N-1)}}\right) .
\]
Here the counting functional initially vanishes. The bound uses fixed lattice spacing. The one-body estimate also controls bounded Poisson readouts of the evolved density, since \(G_a(x,\cdot)\) is a bounded observable uniformly in \(x\). [Pickl's counting method](https://arxiv.org/abs/0907.4464)

## Two correlated preparations with identical parity data

Pin two orthogonal site modes \(A,B\) in distinct spatial parities and restrict the Hamiltonian to their span on each particle. The projected kinetic term is a common diagonal constant. The pair interaction has strength \(-\eta=-gG_a(A,A)\) on \(AA\) and \(BB\), and zero on \(AB\) and \(BA\). With \(M=N-1\) and \(\theta=\eta t\), a product with one-body diagonal probabilities \(p,1-p\) multiplies its \(AB\) coherence by
\[
 z_M(p)^M,\qquad z_M(p)=p e^{i\theta/M}+(1-p)e^{-i\theta/M}.
\]
Indeed a rest configuration with \(k\) particles in \(A\) gives conditional phase \(\theta(2k-M)/M\). Tracing over those particles gives the binomial average. The product limit is \(e^{i\theta(2p-1)}\). Its error in this coherence multiplier is at most \(\theta^2[1-(2p-1)^2]/(2M)\). View the multiplier as \(\mathbb E e^{i\theta\bar X}\) for \(M\) independent signs with mean \(2p-1\), subtract the constant and linear Taylor terms at that mean, and bound the quadratic remainder.

Take \(p=4/5\) and let \(s=\sqrt{p(1-p)}=2/5\). The first preparation is the equally weighted mixture of the \(N\)-fold products of the orthogonal vectors
\[
 \sqrt p\,A+\sqrt{1-p}\,B,\qquad
 \sqrt{1-p}\,A-\sqrt p\,B.
\]
For the second preparation, reverse the \(B\) amplitude in both vectors before forming the mixture of products. Both initial one-body states are \(I/2\). All joint statistics of parity outcomes are identical for the two preparations, since reversing the amplitudes leaves every configuration probability unchanged. The pair covariance of the parity sign in either preparation is \((2p-1)^2=9/25\).

The two evolved one-body \(AB\) entries are \(+i s\,\mathrm{Im}[z_M(p)^M]\) and \(-i s\,\mathrm{Im}[z_M(p)^M]\). Their trace distance tends to
\[
 \frac45\left|\sin\left(\frac35\theta\right)\right|.
\]
Thus the one-body density and every parity-number distribution together can miss the sign of a later coherent readout. The particle Hamiltonian evolves full preparations linearly. The pure-product effective equation describes a branch of the mixture, and its nonlinear evolution is averaged over branches. This gives a Newtonian dynamics example of why controlling preparation matters for mean-source readouts. [One-axis-twisting Hamiltonian](https://doi.org/10.1103/PhysRevA.47.5138) · [Correlated clock readout](../mean-source-asymptotic/README.md)

## Exact replay

The replay enumerates rest-particle occupation numbers with rational unit-circle phases. It matches the binomial sum to the closed form and checks the same parity distribution and opposite later coherence for the two correlated preparations. It also uses phases with \(\theta\) tending to one and checks a positive trace separation by rational arithmetic.

The Hamiltonian uses a supplied Newtonian pair interaction. Quantized dynamical metric degrees of freedom, relativistic backreaction and a simultaneous removal of the spatial cutoff remain open.

~~~sh
python3 experiments/quantum-geometry/centered-quantum-mean-field/ch39-centered-quantum-mean-field.py
~~~
