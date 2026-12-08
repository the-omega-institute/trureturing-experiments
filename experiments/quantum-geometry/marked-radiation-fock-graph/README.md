# A many-particle domain for the smooth marked radiation cubic

The smooth three-scalar cubic defines a closable operator on the finite occupation span in the marked ADM radiation model. A joint number and energy norm controls its action and gives strong cutoff convergence on that domain. The exponent of the one-particle energy and the power of the number factor are separately sharp. [Research issue #2207](https://github.com/the-omega-institute/trureturing-experiments/issues/2207) · [Sharp one-particle scalar graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2201)

## Setup

Use the three-scalar cubic of the pure marked ADM radiation barotrope, at fixed material density and homogeneous log-volume clock on the flat three-torus. The modes are the nonzero integer momenta. The linear scalar curvature chart has frequencies \(\omega_k=|k|/\sqrt3\). Let \(f\) be a real nonzero compact smooth function at positive conformal time, and let \(T_f\) denote the integrated interaction-picture Wick cubic. The first coupling derivative is \(-iT_f\). The starting domain is the span of finite-support occupation vectors, and all three mode radii are retained in the sharp cubic cutoff.

Write \(\mathcal H_1=\ell^2(\mathbb Z^3\setminus\{0\})\), \(h=1+\omega\), \(\mathcal N\) for the number operator, and \(H_0=d\Gamma(\omega)\) for the free energy. Let \(B:\mathcal H_1\to\operatorname{Sym}^2\mathcal H_1\) be the one-to-two coefficient map on finite Fourier support, with the normalized pair convention. Its columns are orthogonal across total momentum and satisfy
\[
 \|B e_k\|^2\le C_f h(k)^{11},\qquad
 \|B e_k\|^2 \sim c_f |k|^{11}
\]
with \(c_f>0\) and uniform asymptotics. These statements follow from the three-dimensional scalar transfer calculation. Also put \(C=T_f\Omega\in\operatorname{Sym}^3\mathcal H_1\). Its fully created frequencies enter the time transform with a positive sum. The unsmeared kernel and all time derivatives have polynomial growth, and the time test has rapid Fourier decay. Momentum conservation leaves two independent lattice sums, so \(C\) is square summable.

## Creation and annihilation bounds

Let \(S_n\) denote the orthogonal projection onto the symmetric \(n\)-particle sector of the ordered tensor product. The two-creation, one-annihilation block out of sector \(n\ge1\) is
\[
 T_n^+=n\sqrt{\frac{n+1}{2}}\,
    S_{n+1}(B\otimes I^{\otimes(n-1)}).
\]
Annihilating a specified tensor factor gives \(\sqrt n\), and creating two ordered factors gives \(\sqrt{n(n+1)}\). On one particle this is \(\sqrt2\) times the unsymmetrized two-output kernel and is already included in \(B\). This yields the displayed sector coefficient for both equal and unequal created modes.

On a symmetric input \(\psi_n\), the norm of \(h^{11/2}\) acting on one factor squared is \(1/n\) times the expectation of \(d\Gamma(h^{11})\). The one-body bound on \(B\) and that identity show
\[
 \|T_n^+\psi_n\|
 \le C_f \sqrt{\frac{n(n+1)}{2}}\,
             \|d\Gamma(h^{11})^{1/2}\psi_n\|.
\]
The two-annihilation, one-creation block is the adjoint of the raising block from sector \(n-1\). On the first two tensor factors use their free pair weight \((1+\omega_p+\omega_q)^{11/2}\). The adjoint kernel satisfies
\[
 \|B^*\phi\|^2\le
 C_f \sum_{p,q}(1+\omega_p+\omega_q)^{11}|\phi(p,q)|^2 .
\]
To see this, each \(B e_k\) is supported on \(p+q=k\). On that fiber \(h(k)\le1+\omega_p+\omega_q\) by the triangle inequality. Applying Cauchy–Schwarz to the column with the inverse pair weight and summing the disjoint fibers gives the estimate.

The exact lowering factor is \((n-1)\sqrt{n/2}\). The pair weight squared is bounded by \(2^{10}(h(p)^{11}+h(q)^{11})\). Symmetry shares this bound evenly over the tensor factors, so
\[
 \|T_n^-\psi_n\|\le C_f(n-1)\|d\Gamma(h^{11})^{1/2}\psi_n\|,\qquad n\ge2.
\]
The triple-creation block is
\(\sqrt{(n+1)(n+2)(n+3)/6}\,S_{n+3}(C\otimes I^{\otimes n})\).
Its adjoint gives the triple-annihilation block with the corresponding falling factorial. Both are bounded by \(C_f(n+1)^{3/2}\) on sector \(n\). Since \(d\Gamma(h^{11})\ge \mathcal N\), this number bound fits the same graph as the preceding estimates.

Each of the four changes of particle number sends distinct incoming sectors to orthogonal outgoing sectors. Summing each block and using the triangle inequality for their sum yields
\[
     \|T_f\psi\|\le C_f
       \big\|(\mathcal N+1)[1+d\Gamma(h^{11})]^{1/2}\psi\big\|.
\]
The same bound holds uniformly when all three interaction mode radii are cut off. The raising and lowering kernels are compressions on the one- and two-particle momentum slots, and the creation-only kernel is truncated in its three slots.

## Closure and sharp powers

The cutoff operators converge in norm on each vector of the finite occupation span. For the raising and triple-creation parts this follows from the square-summable affected columns. The lowering parts for a fixed finite-support input have finite outputs by momentum conservation and the finite set of annihilated modes. Since \(f\) is real, the limit is symmetric on this span and hence closable. Finite support is dense in
\[
 Y=D\!\left((\mathcal N+1)[1+d\Gamma(h^{11})]^{1/2}\right)
\]
in the norm defined by its positive weight. The uniform estimate therefore shows \(Y\subset D(\overline{T_f})\) and cutoff convergence on \(Y\). Here each cutoff operator on \(Y\) uses the unique continuous extension of its action on the finite span with respect to the weight norm.

On the one-particle sector the full closure has exact intersection \(D(h^{11/2})\). Sufficiency follows from \(Y\). For necessity, test the closed operator against arbitrary two-particle finite-occupation vectors. By symmetry the resulting coordinates on \(\mathcal H_2\) must be those of the same \(B\) column map, even if a graph-approximating sequence includes other particle sectors. The orthogonal column weights and their positive uniform asymptotic give the condition. This proves sharpness of the one-body exponent for any fixed number weight.

The number power is also sharp relative to this quadratic energy weight. For each nonzero \(f\), the positive one-to-two limit gives a fixed momentum triad with a nonzero entry. Choose occupation vectors with a positive fraction of the particles in its input mode and in each of its output modes. The outgoing occupation under that entry changes in exactly these slots. Its matrix element grows as \(n^{3/2}\) by the exact creation and annihilation factors. The same calculation with the two consecutive creation factors applies to equal daughters. Another monomial can reach that outgoing occupation only with the same three slots and the same net change, whose contributions already define the column entry. On this fixed finite set of modes, \([1+d\Gamma(h^{2r})]^{1/2}\) grows as \(n^{1/2}\) for each fixed \(r\). Thus in bounds of this product form the number exponent must be at least one.

For comparison the elementary estimate \(d\Gamma(h^{11})\le (\mathcal N+H_0)^{11}\) and \(\mathcal N\le\sqrt3H_0\) give the sufficient energy-only domain \(D((1+H_0)^{13/2})\). Its optimal exponent, the maximal many-particle domain, and nonlinear interacting propagation remain open.

## Replay

    python3 -B ch39-marked-radiation-fock-graph.py

The replay uses the Python standard library. Exact rational arithmetic checks all four operations on 210 occupation states, including the adjoints, weighted estimates, and finite-mode compression. The high-occupation fixture puts \(m\) particles in each of three modes \(3,1,2\) with a nonzero transfer \(3\to1+2\). Its squared amplitude divided by \(N^3\), \(N=3m\), tends to \(4/243\).
