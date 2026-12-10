# The four-standing quartic jet admits a unitary sextic completion

The finite four-standing radiation Hamiltonian has a coisometric incoming weak endpoint and fails to have a forward strong endpoint on its infinite-dimensional escaping subspace. A fixed positive radial sextic Wick term preserves the classical amplitude jet through degree four, including the exact cubic and quartic from the trace equation. It gives a common self-adjoint domain and unitary propagation across the same reading. As the sextic strength vanishes, the regularized propagator recovers the original strict-time dynamics and the original weak endpoint. Its lost norm is exactly the part that fails to converge strongly in this limit.

## A fixed sextic term and its operator domain

Let \(H(t)\) denote the actual degree-four four-oscillator Wick model on a compact positive-time interval with the first threshold \(c\) in its interior. Use the original physical quadratures \((q_j,\xi_j)\), the associated annihilators \(a_j\), and the occupation weight \(W=1+N\) with \(N=\sum_{j=1}^4N_j\). At each time add the positive homogeneous classical term
\[
          \epsilon\left(\sum_{j=1}^4 |\alpha_j|^2\right)^3,
       \qquad \alpha_j=(q_j+i\xi_j)/\sqrt2,\qquad \epsilon>0 .
\]
Use the same Wick convention as in \(H\), so all added monomials have normal order six. For a Hermite state with occupations \(n=(n_1,\ldots,n_4)\), the multinomial formula gives
\[
 R=\operatorname{Wick}\left(\sum_j|\alpha_j|^2\right)^3
      =N(N-1)(N-2).
\]
Indeed each term with \(|k|=3\) contributes \(3!/\prod_j k_j!\) times \(\prod_j n_j^{\underline{k_j}}\), and the sum counts ordered triples of distinct occupation slots. The oscillator identification and \(R\) are independent of time. This completion preserves the half-period spatial translation since the translation preserves \(N\).

On \(D(W^3)\), \(R\) is self-adjoint and \(R+\mathrm{const}\) has graph norm equivalent to that of \(W^3\). The finite Hermite bands of \(H(t)\) give \(\|H(t)u\|\le C\|W^2u\|\) uniformly on the compact interval. The same bound holds for the derivative of its coefficients. For each fixed \(\epsilon>0\), the elementary inequality \(W^2\le \eta W^3+C_\eta\) on the occupation spectrum therefore makes \(H(t)\) infinitesimally \(\epsilon R\)-bounded. The Kato–Rellich theorem gives the self-adjoint sum \(H_\epsilon(t)=\epsilon R+H(t)\) with domain \(D(W^3)\), and the graph norms are uniformly equivalent on the time interval for this fixed \(\epsilon\). The finite Hermite span remains a graph core. The maps \(t\mapsto H_\epsilon(t)\) are continuously differentiable from this fixed graph to the Hilbert space. The stable common-domain evolution theorem gives a unitary two-parameter family \(U_\epsilon(t,s)\), jointly strongly continuous, including across \(c\). [Kato's common-domain evolution theorem](https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-25/issue-4/Linear-evolution-equations-of-hyperbolic-type-II/10.2969/jmsj/02540648.full)

The equality of jets concerns the classical amplitude variables and the fixed Wick prescription. A conversion of the sextic term to Weyl order produces the corresponding lower Weyl contractions.

## Vanishing strength for strict times and at the threshold

Fix a strictly precritical source \(s<c\). The original quartic evolution \(U(t,s)\) on strictly precritical intervals is unitary on the Hilbert space and graph-continuous on \(D(W^2)\). For each \(f\) in that graph, \(g(t)=U(t,s)f\) is a strong solution. Let \(P_M\) project to total occupation at most \(M\). The path \(P_Mg(t)\) is an admissible finite-core comparison family for the full \(U_\epsilon\). Its residual is
\[
 (i\partial_t-H_\epsilon(t))P_Mg(t)
    = [P_M,H(t)]g(t)-\epsilon R P_Mg(t).
\]
For a fixed strict compact time interval containing \(s\), the first term tends to zero in Hilbert norm uniformly there as \(M\to\infty\). The two terms in the commutator are bounded using the graph tail of \(g(t)\) and the Hilbert tail of \(H(t)g(t)\), both uniformly small by continuity and compactness of their path images. At fixed \(M\) the second term tends to zero uniformly as \(\epsilon\to0\). Use variation of constants and unitarity, first take \(\epsilon\downarrow0\) for each \(M\) and then take \(M\to\infty\). Density extends the strong limit \(U_\epsilon(t,s)\to U(t,s)\) to every Hilbert input, uniformly on that strict compact interval for each input. The same argument works when the initial reading is any strict endpoint and the evolution is run backwards. [Four-standing strict evolution and weak endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md)

Let \(T_s=\operatorname{s\!-\!lim}_{t\uparrow c}U(s,t)\), the original isometric adjoint endpoint. For every fixed finite Hermite vector \(g\),
\[
 \|(U_\epsilon(s,c)-U_\epsilon(s,t))g\|
      \le (c-t)\sup_{r\in[t,c]}\|(\epsilon R+H(r))g\|.
\]
The constant after \(c-t\) stays bounded for \(0<\epsilon\le1\), since the source derivative acts on the fixed finite vector. Compare at strict \(t<c\), send \(\epsilon\downarrow0\), then \(t\uparrow c\). Unitarity extends \(U_\epsilon(s,c)\to T_s\) strongly to every fixed input. Taking adjoints gives \(U_\epsilon(c,s)\rightharpoonup T_s^*\) in the weak operator topology. Using the exact norms of the approximating unitary trajectories,
\[
   \lim_{\epsilon\downarrow0}
       \|U_\epsilon(c,s)f-T_s^*f\|^2
      =\|f\|^2-\|T_s^*f\|^2
      =\|P_{\ker T_s^*}f\|^2 .
\]
In particular each fixed completion has a unitary endpoint, yet the vanishing-strength endpoint fails to converge strongly on every vector with a nonzero escaping component. The two incoming channel ranges supply an infinite-dimensional space of such inputs.

Thus the same classical ADM coefficients through degree four admit polynomial quantizations with different endpoint laws when degree six can vary. The added radial term is a model comparison. Selecting the high-amplitude dynamics from the exact Einstein–radiation constraint requires additional information about that constraint and its quantum representation.

## Replay

The standard-library script verifies the normal-order diagonal on four oscillator indices, its comparison with the cubic power of the occupation weight, and a family of finite permutations. The permutations reproduce the adjoints on each fixed coordinate in the limit, with even-coordinate range for the limiting isometry. Its fixed-coordinate norm-defect calculation illustrates the limit proved above.
