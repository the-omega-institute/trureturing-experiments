# Metric variations of the covariant frozen radiation inverse

Fix the parameters \(C,\mu>0\) of the covariant frozen scalar operator, a finite Cauchy slab, and a common compact causal corridor for the sources under consideration. Let \(g_\lambda\) be a smooth finite-parameter family of smooth prescribed globally hyperbolic metrics on the slab, with the same incoming Cauchy slice and a common Cauchy time coordinate. Work locally in the parameter set so that the lapse, spatial metric bounds, and the finite derivatives of the geometry in the corridor are uniform. Smooth sources vanish near the incoming slice and fit in a common corridor preserved by all retarded solution maps. Put \(P_g=-\Box_g\), \(G_{g,s}=(P_g+s)_{\rm ret}^{-1}\), and let \(R_g\) be the inverse of \(D_g=\tfrac12 P_g L_g-C\) where \(L_g\) is the causal logarithm. The covariant inverse construction gives the signed measure representation
\[
 R_g=\int_{[-m^2,\infty)}G_{g,s}\,d\omega(s),
 \qquad d\omega=a\,\delta_{-m^2}-\sigma(s){\bf1}_{s>0}ds.
\]
Here \(m^2\) is the positive pole, \(a>0\) is its residue in the squared-frequency variable, and \(\int\sigma<\infty\). The measure is independent of \(g\). The following estimates give smooth dependence of \(L_g,D_g,R_g\) in each finite output seminorm, with a finite increase in the required source regularity. [Covariant frozen inverse and mass estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/9be199d7ed36100271e1e6b6667304e31299a614/experiments/quantum-geometry/radiation-covariant-frozen-inverse/README.md)

## The parameter-uniform resolvent estimate

For a compact corridor and each nonnegative integer \(j\), the energy estimates for \(G_{g,s}\) give a finite integer \(n(j)\) and a local uniform bound
\[
 \|G_{g,s} f\|_{C^j}\le C_j(1+s_+)^{-1}\|f\|_{C^{n(j)}},
 \qquad -m^2\le s<\infty,\quad s_+=\max(s,0).
 \tag{1}
\]
The geometry-dependent constants in that argument use the lapse and slice bounds, finitely many curvature derivatives, the fixed time length, and the corridor size. These are uniformly bounded on the stipulated compact parameter neighborhoods. The mass \(s\) commutes with the covariant derivatives in the energies. At large positive \(s\) the expansion \(G_{g,s}f=(f-G_{g,s}P_gf)/s\) gives the displayed inverse power in every fixed seminorm. For a chain of \(r\) resolvents with second-order differential operators between them, apply (1) successively, increasing the intermediate seminorms. The chain gains \((1+s_+)^{-r}\), times a product of finite coefficient seminorms. Differential operators preserve the retarded support needed at each application.

Write \(G=G_{g,s}\), \(G'=G_{g',s}\), and \(V=P_{g'}-P_g\), with both metrics in a common corridor. Zero incoming data and uniqueness give
\[
 G'-G=-G' V G,\qquad G'-G+G V G=G' V G V G. \tag{2}
\]
For \(V=\sum_{|\alpha|\le2}v_\alpha\partial^\alpha\) let \(|V|_n\) be the maximum of the coefficient \(C^n\) norms on the corridor, measured in a fixed finite collection of coordinate charts. For each \(j\) some finite \(n\) gives
\[
 \|(G'-G)f\|_{C^j}\le C_j (1+s_+)^{-2}|V|_n\|f\|_{C^n},\quad
 \|(G'-G+G V G)f\|_{C^j}\le C'_j(1+s_+)^{-3}|V|_n^2\|f\|_{C^n}.
 \tag{3}
\]
Both estimates use the same signed mass half-line, including the isolated point at \(-m^2\). The estimates allow the finite increase in input regularity needed by the second-order factors.

## Differentiate the retarded mass integrals

For commuting parameter directions \(h_1,h_2\), use \(V_i=\partial_i P_g\) and \(V_{12}=\partial_1\partial_2 P_g\) as differential operators. For a covariant metric variation \(h\), indices raised by \(g\), the first derivative on scalars is
\[
 V_h=h^{ab}\nabla_a\nabla_b+
  \left(\nabla_a h^{ab}-\tfrac12\nabla^b\operatorname{tr}_g h\right)\nabla_b.
\]
This follows by varying the inverse metric and the Levi–Civita connection in \(-g^{ab}\nabla_a\nabla_b\).

The first and mixed second derivatives of the resolvent are
\[
 \partial_i G=-G V_i G,\qquad
 \partial_1\partial_2 G
 =G V_1G V_2G+G V_2G V_1G-G V_{12}G . \tag{4}
\]
Equation (2) proves the first derivative with the quadratic remainder of (3). The product rule and (1) prove the second. At higher orders each term is a finite chain of positive-order derivatives of \(P_g\) separated by resolvents, with one more resolvent than inserted derivative factors. Every positive-order derivative therefore has at least two resolvents. A term with \(r\) insertions has bound \(O((1+s_+)^{-r-1})\) in its chosen output seminorm. A higher derivative of the metric can occur in a single insertion, so the bound valid for all terms at each positive order is \(O((1+s_+)^{-2})\).

The logarithm is \(L_g f=\int_0^\infty[(\mu^2+s)^{-1}f-G_{g,s}f]\,ds\). Differentiating it and the signed inverse gives
\[
 \partial_i L_g=\int_0^\infty G_{g,s}V_iG_{g,s}\,ds,\qquad
 \partial_i R_g=-\int_{[-m^2,\infty)}G_{g,s}V_iG_{g,s}\,d\omega(s).
\]
Their mixed second derivatives are the integrals of (4), with measure \(-ds\) on the nonnegative axis for \(L_g\) and \(d\omega\) for \(R_g\). Positive-order derivatives are dominated by the integrable large-mass power established above, and the zero-order logarithmic integrand has the same decay by its defining subtraction. Finite parameter derivatives commute with these integrals in each output seminorm. Equations (2) and (3) also show that the operator difference with its term linear in the finite coefficient difference \(V\) removed is bounded by \(C|V|_n^2\|f\|_{C^n}\), both for \(L_g\) and \(R_g\). This statement compares metrics with a common corridor and measures the variation in coefficient seminorms. On a smooth parameter family, ordinary Taylor estimates for \(P_g\) give the corresponding quadratic parameter remainder.

Finally, differentiating \(D_gR_g=R_gD_g=I\) gives
\[
 \partial_i D_g=\tfrac12(V_i L_g+P_g\partial_i L_g),\qquad
 \partial_i R_g=-R_g(\partial_i D_g)R_g .
\]
The products are justified using sufficiently high intermediate seminorms on the same retarded space. All variation formulas are causal because every resolvent and differential factor respects the common past support. These conclusions apply to the scalar operator defined by the covariant mass integral. A nonlinear metric evolution would require bounds in spaces that control the derivative costs and determine the metric from its own equations.

## Replay

Run `python3 -B ch39-radiation-metric-resolvent-variation.py`. The Python companion uses exact rational lower-triangular matrices with noncommuting coefficient variations. It checks the finite-difference identity, the quadratic remainder, and the two orders in the mixed second derivative. Supply the pinned covariant frozen inverse README when the adjacent version has changed.
