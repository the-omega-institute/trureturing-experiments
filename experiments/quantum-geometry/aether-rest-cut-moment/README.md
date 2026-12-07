# The invariant energy-weighted rest cut

The radius-resolved heavy–light calculation extends to any finite real scalar multiplet. At a common nonzero momentum radius, the energy-squared-weighted rest spectral measure detects precisely the mass–gradient commutator. For noncommuting matrices, the joint metric/vector momentum-source block has three independent null directions and rank three. [Rest Ward cut and Fourier convention](https://github.com/the-omega-institute/trureturing-experiments/pull/1630) · [Research issue #1633](https://github.com/the-omega-institute/trureturing-experiments/issues/1633)

## Radius-resolved measure

Let the spatial kinetic matrix \(C\) and mass-squared matrix \(M^2\) be real symmetric positive definite. At common radius \(r>0\) set
\[
 A_r=M^2+r^2 C,\qquad B_r=\sqrt{A_r},\qquad K=[M^2,C].
\]
Write \(C_{ab}\) in an orthonormal basis of energy eigenvectors, with \(B_r v_a=E_a v_a\). For a pair with momenta \(p,-p\), the two amputated momentum-source vertices agree and equal \((E_a-E_b)p_i C_{ab}\). Repeated energies give zero contributions even for nondiagonal \(C\) within the repeated-energy space. Let \(x,y\in\mathbb R^3\) be the metric and vector test coefficients in the combinations \(x_i T^{0i}+y_i J_i\).

With positive-frequency Fourier convention as in the two-species cut, the radial density of the positive-energy measure is
\[
 d\nu_r(\Omega;x,y)=\frac{r^4|x+y|^2}{24\pi}
 \sum_{a,b}\frac{(E_a-E_b)^2 |C_{ab}|^2}{E_a E_b}\,
       \delta_{E_a+E_b}(d\Omega).
\]
Integrating \(d\nu_r\,dr\) gives the full rest spectral measure. The sum is ordered, hence the \(1/2\) in the two-particle completeness formula. The other factors are \(r^2\) from \(d^3p\), \(r^2\) from the squared vertex, \(1/(16\pi^2E_aE_b)\) from phase space and \(4\pi/3\) from angular averaging. Each Dirac mass above is therefore before the radial integration, so there is no radial Jacobian in this formula.

## Recover the commutator and joint kernel

Put \(L=[B_r,C]\). The positive Sylvester map takes \(L\) to
\[
 B_r L+L B_r=[A_r,C]=K .
\]
In an energy basis its entrywise multiplier is \(E_a+E_b>0\), including equal-energy pairs. Thus the second energy moment at fixed radius is
\[
 \int\Omega^2\,d\nu_r(\Omega;x,y)=
 \frac{r^4}{24\pi}\|B_r^{-1/2}K B_r^{-1/2}\|_F^2 |x+y|^2 .
\]
The weighted norm is invariant under orthogonal basis changes. Invertibility of \(B_r^{-1/2}\) means it vanishes exactly when \(K=0\). For \(K\ne0\) the moment is a positive multiple of \(|x+y|^2\). Its null space is exactly \(\{(x,-x)\}\) and its rank is three. The argument uses the sum over all pair energies at fixed radius. In a multiplet the individual pairs can have different thresholds and different radial roots at the same total energy.

The scalar coefficient of \(|x+y|^2\), normalized by its \(r^4\) factor, decreases strictly as \(r\) grows when \(K\ne0\). Indeed \(A_{r_2}\succ A_{r_1}\) for \(r_2>r_1\ge0\), so \(B_{r_2}\succ B_{r_1}\). One proof uses \(\sqrt{X}=\pi^{-1}\int_0^\infty t^{-1/2} X(X+tI)^{-1}\,dt\) for a positive matrix \(X\), established by diagonalization and the scalar integral. Inverse reverses strict positive-definite order, so the difference of the integrands is positive definite for all \(t>0\). Now \(P=B_{r_2}^{-1/2}B_{r_1}^{1/2}\) has operator norm strictly below one since \(PP^\mathsf{T}\prec I\). The later weighted commutator is \(P\) times the earlier weighted commutator times \(P^\mathsf{T}\). The inequality \(\|P ZP^\mathsf{T}\|_F\le\|P\|_{\rm op}^2\|Z\|_F\) gives the strict comparison.

For two species a real skew matrix has just one independent entry of magnitude \(\mathscr J\), so the normalized squared norm is
\[
 \|B_r^{-1/2}K B_r^{-1/2}\|_F^2
 =\frac{2\mathscr J^2}{E_1E_2}
 =\frac{2\mathscr J^2}{\sqrt{\det(M^2+r^2 C)}} .
\]
Both equalities also hold at repeated energies. In the noncommuting direct-vertex fixture at \(r^2=13/16\), \(\mathscr J=3/4,\ E_1=2,\ E_2=1\). The weighted norm is \(9/16\), and the coefficient of \(|x+y|^2\) in the radial moment is \(507/(32768\pi)\). For \(K\ne0\), \(B_r/r\to C^{1/2}\). Continuity of the positive matrix powers gives
\[
 r^2\|B_r^{-1/2}K B_r^{-1/2}\|_F^2\ \longrightarrow\
 \|C^{-1/4}K C^{-1/4}\|_F^2>0 .
\]
Hence for \(x+y\ne0\) the second moment integrated up to radius \(R\) grows as \(R^3|x+y|^2\|C^{-1/4}K C^{-1/4}\|_F^2/(72\pi)\).

The exact replay checks a rational rotation within a degenerate eigenspace in three species, both signs of source pairing, and the strict two-species comparison using the square of the normalized moment. It also tests a commuting control on the same spectrum.

~~~sh
python3 ch39-aether-rest-cut-moment.py
~~~
