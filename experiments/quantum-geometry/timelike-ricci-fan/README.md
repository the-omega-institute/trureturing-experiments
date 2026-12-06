# Ricci curvature from seventeen timelike intervals

Run `python3 ch39-timelike-ricci-fan.py` from this directory. Seventeen rational timelike direction pairs determine the ten Ricci components of an arbitrary four-dimensional algebraic curvature tensor. The measurement kernel consists of three Weyl components. The exact replay checks the kernel dimension, the contraction against two Weyl fixtures, and the resulting error amplification. [Experiment #1186](https://github.com/the-omega-institute/trureturing-experiments/issues/1186) · [Full-tensor interval reconstruction #1176](https://github.com/the-omega-institute/trureturing-experiments/pull/1176)

## Curvature components seen by one interval

Supply the marked tangent frame, \(\eta=\operatorname{diag}(-1,1,1,1)\), and the normal-coordinate endpoint events as in #1176. For each pair \(v,w\), the curvature measurement is \(R(v,w,v,w)\), obtained from the quartic coefficient in squared geodesic proper time. Use the same convention \(R_{abcd}=g(R(e_c,e_d)e_b,e_a)\), with \(\operatorname{Ric}_{bd}=\eta^{ac}R_{abcd}\).

Use oriented bivectors \(01,02,03,23,31,12\), in that order. Write the symmetric curvature matrix in blocks as
\[
\mathcal R=\begin{pmatrix}U&B\\B^{\mathsf T}&V\end{pmatrix},
\qquad U=U^{\mathsf T},\quad V=V^{\mathsf T},\quad \operatorname{tr}B=0.
\]
The last equation is the first Bianchi identity. For \(v\wedge w=(x,y)\) in this basis, a probe gives
\[
q(x,y)=x^{\mathsf T}Ux+2x^{\mathsf T}By+y^{\mathsf T}Vy .
\]
The simple bivector condition is \(x\cdot y=0\). The bivector represents a timelike plane if \(|x|^2>|y|^2\).

In spatial indices \(1,2,3\), set \(A_{ij}=B_{ij}-B_{ji}\). Contraction gives
\[
\operatorname{Ric}_{00}=\operatorname{tr}U,\qquad
(\operatorname{Ric}_{01},\operatorname{Ric}_{02},\operatorname{Ric}_{03})
=(A_{23},A_{31},A_{12}),\qquad
\operatorname{Ric}_{ij}=-U_{ij}+\delta_{ij}\operatorname{tr}V-V_{ij}.
\]
Indeed the spatial bivector \(e_i\wedge e_j\) has magnetic coordinates \((\epsilon_{mij})_m\), where \(\epsilon_{123}=1\). Hence \(\sum_kR_{ki,kj}=(\operatorname{tr}V)\delta_{ij}-V_{ij}\). For the mixed term, \(\sum_kR_{k0,ki}=-\sum_{k,m}B_{km}\epsilon_{mki}\), giving the three listed differences. These component formulas also identify the Weyl subspace. Its elements have \(U\) tracefree, \(V=-U\), and \(B\) symmetric tracefree.

## Seventeen fixed pairs

Here \(e_i\) denotes a standard basis vector of \(\mathbb R^3\). Take the following bivectors.

- Six with \(y=0\), using \(x=e_i\) for \(i=1,2,3\) and \(x=e_i+e_j\) for \(i<j\).
- For each \(i<j\), take \(x=2(e_i+e_j)\), \(y=\pm(e_i-e_j)\), and \(x=2(e_i-e_j)\), \(y=\pm(e_i+e_j)\). Omit the negative \(y\) of the second orientation for \((i,j)=(2,3)\), leaving eleven mixed probes.

For each specified \((x,y)\), put \(u=(x\times y)/|x|^2\), \(v=(1,u)\), \(d=(4,4u+x)\), and \(w=v+d\). Then \(u\cdot x=0\) and \(u\times x=y\), so \(v\wedge w=(x,y)\). The time components of \(v,d,w\) are positive. Here \(|u|^2=0\) on the first six probes and \(1/4\) on the others. Thus \(\eta(v,v)=-1+|u|^2<0\) and \(\eta(d,d)=-16(1-|u|^2)+|x|^2<0\). Their sum \(w\) is future timelike. All the vectors are rational and give strictly timelike intervals for sufficiently small positive scale.

The six electric probes recover \(U\) by polarization. Subtract its contribution from the eleven mixed probes. In each complete \(\pm y\) pair, the average is \(y^{\mathsf T}Vy\) and the half-difference is \(2x^{\mathsf T}By\). If \(x=2(e_i+s e_j)\) and \(y=e_i-s e_j\) with \(s=\pm1\), then
\[
2x^{\mathsf T}By=4\bigl(B_{ii}-B_{jj}-s A_{ij}\bigr).
\]
The two complete orientations for each of the pairs \(12,13\) give \(B_{11}-B_{22}\), \(B_{11}-B_{33}\), \(A_{12}\), and \(A_{13}\). The complete first orientation for \(23\) then gives \(A_{23}\). These values give the mixed contribution to the one remaining single probe, so the readings give all six values of \(V\) on the bisectors \(e_i\pm e_j\). Their differences isolate the three off-diagonal entries and their sums give the three pairwise sums of diagonal entries. This recovers \(V\).

Every measured symmetric off-diagonal coefficient of \(B\) vanishes, since \(x_i y_j+x_j y_i=0\) on the mixed probes and \(y=0\) on the electric probes. The reconstruction gives \(U,V,\operatorname{diag}B\), and \(A\). Thus the kernel is exactly the three-dimensional space supported on the symmetric off-diagonal of \(B\), a subspace of Weyl. The Ricci formula factors through these 17 readings.

## Finite scale and conditioning

The replay uses the upper triangles of \(U,V\) in lexicographic order, \(B_{11},B_{22}\), and \(A_{12},A_{13},A_{23}\). In these 17 coordinates the measurement matrix has determinant \(-3\cdot2^{27}\), infinity norm \(36\), and inverse infinity norm \(15/2\). The composite map from interval coefficients to the ten numerical Ricci components has infinity norm \(12\), using maximum absolute component norm. The rational fixture checks this norm by elimination and checks the computed Ricci components against direct four-index contraction with two choices of the three invisible Weyl entries.

For measurements of squared proper time with absolute error at most \(\varepsilon\), apply the two-scale estimator of #1176 to each of the 17 pairs. If the smooth metric supplies the bound \(C h^2\) on the per-pair normalized Taylor remainder of that estimator, the Ricci component error is at most \(12(C h^2+99\varepsilon/h^4)\). This uses 34 interval readings at scales \(h\) and \(h/2\). The 17 refers to the independent directional observations in the leading-coefficient reconstruction. The minimum number of strictly timelike pairs among unrestricted fixed designs is open here.

## Lower bound for any fixed timelike design

Let \(L\) be the map from algebraic curvature to the list of measured coefficients and let \(W=\ker\operatorname{Ric}\). Recovery requires \(\ker L\subseteq W\), so \(L\) induces an isomorphism from the ten-dimensional curvature quotient by \(W\) onto \(\operatorname{im} L/L(W)\). If \(r=\dim L(W)\), then a recovering design has at least \(\operatorname{rank}L=10+r\) probes. We show \(r\ge4\).

For each timelike bivector \((x,y)\), let \(s=|x|^2-|y|^2>0\) and \(z=(x+iy)/\sqrt{s}\). Then \(z^{\mathsf T}z=1\). Rescaling each observation by \(1/s\) preserves ranks. For a Weyl tensor write its blocks as \(U,-U,B\) with \(U,B\) symmetric tracefree. The rescaled row evaluates
\[
q(x,y)/s
=\operatorname{tr}\bigl(U\operatorname{Re}S\bigr)
 +\operatorname{tr}\bigl(B\operatorname{Im}S\bigr),\qquad
S=zz^{\mathsf T}-I/3 .
\]
Both real matrices in this pairing are symmetric tracefree. The trace pairing on that real space is nondegenerate, so \(r\) is exactly the dimension of the real span of the complex matrices \(S\).

Consider also the nine-dimensional family with \(U=V\) symmetric and \(B\) skew. Its Ricci contraction is injective by the component formulas above. With \(H=zz^\dagger\), the rescaled rows on this family are \(\operatorname{tr}(U\operatorname{Re}H)+\operatorname{tr}(B\operatorname{Im}H)\). The real symmetric and real skew parts of \(H\) match those of the test matrices, and each trace pairing is nondegenerate. A design recovering Ricci must therefore have the real span of its \(H\) matrices of dimension nine.

Suppose \(r\le3\). The complex span of the rank-one symmetric matrices \(P=zz^{\mathsf T}=S+I/3\) then has dimension at most four. The vectors \(z\) must span \(\mathbb C^3\), because otherwise their Hermitian products span at most four real dimensions. Send three independent \(z\)'s to the coordinate vectors by an invertible complex matrix \(M\). The congruence \(P\mapsto MPM^{\mathsf T}\) preserves the complex span dimension, and \(H\mapsto MHM^\dagger\) preserves the real Hermitian span dimension. The transformed \(P\) span contains all diagonal matrices, leaving at most one complex direction for the off-diagonal triples.

A rank-one matrix \(zz^{\mathsf T}\) has off-diagonal entries \(z_1z_2,z_1z_3,z_2z_3\). Their support can be empty, a single edge, or all three edges. With no off-diagonals the vectors lie on the three coordinate axes. With a single off-diagonal direction supported on one edge, every vector lies in its coordinate plane or on the remaining coordinate axis. The real Hermitian span then has dimension at most \(2^2+1=5\). If that direction is supported on all three edges, their ratios determine at most one additional projective vector, alongside the three axes. Each projective vector contributes one real Hermitian direction since \((cz)(cz)^\dagger=|c|^2zz^\dagger\). The span then has dimension at most four. A direction supported on exactly two edges cannot contain a nonzero off-diagonal triple of rank one. All cases contradict the required nine-dimensional Hermitian span. This proves the lower bound of fourteen probes. Together with the explicit seventeen-probe design, the minimum lies between fourteen and seventeen.
