# Spatial constraint brackets after eliminating marked mean recoil

On the classical identity-winding marked torus, fixing the mean label displacement and solving the mean spatial constraint leaves a canonical centered phase space. The remaining spatial generators close with a material-dependent correction to the smearing-field bracket. An explicit periodic fixture gives a nonzero difference from using the original vector-field bracket unchanged. [Research issue #1998](https://github.com/the-omega-institute/trureturing-experiments/issues/1998) · [Exact classical mean row](https://github.com/the-omega-institute/trureturing-experiments/pull/1869) · [Compact constant-row quantization](https://github.com/the-omega-institute/trureturing-experiments/tree/2309a212a89e495ca77bc7dbe30b2e52c6522d9e/experiments/quantum-geometry/marked-quantum-recoil)

## Momentum map and canonical reduction

Write the marked labels as \(Z=x+X+\widetilde\pi\), with \(X\) the mean displacement modulo the target lattice. Split the canonical density into its mean-free and constant parts, \(\Pi=\widetilde\Pi+Q/V\), with coordinate volume \(V\). Then \((X,Q)\) is a canonical pair independent of the mean-free pairs in this chart. Let \(C[b]\) generate spatial pullback along a fixed smooth periodic vector field \(b\). Choose the convention \(\{Z,C[b]\}=D Z\,b\). The cotangent-lift formula is the canonical momentum pairing with the Lie derivatives of all configurations, including \(\Pi\cdot D Z\,b\). For fixed smearings it gives \(\{C[b],C[c]\}=C[[b,c]]\), with \([b,c]=b\cdot\nabla c-c\cdot\nabla b\). This follows by differentiating the momentum pairing twice and using the commutator of Lie derivatives.

Define the constant vector \(A_Z(b)=\langle D Z\,b\rangle\), with coordinate Haar mean. Identity winding gives \(\langle D Z\rangle=I\). The constant constraints are therefore \(C_i=C[e_i]=Q_i+(J_c)_i\), and \(\{X^i,C_j\}=\delta^i_j\). Their mutual brackets vanish. Imposing \(X=0\) and \(C_i=0\) is a second-class reduction in a neighborhood of this reference section. Substituting \(Q=-J_c\) in the canonical one-form drops \(Q\cdot\delta X\), leaving the centered canonical form. The reduced remaining spatial generator is

\[
 C_{\rm red}[b]=C_0[b]-J_c\cdot A_Z(b),
\]

where \(C_0[b]\) is the parent expression with only mean-free label momentum. Constant smearings give zero after the reduction.

## Exact bracket and field-dependent compensation

The inverse of the constraint-bracket matrix for the ordered variables \((X,C)\) is \(\bigl(\begin{smallmatrix}0&-I\\ I&0\end{smallmatrix}\bigr)\). With \(\{X,C[b]\}=A_Z(b)\), the Dirac formula gives

\[
 \{C_{\rm red}[b],C_{\rm red}[c]\}
 = C_{\rm red}\bigl[[b,c]-A_Z(b)\cdot\nabla c+A_Z(c)\cdot\nabla b\bigr].
\]

The parameter on the right is evaluated at the current labeled configuration. In fact the expression inside the brackets is \([v,w]\) with \(v=b-A_Z(b)\) and \(w=c-A_Z(c)\), using their ordinary spatial derivatives. These are the compensated spatial fields tangent to the chosen mean-label slice. [Dirac bracket](https://doi.org/10.4153/CJM-1950-012-1)

The compensators also change as the configuration changes. Let \(\delta_w Z=D Z\,w\) and \(\delta_v Z=D Z\,v\). Differentiating the mean gives \(\delta_w A_Z(b)=\langle v\cdot\nabla(D Z\,w)\rangle\). The omitted constant part of \(b\) integrates a periodic derivative to zero. Interchanging \(v,w\) and using symmetry of the second derivatives of \(Z\) yields

\[
 \delta_w v-\delta_v w=-A_Z([v,w]).
\]

The bracket of the compensated generators thus uses the further projected parameter \([v,w]-A_Z([v,w])\) when represented by a field tangent to the slice. It gives the same constraint functional because the constant smearings vanish there. Write \(B_Z(b,c)=[v,w]\). For fixed \(b,c,d\), the adjusted Jacobi identity for the smearing fields is

\[
 \sum_{\rm cyc}\bigl(B_Z(B_Z(b,c),d)+\delta_d B_Z(b,c)\bigr)=0.
\]

The frozen cyclic sum is \(-\sum_{\rm cyc} A_Z(B_Z(b,c))\cdot\nabla(d-A_Z(d))\) by the ordinary Jacobi identity. In the derivative sum, use \(\delta_b A_Z(c)-\delta_c A_Z(b)=-A_Z(B_Z(b,c))\). It supplies precisely the opposite term. This shows how the field dependence enters an iterated bracket.

## A nonzero correction on the partially reduced space

Use the first angular coordinate \(x=x^1\) and the first vector direction. Set \(\widetilde\pi^1=\epsilon\sin x\) with \(0<|\epsilon|<1\), so the label map is a diffeomorphism in the identity-winding chart. Choose \(b=\cos x\) and \(c=\sin 2x\). Then \(A_Z(b)=\epsilon/2\), \(A_Z(c)=0\), and the correction to the ordinary bracket is \(-\epsilon\cos2x\).

For the same data take mean-free label momentum \(\widetilde\Pi_1=u\cos2x\), with other canonical fields spatially homogeneous. Its centered translation charge is zero, so \(Q=0\) already solves the mean row. On this partially reduced phase space the ordinary bracket would give \(\epsilon u V/2\), whereas the Dirac bracket is zero. The difference follows by integrating \(\widetilde\Pi_1(1+\epsilon\cos x)\) against the ordinary and corrected smearing fields. Taking \(u\) small keeps the datum in the local comoving chart. These evaluations test the bracket before imposing the remaining spatial constraints. With \(d=\sin x\), the frozen cyclic sum in the same fixture is \((2-\epsilon^2/2)\cos2x-(3\epsilon/4)\cos x\), which is nonzero even after discarding constants. The coefficient-variation terms cancel it. The nonlinear quantum representation of these constraints remains open.

## Replay

```sh
python3 -B ch39-marked-dirac-momentum.py
```

The rational Fourier replay checks the ordinary bracket, the mean material compensator, and the exact difference of the two constraint functional values on the partially reduced slice. It also checks the nonzero frozen Jacobiator and its exact cancellation.
