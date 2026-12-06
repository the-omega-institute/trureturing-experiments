# A shared positive clock for two null holonomies

Run `python3 ch39-shared-null-holonomy-clock.py` from this directory. The replay uses the exact Gaussian rational coordinates of the single-loop experiment in the sibling null-holonomy-clock directory. The inputs are two nonidentity unipotents \(S_1=I+A\) and \(S_2=I+B\) in \(SL(2,\mathbb C)\) at the same base point. Each has a unique fixed spinor line, corresponding to a null direction. [Single-loop experiment #1001](https://github.com/the-omega-institute/trureturing-experiments/pull/1001) · [Scope #1004](https://github.com/the-omega-institute/trureturing-experiments/issues/1004)

For a positive Hermitian clock \(h\), let \(h_j=(S_j^{-1})^\dagger h S_j^{-1}\). The return defect of \(S_j\) is the worst absolute relative change in squared norm, \(\sup_{v\ne0}|v^\dagger(h_j-h)v|/(v^\dagger h v)\). Put \(q_j=\operatorname{tr}(h^{-1}h_j)-2\). The relative form has determinant one, so this defect is the increasing function
\[
\delta(q_j)=\frac{q_j+\sqrt{q_j^2+4q_j}}{2}.
\]
An overall positive rescaling of \(h\) leaves each defect unchanged.

When the fixed lines are distinct, choose a basis with its first vector on the fixed line of \(S_1\) and its second vector on that of \(S_2\). In this basis \(A=aE_{12}\) and \(B=bE_{21}\) with \(a,b\ne0\). Write \(h=\begin{pmatrix}u&w\\\overline w&v\end{pmatrix}\), \(D=uv-|w|^2>0\). Direct multiplication gives
\[
q_1=\frac{|a|^2u^2}{D},\qquad q_2=\frac{|b|^2v^2}{D},\qquad
\max(q_1,q_2)\ \ge\ \sqrt{q_1q_2}
=|ab|\frac{uv}{D}\ \ge\ |ab|.
\]
Both inequalities are equalities exactly when \(w=0\) and \(|a|u=|b|v\). The attaining positive form is therefore unique up to scale and is proportional to \(\operatorname{diag}(|b|,|a|)\) in the adapted basis. The sharp minimum of the larger return defect is \(\delta(|\operatorname{tr}(AB)|)\). The trace is invariant under simultaneous conjugation. The individual \(q_j\) are also invariant when the same change of coordinates \(C\) sends \(S_j\) to \(CS_jC^{-1}\) and \(h\) to \(C^{-\dagger}hC^{-1}\).

If the fixed lines coincide, both nilpotents are upper triangular in a common adapted basis. The choice \(h=\operatorname{diag}(r^{-2},r^2)\) sends both \(q_j\) to zero as \(r\to\infty\). Every positive form still gives \(q_j>0\) for each nonidentity input, so the infimum zero is unattained.

The complex rational fixture uses \(a=(9+12i)/5\), \(b=(9+12i)/20\) and \(h=\operatorname{diag}(1/2,2)\). Both \(q_j\) equal \(9/4\), with relative eigenvalues \(4\) and \(1/4\). The replay checks the determinant of the relative pencil at eigenvalue one, the equality, strictness for other clock forms, and invariance under a complex coordinate shear. The calculation takes two based loop matrices as inputs. Schwarzschild has full restricted Lorentz holonomy, so on a simply connected spin patch the connected spin holonomy permits such pairs for some based loops. Constructing prescribed measurement paths that yield the pair, or deriving their connection from the world operator, remains open here. [Hall and Lonie, §3](https://arxiv.org/abs/gr-qc/0310076)
