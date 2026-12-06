# Two-loop clock defect with a finite spectator

Run `python3 ch39-spectator-clock-defect.py` from this directory. It uses the exact Gaussian-rational arithmetic and the return convention of the single-spinor experiments in the sibling directories. The eight-dimensional world-operator test fixes the representation \(\mathbb C^2\otimes\mathbb C^4\), with each spin holonomy acting as identity on the spectator. Below the spectator dimension is arbitrary and finite. The two spin holonomies with distinct fixed null lines are inputs. Local timelike constructions can supply small pairs in the spin factor under the curvature hypothesis of the earlier experiment. [Spinor minimum #1007](https://github.com/the-omega-institute/trureturing-experiments/pull/1007) · [Timelike spin holonomies #1008](https://github.com/the-omega-institute/trureturing-experiments/pull/1008)

Let \(S_1=I+A\) and \(S_2=I+B\) be the given nonidentity unipotents on \(\mathbb C^2\). For a positive Hermitian clock \(H\) on \(\mathbb C^2\otimes\mathbb C^d\), let \(H_j=(S_j^{-1}\otimes I_d)^\dagger H(S_j^{-1}\otimes I_d)\) and define
\[
 \delta_j(H)=\sup_{\xi\ne0}\frac{|\xi^\dagger(H_j-H)\xi|}{\xi^\dagger H\xi}.
\]
The target is \(\min_{H>0}\max_j\delta_j(H)\), ranging over all positive Hermitian matrices \(H\).

Choose the spin basis along the distinct fixed lines, so \(A=aE_{12}\) and \(B=bE_{21}\), with \(a,b\ne0\). For every nonzero spectator vector \(e\), the plane \(\mathbb C^2\otimes e\) is invariant under both actions and their inverses. Its restriction of \(H\) is a positive two-spinor form \(h_e\), and restriction of \(H_j\) equals the transported \(h_e\). Each Rayleigh quotient on the plane is a permissible quotient for the full space. The single-spinor result therefore bounds \(\max_j\delta_j(H)\) below by
\[
 \delta(q)=\frac{q+\sqrt{q^2+4q}}2,\qquad q=|\operatorname{tr}(AB)|.
\]
A product \(H=h_*\otimes G\), with \(h_*=\operatorname{diag}(|b|,|a|)\) and arbitrary positive Hermitian \(G\), attains the bound. The full relative form has the two eigenvalues of the spin relative form, each repeated \(d\) times.

To classify equality write \(H=\begin{pmatrix}U&C\\C^\dagger&V\end{pmatrix}\). If the full clock attains the bound, then every \(h_e\) does, by the same restriction inequality. The equality conditions from the two-spinor problem require \(e^\dagger C e=0\) and \(|a|e^\dagger Ue=|b|e^\dagger Ve\) for every \(e\). Complex polarization gives \(C=0\) and \(|a|U=|b|V\). In particular, tests on \(e_i+e_j\) and \(e_i+i e_j\), in addition to the basis rays, recover each off-diagonal entry of a complex matrix from its quadratic form. Thus the attaining forms are precisely \(h_*\otimes G\). Under simultaneous spin-frame transport these forms transform by the inverse congruence on the spin factor, so the classification is independent of the choice of adapted basis.

In the rational \(d=4\) fixture, the two-spinor minimum has \(q=9/4\) and relative eigenvalues \(4,1/4\). The replay checks their quadratic polynomial on the full eight-dimensional product clock and verifies attainment of defect \(3\). To test the equality condition, add the spin off-diagonal block \(C=(3i/5)(E_{12}-E_{21})\) on two spectator slots with unit weight. Every real spectator ray gives \(e^\dagger Ce=0\). The normalized compression in the direction \(e_1+i e_2\) instead has off-diagonal entry \(-3/5\), so both compressed parameters equal \(225/64>9/4\). A positive block factorization verifies that this perturbed clock is admissible and the compression yields a strict defect increase on the full space. The exact replay uses unnormalized rational vectors and divides the compressed matrix by their squared norm where needed.
