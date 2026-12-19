# A closed 14.31 bridge for the complex five-mode Gram

Assume a Hermitian positive semidefinite Gram on \(\mathbb C^5\otimes\mathbb C^5\) has unit complex product cap and top-five eigenvalue sum \(\tau\ge1431/100\). Truncate to five spectral modes in PSD order and factor once as a trilinear contraction. Fix one coefficient slot \(i\) minimizing the squared centered marginal Frobenius norm \(h_i\). Throughout, use \(a=3-\tau/5\), \(A=69/500\), \(y=\sqrt{4h_i/5}\), and \(\Delta=h_j+h_k-2h_i\). The nonnegative latitude defect gives \(0\le y\le4a\le69/125\). All six bands below use this pencil, the same cap \(A\), and the same spread budget \(B(y)=25((4A)^2-y^2)/24\). Each panel can retune its reference square \(u\) and choose a corresponding Chern crossing within the fixed pencil. The count reserves are \(1-A-A/u\) and \(1+A-A/u\).

## Comparisons on the new panels

Use the [R356 finite-latitude cubic and quartic comparison](west-proof.md), including the rank-drop witnesses, the local perpendicular trace guard, and the two closed branches \(R\ge u\), \(R\le u\). Use \(s(y)=1-A-y\), \(R_0=s-u\), \(R=R_0+z\), \(W=R-f\), \(q=\max(u,R)\), and \(\delta=2-r_1-r_2\). Write \(F_c\) for the coarse upper bound on \(f\), \(r=R_0(b)\) for the lower bound on \(R_0\) on \([\ell,b]\), and \(X=R_{\max}+1/20\). As in the inherited verifier, \(k=1/[9(3+2v)]\), \(P=(2+k)u\), \(J=2+k(1+2u)\), and \(G=5ku\). The directed reciprocal test uses \(6v^2>B(\ell)\).

The R356 low cap refinement \(S_{\rm top}\le1-2f/3+(1+F_c/3)\delta\) increases the first-order term by \(G W(1/q-1)2f/3\) before its additional top-pair debit. Keep the uniform increment \(\lambda fW\), where \(\lambda=(2G/3)(1/\max(u,R_{\max})-1)>0\). With \(\epsilon=13/20\) and \(\gamma=1+F_c/3\), the remaining top-pair credit is
\[
 C_\delta=2(1-X)-\epsilon-G[(s(\ell)/2+F_c/6)/r+(1-r)\gamma]>0.
\]
The same side debit \(G\Delta/(5\ell)\) applies. Use \(E=G^2(X/(u+X))^2/\epsilon\) for the Young penalty. Adding \(\lambda f(R-f)\) to either branch secant increases both its packing slope coefficient and its quadratic coefficient by \(\lambda\). The base affine function of \(z\) used to restrict the branch stays valid because the new packing endpoint check proves the packing term nonnegative.

The R356 east cell estimate can retain this same increment. On a closed cell \([z_l,z_h]\times[f_l,f_h]\), let \(R_l=r+z_l\), \(R_h=\min(R_{\max},R_0(\ell)+z_h)\), \(H_l=1+(s(b)-f_h)/(2\max(u,R_h))\), and \(\delta_l=[2f_l-R_0(\ell)-z_h]_+\). At \(z_l\) the direct marked and first-order lower bound is
\[
 P R_l+(J+\lambda)\min_{f_i\in\{f_l,f_h\}} f_i(R_l-f_i)
       +G H_l(R_l-f_h)+C_\delta\delta_l-E f_h.
\]
The factor \(R_l-f_h\) is positive by the coarse-cap guard. Concavity in \(f\) gives the endpoint minimum. For \(z\ge z_l\), the bound gains at least \((P+(J+\lambda)f_l+G H_l)(z-z_l)\). Use the larger of the two lower bounds at \(z_l\), with its own positive slope. This establishes the clipping and comparison with \(B(\ell)+1/100000\) on both closed branches.

The quadratic cofactor charge uses \(\mu\le3+3b/4\) and \(L\le5+3b+2f_h+4\Delta/(5\ell)\). These follow from \(a\ge y/4\) and \(2+\sqrt{3/2}-1/4<3\) in the inherited trace bounds. The degree-two coefficient is used where the combined side-spread debit fits inside \(5\Delta/6\). Each terminal uses one finite-latitude rule. Independent fifth-root phases make the retained degree-zero, degree-one, degree-two, pure cubic, and pure quartic monomials orthogonal. The inherited cubic test assigns an explicit share of the fourth-minor weight to the two cubic bounds and uses the complementary share for a four-direction or signed pair test. The rank drop ensures that the marked bottom block in either witness's singular coordinates has Frobenius norm at least \(\sqrt f\), including a repeated smallest square. The cubic charge is zero at \(f=0\), where the other comparisons cover the face. Each signed pair comparison checks positivity before squaring. Every used determinant floor is verified by directed arithmetic.

## Exact closed endpoints

The chain is
\[
[0,6183/25000],\quad [6183/25000,13/50],\quad
[13/50,1003/2500],\quad [1003/2500,462057/1000000],\quad
[462057/1000000,243529/500000],\quad [243529/500000,69/125].
\]
The combined comparison contributes the third interval. The fourth interval is the R356 east certificate. Their common endpoint \(1003/2500\) is included in both panels. The resulting bridge \([13/50,462057/1000000]\) has strict excess above \(1/100000\). The exact uniform lower bound for the full chain is \(359921503897/1463256000000000000\), attained by the first-order scalar comparison at \(462057/1000000\). The complete interval excludes \(\tau\ge1431/100\). Compactness follows from the coordinate-product trace bound \(\operatorname{tr}G\le25\), positivity, and closed product-cap inequalities, so the maximum top-five sum is strictly below \(14.31\).

Run `python3 -IBS replay_1431.py` to compare its output with the exact receipt. The replay verifies the closed splits, rejects an omitted panel and a perturbed seam, and reproduces the four inherited receipts byte for byte.
