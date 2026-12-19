# Four labels for the native serial CPTP endpoint

At \(K_*=\operatorname{diag}(6/41,6/41,23/164)\), four equally likely labels and a four-dimensional travelling quantum register suffice to realize the native double-cross channel. The two stages use arbitrary CPTP branches with a common retained label. Both standalone averages are completely depolarizing. The unrestricted lower bound of three labels therefore leaves only three-label feasibility open. [Five-label construction and lower bounds](../ch39-five-label-serial/README.md) · [Native double-cross endpoint](../ch39-native-double-cross.md)

Let \(D(M)=\operatorname{tr}(M)I_4/4\). In \((X,Y,Z)\) order, the target is \(\Lambda_*=D+\sum_a (K_*)_{aa}(T_a\otimes T_a)\) with \(T_a=[\sigma_a,\,\cdot\,]/(2\mathrm i)\). Write \(e_0=(Y\otimes I)\Phi^+\), \(e_a=-\mathrm i(Y\otimes\sigma_a)\Phi^+\) for \(a=1,2,3\), with \(\Phi^+=(|00\rangle+|11\rangle)/\sqrt2\). Use the reference-first unnormalized Choi matrix \(C(B)[4x+u,4y+v]=B(|e_x\rangle\langle e_y|)[u,v]\), so \(C(D)=I_{16}/4\). The target annihilates the Choi vector of \(H=\operatorname{diag}(-30,64,64,66)\).

## Encoders and their exact calibration

Build the real orthogonal matrix \(W\) with entries \(W[4x+(x\mathbin{\mathrm{xor}}s),4s+z]=(-1)^{\operatorname{popcount}(x\mathbin{\mathrm{and}}z)}/2\), and zero elsewhere. Fill the strict upper triangle of the skew matrix \(S_0\) in lexicographic order from the certificate's Cayley integers divided by \(10^{30}\). Apply \(U_0=(2(I-S_0)^{-1}-I)W\).

Let \(S(t)\) be the skew matrix whose upper entries at the 27 listed axes are the coordinates of \(t\). Its other upper entries are zero. Set \(U(t)=(2(I-S(t))^{-1}-I)U_0\). For each label \(j\), let \(U_j(t)\) consist of the four columns assigned to \(j\), and put \(E_j(t)=U_j(t)U_j(t)^\mathsf T\). Define \(F(t)\) from the upper triangles of \(\operatorname{tr}_{\rm out} E_j(t)-I_4\) for \(j=0,1,2\), omitting the \((3,3)\) entry in each. Take \(t_*\) to be the unique zero of \(F\) on the closed cube \(\|t\|_\infty\le r=10^{-21}\), and set \(C(A_j)=E_j(t_*)\).

Here is the exact existence check. Round \(U_0\) entrywise down at scale \(10^{30}\) to get \(\widehat U\), whose operator norm error is at most \(16\cdot10^{-30}\). Its four projections differ from the original projections by at most \(48\cdot10^{-30}\). The resulting errors in \(F(0)\) and \(DF(0)\) in infinity norm are at most \(192\cdot10^{-30}\) and \(21000\cdot10^{-30}\), respectively. For the derivative bound, each coordinate derivative at zero is \(2(K_i E_j-E_j K_i)\) with \(\|K_i\|=1\). A partial trace sums four entries, and there are 27 coordinate directions.

On the cube, \(\|S(t)\|\le\sqrt{54}r<8r\). The resolvent of a real skew matrix has \(\|(I-S)^{-1}\|\le1\), so the Cayley factor \(V\) obeys \(\|V-I\|\le2\|S\|\). Its derivative \(2(I-S)^{-1}K_i(I-S)^{-1}\) differs from \(2K_i\) by at most \(4\|S\|\). Differentiating \(V E_j V^\mathsf T\) and summing the four partial trace entries in each of the 27 directions gives \(\|DF(t)-DF(0)\|_\infty\le40000r\). The replay certifies a rational matrix \(L\) for which \(t\mapsto t-LF(t)\) has Lipschitz bound below \(10^{-8}\) and displacement at zero below \(10^{-26}\). The inverse defect bound makes \(L\) invertible. The map sends the cube into itself, so its unique fixed point gives the asserted zero.

Every \(E_j(t_*)\) is a rank-four projection and their sum is \(I_{16}\). The three enforced partial traces are \(I_4\) because each projection has trace four. The fourth follows by summing. Thus each \(A_j\) is CPTP and \(\sum_j A_j/4=D\).

## Decoders and the matched channel

For each label use the twelve columns of \(U(t_*)\) whose labels differ from \(j\). From each such column \(c\), form \(T_j[4u+x,c]=(60/H_{xx})U(t_*)[4x+u,c]\). Given real symmetric \(12\times12\) matrices \(G_j\), define \(W_j=T_j G_jT_j^\mathsf T\) and \(C(B_j)=4W_j\). The exact \(G_j\) are specified below.

Stack the upper triangles of \(G_j\) in label order into \(g\in\mathbb R^{312}\). The linear system \(Mg=b\) has 276 rows. The first rows fix the upper triangle of \(\sum_j W_j\) to \(I_{16}/4\), and the next rows fix \(\operatorname{tr}_{\rm out} W_j=I_4/4\) for \(j=0,1,2\). The last 110 rows match entries of the target Choi matrix. Start from the upper triangle on indices \(1,\ldots,15\), and omit \((4x+a,4y+a)\) for each \(0\le x\le y\le3\) with \(a\) the smallest index outside \(\{x,y\}\). The matched coefficient is the sum of \(E_j[4x+u,4y+v]W_j[4u+a,4v+b]\) over \(j,u,v\) for output indices \(a,b\).

Use \(g_0\) from the decoder Gram integers divided by \(10^{17}\). Define the exact correction by
\[
g=g_0+M^\mathsf T(MM^\mathsf T)^{-1}(b-Mg_0).
\]
To bound it, note \(\|U(t_*)-\widehat U\|<18r\). Put \(d=\|U(t_*)-\widehat U\|\). Each encoder projection entry changes by at most \(3d\). Each column of \(T_j\) has norm below three and changes by at most \(2d\). A decoder Gram basis entry has magnitude at most 18 and changes by at most \(24d\). A matched coefficient sums sixteen products, giving change at most \(16(3\cdot18+4\cdot24)d=2400d\). The reset and trace rows satisfy the same bound. Computing the rounded system \(\widehat M\) from \(\widehat U\) at scale \(10^{17}\) gives
\[
\|M-\widehat M\|_\infty\le312(2400\cdot18r+10^{-17}).
\]
The replay verifies a rational approximate right inverse \(R\) with \(\|I-MR\|_\infty<10^{-8}\). It bounds the correction \(R(MR)^{-1}(b-Mg_0)\) in infinity norm by \(10^{-9}\) using the geometric series and the exact residual. The least Euclidean correction defining \(g\) thus has norm below \(18\cdot10^{-9}\). Every \(G_j(g_0)\) exceeds \(I_{12}/2000000\) by the checked leading principal minors. Its perturbation in operator norm is at most \(12\cdot18\cdot10^{-9}\), so each \(G_j(g)\) is positive definite. Consequently each \(W_j\) is positive semidefinite of rank twelve. Summing the three fixed partial traces and the reset equation gives the fourth partial trace, so all \(B_j\) are CPTP and \(\sum_j B_j/4=D\).

It remains to recover the omitted matched entries. The encoder and decoder column subspaces give \(\operatorname{tr}(HBA)=0\) for each matched pair of Kraus matrices by orthogonality of the selected and complementary columns of \(U(t_*)\). Thus the matched Choi matrix annihilates the Choi vector of \(H\). Since \(H_{00}\ne0\), the other 15 coordinates determine row and column zero. The ten omitted entries have both indices outside the support of that kernel vector, so they do not enter the reconstruction of row and column zero. Each omitted entry contributes to a different upper-triangle partial trace entry, and trace preservation gives each missing equality. Thus \(\sum_j B_jA_j/4=\Lambda_*\) on all of \(M_4(\mathbb C)\).

The encoder images of \(|e_0\rangle\langle e_0|\) are mixed. Their largest eigenvalues are strictly below \(27/50,59/100,73/100,58/100\), respectively. The replay checks these bounds with exact shifted principal minors at the rounded center and the uniform projection perturbation bound. This uses the unrestricted CPTP model.

## Reproduce the certificate

Run from this directory with Python, NumPy 2.4.6 and SymPy 1.14.0.

    OPENBLAS_NUM_THREADS=1 python3 -B replay.py certificate.json

The integer numerators are inputs to the proof. The inverse proposals use floating point. All checks on those proposals, the perturbations, the target Choi entries and the positivity margins use integers or rational arithmetic. The matched coefficients are computed independently by direct index contraction.
