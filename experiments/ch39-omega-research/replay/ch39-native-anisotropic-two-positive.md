# Sharp two-positivity on the Chapter 39 anisotropic path

Use the complex-linear map
\[
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+
\sum_{i,j}K_{ij}(T_i\otimes T_j)(M),\qquad
T_i=[\sigma_i,\cdot]/(2\mathrm i),\quad M\in M_4(\mathbb C).
\]
The calibrated Pauli axes are \((X,Y,Z)=(j,k,i)\). Put \(D_h=\operatorname{diag}(1,1,h)\), \(P=\left(\begin{smallmatrix}0&1&0\\0&0&1\\1&0&0\end{smallmatrix}\right)\), and \(K=tD_hP\). Take \(t\ge0\) and \(-3/5\le h\le-2/5\). Define
\[
x=x_2(h)=\frac{2-h+\sqrt{(2-h)^2+4}}4,\qquad
t_2(h)=\frac{\sqrt{(2-h)^2+4}-(2-h)}4.
\]
Then \(\mathrm{id}_2\otimes\Lambda_K\) is positive exactly for \(0\le t\le t_2(h)=1/(4x)\). The sharp normalized Choi floor on unit complex matrices of rank at most two is \((1-4tx)/16\). At \(h=-1/2\) this gives \(t_2=(\sqrt{41}-5)/8\).

## Reference cut and calibrated sectors

Use \(\Omega_4=\sum_r|r,r\rangle/2\) and \(\operatorname{vec}(A)=\sum_{r,o} A_{or}|r,o\rangle\). The Schmidt cut is between the unrestricted reference and the whole physical pair. For \(x_{\rm in}=\sum_j |j\rangle x_j\) and \(y=\sum_j |j\rangle y_j\), the amplified pairing is \(4\langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle\) with \(A=\sum_j y_jx_j^\dagger\). This follows from the expansion in matrix units. All matrices of rank at most two have such a factorization with two columns. Rank-one positive operators generate the positive cone of the amplified input, so the pairing gives the desired equivalence.

The unitary \(G=I_2\otimes(I_2-\mathrm i(X+Y+Z))/2\) rotates the second Pauli frame by \(P^{\mathsf T}\). Conjugating the input and output carries \(tD_h\) to \(tD_hP\), with \(A\mapsto GAG^\dagger\) preserving rank and Frobenius norm. Work first at \(tD_h\) and write \(J_{tD_h}=I_{16}/16-tW/4\).

In the singlet–triplet frame \(e_0=s=(|01\rangle-|10\rangle)/\sqrt2,\ e_i=(\sigma_i\otimes I)s\), the diagonal sector of \(W\) is \((g\mathbf1^{\mathsf T}+\mathbf1g^{\mathsf T})/4\), with \(g=(-(2+h),h,h,2-h)\). The other terms are
\[
\sum_{i=1}^3 k_i\bigl(\Pi_{E_{0i}+E_{i0}}-\Pi_{E_{jl}-E_{lj}}\bigr),\qquad
(k_1,k_2,k_3)=(1,1,h),\qquad \{i,j,l\}=\{1,2,3\}.
\]
Here \(E_{ab}=|e_a\rangle\langle e_b|\) and \(\Pi\) is the Hilbert–Schmidt projection onto the given line. For a derivation, take \(L_i=\sigma_i\otimes I_2\), \(R_i=I_2\otimes\sigma_i\). The double-cross term is \(-[L_i,[R_i,M]]/4\), and \(M\mapsto BMC\) has Choi matrix \(|\operatorname{vec}(B)\rangle\langle\operatorname{vec}(C^\dagger)|/4\). The corresponding summand of \(W\) is one fourth of \(|L_iR_i\rangle\langle I|+|I\rangle\langle L_iR_i|-|L_i\rangle\langle R_i|-|R_i\rangle\langle L_i|\) in matrix Hilbert space. The opposite symmetric cross parts of \(L_i,R_i\) and their common imaginary skew triplet parts give the two projections. The signed diagonal of \(L_iR_i\) is negative at \(0,i\) and positive at the other two indices.

Now use the orthonormal circular frame \((s,v_+,v_-,e_3)\), \(v_\pm=(e_1\pm\mathrm i e_2)/\sqrt2\). The positive triplet skew line for axis 3 becomes the diagonal difference line \((P_{v_+}-P_{v_-})\), where \(P_u=uu^\dagger\) for a unit vector \(u\). Thus the diagonal block in this frame is
\[
B_c=\begin{pmatrix}
-(2+h)/2&-1/2&-1/2&-h/2\\
-1/2&0&h&1/2\\
-1/2&h&0&1/2\\
-h/2&1/2&1/2&(2-h)/2
\end{pmatrix}.
\]
The four off-diagonal entries connecting \(s\) to \(v_\pm\) form a reducing subspace on which \(W\) is a rank-two projection. On its remaining off-diagonal coordinates \(W\preceq0\). In fact the two planar skew terms connect \(e_3\) to the circular lines, while the remaining cross term has coefficient \(h<0\) and connects \(s\) to \(e_3\). The off-diagonal sector therefore stays orthogonal to the diagonal sector.

## A uniform rank-two bound

Set \(p=x+h>0,\ k=-1/2-hx>0\). Define positive weights in circular order by
\[
w_0=k/\sqrt p,\quad w_+=w_-=\sqrt p,\quad w_3=\sqrt p/(2x),
\qquad C=\operatorname{diag}(\sqrt{w_0},\sqrt{w_+},\sqrt{w_-},\sqrt{w_3}).
\]
For \(H=xI-W\) the following inequality holds on all matrix coordinates:
\[
\langle A,HA\rangle\ \ge\
\|CAC\|_F^2-\tfrac12|\operatorname{tr}(CAC)|^2.
\tag{A}
\]
For off-diagonal entries the coefficients on the right are \(w_iw_j\). On the four \(s\)-to-circular coordinates these equal \(k<x-1\). All weights are at most \(\sqrt p\), and \(p<x\), so the difference in (A) is strictly positive on every nonzero off-diagonal vector.

For diagonal entries subtract \(\operatorname{diag}(w_i^2)-ww^{\mathsf T}/2\) from \(xI-B_c\) and call the result \(N\). Let \(u_a\) be the unit diagonal coordinate for label \(a\). The identity \(x^2-(2-h)x/2-1/4=0\) gives
\[
N(u_++2xu_3)=N(u_-+2xu_3)=0.
\]
The vectors \(u_0,u_3\) complete these two to a basis. The principal block on \(u_0,u_3\) is
\[
\begin{pmatrix}
x+(2+h)/2-k^2/(2p)&h/4-1/(8x)\\
h/4-1/(8x)&(x-h)/(8x^2)
\end{pmatrix}.
\]
One has \(11/8<x<3/2\) by evaluating the defining quadratic at those two values for \(h=-2/5,-3/5\), respectively. It follows that \(p>31/40,\ 1/20<k<2/5\), and \((1+h)x>(2/5)(11/8)>1/2\), which gives \(k<x-1\). The two diagonal entries of the principal block exceed \(19/10\) and \(9/100\), and the magnitude of the off-diagonal entry is below \(1/4\). Its determinant therefore exceeds \(217/2000\). This proves (A) with the stated diagonal nullspace.

If \(\operatorname{rank}A\le2\), then \(\operatorname{rank}(CAC)\le2\). For any matrix \(F\) of rank \(r\le2\), choose the orthogonal projection \(Q\) onto its range. Since \(\operatorname{tr}F=\langle Q,F\rangle_F\), Hilbert–Schmidt Cauchy–Schwarz gives \(|\operatorname{tr}F|^2\le r\|F\|_F^2\). This proves the bound for arbitrary complex matrices of rank at most two.

For equality, the strict off-diagonal estimate and the nullspace of \(N\) force the diagonal of \(A\) to be \((0,b,c,2x(b+c))\). For a nonzero \(F=CAC\), equality of the trace inequality requires rank exactly two and \(F\) proportional to its range projection. If both \(b,c\) are nonzero, rank at most two forces \(b+c=0\), and then the trace of \(F\) vanishes, ruling out equality. The remaining possibilities have exactly one nonzero circular coordinate and give
\[
A_\pm=2xP_{e_3}+P_{v_\pm}.
\]
For these two matrices the weighted diagonal entries on the support coincide, so they attain equality. All nonzero maximizers are their nonzero complex multiples, transported by \(G\) for \(D_hP\). For \(t>0\) their normalized vectorizations are all unit Choi minimizers. At \(t=0\) the Choi pairing on all unit matrices is \(1/16\). Identical physical input and test columns proportional to \((\sqrt{2x}\,Ge_3,Gv_\pm)\), divided by \(\sqrt{1+2x}\), give the boundary zero and a negative amplified expectation for every \(t>t_2(h)\).

## Rank hierarchy and native controls

The three-positivity calculation gives \(x_3=(2+h+\sqrt{9h^2-12h+12})/4\) and \(t_3=1/(4x_3)\) on this same interval. The diagonal triplet compression sends the rank-two witness to a vector with opposite circular coordinate \(p>0\). Adding a sufficiently small positive coefficient on that circular projector strictly increases the Rayleigh quotient, so \(x_3>x\). The unassisted slope is \((2-h)/2\) by formula (4), and it is strictly below \(x\) by the defining quadratic. Consequently \(t_{\rm CP}\le t_3<t_2<t_1\), with \(t_{\rm CP}=1/(4\sqrt{2+h^2})\) and \(t_1=1/(2(2-h))\). The first inequality is equality only at \(h=-1/2\).

The operator theorem uses the stated complex-linear map. For native interpretation use the frozen two labeled loops with inherited reverses, independent full right Hopf gauges, pointwise gauge independence of the full unmarked output, product-preparation affinity, standalone and matched one-body resets, and cancellation of the axial pair and both mixed axial–tangent moments. The adaptive 64-history law permits correlated lift-dependent block masses, continuation from both complete first histories, jointly uniform first signs conditional on the block pair, jointly uniform second signs unconditionally, fair second singles conditional on both first histories, and zero masses. The calibrated coefficient has top two singular values \(t,t\). Formula (1) gives the native feasibility conditions \(t\le(72/125)^2\) and \(2\sqrt{2-(7/25)^2}\,t\le(24/25)^4\). Every threshold \(t_2(h)<2/11\) lies strictly within those conditions and below the stronger full fibre-constant block table ceiling \((24/25)^4/4\).

For \(h=-71/140\) one has \(x=10/7,\ t_2=7/40\). At \(t=7/40\) the normalized qubit-reference witness gives zero, and the normalized three-column input and test obtained by adding \(Gv_-\) to the \(v_+\) columns above give \(-1421/462400\). At \(t=9/50\) the sharp unit rank-two Choi floor is \(-1/560\), the amplified qubit pairing on the two columns is \(-449/102060\), and the sharp unassisted density floor is \(341/14000\). Both scales are strictly native.

[Sharp three-positivity interval](ch39-native-anisotropic-three-positive.md)

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-anisotropic-two-positive.py

The replay verifies the calibrated Choi sectors, rank-two weighting inequalities, rational reference tests and native margins. [Replay source](ch39-native-anisotropic-two-positive.py)
