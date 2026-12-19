# Five-label simulation with two depolarizing stages

At \(K_*=\operatorname{diag}(6/41,6/41,23/164)\), the native double-cross map has a five-label simulation with a four-dimensional travelling register. The unrestricted minimum is between three and five. If every encoder sends each of the four specified Bell basis inputs to a pure memory state, at least six labels are necessary. [Native two-cell endpoint](../ch39-native-double-cross.md)

## Endpoint and serial model

The matched endpoint is
\[
\Lambda_*(M)=D(M)+\sum_{a=1}^3 (K_*)_{aa}(T_a\otimes T_a)(M),
\quad
D(M)=\operatorname{tr}(M)I_4/4,\quad
T_a(M)=[\sigma_a,M]/(2\mathrm i).
\]
Each stage uses a complex-linear CPTP branch, \(A_j\) or \(B_j\), on \(M_4(\mathbb C)\). A common input-independent label has positive probabilities \(p_j\), which sum to one. The required identities are \(\sum_jp_j A_j=D\), \(\sum_jp_j B_j=D\), and \(\sum_jp_j B_jA_j=\Lambda_*\). The label and register go from the first stage to the second.

Let Φ+=(|00>+|11>)/√2, e_0=(Y⊗I)Φ+, e_a=−i(Y⊗σ_a)Φ+ for a=1,2,3, and E_xy=|e_x><e_y|. Use the same Bell frame on input, memory and output, and its conjugate on the reference. The unnormalized Choi matrix C(Φ)=Σ_xy |bar e_x><bar e_y|⊗Φ(E_xy) has C(D)=I_16/4. The normalized matrix is C(Φ)/4. Label Bell indices by 0,1,2,3 with bitwise XOR.

## Exact five-label construction

For s,z∈{0,1,2,3}, let U_s e_x=e_(x xor s) and Z_z e_x=χ_z(x)e_x, where χ_z(x)=(-1)^popcount(z & x). Entry (s,z) of the partition table gives the retained label of Ad_(U_s Z_z). Let G_j be its assigned set and n_j=|G_j|. Take p_j=n_j/16 and A_j to be the uniform mixture over G_j. The selected Weyl index is discarded locally. For x≠y, averaging χ_z(x xor y) over z gives zero. For x=y, uniform shifts give I_4/4. Hence the full Weyl average proves the encoder reset.

For each label j use four symmetric blocks W_(j,r). In the unnormalized Choi convention W_(j,r) is the block of p_j B_j on span{|bar e_x>⊗|e_(x xor r)>}. Set p_j B_j(E_xy)=Σ_r W_(j,r)[x,y] E_(x xor r,y xor r). Divide the listed upper triangle entries by the common denominator and reflect them. Their order is (0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3). Blocks are stored in j then r order. Positivity of each block and Σ_r W_(j,r)[x,x]=p_j give CPTP after dividing by p_j.

The matched Choi matrix has rank 15 and kernel spanned by the vectorization of H=diag(−30,64,64,66) in the Bell frame. Since matched Choi summands are PSD, each Kraus product L U_s Z_z from a matched label obeys tr(H† L U_s Z_z)=0. For each (s,z)∈G_j this gives W_(j,s) v=0 with v[a]=H_(a xor s,a xor s)χ_z(a xor s). This is imposed during construction and independently verified for all 16 atoms. For fixed j,s these vectors are independent because H is invertible and the characters are orthogonal. The verified decoder rank in each block is 4 minus the number of these atoms. Each branch saturates rank C(A_j)+rank C(B_j)≤16, which also follows directly from orthogonality to the invertible image H times the adjoint encoder Kraus span.

The certificate contains the assignment of sixteen Weyl choices and the twenty weighted decoder Choi blocks. The label probabilities are \(3/16,3/16,3/16,3/16,1/4\). The replay checks all three channel identities entry by entry, verifies the Choi kernel constraints and checks every decoder block by its principal minors. [Exact certificate](certificate.json)

## Lower bounds

For arbitrary CPTP branches, at least three labels are necessary.

On Hilbert–Schmidt M_4 form E_j=4p_j Σ_a |A_{ja}†)(A_{ja}†| and F_j=4p_j Σ_b |B_{jb})(B_{jb}| from any branch Kraus matrices. The two standalone resets give ΣE_j=ΣF_j=I. Let T be left multiplication by H and let U_E and U_F be the isometries stacking the positive square roots of E_j and F_j. Put Z=U_F T U_E†.

The matched kernel says that each diagonal block Z_jj=F_j^(1/2) T E_j^(1/2) vanishes. For at most two labels, every summand Z_ij Z_kj† Z_ki in the diagonal block (ZZ†Z)_ii has a diagonal factor, since i,j,k cannot be mutually distinct. Thus all diagonal blocks of U_F T³ U_E† vanish, forcing tr((H³)† B_{jb} A_{ja})=0 for all matched Kraus products.

With ordinary unnormalized matrix vectorization and the unnormalized reference-first Choi convention, the replay gives <vec(H³),C(Λ*)vec(H³)>=187374182400/41>0. This contradicts the forced vanishing with at most two labels.

The pure Bell output restriction strengthens this to six labels.

Write A_j(E_xx)=|v_jx><v_jx| with ||v_jx||=1. For each x the encoder reset makes the 4×N matrix V_x with columns √(4p_j) v_jx a coisometry. In particular N≥4. Purity and the Kraus formula give A_j(E_xy)=c_j(x,y)|v_jx><v_jy|. For x≠y the encoder reset gives V_x diag(c_j(x,y)) V_y†=0.

For N=4, V_x is unitary and each diag(c_j) vanishes. Every encoder kills off-diagonal Bell units, whereas Λ*(E_xy) has nonzero coefficients for x≠y.

For N=5, the rank-four projection V_x†V_x has a one-dimensional kernel. A unit vector in it has squared coordinate magnitudes 1−4p_j. Choose phases of the individual v_jx so the kernel is spanned by the same nonnegative vector w for each x, and let P=I−ww†. Then P diag(c_j(x,y)) P=0. If w_j=0, testing the j-th label coordinate gives c_j(x,y)=0. For distinct i,j with w_i,w_j>0, test w_j e_i−w_i e_j in the label space to obtain w_j²c_i(x,y)+w_i²c_j(x,y)=0. With at least three positive w_i these pairwise relations imply all c_j(x,y)=0, giving the same endpoint contradiction. The support of w has size at least two because Σ_j w_j²=1 and p_j>0.

If w has support {i,j}, the corresponding columns of V_x are collinear because the compression P on these two coordinates has rank one. Hence A_i(E_xx)=A_j(E_xx)=ρ_x for a pure state ρ_x and each x. Every other encoder kills all off-diagonal Bell units. Such an encoder has Kraus operators |v_lx><e_x|. The matched Choi kernel therefore gives h_x <e_x|B_{lb}|v_lx>=0 for every decoder Kraus matrix B_{lb}, where h_x is a nonzero diagonal entry of H. Thus these labels contribute zero to <e_x|Λ*(E_xx)|e_x>.

The two remaining labels contribute at most <e_x|Σ_l p_l B_l(ρ_x)|e_x>=1/4 by positivity and the decoder reset. At x=0 the exact population is 153/328>1/4. This excludes the last case for five labels.

## Exact replay

Run with the Python 3 standard library.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-five-label-serial/replay.py experiments/ch39-omega-research/replay/ch39-five-label-serial/certificate.json

The replay checks 256 entries per channel identity and 300 decoder principal minors. The target Choi blocks have ranks 3, 4, 4, and 4. [Replay source](replay.py)
