# Do two adaptive queries recover the exact persistent-pulse route advantage?

Three queries are necessary and sufficient to attain success $11293/20000$ for the [fixed persistent signed prime-clock pulse](native-pulse-persistence.md), with equal route priors. Three parallel queries suffice. The lower bound also permits adaptive intermediate measurements, arbitrary memory and arbitrary known controls independent of the hidden pulse. Each query applies the same four-dimensional terminal black box once in the forward direction. The model provides neither its label nor a control port inside the black box.

## When can a decision reproduce the full-label success?

Undo the known common gate. Each hypothesis now chooses among the same 64 bilateral quaternion matrices $T_i$ with its own label probabilities. The signed count differences have 24 positive and 36 negative entries, and four ties. The absolute differences sum to 5172 out of 20000. If the decision reports the first hypothesis on label $i$ with probability $p_i$, its equal-prior advantage over chance is $\sum_i d_i p_i/40000$. Equality in the full-label bound forces $p_i=1$ at every positive entry and $p_i=0$ at every negative entry. Hence the output supports of any cross-sign pair must be orthogonal. The tied entries impose no constraints.

## Two forward queries with intermediate control

Purify the preparation and postpone measurements. In the first query's input basis write the joint input as $\sum_a |a\rangle|\psi_a\rangle$. A fixed intermediate isometry sends $|b\rangle|\psi_a\rangle$ to $\sum_c |c\rangle|v_{cba}\rangle$ with arbitrary memory vectors. Its isometry law says
$$
\sum_c \langle v_{cba},v_{cb'a'}\rangle=\delta_{bb'}\rho_{aa'},\qquad
\rho_{aa'}=\langle\psi_a,\psi_{a'}\rangle,\qquad \operatorname{tr}\rho=1 .
$$
Consequently the Gram matrix $X$ of the $v_{cba}$ is positive semidefinite and obeys $\operatorname{tr}_{c}X=I_b\otimes\rho$. This formulation includes coherently stored classical outcomes and outcome-dependent controls. The matrix $J_i$ has rows indexed by the final output $h$ and columns by $(c,b,a)$, with entry $(T_i)_{hc}(T_i)_{ba}$. The final vector for label $i$ is $\sum_{h,c,b,a}(J_i)_{h,cba}|h\rangle|v_{cba}\rangle$. For every cross-sign pair its inner product is thus $\sum_h J_i[h,:] X J_j[h,:]^\top=0$. All $J_i$ are real. Taking real parts gives real symmetric feasible $X,\rho$ whenever a complex strategy is feasible. Positivity of the real part follows by testing real vectors.

## Finite rational obstruction

Use lexicographic order $(h,c,b,a)$ to flatten each $4$ by $64$ matrix $J_i$. The positive and negative row spans in dimension 256 have dimensions 22 and 34 and an intersection of dimension 8. Orthogonality of the two output families implies that the linear map to final vectors kills every element of this intersection. For each of its eight basis vectors, reshape it as four rows. Every individual row lies in the kernel of $X$, since its corresponding memory-vector sum vanishes. These 32 rows have rank 28. Let the rows of $N$ be a rational basis of their common nullspace, of dimension 36. Then $X=N^\top Y N$ for some real symmetric $Y$. An arbitrary rational row-basis scale is allowed.

Use the $24\cdot36=864$ cross-sign pairs to impose output orthogonality on $Y$. Impose the 136 upper-triangular entries of $\operatorname{tr}_{c}(N^\top YN)=I_b\otimes\rho$, followed by the trace-one normalization. The 1001 linear equations have 666 symmetric entries of $Y$ and ten entries of $\rho$ as unknowns. Exact integer elimination gives coefficient rank 358 and augmented rank 359. The normalization is inconsistent even after dropping the remaining positivity constraints. Any protocol with one useful call can be padded to two by retaining its output and sending a separate disposable system through the second call. The three-call label readout gives the matching upper bound.

Run **python3 two_query_native_pulse.py zeros1** with python-flint. The script checks the signed table through the preceding replay, constructs the 64 gates by integer Hamilton multiplication, computes the intersection and its support constraints, and checks both ranks over the rationals. The gate matrices in the rank computation carry a common factor four, which preserves all homogeneous orthogonality equations and support subspaces.
