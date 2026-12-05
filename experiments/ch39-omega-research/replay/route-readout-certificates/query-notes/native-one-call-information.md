# Which readout extracts the most route information for each gate call?

At zero bias, the renewed native-pulse model gives a uniform law on 64 bilateral pulses. Let $d_{ij}=u_i+v_j$ be the direct-minus-split cell difference on the ordered Landau scale: $\sum u_i=\sum v_j=0$ and each is invariant under $i\mapsto7-i$. The same algebra applies to the limiting tangents at each fixed smoothing order. The [renewal experiment](native-renewal-information.md) has full terminal-label local information $J=64\sum d_{ij}^2$. Count one independent draw each time a fresh pulse is prepared. In a block allow a fixed number $k$ of ordinary calls to that pulse and measure a classical output before moving to the next block. The local information of an outcome law with baseline masses $p_y$ and difference coefficients $b_y$ is $\sum_y b_y^2/p_y$, omitting null outputs. Blocks in this comparison are independent.

## A single call suffices to attain half the full-label information

Use the normalized Choi representation of a four-dimensional channel, obtained by applying the gate to one half of a four-dimensional Bell state. In the Hilbert–Schmidt orthonormal basis of bilateral coordinate operators its terminal vectors are $|s_i\rangle\otimes|s_j\rangle$ with $s_i=(1,x_i,y_i,z_i)/2$. Let $X=\sum_i u_i|s_i\rangle\langle s_i|$ and $Y=\sum_j v_j|s_j\rangle\langle s_j|$. Since $\sum_i|s_i\rangle\langle s_i|=2I_4$, the difference tangent is
$$
B=2(X\otimes I_4+I_4\otimes Y).
$$
Both $X$ and $Y$ are traceless real symmetric. Diagonalize them in real orthonormal bases. Each product eigenvector of $B$ is a normalized Choi vector of a genuine bilateral unitary: each of its two real four-dimensional factors represents a unit quaternion. Thus $B=\sum_\ell \lambda_\ell J_\ell$ for sixteen mutually orthogonal unitary Choi projectors, and the uniform baseline $I_{16}/16=\sum_\ell J_\ell/16$ represents an equal mixture of those same channels.

This gives a bound for every fixed one-call input, ancillary system and terminal measurement. Denote by $K(y|\ell)$ its probability of outcome $y$ on the $\ell$-th eigenunitary. Linearity gives $p_y=\sum_\ell K(y|\ell)/16$ and $b_y=\sum_\ell\lambda_\ell K(y|\ell)$. Applying weighted Cauchy–Schwarz to each outcome gives $\sum_y b_y^2/p_y\le16\sum_\ell\lambda_\ell^2$. With a Bell input, measuring in the product eigenbasis achieves equality because the sixteen terminal states are orthogonal. This proof uses the spectral decomposition of the channel difference and of the uniform baseline. The two height-dependent channels can have different eigenvectors.

For distinct sign triples of the same parity, the quaternion overlap is zero; between opposite parities its squared magnitude is $1/4$. Reflection interchanges the parities, so the weights $u_i$ sum to zero on each parity. Consequently $\operatorname{tr}X^2=\sum u_i^2$, and likewise for $Y$. Taking the tensor trace gives the exact ratio
$$
16\operatorname{tr}B^2
=256\left(\sum u_i^2+\sum v_j^2\right)=J/2.
$$
In the ordered limit this equals $0.0505954554051\ldots$ per call. An eigenbasis of the ordered limiting matrices attains the ordered maximum even if it is fixed independently of the finite height. Three calls can recover the full terminal label at information cost $J/3$ per call; in any block of $k\ge2$ calls, observing the pulse name itself upper-bounds the information, giving at most $J/k\le J/2$ per call. Thus independently measured single-call blocks attain the largest local route information per gate call among fixed-size blocks in this model. Collective measurements spanning independent draws define a further observation protocol.

Run **python3 native_one_call_information.py zeros1** with python-flint. It forms the sixteen-dimensional tangent from the actual ordered prime-clock coefficients and checks the trace calculation against the independent full-label certificate.

## Minimum reference dimension

The sixteen tangent eigenvalues for the base-2/base-3 clocks are distinct. The two marginal matrices each have a zero scalar coordinate. Writing the off-diagonal entries of the remaining three-by-three block as $a,b,c$, its polynomial is $t^3-(a^2+b^2+c^2)t-2abc$. Isolate the three real roots with interval coefficients, append zero, and take the sixteen pairwise sums times two. The minimum gap exceeds $0.0001983889$. The replay checks each isolation and separation.

Equality in the outcome-by-outcome Cauchy–Schwarz bound now requires that each observed outcome have nonzero conditional probability for at most one eigenunitary: it cannot combine two distinct scores. Hence an optimal one-call preparation and measurement must perfectly identify all sixteen eigenunitaries. With signal dimension four and reference dimension $r$, their output states have disjoint nonzero supports and require $4r\ge16$. Bell preparation attains $r=4$. For a pure optimal preparation the equally weighted output ensemble is the mixture of sixteen orthogonal pure states, with all sixteen nonzero eigenvalues $1/16$. On the other hand the baseline channel is completely depolarizing, so this ensemble is $I_4/4\otimes\rho_R$. The reduced reference state is consequently maximally mixed on a four-dimensional support. This reference bound concerns the one-call optimum for the ordered local coefficient.
