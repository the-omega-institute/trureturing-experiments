# Sharp three-positivity for an anisotropic native two-cell endpoint

Let \(D_h=\operatorname{diag}(1,1,h)\) and let \(P\) have rows \((0,1,0),(0,0,1),(1,0,0)\). The coefficient of the native double-cross endpoint is \(K=tD_hP\), with \(t\ge0\) and \(-1\le h\le1\). We use the complex-linear map
\[
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+
\sum_{a,b}K_{ab}(T_a\otimes T_b)(M),
\qquad T_a(M)=[\sigma_a,M]/(2\mathrm i).
\]
The three-positivity cutoff on a closed parameter interval is
\[
t_3(h)=\frac{1}{2+h+\sqrt{9h^2-12h+12}},
\qquad
-3^{-1/3}\le h\le h_+,
\]
where \(h_+\) is the unique root of \(3h^3-10h^2+6h+3\) in \((-1/3,-3/10)\). Within \([-1,1]\), this is the maximal interval for the displayed formula. Outside it the three-positivity cutoff is strictly smaller than the displayed expression. The completely positive threshold is \(1/(4\sqrt{2+h^2})\). The two thresholds coincide here at \(h=-1/2\). [Native two-cell map](ch39-native-double-cross.md)

## Choi normalization and the diagonal frame

Let \(J_K=(\mathrm{id}_4\otimes\Lambda_K)(|\Omega_4\rangle\langle\Omega_4|)\), where \(\Omega_4=\sum_r |r,r\rangle/2\), in reference-first order. Across a three-dimensional reference cut, the physical pairing is \(4\langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle\) with \(A=\sum_j y_jx_j^\dagger\). Every rank-at-most-three complex matrix has such a factorization. Normalizing the input and test scales the pairing by a positive factor.

Use the singlet \(e_0=(|01\rangle-|10\rangle)/\sqrt2\) and triplets \(e_i=(\sigma_i\otimes I)e_0\). For the diagonal frame let \(W=-4(J_{D_h}-I_{16}/16)\). In the calibrated frame \(G=I_2\otimes(I_2-\mathrm i(X+Y+Z))/2\) transports \(A\) to \(GAG^\dagger\). This preserves rank and Frobenius norm and sends the second-wing axes \(X,Y,Z\) to \(Y,Z,X\). A sharp slope \(x\) for \(W\) gives the sharp unit rank-three Choi floor \((1-4tx)/16\).

## Diagonal Choi block and the candidate slope

Identify W=−4(J_diag(1,1,h)−I₁₆/16) with its Hilbert–Schmidt matrix action. Set k=(1,1,h), S=2+h, g=(−S,h,h,2−h), and R=√(2+h²). On diagonal coordinates W has block B=(g1ᵀ+1gᵀ)/4. The other blocks are k_i times the projection onto (E₀i+E_i0)/√2 and −k_i times the projection onto (E_jℓ−E_ℓj)/√2 for {i,j,ℓ}={1,2,3}, with zero on the six complementary lines. Here E_ab=|e_a⟩⟨e_b|. The identity W follows by taking the normalized Choi matrix of the double commutators on matrix units. The spectrum of B is R,−R,0,0 because 1ᵀg=0 and ‖g‖=2R. The off-diagonal spectrum lies in [−1,1].

Omitting coordinate 0 from B gives the simple highest compressed eigenvalue \(x=(2+h+\sqrt{9h^2-12h+12})/4\) with eigenmatrix \(A_*=\operatorname{diag}(0,p,p,1)\) in the singlet–triplet frame. Its equations are xp=hp+1/2 and x=p+1−h/2. Thus h=(2p²+2p−1)/(3p) and x=(2p+1)²/(6p). The map p↦h increases strictly on p>0, and −1≤h≤1 corresponds to (√33−5)/4≤p≤1. In particular x−1=(4p²−2p+1)/(6p)>0. With H=xI−W and c=p+h/2 one has HA_*=cE₀₀.

## An inverse-form certificate for every complex kernel

The necessary and sufficient inequality for the compressed branch to be exact is x−1≥|c|/p. The sufficiency proof for every complex kernel follows below. The midpoint satisfies the inequality and has a direct spectral proof. The exterior perturbation supplies necessity.

Let u=x−S and δ=R²−x². The identity 3δ=u² and u=(1−4p)/(2p) show that away from p=1/4 the shift H has inertia (15,1,0), in positive, negative, zero order. Its inverse on diagonal coordinates is C=I₄/x−11ᵀ/(4x)−(x1+g)(x1+g)ᵀ/(4xδ). In particular C₀₀=0 and C₀i=(p,p,1)_i/c for i>0 by HA_*=cE₀₀. Its inverse on off-diagonal coordinates is bounded above by 1/(x−1) times the identity.

Take any complex unit v in the right kernel. Put s=sgn(u), r_i=(x+g_i)/|u| for i>0, z=(v₀,s v₁,s v₂,s v₃), y_i=|v_i|², and F=zv†. The r_i are positive because x>1 and h≥−1. The diagonal part of ⟨F,H⁻¹F⟩ is the sum over ordered indices a,b of η_aη_b C_ab y_a y_b with η=(1,s,s,s). The off-diagonal part is at most Σ_{a≠b}y_a y_b/(x−1). For pairs 0,i one has sC₀i=−|C₀i| and |C₀i|=(s+3r_i)/(4x)≥1/(x−1), using x−1≥|c|/p and p≤1. Therefore r_min>1 since s+3r_min≥4x/(x−1)>4. For i,j>0 with i≠j, 1+3r_i r_j≥1+3r_min²>s+3r_min, so C_ij=−(1+3r_i r_j)/(4x)<−1/(x−1). For i>0, C_ii=3(1−r_i²)/(4x)<0. The total certificate is nonpositive and is strictly negative whenever v has a nonzero triplet coordinate. The strict diagonal coefficients also yield this result at either domain endpoint.

For Av=0 put N=H⁻¹F. Then ⟨N,HA⟩=z†Av=0 and ⟨N,HN⟩≤0. In coordinates with H-form diag(I₁₅,−1), write N=(b,q) and A=(d,e), so q≠0 and |q|²≥‖b‖². Orthogonality gives ⟨A,HA⟩=‖d−(e/q)b‖²+|e/q|²(|q|²−‖b‖²). A strict certificate gives a positive form on nonzero A satisfying Av=0. The remaining kernel is span(e₀), for which F=E₀₀, N=A_*/c, and equality gives exactly its complex line. This proves the upper bound and attainment for all arbitrary complex test matrices of rank at most three.

## Parameter endpoints and the singular case

Since c/p=(4p−1)(2p+1)/(6p²), multiplying the signed branches of x−1≥|c|/p by 6p² gives 4p³+6p²+3p−1≥0 for p≤1/4 and 4p³−10p²−p+1≥0 for p≥1/4. The first polynomial equals ((2p+1)³−3)/2, yielding p_-=(∛3−1)/2 and h_- = −3^(−1/3). The second decreases strictly on [1/4,1] and changes sign between 1/4 and 3/10. Its root maps to a negative h, and elimination using 3ph=2p²+2p−1 yields 3h³−10h²+6h+3=0. That cubic increases strictly for h≤0 and changes sign between −1/3 and −3/10. The original closed interval [−3/5,−2/5] lies strictly inside the new interval.

At h=−1/2 one has p=1/4, x=R=3/2, and u=δ=c=0. The highest eigenvalue R of the full W is simple because the diagonal block has only one +R eigenvalue and the off-diagonal block has eigenvalues at most 1. The eigenmatrix diag(0,1,1,4) has rank three, giving both the unique maximizing line and the common cutoff 1/6. The singular operator is H. The normalized Choi matrix at t=1/6 is positive semidefinite of rank 15, and diag(1,1,−1/2) is invertible.

## Exterior counterexamples and native scope

For any exterior h write d=|c|/p−(x−1)>0 and choose ζ∈{1,i} with ζ²=−sgn(c). For ε>0 set A=A_*+ζε(E₀₁+E₁₀)+ζ²ε² E₀₀/p. Its 0,1 block has determinant zero and rank one, so A has rank three. The exact energy is ⟨A,HA⟩=−2d ε²+(x+S/2)ε⁴/p². For instance ε²=p²d/(x+S/2) gives a strictly negative energy. At t=1/(4x), the Choi pairing equals t⟨A,HA⟩/4, and transporting A by G gives the same counterexample in calibrated axes.

In particular, there are rational tests just beyond both endpoints. Their shifts \(H=xI-W\) give energies \(-9249811/9165976875000000\) and \(-420361/1442315000000000\). The replay verifies the exact values and rank-three restriction.

The adaptive realization uses both calibrated loops and their reverses, independent full right Hopf gauges, ordinary product-preparation affinity, calibrated standalone and matched one-body resets, and pointwise cancellation of the axial pair and both mixed axial–tangent moments. Block weights may depend on both lifts. Continuation may depend on both full first histories. First signs are uniform conditional on the block pair, second signs are jointly uniform unconditionally, and each is fair conditional on both first histories. Zero masses are allowed. The two endpoint laws are mixed with constant weights (1+h)/2 and (1−h)/2. All proposed threshold scales and the exact exterior fixtures obey t<(1/4), since x>1. Both native sufficient bounds t≤(72/125)² and 2√(2−(7/25)²)t≤(24/25)^4 hold strictly even at 1/4. The mathematical threshold itself uses only the complex-linear map hypotheses.

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-anisotropic-three-positive.py

The replay checks all calibrated Choi matrix units, the inverse certificate, both endpoint polynomials, the singular midpoint, and the exterior witnesses. [Replay source](ch39-native-anisotropic-three-positive.py)
