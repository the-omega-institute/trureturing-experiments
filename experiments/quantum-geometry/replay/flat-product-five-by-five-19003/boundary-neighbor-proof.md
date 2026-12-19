# First face neighbor of the R132 principal-angle family

Read the joined R132 port's final surviving tagged stream in increasing (serial, late) order and require a two-dimensional intersection with the closed parent-1014 box. Its first face neighbor is (8390, ""), parent 1013, R116 address 100100 in split order r,s,t,r,s,t. Its matched parent-1014 leaf is (8391, ""), address 000000. The intersection has integer widths (25600000, 51200000, 0) at grid 838860800000. The certificate covers the full closed box of 8390 including the common face.

## Premises and claim

Use the inherited real PSD Gram on R^5 tensor R^5 with unit cap on real unit product vectors. Its raw leading-five sum, with multiplicity and zero padding, is S. The following collision-frame premises apply for S >= 19003/1000.

* P and W are two orthonormal coefficient directions in the leading-five factorization. Here orthonormal refers to the coefficient space. Let J = {1,2}, i = 3, B = {4,5}, and E = {3,4,5}. In the same frame P = diag(p1,p2,sqrt(1-r),sqrt(t),sqrt(t)) with 0 <= p1,p2 <= 1, and W = H+K with H real symmetric and K real skew. Put p_i = sqrt(1-r) and p_B = sqrt(t).
* For all real x,y the squared evaluations of P,W sum to at most ||x||^2 ||y||^2. The same statement holds for H-K by transposition since P is symmetric. K^T K = (1-ell/2) U U^T with U^T U = I_2 and 0 <= ell = 2-||K||_F^2 < 2.
* There is one real contraction L with 2H_jk = sqrt((1-p_j)(1+p_k)) L_jk + sqrt((1-p_k)(1+p_j)) L_kj.
* Lambda = 4-s^2 is the top eigenvalue. Write d = 1-t, k = 2t-r, h = 3/1000+3s^2, D = 2-p1^2-p2^2, q = ||P||_F^2 = 3+k-D, w2 = ||W||_F^2, C = tr(PH), and x0 = q+w2-7-h. The leading-five ordinary trace bound S <= q+w2+3 Lambda gives x0 >= 0. The actual compression Gamma_2 = [[q,C],[C,w2]] satisfies Gamma_2 <= Lambda I by restriction of the coefficient covariance.
* The coordinates (s,t,r) lie in the closed box with ordered integer endpoints (39321600000,39347200000,113459200000,113510400000,135859200000,135884800000) on the grid above.

Omit the assumed upper bound on Gamma_2 temporarily. The other listed premises force lambda_max(Gamma_2) > Lambda+1/125 throughout that box. Restoring the actual upper bound excludes tag 8390 at the inclusive threshold.

## Common-completion budget

Put a = L_Bi, b = (L_iB)^T, omega = (a+b)/2, z = (a-b)/2, and m0 = 1-(||a||^2+||b||^2)/2. Let F = sqrt(dr)-sqrt(t(1-r))-(r-t), epsilon = F-h, m_b = F m0+2sqrt(dr)||z||^2, m = m_b/F, and R = epsilon-m_b. The coordinate guards in the checker prove 0 < h < F <= 2sqrt(dr), so m0+||z||^2 <= m. The last upper bound also follows directly from r>t.

For d_j = 1-p_j^2 put rho_j = (d_j+1-p_j)/2 and gamma_j = (d_j+p_j-1)/2. These weights are nonnegative. Let S_R = tr(diag(rho)(I-LL^T)) and S_C = tr(diag(gamma)(I-L^TL)). Write V_i,V_B for the sums of squares of the two directions from J to i and from J to B, respectively. For u >= D with u < min(t,r,1/2), put j_* = sqrt(1-u) and use
~~~
mu_i = (j_* p_i - sqrt(ur))(1-j_*p_i-sqrt(ur))
mu_B = (j_* p_B - sqrt(ud))(1-p_B-sqrt(ud)).
~~~
Both factors of each penalty have a positive lower bound in the accepted bands. Write d_j for the individual deficit in J. In a completion pair j,k the correction to the weighted sum is ((sqrt(d_j d_k)-p_j p_k)(1-sqrt(d_j d_k)-p_j p_k))(L_jk^2+L_kj^2)/2 minus sqrt(d_j d_k)(L_jk-L_kj)^2/2. This follows by squaring the completion identity, adding and subtracting the cross square, and using rho_j+gamma_k. The diagonal terms are d_j L_jj^2. The weighted sum without corrections is 5-q-S_R-S_C.

The correction for the i,B block is F-m_b and for the B,B pair it is nonpositive. For J,J it is nonpositive since sqrt(d_j d_k) <= p_j p_k and sqrt(d_j d_k)+p_j p_k <= 1. For a pair j in J and k in {i} or B, the respective weighted correction is at most -mu_i/2 or -mu_B/2 times the two directed squared entries. The positive lower bounds for p_j p_k-sqrt(d_j d_k) use p_j >= j_*. For i, the second factor uses that p_i sqrt(1-v)+sqrt(rv) is increasing on [0,u] when u<r, with v=d_j. For B, the second factor uses p_j <= 1. Since ||H||_F^2 = 5-q+h+x0+ell, this proves
~~~
x0+ell+v_i+v_B+S_R+S_C <= R,      v_i = mu_i V_i/2,  v_B = mu_B V_B/2.
~~~
All terms on the left are nonnegative, and m_b is nonnegative, so 0 <= m_b <= epsilon.

## Orthogonal block geometry

Use n = omega/||omega|| and n' perpendicular in B. The B rotation preserves the completion formula because P and its diagonal weights are scalar on B. The identity ||omega||^2 = 1-m0-||z||^2 gives ||omega||^2 >= 1-m. Averaged row and column squares of L at i give L_ii^2+V_i/2 <= m0. At n the contribution from i is ||omega||^2+|n^T z|^2. The remaining squared terms bound L_nn^2+(L_nn'^2+L_n'n^2)/2 by m. Therefore the skew part A_a of L_BB has norm at most sqrt(m). At n' the averaged contribution from i is |n'^T z|^2, and the contribution from n is at most m. The remaining cost of the J entries and the row and column defects at n' is at most R max(1/mu_B,1/(2rho_B),1/(2gamma_B)). Thus L_n'n'^2 is at least
~~~
T = 1-||z||^2-m-R max(1/mu_B,1/(2rho_B),1/(2gamma_B)).
~~~

For v=n or n', the mixed row and column inner products at i,v, after averaging and restricting the sums to E, equal ||omega||(L_ii<v,n>+v^T A_s n)-v^T A_a z, where A_s is the symmetric part of L_BB. The omitted J contribution in absolute value is at most sqrt(V_i V_B)/2. Bound this by min(R/(2sqrt(mu_i mu_B)),sqrt(mR/mu_B)) using the shared cost for its first term and V_i<=2m for its second. For the total mixed inner products, the PSD row and column defects give an absolute upper bound R max(1/(4sqrt(rho_i rho_B)),1/(4sqrt(gamma_i gamma_B))). For example the row contribution is at most (rho_i defect_ii+rho_B defect_vv)/(4sqrt(rho_i rho_B)) after the average. The same argument applies to the column contribution, and the two weighted sums share R. The term v^T A_a z has absolute value at most sqrt(m)||z||. These bounds, after division by ||omega||, give a common upper bound e_s for |L_ii+L_nn| and |(A_s)_n'n|.

The B trace coefficient is b_t = sqrt(t(1-t)), and Delta = sqrt(r(1-r))-b_t >= 0 since t<r<1/2. The diagonal entries of the completion now give
~~~
|tr(P_E H_EE)| >= b_t sqrt(T)-Delta sqrt(m)-b_t e_s.
~~~
To estimate the least singular value of H_EE, use c^2 = (1-p_i p_B+sqrt(dr))/2 and e^2 = (1-p_i p_B-sqrt(dr))/2. The off-diagonal form from the completion in the i,B pairs is c omega plus or minus e z. In the i,n block the off-diagonal entry is at least c||omega||-e||z||, and the absolute trace is at most (sqrt(d)-sqrt(r))sqrt(m)+sqrt(d)e_s. For a symmetric 2x2 matrix the smaller absolute eigenvalue is bounded below by the absolute off-diagonal entry less half the absolute trace. The absolute n' diagonal of H is at least sqrt(d T). The coupling to n' has Euclidean norm at most sqrt(e^2||z||^2+d e_s^2), which bounds the operator norm of the perturbation that restores these off-diagonal entries. The smaller block floor less this norm gives a positive g <= sigma_min(H_EE) in every accepted band. The checker keeps g <= 1.

## Sharp joint bound for the two remaining costs

Average the cap for both signs of K to get the PSD matrix S_* = I-H^2-K^T K. Write y = ||H_EJ||_F and tau = ||U_E||_F^2. The inequality U^T H^2 U <= (ell/2) I gives ||HU||_F <= sqrt(ell). Projection to E and the reverse triangle inequality give g sqrt(tau) <= sqrt(ell)+y, using ||U_J||_op <= 1.

For each coordinate j, restrict the all-product cap to y=e_j, then take the two-column Gram of P e_j and (H+K)e_j. The identity upper-bounds this Gram. Averaging its PSD deficit with the corresponding deficit for H-K gives p_j^2 H_jj^2 <= d_j(S_*)_jj. Consequently H_jj^2 <= d_j((S_*)_jj+H_jj^2), including d_j=0. Cauchy-Schwarz on the J trace and p_j^2 <= 1 give
~~~
|tr(P_J H_JJ)|^2 <= D sum_(j in J) ((S_*)_jj+H_jj^2)
                  = D [ell+(1-ell/2)tau-y^2-2H_12^2]
                  <= D [ell+g^(-2)(sqrt(ell)+y)^2-y^2].
~~~
The exact middle identity uses ||U_J||_F^2 = 2-tau. Also, the completion under squared Cauchy-Schwarz bounds H_jk^2 by (1-p_j p_k)(L_jk^2+L_kj^2)/2. Thus y^2 <= G(R-ell) with G = max((1-j_*p_i)/mu_i,(1-j_*p_B)/mu_B).

The last trace bracket is nondecreasing in y>=0 because g<=1. Substitute y = sqrt(G(R-ell)) and write v = (sqrt(ell),sqrt(R-ell)). The result is the quadratic form v^T M v with ||v||^2=R and
~~~
M = [[1+g^(-2),        sqrt(G)*g^(-2)],
     [sqrt(G)*g^(-2),  G*(g^(-2)-1)  ]].
~~~
Therefore |tr(P_J H_JJ)|^2 <= D R lambda_max(M). This is the best scalar coefficient for that cost relaxation. For R>0 and G>0 the top unit eigenvector has nonnegative coordinates because the off-diagonal entry is positive. Taking v equal to that vector times sqrt(R) and saturating the y cap attains the Rayleigh coefficient for the scalar quadratic form. This sharpness concerns the cost relaxation. The geometric inequalities used to reduce to it still have slack in general.

## Upper compression contradiction and directed verification

Suppose Gamma_2 <= (Lambda+1/125) I. Its two diagonal deficits are A+D and B0-D-x0 with A=1-k-s^2+1/125 and B0=k-h-s^2+1/125. Hence 0 <= D <= B_+ and |C|^2 <= (A_++D)(B_+-D), where A_+ and B_+ are outward coordinate bounds. The checker verifies A_+>B_+>0 so the product decreases with D. In a band [D_lo,D_hi] its outward ceiling uses D_lo. A feasible point must satisfy |tr(P_E H_EE)| <= |C|+|tr(P_J H_JJ)|.

The arithmetic bisects the given leaf at t=113484800000/838860800000, with both slabs closed. For each slab the endpoint derivative guards prove F increasing in r and decreasing in t. Let E0 be the slab upper bound on epsilon. The cost rectangles bisect [0,B_+] x [0,1] in (D,f), where f=m_b/epsilon, with shared boundaries in both children. Use R <= (1-f_lo) E0, ||z||^2 <= f_hi E0/(2 sqrt(dr)_lo), and m <= f_hi E0/(h_lo+E0) from m=f epsilon/(h+epsilon). Every radical is enclosed by integer square roots on a 10^-12 grid. The Rayleigh coefficient uses the exact formula (M11+M22+sqrt((M11-M22)^2+4 M12^2))/2 with upward rounding and an additional check of the resulting 2x2 PSD deficit. Lower and upper interval substitutions are given in the embedded checker.

All 103 terminal rectangles satisfy the strict trace contradiction with margin greater than 1/1000000. The global minimum of their outward rational margins lies in [5222309,5222310]/10^12. The 60 and 43 rectangles cover their respective closed cost domains and the two slabs cover the indivisible tagged leaf. The contradiction uses only the ordinary trace, the collision-frame constraints above, and the relaxed upper compression.

The scoped replay authenticates the joined source receipts and original exit files, streams the existing leaf data, and removes only the newly certified tag in the contingent calculation. Its transfer is one leaf of coordinate volume 1/17592186044416 and root fraction 1/2199023255552. The resulting potential counts are 34274 residual and 177417 excluded in the joined-port ledger. Integration is root-owned and the global inclusive threshold remains open.
