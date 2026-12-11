# Rank-two compression outside the common-deficit band

Let the ambient Gram be real symmetric and PSD on R^5 tensor R^5 with the unit product cap. Let S be the sum of its five largest raw eigenvalues with multiplicity and zero padding. Assume S >= 19003/1000 and use the recorded collision premises in this leading-five factor. The pair is coefficient-orthonormal in one common full physical SVD frame. Write P = diag(p1,p2,sqrt(1-r),sqrt(t),sqrt(t)) and W = H+K with H symmetric and K skew of rank at most two. Use both product-cap signs and the single real contraction L from the completion identity. With ell = 2-||K||_F^2 in [0,2), use K^T K = (1-ell/2) UU^T with U^T U = I_2. The symmetric and skew parts are Frobenius-orthogonal.

Write Lambda = lambda_1 = 4-s^2, h = 3/1000+3s^2, c0 = 43/2000, k = 2t-r, and D = 2-p1^2-p2^2. The compressed covariance is Gamma = [[q,C],[C,w2]], where q = 3+k-D, w2 = ||W||_F^2, and C = tr(PH). Extend the coefficient pair to an orthonormal basis of the five-space. If T_perp is the sum of the other three diagonal energies, then S = tr Gamma + T_perp, with T_perp <= 3 Lambda. The common trace slack is x = tr Gamma-7-h = (S-19003/1000)+(3 Lambda-T_perp) >= 0. This argument uses the trace of the same pair and is invariant under an orthogonal change of its coefficient basis.

## Lower compression and the same trace slack

The pinned R101 capped-pencil cutoff gives lambda_5 <= 5128/1721 < 3 whenever lambda_4 >= 7957/2000. Here lambda_5 >= S-4 Lambda >= 3+3/1000+4s^2 > 3. Thus lambda_4 < 4-c0 and lambda_5 >= S-3 Lambda-lambda_4 > mu = 3+h+c0. Compress the full leading-five covariance to obtain Gamma > mu I. Its first diagonal gives D < Q = k-h-c0. Its determinant gives
\[
 |C|^2 < (Q-D)(1-k-c_0+D+x).
\]
Both factors use the same pair. The diagonal-only relaxation admits the exact control below.

Use F = sqrt((1-t)r)-sqrt(t(1-r))-(r-t), epsilon = F-h, ell = 2-||K||_F^2, m_b = F m0+2 sqrt((1-t)r)||z||^2, R = epsilon-m_b, m0 = 1-(||L_Bi||^2+||L_iB||^2)/2, and z = (L_Bi-L_iB^T)/2, where i=3 and B={4,5}. The pinned completion inequality gives x+ell+mu_i V_i/2+mu_B V_B/2+S_R+S_C <= R on its positivity guards. In particular 0 <= x <= R <= epsilon and tr Gamma <= 7+F. Throughout a band with 0 < h < F, f=m_b/epsilon belongs to [0,1].

For J={1,2}, E={3,4,5}, set T_I=tr(P_I H_II). The same-frame estimates give C=T_E+T_J, |T_E| >= floor and |T_J|^2 <= D B_g (R-x), where B_g=1+(1+G)/g^2 and g,G are the lower singular and cross-block bounds of the geometry kernel. Consequently a necessary trace bound, on the guards with b=1-k-c0+D>=0, is
\[
 |T_E| \le \max_{0\le x\le R}
 \left[\sqrt{(Q-D)(b+x)}+\sqrt{D B_g(R-x)}\right].
\]
This retains the same x in the covariance and the leading trace cost. For u=Q-D and v=D B_g with u+v>0, the maximizer is the clamp of (u R-v b)/(u+v) to [0,R]. To see this, differentiate in the interior with positive radicands, where the derivative vanishes at that fraction and concavity places a boundary maximum at the nearer endpoint if needed. The formula extends by continuity when either coefficient is zero, and the maximum is zero when both are zero. The weaker upper bound sqrt(u(b+epsilon))+sqrt(D B_g R) follows by bounding the two summands directly. The certificate uses this weaker bound.

## Exact whole-cell evaluation

The authenticated post-357 and post-tag52768 residuals contain tag (34466, empty suffix) with R115 parent 4350. Its closed (s,t,r) box is [25/512,1601/32768] x [77/512,2465/16384] x [6031/32768,377/2048]. Its s upper endpoint lies 47/32768 below the R147 neighborhood hull. The whole cell also has the scalar shifted diagonal-deficit ceiling b_shift=2t-r-3/1000-4s^2+1/80 at least 3914142979/33554432000, above the former common ceiling 15235059/131072000. That comparison concerns the two ceilings on D. The positivity and upper bound on D in this proof come from the lower compression.

Let B_box=2791809/32768000 enclose Q from above and A_box=55240557280381/64000000000000 enclose 1-k-c0+epsilon from above. The determinant upper bound becomes (B_box-D)(A_box+D). The replay covers [0,B_box] x [0,1] with the two equal closed halves on each axis. On each band the pinned geometry gives a rational floor and V >= B_g R. At the band's D midpoint d0, let p be a positive outward upper root of (B_box-d0)(A_box+d0). For Q_det(D)=(B_box-D)(A_box+D), use sqrt(Q_det(D)) <= (p+Q_det(D)/p)/2 and drop the remainder -(D-d0)^2/(2p). The result is an affine majorant intercept-slope*D. The slope is positive. Adding sqrt(V D) gives a concave function with its maximum at the clamp of V/(4 slope^2) to the band. Directed rounding and an independent squared sign check give a minimum floor-minus-cap bracket [37205298652,37205298653]/10^12, strictly above 37/1000. The strict margin applies on all shared band and cell faces.

At the cell midpoint the scalar control D=x=0, q=204261/65536, w2=2090243285111/536870912000 and C=1/2 passes the individual lower and physical upper diagonal caps, positive covariance, and the joint trace interval. Its lower-compression determinant is -776920711833765593/4398046511104000000. The control concerns the stated scalar relaxation.

The R101 cutoff applies to the ambient pencil by its geometric argument. Its auxiliary coefficient directions may differ from the local pair. The cutoff is a bound on the same ordered spectrum. All deficits, contractions and traces in the local argument refer to the single physical frame of the selected pair.

The exclusion applies at the inclusive score 19003/1000 to the selected same-frame collision triples in the entire closed cell, under the pinned physical and ambient premises. The global inclusive threshold remains open.
