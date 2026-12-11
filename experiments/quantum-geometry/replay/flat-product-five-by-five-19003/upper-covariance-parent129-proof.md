# Upper coefficient covariance on closed R115 parent 129

The replay uses the [inherited geometry](upper-frobenius-parent127-proof.md) in the common collision frame.

Let S denote the sum of the leading five raw eigenvalues of the real PSD Gram, with zero padding, and assume S >= 19003/1000. Use the real product cap, the common collision frame and contraction completion, the rank-two skew representation and the coefficient-space orthonormality of the two slices in the authenticated geometry excerpt. Specifically set P=diag(p1,p2,sqrt(1-r),sqrt(t),sqrt(t)), W=H+K, J={1,2}, E={3,4,5}. Use q=||P||_F^2, w2=||W||_F^2, C=tr(PH), Gamma_2=[[q,C],[C,w2]], and Lambda=4-s^2. The ordinary coefficient trace bound gives S <= q+w2+3 Lambda, so x0=q+w2-7-h >= 0 for h=3/1000+3s^2. The physical coefficient covariance compresses to Gamma_2 <= Lambda I. Test the weaker premise Gamma_2 <= (Lambda+1/125) I.

Set D=2-p1^2-p2^2 and k=2t-r, so q=3+k-D. The shifted PSD deficit has diagonal entries a0+D and b0-D-x0, where a0=1-k-s^2+1/125 and b0=k-h-s^2+1/125. If A and B are the checker's outward upper bounds for a0 and b0, the PSD diagonals give 0<=D<=B. Positivity of both true deficits and x0>=0 give
    |C|^2 <= (A+D)(B-D) = M-wD-D^2,  M=AB,  w=A-B>0.
This step uses upper compression without a lower coefficient eigenvalue floor.

For T_E=tr(P_E H_EE) and T_J=tr(P_J H_JJ) we have C=T_E+T_J. The authenticated completion and averaged product estimates give T_E in absolute value at least the recorded floor and |T_J|^2 <= D(R-x0)(1+(1+G)/g^2). Here R is the remaining completion budget, g is the lower bound for the smallest singular value of H_EE, and G controls the coupling H_EJ. Their definitions and geometric proof are included in the inherited excerpt. That proof depends on the displayed coordinate and band guards. Those guards are checked on the entire parent 129 with fresh enclosures. For D in a band [u,v] the checker computes V >= R(1+(1+G)/g^2). It uses f=m_b/(F-h) in [0,1] and the nonnegative budgets of the inherited proof. In a cost band [f_lo,f_hi], the bounds are R <= (1-f_lo) eps_hi, m=m_b/F <= f_hi eps_hi/(eps_hi+h_lo), and ||z||^2 <= f_hi eps_hi/(2 alpha) with alpha <= sqrt((1-t)r). The signs of the F derivatives follow from the two sums of square roots being strictly greater than 2. All square roots in the checker are rounded outward by integer square roots on the 10^12 grid.

For any positive rational eta, Young's inequality gives
    |T_E|^2 <= (1+eta)|C|^2 + (1+1/eta)|T_J|^2
             <= gamma (M-D^2) + beta D,
    gamma=1+eta, beta=(1+1/eta)V-gamma*w.
The first step follows from the triangle inequality and (sqrt(eta)|C|-|T_J|/sqrt(eta))^2 >= 0. The last expression is a concave quadratic. On [u,v] it is maximized at D*=min(v,max(u,beta/(2 gamma))). Each band uses eta=V/w and the directed upper square-root of V d_mid/((A+d_mid)(B-d_mid)) for d_mid=(u+v)/2. The denominator is strictly positive since d_mid<B. Each weight gives a separate valid upper bound uniformly on the band. Taking their minimum preserves the bound. This detector retains the -D^2 term and maximizes a rational quadratic obtained from Young's inequality.

The 16 by 16 closed bands cover [0,B] times [0,1]. The directed lower floor minus the directed square-root of the smaller Young cap is strictly greater than 1/2000 in every band. Its exact minimum is in [564321355,564321356]/10^12 at zero-based band (0,15). The square of the directed floor minus the smaller Young cap is also strictly positive, with its minimum in [365524568,365524569]/10^12 at the same band. The single-weight eta=V/w control has 22 nonpositive bands and a minimum in [-13490386224,-13490386223]/10^12 at (15,6). The two-weight inequality therefore supplies the strict contradiction. Under the premises lambda_max(Gamma_2)>4-s^2+1/125 on the whole closed box, which excludes the parent under the physical upper compression at the inclusive score.

The portable replay moves tags 539, 540, 541, 550, 551, and 556 in native order. The post-parent127 ledger has 34,260 residual and 177,431 excluded leaves. The extension has 34,254 residual and 177,437 excluded leaves, with first residual tag `(147, "")`.
