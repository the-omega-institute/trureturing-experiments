# Upper compression on closed R115 parent 127

The coordinate denominator is 838860800000. The closed parent endpoints in order (s_lo,s_hi,t_lo,t_hi,r_lo,r_hi) are (37785600000,37888000000,124108800000,124313600000,147763200000,147865600000). At inclusive score 19003/1000 the following local premises force the two-coefficient covariance to have largest eigenvalue strictly above 4-s^2+1/125. Its physical upper bound excludes the entire closed parent. Tag (538,""), address 100110, is the parent's only leaf in the joined R134 residual.

## Exact premises

Start with a real PSD Gram on R^5 tensor R^5 with unit cap on every real unit product vector. Let S be the sum of its leading five raw eigenvalues, with multiplicities and zero padding. Use the inherited collision frame for S >= 19003/1000. P and W correspond to two orthonormal directions in the leading-five coefficient space, with the same left and right frame for the representations below. Orthonormality is in coefficient space. Set J={1,2}, i=3, B={4,5}, E={3,4,5}, and use

```
P = diag(p1,p2,p_i,p_B,p_B), 0 <= p1,p2 <= 1,
p_i = sqrt(1-r), p_B = sqrt(t), d=1-t,
W = H+K, H^T=H, K^T=-K,
K^T K = (1-ell/2) U U^T, U^T U=I_2, 0 <= ell = 2-||K||_F^2 < 2.
```

Require the product inequality for every real x,y and both signs.

```
(x^T P y)^2+(x^T (H ± K)y)^2 <= ||x||^2 ||y||^2.
```

The minus sign follows from transpose. Require one real contraction L with

```
2 H_jk = sqrt((1-p_j)(1+p_k)) L_jk + sqrt((1-p_k)(1+p_j)) L_kj
```

for all j,k. Set Lambda=4-s^2=lambda_1, h=3/1000+3s^2, k=2t-r, D=2-p1^2-p2^2, q=||P||_F^2=3+k-D, w2=||W||_F^2, C=tr(PH), and x0=q+w2-7-h. The ordinary score bound S <= q+w2+3 Lambda gives x0>=0. The physical covariance is Gamma_2=[[q,C],[C,w2]] and its upper bound Gamma_2 <= Lambda I follows by compression of the coefficient covariance. Assume Gamma_2 <= (Lambda+delta)I with delta=1/125 for the contradiction.

## Completion estimates

Put a=L_Bi, b=(L_iB)^T, omega=(a+b)/2, z=(a-b)/2, m0=1-(||a||^2+||b||^2)/2. Define

```
F = sqrt(dr)-sqrt(t(1-r))-(r-t), eps=F-h,
m_b=F m0+2sqrt(dr)||z||^2, m=m_b/F, R=eps-m_b.
```

For d_j=1-p_j^2 let rho_j=(d_j+1-p_j)/2 and gamma_j=(d_j+p_j-1)/2. Let S_R=tr(diag(rho)(I-LL^T)), S_C=tr(diag(gamma)(I-L^TL)). Denote by V_i,V_B the summed squared Frobenius norms of the two directed blocks joining J to i and J to B, respectively. The shifted compression will give D<=B_+ and the arithmetic checks B_+<min(t,r,1/2). For an upper bound u>=D in this range put j_*=sqrt(1-u) and use the positive penalties

```
mu_i=(j_* p_i-sqrt(ur))(1-j_* p_i-sqrt(ur)),
mu_B=(j_* p_B-sqrt(ud))(1-p_B-sqrt(ud)).
```

Squaring the completion gives the total weighted contribution 5-q-S_R-S_C plus the pair corrections. For j<k the correction is

```
 (sqrt(d_j d_k)-p_j p_k)(1-sqrt(d_j d_k)-p_j p_k)
       * (L_jk^2+L_kj^2)/2 - sqrt(d_j d_k)(L_jk-L_kj)^2/2.
```

This follows by extracting the displayed difference square from 2H_jk^2. The remaining base coefficients are rho_j+gamma_k for L_jk^2 and rho_k+gamma_j for L_kj^2. The diagonal base coefficient is d_j. For the i,B block the total correction is F(1-m0)-2sqrt(dr)||z||^2. The B,B pair is nonpositive since d+t=1. The J,J correction is nonpositive since d_j+d_k<1 and sqrt(d_j d_k)+p_j p_k<=1. The J,i and J,B corrections are bounded above by the negative penalties times the respective directed squared norms divided by 2. For J,i use that sqrt(1-v)p_i+sqrt(rv) is increasing for 0<=v<=u<r. For J,B use p_j<=1. Since ||H||_F^2=5-q+h+x0+ell, the result is

```
x0+ell+mu_i V_i/2+mu_B V_B/2+S_R+S_C <= R.
```

The coordinate checks give 0<h<F<=2sqrt(dr). All terms on the left are nonnegative, so 0<=m_b<=eps, m<1 and m0+||z||^2<=m. Therefore ||omega||^2>=1-m and there is a unit n along omega. Choose n' perpendicular to n in B. Rotating B preserves the completion and the scalar weights on B. Averaging row and column squared norms at i gives L_ii^2+V_i/2<=m0. At n the averaged i contribution is ||omega||^2+|n^Tz|^2. It follows that L_nn^2+(L_nn'^2+L_n'n^2)/2<=m, and that the skew part A_a of L_BB has norm at most sqrt(m). Averaging at n' and using the shared budget for the J blocks and row and column defects gives

```
 L_n'n'^2 >= T = 1-||z||^2-m-R max(1/mu_B,1/(2rho_B),1/(2gamma_B)).
```

For v=n or n', the average of the mixed row and column inner products at i,v restricted to E equals ||omega||(L_ii<v,n>+v^T A_s n)-v^T A_a z, with A_s the symmetric part of L_BB. The omitted J contribution is bounded by sqrt(V_i V_B)/2, hence by min(R/(2sqrt(mu_i mu_B)),sqrt(m R/mu_B)). PSD row and column defect minors bound the average of the full mixed inner products in absolute value by R max(1/(4sqrt(rho_i rho_B)),1/(4sqrt(gamma_i gamma_B))). For example the averaged row term is bounded by the sum of the two weighted row deficits divided by 4sqrt(rho_i rho_B). The row and column weights consume the same budget. With the bound sqrt(m)||z|| on |v^T A_a z|, division by sqrt(1-m) bounds both |L_ii+L_nn| and |(A_s)_n'n| above by e_s, where

```
e_s = (R max(1/(4sqrt(rho_i rho_B)),1/(4sqrt(gamma_i gamma_B)))
       + min(R/(2sqrt(mu_i mu_B)),sqrt(m R/mu_B)) + sqrt(m)||z||)/sqrt(1-m).
```

Put T_E=tr(P_E H_EE), b_t=sqrt(t(1-t)) and Delta=sqrt(r(1-r))-b_t>=0. The diagonal completion gives |T_E| >= b_t sqrt(T)-Delta sqrt(m)-b_t e_s for T>0. Put c^2=(1-p_i p_B+sqrt(dr))/2 and e^2=(1-p_i p_B-sqrt(dr))/2. In the i,n block the off-diagonal entry is at least c sqrt(1-m)-e||z||, and the absolute trace is at most (sqrt(d)-sqrt(r))sqrt(m)+sqrt(d)e_s on this coordinate range. The smaller absolute eigenvalue of a symmetric 2x2 matrix is bounded below by its absolute off-diagonal entry less half its absolute trace. The n' diagonal has magnitude at least sqrt(dT). The perturbation restoring the two off-diagonal couplings to n' has operator norm at most sqrt(e^2||z||^2+d e_s^2). This gives the certified singular floor g in the checker, with 0<g<=1.

## Sufficient condition with one common deficit

Let y=||H_EJ||_F. The squared completion coefficients give y^2 <= G(R-x0-ell), where G=max((1-j_*p_i)/mu_i,(1-j_*p_B)/mu_B). Indeed H_jk^2 <= (1-p_jp_k)(L_jk^2+L_kj^2)/2, and the two penalties share the budget.

The two product cap signs imply S_*=I-H^2-K^TK >=0 by dropping the P term and averaging the bounds on (H±K)^T(H±K). Compress to U to get ||HU||_F^2<=ell, and project to E to get g||U_E||_F<=sqrt(ell)+y. This uses ||U_J||_op<=1. For y_fixed=e_j the two-column Gram of P e_j and (H±K)e_j is at most I_2. Averaging its PSD deficits gives p_j^2 H_jj^2 <= d_j (S_*)_jj. Thus H_jj^2 <= d_j((S_*)_jj+H_jj^2), and zero d_j forces H_jj=0. Cauchy-Schwarz with sum_J p_j^2 d_j<=D then gives, for T_J=tr(P_J H_JJ) and tau=||U_E||_F^2,

```
 |T_J|^2 <= D [ell+(1-ell/2)tau-y^2-2H_12^2]
         <= D [ell+g^(-2)(sqrt(ell)+y)^2]
         <= D (R-x0) (1+(1+G)/g^2).
```

The bracket identity follows by summing (S_*)_jj+H_jj^2 on J, using ||U_J||_F^2=2-tau. The last step uses Cauchy-Schwarz on the two square roots sqrt(ell) and sqrt(R-x0-ell). Thus any outward V>=R(1+(1+G)/g^2) bounds |T_J|<=sqrt(VD) throughout a band.

From the PSD compression, q and w2 have shifted deficits A+D and B0-D-x0 with A=1-k-s^2+delta, B0=k-h-s^2+delta. Let A_+,B_+ be outward upper bounds for A,B0 with A_+>B_+>0. The two PSD diagonals and determinant give D<=B_+ and |C|^2 <= (A_++D)(B_+-D). Write M=A_+ B_+, w=A_+-B_+. Dropping -D^2 gives the affine squared cap |C|^2<= M-wD. Retaining the same D in both trace bounds yields
```
 |T_E|=|C-T_J| <= sqrt(M-wD)+sqrt(VD).
```
For V>0 on a closed band [Dlo,Dhi], the right side attains its maximum at
```
 D_c = min(Dhi, max(Dlo, M V/(w (w+V)))).
```
The function is concave. Its derivative vanishes at M V/(w(w+V)), as can be seen by equating sqrt(V)/sqrt(D) to w/sqrt(M-wD). The case V=0 has maximum at Dlo. The derivative argument extends to D=0 by continuity, and M-wD>=B_+^2 on the stated range. Therefore a lower bound on |T_E| strictly greater than sqrt(M-w D_c)+sqrt(V D_c) suffices to exclude that entire band.

Divide [0,B_+] and [0,1] each into 16 equal closed bands for D and f=m_b/eps. On each use R<=(1-flo)eps_hi, m<=fhi eps_hi/(eps_hi+h_lo) and ||z||^2<=fhi eps_hi/(2 sqrt(dr)_lo). The upper/lower bounds on F use monotonic increase in r and decrease in t. The checker verifies both derivative signs using respectively sqrt((1-t)/r)+sqrt(t/(1-r))>2 and sqrt(r/(1-t))+sqrt((1-r)/t)>2. Every square root is directed by integer square roots at scale 10^12. The 256 exact margins all exceed 1/2000. The minimum lies in [680978531,680978532]/10^12 at zero-based band (0,15). The separate-endpoint trace sum with the same geometric data has minimum in [-1857620770,-1857620769]/10^12 on these bands. This is a comparison of outgoing enclosure tests.

## Rational independence on the local pencil premises

Use s=2955/65536, u_i=1087391/10^7 and u_B=3027561/10^7. For each u define v=(1-u^2)/(1+u^2), w=2u/(1+u^2), and p=v^2-w^2. Set p_i,p_B this way and sqrt(r)=2v_i w_i, sqrt(d)=2v_B w_B, t=p_B^2. These rational coordinates are strictly inside tag 538.

First set p1=p2=1, K e1=e2, K e2=-e1, and K zero on E. Write a=720549/10^6, b=923049/10^6. The only nonzero entries of H are H_34=H_43=a and H_55=b. Use L=I on J, a/(w_i v_B+w_B v_i) times the swap on coordinates 3,4, and b/sqrt(d) on 5. This implements the completion and is a contraction. For alpha^2+beta^2=1, alpha P+beta W is orthogonal on J. On coordinates 3,4, the two diagonal entries of I minus the pencil are positive and its determinant is
```
 (p_i p_B+a^2) alpha^2 - (p_i+p_B) alpha +1-a^2.
```
Its leading coefficient is positive and its discriminant is strictly negative. Replacing alpha,beta by their negatives gives the other spectral bound. The last coordinate is bounded by sqrt(t+b^2)<1. The circle pencil is therefore contractive for every alpha,beta, which gives the all-product cap by the duality of the Euclidean norm. The trace slack x0 is positive. At delta=1/125 the shifted compression diagonals are positive and the determinant lies in [-23660226716,-23660226715]/10^12.

For the opposite implication keep E, K and p1 as before. Set p2=1023/1025, H_22=-64/1025, L_22=-1. The decrease in q equals the increase in w2, which preserves x0. The completion and skew premises hold. The unshifted compression is positive in both deficits with determinant in [5741021770,5741021771]/10^12. The product cap fails with y=e2 and x=W e2/||W e2|| since ||W e2||^2=1054721/1050625>1. These exact witnesses concern the reduced local pencil assumptions. The collision-frame reduction is an inherited premise of the ambient application.

## Scope

On the branch applying the separately certified R129 trio and parents 118 and 124 to joined R134, (538,"") is the first remaining tag. The transfer is one leaf, of coordinate volume 1/17592186044416 and root fraction 1/2199023255552. The standalone joined R134 ledger and both contingent predecessor branches are recorded separately. The global inclusive threshold remains open. Integration is root-owned.
