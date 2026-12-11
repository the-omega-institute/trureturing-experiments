# Upper Frobenius exclusion for R115 parent 124

## Physical premises

Use a real positive semidefinite Gram on R^5 tensor R^5 with unit cap on every real unit product vector. Its score S is the sum of its leading five raw eigenvalues with multiplicities and zero padding. Assume S >= 19003/1000 and use the inherited leading-five collision frame for two orthonormal coefficient directions P and W. Write J={1,2}, i=3, B={4,5}, E={3,4,5} and

```
P = diag(p1,p2,p_i,p_B,p_B),  0 <= p1,p2 <= 1
p_i = sqrt(1-r), p_B = sqrt(t), d = 1-t
W = H+K, H^T=H, K^T=-K
K^T K = (1-ell/2) U U^T, U^T U=I_2, 0 <= ell = 2-||K||_F^2 < 2.
```

For all real x,y require (x^T P y)^2+(x^T (H+K)y)^2 <= ||x||^2||y||^2. Transposing x,y gives the H-K cap. Require one real contraction L such that for every j,k,

```
2H_jk = sqrt((1-p_j)(1+p_k)) L_jk + sqrt((1-p_k)(1+p_j)) L_kj.
```

Put Lambda=4-s^2=lambda_1, h=3/1000+3s^2, k=2t-r, D=2-p1^2-p2^2, q=||P||_F^2=3+k-D, w2=||W||_F^2, C=tr(PH), and x0=q+w2-7-h. The ordinary trace bound S<=q+w2+3Lambda gives x0>=0. The compression to the two coefficient directions is Gamma_2=[[q,C],[C,w2]] and the top eigenvalue of the full covariance gives Gamma_2 <= Lambda I. The argument temporarily relaxes that last condition to Gamma_2 <= (Lambda+delta) I for delta >= 0.

The grid denominator is 838860800000. Parent 124 has the closed integer endpoints (37785600000,37888000000,122470400000,122675200000,145715200000,145817600000), in order (s_lo,s_hi,t_lo,t_hi,r_lo,r_hi). The geometric lemma below is independent of this choice of box.

## Shared completion budget and bounds on E

Set a=L_Bi, b=(L_iB)^T, omega=(a+b)/2, z=(a-b)/2, and m0=1-(||a||^2+||b||^2)/2. Define

```
F = sqrt((1-t)r)-sqrt(t(1-r))-(r-t),
epsilon = F-h,  m_b = F m0+2sqrt((1-t)r)||z||^2,
m = m_b/F,  R = epsilon-m_b.
```

For d_j=1-p_j^2 take rho_j=(d_j+1-p_j)/2 and gamma_j=(d_j+p_j-1)/2. Define S_R=tr(diag(rho)(I-LL^T)), S_C=tr(diag(gamma)(I-L^TL)). Let V_i,V_B be the squared Frobenius norms summed over the two directed blocks from J to i or from J to B. Use a deficit cap u >= D with u<min(r,t,1/2), put j_*=sqrt(1-u), and require positive factors in

```
mu_i=(j_*p_i-sqrt(ur))(1-j_*p_i-sqrt(ur)),
mu_B=(j_*p_B-sqrt(ud))(1-p_B-sqrt(ud)).
```

The completion gives x0+ell+mu_i V_i/2+mu_B V_B/2+S_R+S_C <= R. To see this, the coefficient of L_jk^2 in the expansion of 2H_jk^2 for j<k is rho_j+gamma_k+g_jk/2 after extracting the term -sqrt(d_j d_k)(L_jk-L_kj)^2/2, where g_jk=(sqrt(d_j d_k)-p_j p_k)(1-sqrt(d_j d_k)-p_j p_k). Add the diagonal terms d_jL_jj^2. The rho and gamma terms sum to 5-q-S_R-S_C. The i,B correction is F-m_b, the B,B and J,J corrections are nonpositive, and the J,i and J,B corrections give the penalties. For the second J,i factor use the monotonic increase of p_i sqrt(1-v)+sqrt(rv) for v in [0,u] with u<r. For J,J, D<1 ensures sqrt(d_j d_k)<=p_j p_k, and Cauchy-Schwarz gives sqrt(d_j d_k)+p_j p_k<=1. The identity ||H||_F^2=5-q+h+x0+ell yields the budget.

Assume 0<h<F<=2sqrt(dr), positive rho_i,rho_B,gamma_i,gamma_B, and m<1. The budget and contraction imply 0<=m_b<=epsilon and ||omega||^2>=1-m. Choose n=omega/||omega|| and unit n' perpendicular to n in B. Rotating within B preserves P and the completion. The average row and column norms at i and n give L_ii^2+V_i/2<=m0<=m and L_nn^2+(L_nn'^2+L_n'n^2)/2<=m. In particular the skew part A_a of L_BB has operator norm <=sqrt(m). At n' the same average gives L_n'n'^2 >= T, where

```
T = 1-||z||^2-m-R max(1/mu_B,1/(2rho_B),1/(2gamma_B)).
```

For v=n,n', the average mixed row and column inner products at i,v, restricted to E, is ||omega||(L_ii<v,n>+v^T A_s n)-v^T A_a z, where A_s is the symmetric part of L_BB. The J contribution has absolute value at most sqrt(V_i V_B)/2, bounded by min(R/(2sqrt(mu_i mu_B)),sqrt(mR/mu_B)). The absolute average for the full columns and rows is bounded by R max(1/(4sqrt(rho_i rho_B)),1/(4sqrt(gamma_i gamma_B))) using PSD deficit minors and the shared budget. Thus both |L_ii+L_nn| and |(A_s)_n'n| are bounded by e_s, the sum of these two bounds and sqrt(m)||z|| divided by sqrt(1-m).

Put b_t=sqrt(t(1-t)), Delta=sqrt(r(1-r))-b_t>=0 for t<r<1/2, and T_E=tr(P_E H_EE). The diagonal completion gives |T_E|>=b_t sqrt(T)-Delta sqrt(m)-b_t e_s when T>0. Let c^2=(1-p_i p_B+sqrt(dr))/2 and e^2=(1-p_i p_B-sqrt(dr))/2. The i,n block of H has positive off-diagonal lower bound whenever c sqrt(1-m)-e||z||>0. Its absolute trace is at most (sqrt(d)-sqrt(r))sqrt(m)+sqrt(d)e_s on the checked range r<d. The absolute eigenvalues of a symmetric 2x2 matrix are bounded below by its absolute off-diagonal minus half its absolute trace. Combine that floor with the n' diagonal floor sqrt(dT) and subtract the coupling bound sqrt(e^2||z||^2+d e_s^2) for the perturbation restoring i,n' and n,n'. This yields g <= sigma_min(H_EE), required to satisfy 0<g<=1.

## Reusable weighted trace inequality

Write y=||H_EJ||_F, tau=||U_E||_F^2, and T_J=tr(P_J H_JJ). Cauchy-Schwarz on the completion coefficients gives H_jk^2 <= (1-p_jp_k)(L_jk^2+L_kj^2)/2. Thus y^2 <= G(R-x0-ell) with G=max((1-j_*p_i)/mu_i,(1-j_*p_B)/mu_B). Averaging the two product cap signs gives S_*=I-H^2-K^TK positive semidefinite. Compressing S_* to U gives ||HU||_F^2<=ell. Project to E and use ||U_J||_op<=1 to obtain g sqrt(tau)<=sqrt(ell)+y.

For y_fixed=e_j in the product cap, the two-column Gram of P e_j and (H+K)e_j is at most I_2. Average its deficit with the corresponding H-K deficit, and take its 2x2 determinant to get p_j^2 H_jj^2 <= d_j(S_*)_jj. Equivalently H_jj^2 <= d_j((S_*)_jj+H_jj^2). Terms with d_j=0 have H_jj=0. Apply Cauchy-Schwarz to the weighted trace terms p_j sqrt(d_j) and H_jj/sqrt(d_j) after omitting terms with d_j=0. Since sum_J p_j^2 d_j = D-sum_J d_j^2 <= D(1-D/2), the result is

```
|T_J|^2 <= D(1-D/2) [ell + (1-ell/2)tau - y^2 - 2H_12^2].
```

The bracket is the sum over J of (S_*)_jj+H_jj^2, by ||U_J||_F^2=2-tau. Discard 2H_12^2 and replace (1-ell/2)tau by its upper bound (sqrt(ell)+y)^2/g^2. The resulting bracket is nondecreasing in y>=0 for 0<g<=1. On substituting y=sqrt(G(R-x0-ell)) it becomes a quadratic form in (sqrt(ell),sqrt(R-x0-ell)), a vector with squared length R-x0. Its matrix is

```
M = [[1+g^(-2),        sqrt(G) g^(-2)],
     [sqrt(G) g^(-2),  G(g^(-2)-1)]].
```

Consequently |T_J|^2 <= D(1-D/2)(R-x0) lambda_max(M). The matrix is the joint cost estimate used on R133 row 8390, and the weighted trace factor and explicit x0 debit strengthen it here. The proof uses product-cap constraints before applying any spectral compression.

## Compression and finite certificate

With delta>=0, the deficits of (Lambda+delta)I-Gamma_2 are 1-k-s^2+delta+D and k-h-s^2+delta-D-x0. The two diagonal tests and the determinant give

```
0 <= D <= B_+,
|C|^2 <= (A_++D)(B_+-D),
A_+ = 1-k_lo-s_lo^2+delta,    B_+ = k_hi-h_lo-s_lo^2+delta.
```

For A_+>B_+>0 the product decreases on [0,B_+]. The tail is necessary because C=T_E+T_J, so |T_E|<=|C|+|T_J|. On each closed band the checker compares the lower bound on |T_E| with the sum of the two upper bounds.

The checker uses ten equal closed intervals each on [0,B_+] for D and on [0,1] for f=m_b/epsilon. On a band, bound R by (1-f_lo)epsilon_hi, m by f_hi epsilon_hi/(epsilon_hi+h_lo), and ||z||^2 by f_hi epsilon_hi/(2sqrt(dr)_lo). The D contribution to the weighted J bound uses D_hi(1-D_hi/2) because the weight increases on [0,1]. The covariance contribution uses D_lo. Positive rational derivative guards imply F increases in r and decreases in t, and the checker uses an upward ceiling for lambda_max(M) with a direct PSD check of its deficit. The square roots are directed by integer square roots on a denominator of 10^12.

For delta=1/200 on parent 124 all 100 margins exceed 1/2500. The minimum lies in [440901012,440901013]/10^12, at band (0,9). Thus product geometry and ordinary trace force lambda_max(Gamma_2)>Lambda+1/200 on the entire closed parent. The actual coefficient bound yields the exclusion. At the same shift the parent 121 crude inequality on this grid has a negative minimum outward margin in [-115760052,-115760051]/10^12. At shift 1/1000 that crude inequality alone verifies parent 124, with minimum in [6345794649,6345794650]/10^12. Replaying the parent 121 control at 1/1000 recovers [6685641849,6685641850]/10^12. The numerical obstruction uses only the stated frame, completion, rank-two skew, product cap, ordinary trace, and upper compression.

## Two rational independence witnesses in tag 533

Let v=(1-u^2)/(1+u^2), w=2u/(1+u^2), p=v^2-w^2 and use u_i=107896/10^6, u_B=303509/10^6, s=2955/65536. This gives p_i,p_B, sqrt(r)=2v_i w_i and sqrt(d)=2v_B w_B. Set K e1=e2 and K e2=-e1 with K zero on E, H_34=H_43=a=720349/10^6 and H_55=b=924106/10^6. On (3,4) take L to be the swap multiplied by a/c with c=w_i v_B+w_B v_i. On 5 use L_55=b/sqrt(d). The coordinates are strictly inside the first selected tag 533.

In the first witness p1=p2=1, H_JJ=0 and L_JJ=I_2. The circle pencil alpha P+beta W with alpha^2+beta^2=1 is orthogonal on J. On (3,4) the two diagonal deficits for I minus the pencil are positive, and the determinant equals (p_i p_B+a^2)alpha^2-(p_i+p_B)alpha+1-a^2. It is positive since its leading coefficient is positive and its discriminant is strictly negative. Applying the same argument after replacing alpha,beta by their negatives gives the other spectral bound. The tail satisfies t+b^2<1. Maximization over the circle gives the all-product cap. The contraction implements H and the exact shared budget holds with equality. The ordinary trace slack x0 is positive, but the upper compression with delta=1/200 fails by determinant in [-26340208345,-26340208344]/10^12.

In the second witness keep the same E block and K. Put p2=1023/1025, sqrt(d_2)=64/1025, L_22=-1, H_22=-64/1025, and keep p1=1, L_11=1. The same ordinary trace slack and budget hold, as the decrease in q is offset by the increase in w2. The unshifted compression passes with positive diagonals and determinant in [5804095868,5804095869]/10^12. The product cap at x=W e2/||W e2||, y=e2 fails already from the W term since ||W e2||^2=1054721/1050625>1. These local pencils establish independence on the reduced premises of the two inequalities.

## Ordered selection

The preimage is the boundary and parent 121 release, with 177420 excluded
and 34271 residual leaves. The R116 markers form a closed partition of
parent 124 into 32 boxes with disjoint interiors. The ledger transfers ten of
the 16 depth-six open marker boxes. The other six already belong to earlier
exclusions. The transfer preserves the order and bytes of each retained row.

The ordered tag and address pairs are (533,000010), (534,000110),
(535,100010), (536,100110), (537,100111), (547,010100), (548,110000),
(549,110100), (554,110010) and (555,110110). Every transfer is disjoint
in interior from all prior exclusions, the other selected boxes and the
retained leaves. Closed marker boxes can share boundary points.

The transfer volume is 10/17592186044416 in coordinates and
10/2199023255552 of the root. The resulting 211691-leaf partition contains
177430 excluded and 34261 residual leaves. The global inclusive threshold
remains open.
