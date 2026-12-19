# Upper coefficient Rayleigh bound on closed tag 557

Let S denote the sum of the leading five raw eigenvalues, with multiplicities
and zero padding, of a real PSD Gram on R^5 tensor R^5. Assume unit cap on all
real unit product vectors and S >= 19003/1000. Use the common collision frame
for two orthonormal leading-five coefficient directions. Set

    Lambda = lambda_1 = 4-s^2
    P = diag(p1,p2,sqrt(1-r),sqrt(t),sqrt(t)), 0 <= p1,p2 <= 1
    W = H+K, H^T = H, K^T = -K
    K^T K = (1-ell/2) U U^T, U^T U = I_2, 0 <= ell = 2-||K||_F^2 < 2.

For all real x,y and both signs the product inequality is

    (x^T P y)^2 + (x^T (H +/- K)y)^2 <= ||x||^2 ||y||^2.

One real contraction L satisfies, for all j,k,

    2H_jk = sqrt((1-p_j)(1+p_k)) L_jk + sqrt((1-p_k)(1+p_j)) L_kj.

The closed leaf has integer endpoints
`[37888000000,37913600000,119603200000,119654400000,142105600000,142131200000]`
on grid `838860800000` in order `(s_lo,s_hi,t_lo,t_hi,r_lo,r_hi)`.

Set q=||P||_F^2, w2=||W||_F^2, C=tr(PH), and Gamma_2=[[q,C],[C,w2]].
The score bound S <= q+w2+3 Lambda gives x0=q+w2-7-h >= 0, where
h=3/1000+3s^2. Coefficient-space compression gives Gamma_2 <= Lambda I.
The contradiction uses the weaker inequality Gamma_2 <= (Lambda+1/125)I.

Set D=2-p1^2-p2^2, k=2t-r and delta=1/125. The diagonal entries of
(Lambda+delta)I-Gamma_2 are a0+D and b0-D-x0, where a0=1-k-s^2+delta
and b0=k-h-s^2+delta. Let A and B be outward upper bounds for a0 and b0.
Positive semidefiniteness implies 0<=D<=B. With theta=7/20 and
sigma=sgn(C), taking sigma=1 for C=0, test the PSD quadratic form on
(sqrt(theta),sigma/sqrt(theta)). It gives

    |C| <= a-bD,  a=(theta*A+B/theta)/2 = 186033695459/587202560000,
                 b=(1/theta-theta)/2 = 351/280.

Partition D and the completion cost f=m_b/(F-h) into 64 closed bands per axis.
For J={1,2} and E={3,4,5} set T_E=tr(P_E H_EE) and T_J=tr(P_J H_JJ),
so that C=T_E+T_J. The completion estimates give L_E<=|T_E| and |T_J|^2<=VD
on each band. The checker recomputes the coordinate guards, contraction penalties
and singular floor with the parent129 enclosure kernel. See the [parent 127
proof](upper-frobenius-parent127-proof.md) for the inherited estimates.

In a deficit band [D_lo,D_hi] the maximum of a-bD+sqrt(VD) is at
D*=min(D_hi,max(D_lo,V/(4b^2))). Its value is a+V/(4b) at the stationary
point. At a clipped endpoint the checker rounds the square root upward at
scale 10^12. The directed floor L_E exceeds this cap by more than 1/1000
throughout. The rational cross-check verifies that L_E-a-1/1000+bD is
positive across each band and minimizes (L_E-a-1/1000+bD)^2-VD by clipping
its vertex to the band. The directed trace margin has minimum in
[1262432861,1262432862]/10^12 and the squared margin has minimum in
[95467,95468]/10^12, both at zero-based band (0,63).

The contradiction forces lambda_max(Gamma_2)>4-s^2+1/125 on the entire
closed leaf under the stated premises.
