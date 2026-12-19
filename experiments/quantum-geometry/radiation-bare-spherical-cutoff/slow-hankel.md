# Slowly diverging Hankel argument in the prescribed charged radiation model

## Premises and result

Use the [finite-argument Hankel profile](critical-cutoff.md) from the retained #3049 head `c729820624968d83dcd5436348891d4b0415f05b` and the quantitative oscillator estimates from the [accepted #3038 moving-cutoff proof](moving-cutoff.md).

Fix S, kappa, A, v_*, a_*, hbar > 0 and minimal test mass mu >= 0. The prescribed expanding LRS Bianchi I metric has v=b_geom a_geom^2, S=v(H_b-H_a)>0, radiation density A v^(-4/3)/(3 kappa), and scalar charge J=v dot(phi) != 0 of either sign. Define

    L^2 = S^2 + 3 kappa J^2/2,
    ell = (2/3)(1-S/L) = kappa J^2/[L(L+S)],
    0 < ell <= 1/12  (equivalently 0 < kappa J^2 <= 10 S^2/49),
    r = 1-ell/2, alpha = ell/r <= 2/23,
    x = v/v_*, y = sqrt(L^2 + A v_*^(2/3) x^(2/3)),
    g = (y+L)/(2L), f = g^(S/L), c = a_*/f(1),
    a_geom = c x^(ell/2) f, b_geom = v_* x/a_geom^2,
    lambda = c^2/L, m_ax = hbar kappa/[pi(L+S)].

The coordinates have periods 2 pi. For every signed nonzero integer n with |n|<=R (real R>=2), use h=|n_1|, K=sqrt(n_2^2+n_3^2). The two signed points of each +/- pair represent two mean-square-one real oscillators. Use the same oscillator and preparation as #3038/#3049:

    P=h lambda, Q=K v_*/(Lc), U=mu v_*/L,
    x_0=max(1,Q)^(-1/r), p=P x_0^ell,
    T=log(x/x_0)-3 log g, dT/dlog x=L/y,
    u=sqrt(L) chi, u''+q u=0,
    q=q_L+Q^2 x^(2r) f^(-2)+U^2 x^2,
    q_L=P^2 x^(2ell) f^4,
    (u,u')|_{x=1}=(1,-i w_*)/sqrt(2w_*), w_*=sqrt(q(1)).

Primes denote T derivatives. The current is i(conj(u) u' - conj(u') u)=1. The spatially averaged bare comoving ratio uses the denominator J^2/(2v^2). Its summands in units m_ax are M_C=(pi/ell)(|u'|^2+q|u|^2) and the endpoint M=(pi/ell)|D|^2, D=lim_{T->-infinity}u'. Take this finite-mode affine endpoint at each positive ell before the finite lattice sum. The exact identity M_C-M=(pi/ell) integral_0^x |u(s)|^2 dq(s)>=0 follows from monotone q. Let S_R^C and S_R be their signed sums times m_ax. Define S_{R,perp}, S_{R,off} as the exact h=0 and h>0 endpoint contributions, and S_{R,perp}^C as the exact moving plane contribution.

All fixed-data constants below are independent of R, ell and the evaluation slice in the range

    1 <= A_R=R x^ell/ell <= R^(1/4),   0 < x <= 1.

This is a sufficient window. It contains every diverging subpower path. Put b=b_R=lambda A_R, L_R=log(2+R),

    F(z)=(pi^2/4) z^2 (|H_0^(2)(z)|^2+|H_1^(2)(z)|^2), F(0)=1,
    I(b)=2 pi integral_0^1 (1-t^2) F(bt) dt,
    E_R=R^(2+alpha) (L_R^2+A_R L_R).

Uniformly in the window as R -> infinity,

    (S_R^C-S_{R,perp})/m_ax = R^3 I(b)+O(E_R),                 (1)
    (S_R^C-S_R)/m_ax = R^3 I(b)-S_{R,off}/m_ax+O(E_R)
                     = R^3 [I(b)-4 pi/3]+O(E_R),              (2)
    S_{R,off}/m_ax = (4 pi/3) R^3 + O(R^(2+alpha) L_R^2),     (3, inherited)
    S_{R,perp}/m_ax = pi r R^2/ell+O(R^(9/5)/ell),            (4, inherited)
    0 <= (S_{R,perp}^C-S_{R,perp})/m_ax = O(R^(-53/4) L_R^2). (5)

The exact transverse endpoint in (1) and exact off-plane subtraction in (2) apply even when ell R tends to zero arbitrarily fast. The error in (4) alone may overwhelm a cubic-scale difference. The argument uses the endpoint estimate (3) summed over the signed sphere. It requires no pointwise uniform lower bound on |D|/sqrt(ell).

If A_R -> infinity within the window then b -> infinity because lambda is bounded below. We obtain a more precise expansion

    I(b) = (pi^2/2)b + (pi^2/(4b)) log b + O(1/b),
    (S_R^C-S_{R,perp})/(m_ax R^3)
          = (pi^2/2)b + (pi^2/(4b)) log b + O(1/b),          (6)
    (S_R^C-S_R)/(m_ax R^3)
          = (pi^2/2)b - 4 pi/3 + (pi^2/(4b)) log b + O(1/b). (7)

In particular both the cubic endpoint subtraction and the smaller logarithmic correction survive the uniform mode and lattice errors. The proof estimates b E_R/R^3=O(R^(-19/46) L_R^2)=o(1).

## Quantitative oscillator inputs

Use the following estimates exactly on their retained domains.

* For h>0, c_1 h R^(-alpha)<=p<=C h. On 0<x<=x_0, conformal d eta=dt/b_geom with eta(0)=0 has z=h eta and W=sqrt(w_L)u, w_L=sqrt(q_L). The Hankel columns G_-=(sqrt(pi)/2)sqrt(z)H_0^(2)(z), G_+=conj(G_-) and their z derivatives have state determinant of modulus one. The integrated residual h^(-1) integral_0^{eta(x_0)} |R_cal| d eta <= C(1/h+1/p) holds for all h>0,p>0, since the transverse, mass and geometric powers under integration are x^(2r-ell-1), x^(2-ell-1), x^(2/3-ell-1). Only the matching to (exp(i theta),0)+O((1+log p)/p) needs p>=p_B for a fixed sufficiently large p_B.
* For p<=p_B, T_c=min(0,T_*), x_c=x(T_c) satisfies x_c comparable to x_0 and x_c>=x_0. The state obeys q(T_c)+|u(T_c)|+|u'(T_c)|<=C. The endpoint M<=C/(ell+p). For h=0, K>=1, M=r/ell+O(K^(-1/5)/ell).
* The off-plane endpoint count and error (3) follow from the h>0 estimates in the denominator section of #3038. The h=0 count and annulus sum in dimension two give (4). Use the real-argument Bessel differential equation, Wronskian, first derivative identities, origin logarithmic bounds and leading large-argument value and derivative estimates, as in #3049. The subleading term of F is derived below.

## Proof of (1)-(5)

The charged window gives x^ell=A_R ell/R<=ell R^(-3/4). The uniform exponent bounds 1/ell>=12, (2/3)/ell>=8, r/ell>=23/2 and (r-ell)/ell>=21/2 give

    x <= ell^12 R^(-9),
    x^(2/3)/ell <= ell^7 R^(-6),
    R x^r <= ell^(23/2) R^(-61/8),
    R x^(r-ell) <= ell^(21/2) R^(-55/8),
    (q-q_L)/ell^2 <= C R^(-61/4).

The last line uses Q<=C R, U<=C, x^2<=x^(2r), and ell^(23-2)<=1. Since x_0>=c_2 R^(-24/23), x<=x_0<=x_c for large R uniformly. The relations for the conformal slice are the exact #3049 relations

    z=b (h/R) E_g, E_g=1+O(x^(2/3)),
    rho=f^2/E_g, w_L=ell z rho, m=(log a_geom)'=ell/2+O(x^(2/3)),
    W_z=w_L^(-1/2)(u'+m u).

For all h>0 on this slice z>=c_3/R and z<=C A_R. The geometry satisfies rho=1+O(x^(2/3)) and rho/2-m/ell=O(x^(2/3)/ell).

**Large p.** The bounded column values of G_± on the entire positive axis and their modulus-one state determinant bound the coefficient transfer matrix by C |R_cal|/h^2, because the perturbation is only in the differential equation's second row. Integration in z and Gronwall therefore propagate the high-p match to every 0<z<=z(x_0), with

    (d_-,d_+)=(exp(i theta),0)+O(e_p),
    e_p=(1+log p)/p+1/h.

The constant is independent of the upper evaluation argument since the residual integral is over the whole interval to x_0. The high-p coefficients are uniformly bounded. At the slice define H=d_- H_0^(2)+d_+ H_0^(1) and H_z by differentiating the basis only. In this state representation the exact formulas are

    u = sqrt(pi)/(2 sqrt(ell rho)) H,
    u'/sqrt(ell) = sqrt(pi)/(2 sqrt(rho))
                   [rho z H_z+(rho/2-m/ell)H],
    q |u|^2/ell = (pi/4)[rho z^2+(q-q_L)/(ell^2 rho)] |H|^2.

The cancellation in the derivative formula follows from W_z and the derivative of sqrt(z) in the basis. These are state identities with variable coefficients, and no derivative of the coefficient functions is needed. The Hankel bounds throughout c_3/R<=z<=C A_R imply, for j=1,2,

    |H_0^(j)(z)| <= C L_R,
    |z H_0^(j)(z)|+|z (H_0^(j))'(z)| <= C sqrt(1+z).

Indeed the small-z logarithm and z H_1 limit give a bounded weighted state, whereas the large-z Hankel amplitudes decay as z^(-1/2). In the pure traveling state with rho=1, m/ell=1/2 and q=q_L, the squared energy above is F(z). Changing the coefficients costs O((1+z)e_p) by the squared norm difference estimate | |a|^2-|b|^2 | <= (|a|+|b|)|a-b|. Changing rho costs O((1+z)x^(2/3)). The extra derivative term contributes at most C[R^(-6) sqrt(1+z)L_R + R^(-12)L_R^2], and the transverse/mass energy term costs O(R^(-61/4)L_R^2). The resulting error is bounded by C(1+z)(e_p+R^(-6)L_R^2). The formula F'(z)=(pi^2/2)z|H_0^(2)(z)|^2, derived from the Bessel energy identity, gives a bounded nonnegative derivative on the entire positive axis by the small- and large-argument estimates. Hence F is globally Lipschitz and F(z)<=C(1+z). Replacing z by b h/R costs at most C(b h/R)x^(2/3). Altogether

    |M_C-F(b h/R)| <= C(1+A_R h/R)(e_p+R^(-6)L_R^2).       (8)

For h>0 there are O(R^2) points per positive integer h. From p>=c_1 h R^(-alpha) and p<=C h, e_p<=C R^alpha L_R/h on the high-p sector. Summing (8), including its factor h/R, costs O(R^(2+alpha)(L_R^2+A_R L_R)) + O(R^(-3)(1+A_R)L_R^2)=O(E_R).

**Bounded p, h>0.** Then h<=C R^alpha, so the argument B h x^ell/ell=B A_R h/R<=C A_R R^(alpha-1) tends uniformly to zero for fixed sufficiently large B. If ell R>=1, use the original bounded-state anchor: monotone energy before T_c gives |u'|<=C, and at min(x_c,(ell/(B h))^(1/ell))>=x one has |u|<=C/ell either by the x_c state bound or by w_L comparable to ell there. Integration using dT/dlog s<=1 yields |u(s)|<=C ell^(-1)(1+log(1/(B h s^ell/ell))) for 0<s<=x. The power bound R x^(r-ell)<=C and h>=1 give q(s)<=C h^2 s^(2ell) on that interval. The same positive-measure Stieltjes calculation as #3038/#3049 then yields

    0<=M_C-M<=C Psi(B h x^ell/ell)/ell,
    Psi(t)=t^2(1+log(1/t))^2 for 0<t<=1, Psi(0)=0.

The calculation uses the boundary value of the squared logarithmic majorant at x plus its derivative integral, with the finite moments integral_0^infty e^(-2v)dv=1/2 and integral_0^infty v e^(-2v)dv=1/4. Psi is increasing on [0,1]. For large R the bounding argument C A_R R^(alpha-1) is <=1 and its log is O(L_R) since A_R>=1. Thus the summed extra tail in this sector costs O(A_R^2 R^(3alpha) L_R^2/ell). Under ell R>=1 this is O(A_R^2 R^(1+3alpha)L_R^2), absorbed by O(R^(2+alpha)L_R^2) since A_R^2 R^(-1+2alpha)<=R^(-15/46). The sum of endpoints in the sector is itself O(R^(2+alpha)L_R) by M<=C/(ell+p)<=C/p and the harmonic sum.

If 0<ell R<=1, R^alpha<=exp(24/(23 e)) by log R/R<=1/e and alpha<=(24/23)ell. Here p>=c_4 h>=c_4, and bounded p forces h<=C. At x_0 the bounded-state energy and w_L comparable to p imply bounded |u|, |u'|, |W|, |W_z|. Since z(x_0) is comparable to p/ell and bounded below, the Hankel state matrix has a bounded inverse there by its Wronskian and large-argument bounds. Its coefficients start bounded. The integrated residual for all p>0 now has an O(1) bound, so Gronwall keeps the coefficients bounded down to x. The evaluation argument z<=C A_R/R is small, and z>=c_3/R. The exact slice state identities and geometry errors yield M_C=O(1), hence an O(R^2) sum. No factor 1/ell is lost. In both bounded-p regimes F(bh/R)=O(1) on the omitted sector, whose size is O(R^(2+alpha)). The total cost of replacing its moving values by the profile is within O(E_R).

**Plane.** The signed disk is restricted to K>=1. By the inherited endpoint estimate and unit-square counts, (4) holds exactly with the stated error. Since h=0 and K>=1, q(s)<=C K^2 s^(2r). The bounded state at x_c comparable to K^(-1/r), monotone energy and derivative integration bound |u(s)|<=C(1+log(x_c/s)). For large R, B R x^r<=1 and this bound is at most C(1+log(1/(B K s^r))). The same Stieltjes calculation gives 0<=M_C-M<=C Psi(B K x^r)/ell. Keep the positive power of ell in this bound.

    Psi(B R x^r)/ell
       <= C ell^22 R^(-61/4)(1+log R+|log ell|)^2
       <= C R^(-61/4) L_R^2.

Sum the O(R^2) signed plane points to obtain (5). This estimate is uniform even for ell R arbitrarily close to zero through positive ell.

**Lattice.** The weight F(b |n_1|/R) is bounded by C(1+b) on a fixed thickening of the unit ball and has Lipschitz constant C b in the rescaled variable. Unit cubes of side 1/R approximate the integral in the ball with interior error O(b/R) and boundary layer error O((1+b)/R). Returning to the original lattice units gives O((1+b)R^2). Remove the plane and homogeneous point, which costs O(R^2) by F(0)=1. Slicing the ball using its cross-section pi(1-t^2) gives the full integral I(b) with the sign factor 2. Combining (8), the bounded-p control and the plane discrepancy establishes (1). Subtract the exact off-plane endpoint S_{R,off}, and then use (3), to obtain (2).

## Large-b expansion

For fixed order nu=0,1, normalize the traveling column to

    V_nu(z)=sqrt(pi/2) sqrt(z) exp(-i(nu pi/2+pi/4)) H_nu^(2)(z).

The Bessel equation gives V''+(1+c_nu/z^2)V=0 with c_nu=1/4-nu^2. The usual leading fixed-order Hankel value and derivative bounds give V=e^(-iz)+O(1/z) and V'=-i e^(-iz)+O(1/z). For V_app=e^(-iz)(1+a_1/z+a_2/z^2) the residual is O(z^(-4)) when

    2 i a_1+c_nu=0,
    4 i a_2+(2+c_nu)a_1=0,
    a_1=i c_nu/2, a_2=-c_nu(2+c_nu)/8.

For the difference d=V-V_app both d and d' tend to zero, so the free sine-kernel integral backwards from infinity gives

    |d(z)| <= C z^(-3)+|c_nu| integral_z^infty t^(-2)|d(t)| dt.

For sufficiently large z, take the supremum over t>=z and absorb the second term since the integral of t^(-2) is 1/z. This proves d=O(z^(-3)). The squared magnitude has 1/z term zero, since a_1 is imaginary. Its 1/z^2 coefficient is |a_1|^2+2 a_2=-c_nu/2=(4 nu^2-1)/8. Consequently

    |H_nu^(2)(z)|^2 = (2/(pi z)) [1+(4 nu^2-1)/(8 z^2)+O(z^(-3))],
    F(z) = pi z + pi/(8 z) + O(z^(-2)).

For b>=1 change variables z=bt in I(b). The linear term integrates exactly to (pi^2/2)b since integral_0^1 (1-t^2)t dt=1/4. The bounded interval z in [0,1] contributes O(1/b) to the difference from the linear term by continuity of F. On 1<=z<=b the O(z^(-2)) remainder contributes O(1/b). The reciprocal term contributes exactly

    (pi^2/(4b)) integral_1^b [1-(z/b)^2] dz/z
    = (pi^2/(4b))[log b - 1/2 + 1/(2b^2)].

This proves the asserted expansion for I. Since b comparable to A_R and alpha<=2/23, b E_R/R^3 <= C R^(-1+2/23+1/2)L_R^2 = C R^(-19/46)L_R^2, which tends to zero uniformly. Substitution in (1)-(2) proves (6)-(7).

Keep the charge-dependent b_R=λ(ell) A_R in (6)–(7). Freezing λ at λ_0 changes the leading term in these normalized expressions by O(ell b_R). The stated O(1/b_R) precision therefore allows this substitution when ell b_R^2=O(1). The window alone gives no such bound. The exact finite-cutoff subtraction in (2) is S_{R,off}/m_ax. The constant 4π/3 in (7) is its cubic-order approximation. For bounded A_R use (1)–(2) with the full profile I.

## Relative crossover in the divergent window

Write d_R=ell R. The exact endpoints (3)-(4) give

    S_R/(m_ax R^3) = [4 pi/3+pi r/d_R](1+O(R^(-21/23)L_R^2+R^(-1/5))).

The relative error here is controlled on the positive sum, for all positive d_R. Equation (7) then implies uniformly along A_R->infinity

    S_R^C/S_R - 1 = (pi/2) b d_R/[r+(4/3)d_R] (1+o(1)).    (9)

The absolute bare difference grows like m_ax (pi^2/2)b R^3. In particular the relative convergence S_R^C/S_R->1 is equivalent, in this divergent window, to A_R ell R->0. If A_R ell R->gamma in (0,infinity), then ell R->0, ell->0, r->1 and lambda->lambda_0=a_*^2/(S g_0^2), g_0=(sqrt(S^2+A v_*^(2/3))+S)/(2S). The ratio tends to 1+(pi/2)lambda_0 gamma. If A_R ell R->infinity the excess diverges, since for d_R<=1 it is comparable to b d_R and for d_R>=1 it is comparable to b. For finite nonnegative gamma, ell S_R^C/(m_ax R^2)->pi+(pi^2/2)lambda_0 gamma by (4) and (6). Both (7) and (9) retain the charge-positive hypothesis at each finite R.

Concrete positive-charge paths include A_R=R^(1/8) and ell=1/(R A_R^2), gamma/(R A_R) for fixed gamma>0, or 1/(R sqrt(A_R)). They realize respectively product zero, gamma, and infinity in the limit, with ell R->0 in all three. One can replace A_R by log R for sufficiently large R. Realize x via log x=log(A_R ell/R)/ell and |J| via L=S/(1-3 ell/2), |J|^2=2(L^2-S^2)/(3 kappa). All slices are positive and every state is prepared at x=1. Fixed ell=1/12 is another path with diverging ratio.

The estimate concerns the spatially averaged bare comoving component for the specified state, signed spherical cutoff and nonzero charge. Its sufficient growth window and asymptotic crossover are analytic statements conditional on the retained #3038 oscillator lemmas. Rates above R^(1/4), exact zero charge, affine-null critical limits, other states/cutoffs, renormalization and backreaction are outside the proved domain. The small exact-arithmetic replay checks exponents, Bessel coefficient recurrence, signed lattice moments and crossover algebra. It does not certify the analytic estimates by numerical ODE integration or formal verification.

## Reproduce

Run the arithmetic replay from this experiment directory with Python 3.8 or newer and its standard library.

    python3 -IB slow-check.py

Compare stdout with the [expected result](slow-check.txt).
