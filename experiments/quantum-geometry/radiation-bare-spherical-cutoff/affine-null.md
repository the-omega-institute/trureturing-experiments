# Longitudinal affine distance and conditional bare-null transfer

Use the slowly diverging comoving profile in [slow-hankel.md](slow-hankel.md)
from merged #3058 (head `ce2ef32845692a0ceed7d2efab5d6300d60740c5`,
merge `cefd2b264aa863413c3109a8e54b3707d747b68d`), with its retained
#3038/#3049 oscillator hypotheses. Here we transfer that result to the
spatially averaged bare longitudinal affine-null contraction.

## Exact premises and affine map

Keep the prescribed expanding metric
`-dt^2+b_geom^2 dX_1^2+a_geom^2(dX_2^2+dX_3^2)`, v=b_geom a_geom^2,
v=0 at t=0, S=v(H_b-H_a)>0, fixed S,kappa,A,v_*,a_*,hbar>0,
radiation density A v^(-4/3)/(3 kappa), and fixed minimal test mass mu>=0.
The homogeneous scalar has J=v dot(phi) of either sign with

    L^2=S^2+3 kappa J^2/2, ell=(2/3)(1-S/L)=kappa J^2/[L(L+S)],
    0<ell<=1/12  (0<kappa J^2<=10 S^2/49),
    r=1-ell/2, d=2-ell, alpha=ell/r, x=v/v_*,
    y=dot(v)=sqrt(L^2+A v_*^(2/3)x^(2/3)),
    g=(y+L)/(2L), f=g^(S/L), c=a_*/f(1),
    a_geom=c x^(ell/2) f, b_geom=v_* x/a_geom^2,
    lambda=c^2/L, m_ax=hbar kappa/[pi(L+S)].

Along either longitudinal direction X_1, take a future-directed affine
null tangent k=d/dxi, |b_geom^2 k^1|=1, k^2=k^3=0, xi(0)=0.
Conservation of b_geom^2 k^1 and the null condition give
k^t=1/b_geom, k^1=+/-1/b_geom^2. With d eta=dt/b_geom, eta(0)=0,
one has k^eta=1/b_geom^2 and d xi=b_geom dt=b_geom^2 d eta.
As dt=v_* dx/y, the exact maps are

    xi(x)=v_*^2/(c^2 L) integral_0^x s^(d-1)(L/y(s)) f(s)^(-2) ds,
    eta(x)=lambda integral_0^x s^(ell-1)(L/y(s)) f(s)^2 ds.

Both integrands are positive, so the maps are strictly increasing.
Set C_xi=v_*^2/(c^2 L d), B=A v_*^(2/3)/L^2. In the first integrand,
the factor multiplying s^(d-1) is <=1. As a function of w=s^(2/3)
it has value 1 and derivative -B(1+S/L)/2 at zero, with bounded second
derivative on [0,1] uniformly for S<=L<=8S/7. Integrating its Taylor
expansion, and integrating the O(s^(2/3)) correction in the second
map, gives

    xi/(C_xi x^d)=1-[B(1+S/L)/2] d/(d+2/3) x^(2/3)+O(x^(4/3)),
    eta=(lambda/ell)x^ell [1+O(ell x^(2/3)/(ell+2/3))],
    x^ell=(xi/C_xi)^(ell/d)[1+O(ell x^(2/3))],
    xi=C_xi(ell eta/lambda)^(d/ell)[1+O(x^(2/3))].

For the inverse formula raise the first bracket to ell/d. For the
last formula raise the eta bracket to d/ell, retaining its factor ell
in the error. These estimates apply uniformly near x=0 at positive
ell. In the #3058 window

    R>=2, 0<x<=1, 1<=A_R=R x^ell/ell<=R^(1/4), b_R=lambda A_R,

x^ell<=ell R^(-3/4), so x^(2/3)<=ell^8 R^(-6),
x<=ell^12 R^(-9), and xi<=C ell^23 R^(-69/4). All uniform constants
depend only on the fixed physical data.

## Null summands and exact endpoint subtraction

Keep coordinate periods 2 pi and the signed Euclidean sphere
0<|n|<=R, with each +/- pair representing two independent real
oscillators of spatial mean square one, counted once each with factor
hbar. Put h=|n_1|, K=sqrt(n_2^2+n_3^2), P=h lambda, Q=K v_*/(Lc),
U=mu v_*/L, x_0=max(1,Q)^(-1/r), p=P x_0^ell. Use the same preparation
for every stress and endpoint at each charge:

    T=log(x/x_0)-3 log g, dT/dt=L/v, u=sqrt(L) chi,
    u''+q u=0, q=q_L+Q^2 x^(2r) f^(-2)+U^2 x^2,
    q_L=P^2 x^(2ell) f^4,
    (u,u')|_{x=1}=(1,-i w_*)/sqrt(2 w_*), w_*=sqrt(q(1)).

Primes are T derivatives and i(conj(u)u'-conj(u')u)=1.
For minimal coupling T_kk=(k dot partial(phi))^2. The cross term
between time and longitudinal spatial derivatives averages to zero
by periodicity: for a real basis function Y the mean of
Y partial_1 Y is zero. The means of Y^2 and (partial_1 Y)^2 are 1
and h^2. Thus the per-entry expectation is

    hbar b_geom^(-2)(|dot(chi)|^2+h^2 b_geom^(-2)|chi|^2)
      = hbar b_geom^(-4)(|partial_eta chi|^2+h^2|chi|^2).

The matched homogeneous contraction is J^2/(b_geom^2 v^2).
Since dot(chi)=sqrt(L)u'/v, the ratio is m_ax M_N with

    M_N=(pi/ell)(|u'|^2+q_L|u|^2),
    M_C=(pi/ell)(|u'|^2+q|u|^2),
    M_C-M_N=(pi/ell)(q-q_L)|u|^2>=0.

Write S_R^N=m_ax sum M_N and N_R=J^2 S_R^N/(b_geom^2 v^2) for the
bare summed contraction. In the comoving component use the denominator
J^2/(2v^2); its factor 1/2 cancels against the per-mode numerator.
For fixed n and positive ell, the retained endpoint lemma gives
u'->D and q|u|^2->0 as x->0. Both ratios tend to
m_ax M, M=(pi/ell)|D|^2. Take this limit at fixed finite R and charge.
Let S_R=m_ax sum M and split it into the exact plane S_{R,perp} (h=0,
K>=1) and off-plane S_{R,off} (h>0). In particular the h=0 null
summand retains its entire kinetic term.

The quantitative premises from equations (1), (3)-(5) of #3058 and
its bounded-p anchor are, with L_R=log(2+R),

    (S_R^C-S_{R,perp})/m_ax=R^3 I(b_R)+O(E_R),
    E_R=R^(2+alpha)(L_R^2+A_R L_R),
    I(b)=2 pi integral_0^1 (1-t^2)F(bt)dt,
    F(z)=(pi^2/4)z^2(|H_0^(2)(z)|^2+|H_1^(2)(z)|^2), F(0)=1,
    I(b)=O(1+b), S_{R,off}/m_ax=4 pi R^3/3+O(R^(2+alpha)L_R^2),
    S_{R,perp}/m_ax=pi r R^2/ell+O(R^(9/5)/ell),
    0<=(S_{R,perp}^C-S_{R,perp})/m_ax<=C R^(-53/4)L_R^2.

Also E=|u'|^2+q|u|^2 is nondecreasing in T since q is nondecreasing.
For p<=p_B, some fixed p_B>=1, at x_c between x_0 and 1 the state
satisfies |u|+|u'|+q<=C, in particular on the plane. Off-plane
endpoint estimates are |M-1|<=C((1+log p)/p+1/h) for p>=p_B and
M<=C/(ell+p) otherwise.

For h>=1, q_L>=c_1 h^2 x^(2ell), q-q_L<=C R^2 x^(2r). Thus

    0<=M_C-M_N<=C R^2 x^(2(r-ell)) M_C/h^2,
    R^2 x^(2(r-ell))<=ell^21 R^(-55/4).

By the inherited moving and plane estimates, sum_{h>0} M_C
<=C R^3(1+b_R). The off-plane difference in units m_ax is
O(ell^21 R^(-55/4) R^3(1+b_R))=O(R^(-21/2)).
The pure longitudinal axis K=0,h>0 consists of 2 floor(R) signed
entries. It is included here, with q-q_L=U^2 x^2, so its difference
vanishes for mu=0 and otherwise is O(x^(2(1-ell)) R^3(1+b_R))
=O(ell^22 R^(-53/4)). Its normalized endpoint sum is
2 floor(R)+O(L_R^2) by p=lambda h and the endpoint mode bounds.

On the plane q_L=0 and q<=C R^2 x^(2r). Since
x<=ell^12 R^(-9) and x_0>=c_2 R^(-24/23), the slice precedes
the anchor for sufficiently large R uniformly. Monotone energy
bounds |u'|<=C there. Integrating dT/dlog x=L/y<=1 from the anchor
bounds |u|<=C(1+|log x|). The O(R^2) nonzero plane points give

    0<=(S_{R,perp}^C-S_{R,perp}^N)/m_ax
      <= C R^4 x^(2r)(1+|log x|)^2/ell
      <= C ell^20 R^(-53/4)(1+|log ell|+log R)^2
      <= C R^(-53/4)L_R^2.

For the middle bound the x-dependent factor is increasing on the
small-x window, as follows by differentiation since r>=23/24.
Evaluate it at x=(ell R^(-3/4))^(1/ell), using 2r/ell>=23.
Together with the inherited plane estimate this bounds the absolute
moving-null plane deviation from its exact endpoint by the same
order.

The whole difference (S_R^C-S_R^N)/m_ax is O(R^(-21/2)).
Consequently, uniformly in the window,

    (S_R^N-S_{R,perp})/m_ax=R^3 I(b_R)+O(E_R),
    (S_R^N-S_R)/m_ax=R^3 I(b_R)-S_{R,off}/m_ax+O(E_R).

Cancel the exact finite-R planar endpoint before approximating the
off-plane endpoint. Replacing the former by pi r R^2/ell would
introduce O(R^(9/5)/ell), potentially larger than R^3.
The sign factor 2 in I comes from the two longitudinal signs
and the cross-section pi(1-t^2) of the unit sphere.
If A_R->infinity, #3058 gives
I(b)=(pi^2/2)b+(pi^2/(4b))log b+O(1/b).
Since b_R E_R/R^3=O(R^(-19/46)L_R^2)=o(1),

    (S_R^N-S_R)/(m_ax R^3)
      =(pi^2/2)b_R-4 pi/3+(pi^2/(4b_R))log b_R+O(1/b_R).

Keep lambda(ell) in b_R at this precision. Freezing it at lambda(0)
costs O(ell b_R), so ell b_R^2=O(1) suffices. The divergent-window
relative excess from the positive combined endpoint is

    S_R^N/S_R-1=(pi/2)b_R ell R/[r+(4/3)ell R] (1+o(1)).

In particular this tends to zero exactly when A_R ell R->0.

## Affine weighting and nested limits

The exact identity and near-endpoint geometry give

    xi^2 N_R=J^2 [xi/(b_geom v)]^2 S_R^N,
    b_geom v=v_*^2 c^(-2) x^d f^(-2),
    xi/(b_geom v)=(Ld)^(-1)[1+O(x^(2/3))],
    J^2 m_ax=hbar L ell/pi.

A constant affine rescaling with the same endpoint multiplies k
and divides xi by the same factor, preserving xi^2 N_R.
In the divergent window, the positive leading plane and moving
off-plane terms control the relative errors in their sum.
Since E_R/(R^3 b_R)<=C R^(-21/23)L_R^2, we obtain

    xi^2 N_R/R^2 = hbar/(L d^2) [r+(pi/2)ell R b_R]
                    * [1+O(R^(-1/5)+log(2+b_R)/b_R^2)].

For A_R ell R->gamma in [0,infinity) this tends to
hbar/(4S) [1+(pi/2)lambda(0) gamma], where
lambda(0)=a_*^2/(S g_0^2),
g_0=(sqrt(S^2+A v_*^(2/3))+S)/(2S). It diverges for
A_R ell R->infinity. The relative excess above compares to S_R,
whereas this limit concerns the R^2-normalized affine weighting.

For a baseline xi_R=xi(x_R) in the divergent window,
let s=xi/xi_R, 0<s<=1, and keep the charge at its baseline value
for each R. Direct inversion gives, uniformly for s in compact
subsets of (0,1],

    b_R(s)/b_R=s^(ell/d)[1+O(ell x_R^(2/3))].

At those fixed s the slice remains in the window eventually.
The contraction for tangent d/ds divided by its value at s=1 is

    s^(-2) [r+(pi/2)ell R b_R s^(ell/d)]/[r+(pi/2)ell R b_R] (1+o(1)).

It tends to s^(-2) when ell->0, or to s^(-2+ell_inf/(2-ell_inf))
when ell->ell_inf>0. Affine-distance weighting multiplies these
normalized profiles by s^2.

For two explicit limit-order tests take S=kappa=v_*=a_*=hbar=1,
A=3, mu=0. Then g_0=3/2, lambda(0)=4/9.
At each positive ell the charge is recovered by
L=1/(1-3ell/2), J^2=2(L^2-1)/3.

* For integers j>=2, choose R_j=j^8, ell_j=j^(-9),
  A_{R_j}=j, x_j=j^(-16 j^9), and xi_j=xi(x_j).
  The window holds, ell_j R_j=1/j and A_{R_j} ell_j R_j=1.
  Let G_j(s)=(s xi_j)^2 N_{R_j}(x(s xi_j))/R_j^2, where the inverse
  uses the charge at j. For finite j the s->0 endpoint is
  J_j^2 S_{R_j}/(L_j^2 d_j^2 R_j^2). Its plane part tends to 1/4
  as j->infinity, while its off-plane part is O(ell_j R_j)->0.
  At each fixed 0<s<=1 the inverse gives
  A_{R_j}(s)=j s^(1/(2j^9-1))[1+O(ell_j x_j^(2/3))].
  It tends to infinity within the window with
  A_{R_j}(s) ell_j R_j->1. Thus the iterated limits are

      lim_{j->infinity} lim_{s->0} G_j(s)=1/4,
      lim_{s->0} lim_{j->infinity} G_j(s)=1/4+pi/18.

* At constant ell=1/12, L=8/7, d=23/12, put
  H_R(xi)=xi^2 N_R/R^3. For finite R the xi->0 endpoint is
  J^2 S_R/(L^2 d^2 R^3). Taking R->infinity eliminates the
  planar term and gives 4 ell/(3Ld^2)=14/529.
  For the reverse order, fix any xi>0 in the prepared interval
  (equivalently fixed x>0), with no slow-window assumption.
  The unit current gives 2|u'||u|>=1, so
  |u'|^2+q_L|u|^2>=sqrt(q_L)=lambda h x^ell f^2.
  The signed box R/2<=|n_1|<=3R/4, |n_2|,|n_3|<=R/4 lies strictly
  inside the sphere since 11/16<1. Each positive longitudinal
  interval has >=R/8 integers and each transverse interval has
  >=R/4 for R>=8 by floor/ceiling bounds. Both signs give >=R^3/64
  entries and sum h>=R^4/128. Hence H_R(xi)>=C(xi) R with
  C(xi)>0. The two iterated limits are

      lim_{R->infinity} lim_{xi->0} H_R(xi)=14/529,
      lim_{xi->0} lim_{R->infinity} H_R(xi)=+infinity.

The fixed-charge scalar and radiation background also has
R_kk=kappa b_geom^(-2)[J^2/v^2+4A v^(-4/3)/(9 kappa)] by the
prescribed Einstein source and the longitudinal null contraction.
With sigma=ell/(2d), its leading affine-weighted coefficient is
kappa J^2/(L^2 d^2)=2 sigma(1-sigma), with relative radiation
correction O(x^(2/3)/ell) and geometric correction O(x^(2/3)).
This classical contraction uses the prescribed geometry.

The transfer is conditional on the stated oscillator and slow-window
bounds, and concerns only the prescribed direction, state, spatial
average, minimal coupling and bare regulator. Each charge is positive
in magnitude before taking finite-mode limits. At ell=0 both the
matched scalar ratio and the endpoint-based conformal clock are
singular. Other null directions, other states or regulators,
renormalized stresses and backreaction require separate hypotheses
and analysis.

## Reproduce

From this experiment directory run Python 3.8 or newer with its
standard library and assertions enabled.

    python3 -IB affine-check.py

Compare stdout with [affine-check.txt](affine-check.txt).
The replay checks exact geometry factors and Taylor coefficients,
signed counts, error exponents, and limit-example arithmetic. The
stated analytic estimates and argument supply the convergence.
