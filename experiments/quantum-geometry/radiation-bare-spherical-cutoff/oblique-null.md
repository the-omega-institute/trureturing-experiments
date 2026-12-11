# Conditional oblique affine-null transfer

## Fixed preparation and inputs

Use the expanding prescribed LRS Bianchi I metric of #3069 with longitudinal
scale b_geom, equal transverse scales a_geom, and line element
−dt²+b_geom²dX₁²+a_geom²(dX₂²+dX₃²). The volume is v=b_geom a_geom²
and t=0 at v=0. Fix S, κ, A, v_*, a_*, ℏ>0 and minimal test mass μ≥0.
The radiation density is A v^(-4/3)/(3κ). The homogeneous scalar has either
sign of J=v dφ/dt, with

    L²=S²+3κJ²/2,  ℓ=(2/3)(1−S/L)=κJ²/[L(L+S)],
    0<ℓ≤1/12, equivalently 0<κJ²≤10S²/49.
    x=v/v_* in (0,1], y=sqrt(L²+A v_*^(2/3)x^(2/3)), dt/dx=v_*/y,
    ν=S/L=1−3ℓ/2, g=(y+L)/(2L), f=g^ν, c=a_*/f(1),
    a_geom=c x^(ℓ/2) f, b_geom=v_* x/a_geom²,
    d=2−ℓ, r=1−ℓ/2, α=ℓ/r, λ=c²/L, m_ax=ℏκ/[π(L+S)].

Use coordinate periods 2π and count each signed integer n with 0<|n|≤R
once in the Euclidean coordinate sphere, for real R≥2. Each ± pair
represents two independent real oscillators of coordinate mean square one,
with factor ℏ per signed entry. Match the spatially averaged bare minimal
null contraction to J²(k^t)²/v² on the same ray.

For h=|n₁| and K=sqrt(n₂²+n₃²), use the exact #3069 oscillator

    P=hλ, Q=K v_*/(Lc), U=μv_*/L, x₀=max(1,Q)^(-1/r), p=P x₀^ℓ,
    T=log(x/x₀)−3log g, dT/dt=L/v, u=sqrt(L) χ,
    u''+q u=0, q=q_L+q_T+U² x²,
    q_L=P² x^(2ℓ) f⁴, q_T=Q² x^(2r) f^(-2),
    (u,u') at x=1 is (1,−i w_*)/sqrt(2w_*), w_*=sqrt(q(1)).

Primes denote T derivatives. This fixes the conserved current
i(conj(u)u'−conj(u')u)=1. Use the same state at each charge for all
directions, slices, stresses and endpoints. The preparation proper time
can vary with charge. The mode-dependent clock shift leaves x=1 fixed.

Write S_R^N and S_R^C for the longitudinal null and comoving matched
sums. Let S_R be their exact endpoint, split into S_{R,⊥} (h=0) and
S_{R,off} (h>0). Take the endpoint at fixed finite R and positive ℓ.
In the slow window put

    1≤A_R=R x^ℓ/ℓ≤R^(1/4), b_R=λ(ℓ) A_R,
    E_R=R^(2+α)[log²(2+R)+A_R log(2+R)].

The result uses the retained oscillator estimates and longitudinal estimates
of #3038, #3049, #3058 and #3069. In particular u'→D and q|u|²→0 modewise.
The quantitative inputs are

    S_R=m_ax Σ_n (π/ℓ)|D|²,
    S_{R,⊥}/m_ax=π r R²/ℓ+O(R^(9/5)/ℓ),
    S_{R,off}/m_ax=4π R³/3+O(R^(2+α)log²(2+R)),
    (S_R^N−S_{R,⊥})/m_ax=R³ I(b_R)+O(E_R),
    0≤Σ_n (π/ℓ) q_T|u|²≤(S_R^C−S_R^N)/m_ax=O(R^(-21/2)).

Here I(b)=2π∫₀¹(1−t²)F(bt)dt and I_L(b) is the same integral with F_L,
where F_L(Z)=(π²/4)Z²|H₀^(2)(Z)|² and F−F_L=(π²/4)Z²|H₁^(2)(Z)|².
The continuous values at zero are F(0)=1 and F_L(0)=0. The constants in
the slow-window bounds below depend only on the fixed physical data.
Large-b_R conclusions require A_R→∞. The retained inputs appear in
[moving-cutoff.md](moving-cutoff.md), [critical-cutoff.md](critical-cutoff.md),
[slow-hankel.md](slow-hankel.md) and [affine-null.md](affine-null.md).

## Exact geodesic and stress reduction

Take the future affine tangent k=d/dξ with ξ=0 at x=0. Translation
symmetries conserve p₁=b_geom² k¹ and p_⊥=a_geom²(k²,k³) on each ray.
The total spatial momentum is nonzero. For m=|p₁| and P_⊥=|p_⊥| put

    β=b_geom/a_geom=(v_*/c³)x^ν f^(-3),
    z=P_⊥ β/m, W(z)=sqrt(1+z²), w=z²/(1+z²),
    k^t=sqrt(m²+P_⊥² β²)/b_geom, dξ=dt/k^t.

At m=0 use z=∞, w=1, k^t=P_⊥/a_geom and dξ=a_geom dt/P_⊥.
At P_⊥=0 the angle is zero. Let ξ₀ denote the unit longitudinal distance
and G=ξ k^t/v, G₀=ξ₀/(b_geom v). For m>0, exactly
mξ(x)=∫₀ˣ W(z(u))^(-1)dξ₀(u), so G/G₀ is the dξ₀-weighted average
of W(z(x))/W(z(u)).

Periodicity removes the mixed time-space term. Since the prepared weights
depend only on h,K, independent reflections remove mixed spatial terms
and the interchange of n₂,n₃ replaces the squared transverse projection
by K²/2 in the sum. This holds separately on the plane and its complement.
Write G_R^j=Σ_n(π/ℓ)q_j|u|² for j=L,T. The matched sum S_R^ray, the raw
sum N_R^ray and its affine weighting 𝒲_R satisfy

    S_R^ray=S_R^N+m_ax w(G_R^T/2−G_R^L),
    N_R^ray=(J²/v²)(k^t)² S_R^ray,  𝒲_R=ξ² N_R^ray=J² G² S_R^ray,
    N_R^ray/N_R^N=(m²+P_⊥²β²) S_R^ray/S_R^N  at the same x.

The effective directional gradient in the signed sum is
q_eff=(1−w)q_L+wq_T/2. It lies between zero and q, giving the same exact
matched endpoint S_R for any direction. Common positive scaling of the
momenta preserves the angle, matched sum and affine-weighted contraction.

## Uniform estimates and transfer criteria

The exact measure has dξ₀/dx=(v_*²/(c²L))x^(d−1)(L/y)f^(-2).
The factor (L/y)f^(-2) is 1+O(x^(2/3)). Uniformly for 0<t≤1,
β(xt)/β(x)=t^ν[1+O(x^(2/3))]. Since the logarithmic derivative of W
has absolute value at most one, the same relative error controls the
replacement in the ratio of W factors. Define

    B=B_{d,ν}(z)=∫₀¹ t^(d−1) W(z)/W(zt^ν) dt,
    B(0)=1/d, B(∞)=1/(d−ν), d−ν=1+ℓ/2.

The integrand is bounded by t^(d−1−ν), uniformly integrable since d−ν≥1.
This yields G=(B/L)[1+O(x^(2/3))] uniformly through z=∞.
Also d log β/d log x=ν L/y>0, so 1≤G/G₀≤W(z) at finite z.
Together with the uniform bound this gives |(G/G₀)²−1|≤Cw.
Taylor expansion under the integral gives (dB)²=1+2ν z²/(d+2ν)+O(z⁴).

At baseline x_R with z_R=z(x_R), ξ_R=ξ(x_R), keep each ray's charge and
momenta fixed as t=x/x_R varies. For 0<t≤1,

    ξ(tx_R)/ξ_R =
      [∫₀ᵗ u^(d−1) W(z_R)/W(z_R u^ν) du]/B_{d,ν}(z_R)
      * [1+O(x_R^(2/3))],
    z(tx_R)=z_R t^ν[1+O(x_R^(2/3))] at finite z_R.

Use the limiting integrand at infinity. Domination gives the limiting
maps, including when the charge varies. Strict increase of each limiting
map gives convergence of its inverse at fixed s=ξ/ξ_R>0 by bracketing.

The R131 component argument uses the #3058 exact state on p≥p_B.
For Z=hη, dη=dt/b_geom, η(0)=0, write sqrt(q_L)=ℓ Z ρ_H with
ρ_H=1+O(x^(2/3)). Then u=sqrt(π)H/(2sqrt(ℓρ_H)), where H is the
combination of order-zero Hankel columns with coefficients
(e^(iθ),0)+O(e_p), e_p=(1+log p)/p+1/h. The identity
(π/ℓ)q_L|u|²=(π²/4)ρ_H Z²|H|² and the retained Hankel bounds give
O((1+Z)(e_p+x^(2/3))) error against F_L(Z). The derivative of F_L
is bounded by the small-Z logarithm and H₀'=O(1/Z) at zero, and by
H₀'=-iH₀+O(Z^(-3/2)), H₀=O(Z^(-1/2)) for the second-kind column at infinity.
The leading imaginary product drops out of the squared-norm derivative.
Replacing Z by b_R h/R costs O((b_R h/R)x^(2/3)) per mode.
Summing O(R²) points per h with e_p≤C R^α log(2+R)/h costs O(E_R).
On bounded p with h>0, the component is bounded by the moving comoving
summand in the same units. The retained #3058 bounds for ℓR≥1 and
ℓR≤1 give O(E_R) for its sum there. Also h≤C R^α there, so the model
summands contribute O(R^(2+α)). The plane has zero longitudinal gradient.
Unit cubes give O(R²(1+b_R)) integral comparison error for the Lipschitz
profile by interior variation and the O(1/R) rescaled boundary thickness.
The signed slices of the sphere give G_R^L=R³I_L(b_R)+O(E_R).

It follows that

    (S_R^ray−S_{R,⊥})/m_ax=R³[I(b_R)−w I_L(b_R)]+O(E_R).

Full endpoint subtraction further subtracts S_{R,off}/m_ax exactly.
Use the exact planar endpoint before approximating either sector.
The order-zero Hankel square gives F_L(Z)=πZ/2−π/(16Z)+O(Z^(-2)).
Integration with weight 2π(1−(Z/b)²)/b gives
I_L(b)=(π²/4)b−(π²/(8b))log b+O(1/b). Together with the longitudinal
I(b)=(π²/2)b+(π²/(4b))log b+O(1/b) this yields, uniformly in w,

    (S_R^ray−S_R)/(m_ax R³)
      =(π²/2)(1−w/2)b_R−4π/3
       +(π²/(4b_R))(1+w/2)log b_R+O(1/b_R).

Here α≤2/23, x^(2/3)≤ℓ⁸ R^(-6), and
b_R E_R/R³=O(R^(-19/46)log²(2+R))=o(1). Keep λ(ℓ) in b_R.
Freezing λ(0) costs O(ℓ b_R), so ℓ b_R²=O(1) suffices at this precision.

Both I_L and I−I_L are positive and comparable to 1+b for b≥inf λ>0
by the Hankel Wronskian, continuity and positive linear asymptotics.
The exact difference from the longitudinal sum is
−m_ax w R³ I_L(b_R)[1+O(E_R/(R³(1+b_R)))], with uniform o(1) in the
bracket. The longitudinal O(E_R) transfer holds exactly when
w R³(1+b_R)=O(E_R). With A_R→∞, transfer through the displayed
O(1/b_R) remainder holds exactly when w b_R²=O(1). The leading matched
coefficient transfers exactly when w→0.

Throughout the slow window, 𝒲_R/𝒲_R^N has uniform positive upper and
lower bounds using the planar endpoint, the positivity of I−I_L, and
G/G₀. The distance from one is at most Cw by the geometric estimate,
G_R^L≤S_R^N/m_ax, and the small transverse sum. For A_R→∞ use
J²m_ax=ℏ Lℓ/π and the positive plane and bulk terms to obtain

    𝒲_R/R²=(ℏ/L) B² [r+(π/2)(1−w/2)ℓ R b_R][1+O(δ_R)],
    δ_R=R^(-1/5)+log(2+b_R)/b_R².

The relative excess over the matched endpoint in this divergent window is
(π/2)(1−w/2)b_R ℓ R/[r+(4/3)ℓ R] times 1+o(1), uniformly in angle.
The affine-weighted limit at ℓ R A_R→γ<∞ and z→z_* is
(ℏ/S) B_{2,1}(z_*)²[1+(π/2)(1−w_*/2)λ(0)γ], with the endpoint values
of B and w at z_*=0 or ∞. Here ℓ→0 through positive charges and
λ(0)=a_*²/[S g₀(1)²] with g₀ evaluated at L=S. If ℓ R A_R→∞, the
R²-normalized weighting diverges uniformly in direction.

The positive bulk coefficient is at least half its longitudinal value.
The scaled moving error E_R/(R³b_R) and geometric error are absorbed
by δ_R. Write Θ_R=(π/2)ℓ R b_R/[r+(π/2)ℓ R b_R]. Leading weighted
transfer is equivalent to (dB)²(1−wΘ_R/2)→1. In the fixed-charge bulk,
the small-z correction at Θ_R=1 is −ℓ z²/(d+2ν)+O(z⁴). The transverse
value d²/[2(d−ν)²] exceeds one in the charge range. Continuity allows
a finite nonzero angle with the longitudinal leading weighted coefficient.

For P_⊥>0, limits ∞, positive finite, and zero of m/(P_⊥β) on the
evaluation slice yield the longitudinal leading transfer, a finite nonzero
angle, and the transverse boundary, respectively. A bounded P_⊥/m suffices
for both matched error criteria. A degenerating control is P_⊥=1 and
m=sqrt(β(x_R)). Then m→0 and w≤β(x_R)=O(R^(-63/8)), because
x^ℓ≤ℓ R^(-3/4) and ν/ℓ≥21/2. Both matched error criteria hold and the
weighted relative error tends to zero.

## Degenerating witnesses on the #3069 fixture

Use S=κ=v_*=a_*=ℏ=1, A=3, μ=0, so λ(0)=4/9 and J²=2(L²−1)/3.
Set p_⊥=(1,0) and p₁=m>0 on each ray. The baseline comparison uses
the unit longitudinal ray at identical x_R. Both paths use the exact β
and have m,β(x_R)→0. Thus the raw same-slice ratio tends to zero,
while the matched and weighted ratios have positive limits.

* For integers j≥2 take R_j=j⁸, ℓ_j=j^(-9), x_j=j^(-16 j⁹),
  m_j=β(x_j)/sqrt(3). Then A_{R_j}=j, ℓ_jR_j=1/j, ℓ_jR_j A_{R_j}=1,
  and exactly z_j=sqrt(3), w_j=3/4. The matched excess normalized by
  m_ax R³ b_R tends to 5π²/16 versus π²/2. At the baseline 𝒲_R/R²
  tends to 4/9+5π/81 versus 1/4+π/18. For d=2,ν=1 one has
  B=W(z)/(1+W(z)) by direct integration. The limiting map is
  s=sqrt(1+3t²)−1, giving t→sqrt(s(s+2)/3) and W(z)→1+s
  at fixed 0<s≤1. Since t has a positive limit and ℓ_j→0,
  ℓ_j R_j A_{R_j}(x(sξ_j))→1. The weighted profile in units R_j² tends to

      [(1+s)/(2+s)]² [1+(π/9)(1+(1+s)^(-2))].

  The longitudinal profile is constant at 1/4+π/18. The affine-first
  order gives 1/4 from the planar endpoint and ℓ_j R_j→0.
  The cutoff-first order gives 1/4+π/18 by sending s↓0 in the profile.

* At fixed ℓ=1/12 use L=8/7, d=23/12, ν=7/8, A_R=R^(1/8),
  x_R=12^(-12)R^(-21/2), m_R=β(x_R)². Then z_R=1/β(x_R)→∞.
  The matched excess normalized by m_ax R³ b_R tends to π²/4 versus
  π²/2. The baseline 𝒲_R/(R³ b_R) tends to
  πℓ/[4L(d−ν)²]=21π/1250 versus πℓ/(2Ld²)=21π/2116,
  giving ratio 1058/625. At fixed 0<s≤1 the inverse gives
  t→s^(1/(d−ν)) and the angle at that slice tends to the transverse
  boundary. The factor b_R(s)/b_R tends to s^(ℓ/(d−ν)).
  The weighted profile divided by its value at s=1 tends to s^(2/25)
  versus s^(1/23). The normalized bare profiles multiply these by s^(-2).
  Taking the affine endpoint at each finite R and then the cutoff limit
  of 𝒲_R/R³ gives 14/529. Setting m=0 before the affine endpoint gives
  56/625 after cutoff in the same normalization.

Each fixed-s evaluation eventually stays in the divergent slow window
since A_R(tx_R)=t^ℓ A_R(x_R). At finite R and positive ℓ the exact
weighted endpoint is J²S_R/(L²d²) for m>0 and J²S_R/[L²(d−ν)²] for m=0.
The longitudinal weighted endpoint is thus nonuniform as m degenerates.

## Fixed slices and replay

At fixed positive charge and 0<x≤1, the current and AM-GM give
|u'|²+q_eff|u|²≥sqrt(q_eff). The box
R/4≤n₁,n₂≤R/2, |n₃|≤R/4 lies within the sphere and has order R³
entries with h,K≥R/4. Thus sqrt(q_eff)≥C(x)R there uniformly in
angle, including at m=0. With J²m_axπ/ℓ=ℏ L and G≥G₀>0,
one gets 𝒲_R/R³≥C'(x)R. This separate argument applies outside
the slow window. It gives cutoff-first divergence at fixed positive
affine label in the prepared interval of a fixed ray. It also gives
divergence for varying rays at fixed affine label if their cosmological
slices stay in a compact subset of (0,1].

The scope is the prescribed background, fixed-volume state, spatially
averaged bare minimal contraction, and signed sphere. All weak-charge
paths use positive ℓ before taking limits. The matched normalization
is singular at zero charge. Different preparations and regulators,
renormalized stress and backreaction require separate hypotheses.

Run python3 -IB oblique-check.py in the experiment directory and compare
with its expected stdout. The replay uses exact arithmetic on lattice
sums, coefficients and exponents. The analytic estimates and proof give
the convergence and uniformity. [Expected stdout](oblique-check.txt)
