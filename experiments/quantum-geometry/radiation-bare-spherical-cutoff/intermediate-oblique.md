# Intermediate momentum in the charged-radiation oblique affine-null transfer

## Premises

Use the prescribed expanding LRS Bianchi I model and the instantaneous state at x=1 from the landed #3084 oblique transfer. The metric is −dt²+b_geom²dX₁²+a_geom²(dX₂²+dX₃²), v=b_geom a_geom², and t=0 at v=0. Fix S, κ, A, v_*, a_*, ℏ>0 and test mass μ≥0. The radiation density is A v^(−4/3)/(3κ). Either sign of J=v dφ/dt is allowed. Set

    L²=S²+3κJ²/2,  ν=S/L,  ℓ=(2/3)(1−ν)=κJ²/[L(L+S)],
    0<ℓ≤1/12, equivalently 0<κJ²≤10S²/49,
    x=v/v_* in (0,1],  y=sqrt(L²+A v_*^(2/3)x^(2/3)),  dt/dx=v_*/y,
    g=(y+L)/(2L),  f=g^ν,  c=a_*/f(1),
    a_geom=c x^(ℓ/2) f,  b_geom=v_* x/a_geom²,
    d=2−ℓ,  r=1−ℓ/2,  α=ℓ/r,  λ=c²/L,  m_ax=ℏκ/[π(L+S)].

Use the spatial average of the bare minimally coupled null contraction on coordinate periods 2π. Count each signed n∈Z³ with 0<|n|≤R once in the Euclidean sphere, for real R≥2. Each pair {n,−n} represents two independent mean-square-one real oscillators, with ℏ per signed entry. The comparison is the homogeneous contraction J²(k^t)²/v² on the same ray. For h=|n₁| and K=sqrt(n₂²+n₃²), put

    P=hλ,  Q=K v_*/(Lc),  U=μv_*/L,  x₀=max(1,Q)^(−1/r),  p=P x₀^ℓ,
    T=log(x/x₀)−3log g,  dT/dt=L/v,  u=sqrt(L)χ,
    u″+q u=0,  q=q_L+q_T+U²x²,  q_L=P² x^(2ℓ) f⁴,  q_T=Q² x^(2r) f^(−2),
    (u,u′)|_(x=1)=(1,−i w_*)/sqrt(2w_*),  w_*=sqrt(q(1)).

Use T derivatives and the same state for all directions, sums and endpoints at a given charge. Its current i(conj(u)u′−u conj(u′)) equals one. The uniform estimates below use landed #3084 and its retained inputs from #3038, #3049, #3058 and #3069. Write S_R^N for the unit longitudinal matched sum. The modewise endpoint has u′→D and q|u|²→0. Split S_R=m_ax Σ(π/ℓ)|D|² into S_(R,⊥) for h=0 and S_(R,off) for h>0. For x with 1≤A_R=R x^ℓ/ℓ≤R^(1/4), put b=b_R(x)=λ A_R, G_R^j=Σ(π/ℓ) q_j |u|² (j=L,T), and E_R=R^(2+α)[log²(2+R)+A_R log(2+R)]. Use

    S_(R,⊥)/m_ax=πr R²/ℓ+O(R^(9/5)/ℓ),
    S_(R,off)/m_ax=4πR³/3+O(R^(2+α)log²(2+R)),
    (S_R^N−S_(R,⊥))/m_ax=R³ I(b)+O(E_R),
    G_R^L=R³ I_L(b)+O(E_R),   0≤G_R^T=O(R^(−21/2)).

Define I_L(b)=2π∫₀¹ (1−v²)F_L(bv)dv, F_L(Z)=(π²/4)Z²|H₀^(2)(Z)|², and use I(b) with F(Z)=F_L(Z)+(π²/4)Z²|H₁^(2)(Z)|². Use F_L(0)=0, F(0)=1. The input expansions are I=(π²/2)b+(π²/(4b))log b+O(1/b) and I_L=(π²/4)b−(π²/(8b))log b+O(1/b). The slow-window constants are uniform in positive charge and depend only on the fixed physical data. The large-b conclusions require A_R→∞. The model and state stay prescribed throughout.

## Exact ratios and affine distance

Take ξ=0 at x=0 with future affine tangent k. Keep p₁=b_geom²k¹ and p_⊥=a_geom²(k²,k³) constant on each ray, with total momentum nonzero. They can vary across rays. For the balances use m=|p₁|>0 and P_⊥=|p_⊥|>0, and define

    β=b_geom/a_geom=(v_*/c³)x^ν f^(−3),
    z=P_⊥β/m,  W(z)=sqrt(1+z²),  w=z²/(1+z²),
    k^t=mW(z)/b_geom,  dξ=dξ₀/[mW(z)],
    dξ₀/dx=(v_*²/(c²L))x^(d−1)(L/y)f^(−2).

At m=0 use w=1 and dξ=a_geom dt/P_⊥. At P_⊥=0 use w=0. Periodicity cancels time-space terms. Independent signed reflections cancel mixed spatial terms, and interchange of the two transverse indices gives the effective gradient (1−w)q_L+(w/2)q_T. These symmetries hold separately on the plane and off it. With G=ξk^t/v, G₀=ξ₀/(b_geom v), S_R^ray the matched sum, N_R^ray the raw sum and 𝒲_R=ξ²N_R^ray, the exact relations are

    S_R^ray=S_R^N+m_ax w(G_R^T/2−G_R^L),
    N_R^ray=(J²/v²)(k^t)² S_R^ray,    𝒲_R=J²G² S_R^ray,
    N_R^ray/N_R^N=(m²+P_⊥²β²)(S_R^ray/S_R^N),
    Q_R=𝒲_R/𝒲_R^N=(G/G₀)²(S_R^ray/S_R^N).

Every ratio to the unit longitudinal ray here is at the same x. At fixed finite R, S_R is the exact matched endpoint for all angles since the effective gradient is between zero and q. In fact S_R>0. The fixed-mode bound q=O(x^(2ℓ)), the endpoint D and dT/dlog x=L/y give u=O(1+|log x|), then u′−D=O(x^(2ℓ)(1+|log x|)). Integration gives u=C₀+DT+o(1), so the current i(conj(C₀)D−C₀ conj(D))=1 forces D≠0.

Write

    B(z)=∫₀¹ u^(d−1) W(z)/W(zu^ν) du,
    B(0)=1/d,  B(∞)=1/(d−ν),  J²m_ax=ℏ Lℓ/π.

On [0,x], (L/y)f^(−2)=1+O(x^(2/3)), and β(xu)/β(x)=u^ν[1+O(x^(2/3))] for 0<u≤1. The log derivative of W lies in [0,1]. The integrand is dominated by u^(d−1−ν), with d−ν=1+ℓ/2. Substitution in ξk^t/v gives G=(B(z)/L)[1+O(x^(2/3))] uniformly, including z=∞. For finite m, G/G₀ is the dξ₀-weighted mean over [0,x] of W(z(x))/W(z(u)), so G≥G₀ by monotonicity. The limit m↓0 gives the same inequality at m=0. The log derivative of B in z lies in [0,1] by integrating the derivative of the W ratio. Thus G→1/(Ld) at the finite-R affine endpoint with m>0 and G→1/[L(d−ν)] with m=0.

## Balance criterion and inverse domain

Put x(A)=(ℓ A/R)^(1/ℓ), x_1=x(1), and x_R=x(A_+), 1≤A_+≤R^(1/4). Since dlog g/dlog x=(y−L)/(3y), dlog β/dlog x=ν L/y>0. The exact condition for a unique z=1 in [x_1,x_R] is

    P_⊥β(x_1)≤m≤P_⊥β(x_R).

When m≤P_⊥β(x_R), write m=P_⊥β(x_c), A_c=A_R(x_c), and T_R=x_R/x_c=(A_+/A_c)^(1/ℓ), allowing x_c<x_1. With t=x/x_c, ξ_c=ξ(x_c), ξ_R=ξ(x_R), ζ=ξ/ξ_c, s=ξ/ξ_R, define

    H(t)=∫₀ᵗ u^(d−1)/sqrt(1+u^(2ν)) du,  ŵ(t)=t^(2ν)/(1+t^(2ν)),
    ε_R=x_R^(2/3).

The exact affine map is continuous and strictly increasing on [0,x_R]. Its whole inverse has 0≤s≤1, or 0≤ζ≤ξ_R/ξ_c. Its slow-window inverse has

    A_c^(−1/ℓ)≤t≤T_R,  ξ(x_1)/ξ_c≤ζ≤ξ_R/ξ_c,
    ξ(x_1)/ξ_R≤s≤1,   A_R(x)=A_c t^ℓ exactly.

These geometric domains include t=0 only for the whole inverse. For every 0<t≤T_R, β(x_c t)/β(x_c)=t^ν[1+O(ε_R)]. Insert this and the uniform measure factor into dξ and integrate with a multiplicative error uniform even at arbitrarily small positive t. This proves

    ζ=H(t)/H(1)[1+O(ε_R)],  s=H(t)/H(T_R)[1+O(ε_R)].

Indeed ξ(x_ct)=(v_*²/(c² L m)) x_c^d H(t)[1+O(ε_R)], with the errors taken at each upper limit. For u≤t, 1≤W(t^ν)/W(u^ν)≤(t/u)^ν. Thus t^d/[d W(t^ν)]≤H(t)≤t^d/[(d−ν)W(t^ν)], so the log derivative of H lies in [d−ν,d]. For admissible positive ζ, t/t_ζ=1+O(ε_R) with t_ζ=H^(−1)(ζ H(1)). The approximate inverse is defined for all positive ζ, while the exact one has the finite domain above. Since d−3ν=−1+7ℓ/2≤−17/24, the tail difference of H′ from t^(d−1−ν) is integrable uniformly on [1,∞). Consequently

    H(T)=T^(d−ν)/(d−ν)+O(1) for T≥1,
    ξ_c/ξ_R=(d−ν)H(1) T_R^(−(d−ν))[1+O(T_R^(−(d−ν))+ε_R)].

If A_c→∞ and T_R→∞, then every compact positive ζ interval eventually lies in the divergent slow window. The lower bound follows from t_ζ bounded away from zero uniformly in ℓ, A_R=A_c t^ℓ, and 0<ℓ≤1/12. The upper bound follows from T_R→∞ and monotonicity. If t→0 or ∞ along slow-window slices, their angle tends to longitudinal or transverse, respectively. At fixed s∈(0,1] with T_R→∞, t/T_R→s^(1/(d−ν)) at fixed charge and t/T_R differs from s^(1/(d−ν)) by o(1) uniformly on compact positive s intervals when the charge varies. To see this, the log derivative bound and the relation for s bound t/T_R away from zero uniformly there, so the H tail applies to both arguments. In either case A_R→∞ at these fixed-s slices if A_+→∞.

## Uniform stress transfer

Apply the exact signed transfer before subtracting S_(R,⊥) or S_R. Throughout the slow window,

    (S_R^ray−S_(R,⊥))/m_ax=R³[I(b)−w I_L(b)]+O(E_R).

The endpoint-subtracted form further subtracts S_(R,off) exactly. At bounded b the integral formula applies as stated. At b≥2, multiply the lattice error by b/R³ and use α≤2/23 and b≍A_R≤C R^(1/4) to get O(R^(−19/46)log²(2+R)). Also ε_R≤ℓ⁸ R^(−6), from x_R^ℓ≤ℓ R^(−3/4). The function w has bounded log derivative in the sense |dw/dlog z|≤1/2, so replacing w(z) by ŵ(t) costs O(b ε_R)=O(1/b) in the expansion. Combining the two Hankel expansions gives

    (S_R^ray−S_R)/(m_ax R³)
    = (π²/2)(1−ŵ(t)/2)b − 4π/3 + (π²/(4b))(1+ŵ(t)/2)log b + O(1/b).

For the weighting keep the positive planar and bulk terms. The relative error against their sum is O(δ_R+ε_R), with δ_R=R^(−1/5)+log(2+b)/b². This follows from the plane relative error, the two Hankel errors relative to the leading bulk which stays at least half the axial value, the lattice estimate just given, and the uniform geometric estimate. Write Θ=(π/2)ℓ R b/[r+(π/2)ℓ R b]. The resulting relations are

    S_R^ray/S_R^N=(1−Θ ŵ(t)/2)[1+O(δ_R+ε_R)],
    Q_R=[d B(t^ν)]²(1−Θ ŵ(t)/2)[1+O(δ_R+ε_R)],
    𝒲_R/R²=(ℏ/L) B(t^ν)²[r+(π/2)(1−ŵ(t)/2)ℓ R b][1+O(δ_R+ε_R)].

These three large-b formulas hold with t_ζ in the angle terms, keeping b and Θ at the exact inverse slice. The log derivative bounds prove this substitution at the same error. The raw ratio tends to zero on the displayed divergent-window witnesses since P_⊥=1, m→0, β(x)≤β(x_R)→0, and the matched ratio is bounded. The finite-b integral formula also controls the ratios when b is bounded below by inf λ: I−w I_L≥I−I_L>0 by the Hankel Wronskian and compactness.

## Sharp fixed-charge momentum threshold

Fix positive ℓ, A_+=R^a with 0<a≤1/4, and m=ρ P_⊥β(x_R)R^(−q) for fixed ρ,q>0. There is a unique balance in (0,x_R) for large R. Solving β(x_c)/β(x_R)=ρ R^(−q) gives

    x_c/x_R=ρ^(1/ν) R^(−q/ν)[1+O(ε_R)],
    A_c=ρ^(ℓ/ν)R^(a−qℓ/ν)[1+O(ε_R)].

The order-one balance lies in the divergent slow window exactly for q<q_*:=aν/ℓ. In this case T_R→∞. For q=q_* the balance has bounded A_c→ρ^(ℓ/ν). When ρ>1 it is eventually inside the slow window, and when ρ<1 it is below it. When ρ=1, β(x_1)/β(x_R)=R^(−q_*)[f(x_R)/f(x_1)]³>R^(−q_*), since A>0 and f strictly increases. Thus this exact prefactor places the balance below x_1. An exact balance at x_1 instead uses m=P_⊥β(x_1). For q>q_* the whole slow window lies above x_c. For q≥q_*, every divergent slow slice x≤x_R has z→∞ since z=(A_R/A_c)^(ν/ℓ)[1+O(ε_R)].

At the threshold one can set m=P_⊥β(x(A_*)) for fixed A_*≥1. This places the balance at A_c=A_* exactly and realizes the threshold exponent with asymptotic prefactor A_*^(ν/ℓ). At a fixed t≥A_*^(−1/ℓ) use b=λ A_* t^ℓ and ŵ(t). Then as R→∞ the limits at these bounded-b slices are

    (S_R^ray−S_R)/(m_ax R³) → I(b)−ŵ(t)I_L(b)−4π/3,
    S_R^ray/S_R^N → [I(b)−ŵ(t)I_L(b)]/I(b),
    Q_R → [d B(t^ν)]²[I(b)−ŵ(t)I_L(b)]/I(b).

The fixed charge makes the endpoint plane O(R²). Also E_R/R³→0 at bounded b. The same limits hold at fixed ζ with t=t_ζ in the interior of the limiting slow domain. At the lower boundary the moving exact label ξ(x_1)/ξ_c gives t=A_*^(−1/ℓ) exactly. In the supercritical regime t_min=A_c^(−1/ℓ)→∞, so no fixed ζ lies in the slow domain eventually. On any slow slice with b→b_* finite the same integral formulas use B(∞), w=1 and b_*, by uniform convergence to that angle and continuity. In particular this regime does not require a large-b approximation at the start of the slow window.

## Fixed-charge divergent balance and order of limits

In the subcritical regime let M_R=(S_R^ray−S_R)/(m_ax R³ b_R(x)), with exact local b_R. For compact positive ζ intervals, put z_ζ=t_ζ^ν. Then

    M_R → (π²/2)(1−w(z_ζ)/2),
    S_R^ray/S_R^N → 1−w(z_ζ)/2,
    Q_R → [dB(z_ζ)]²(1−w(z_ζ)/2).

Here Θ→1 by fixed positive charge. The first limit decreases strictly from π²/2 to π²/4. The third begins at 1, dips below 1 and crosses 1 once at positive angle. To prove uniqueness, set η=z², k=d/(2ν). Then

    sqrt(Q(z))=k ∫₀¹ v^(k−1) sqrt((1+η/2)/(1+η v)) dv.

Differentiation has sign 1/2−E_η[v] for the probability weight proportional to v^(k−1)(1+η v)^(−3/2). The mean decreases strictly because its derivative is −(3/2)Cov_η(v,v/(1+ηv)), which is negative by the independent-copy covariance formula for two strictly increasing functions on (0,1). The mean starts at k/(k+1)>1/2. After u=ηv, the rescaled density has finite nonzero limiting mass on (0,∞) since 1<k≤23/21<3/2, and the factor u/η times its truncation converges to zero by dominated convergence. Thus there is exactly one minimum. The small-z coefficient of Q−1 is 2ν/(d+2ν)−1/2=−ℓ/(d+2ν). Its limit at infinity is d²/[2(d−ν)²]≥1058/625>1, proving a unique positive crossing. At that angle the leading affine-weighted ratio transfers while the matched ratio differs from 1.

For the exact R134 witness take S=κ=v_*=a_*=ℏ=1, A=3, μ=0, ℓ=1/24, L=16/15, J²=62/675, d=47/24, ν=15/16 and r=47/48. Set p_⊥=(1,0) and p₁=m_R=β(x_c)>0. Use

    x_R=24^(−24)R^(−18),   x_c=24^(−24)R^(−21),
    A_+=R^(1/4),   A_c=R^(1/8),   T_R=R³.

The β(x_R)², m_R, β(x_R) exponents are −540/16, −315/16, −270/16, respectively. Hence β(x_R)²≪m_R≪β(x_R) with effective q=45/16<q_*=45/8. Exact slow t domain [R^(−3),R³] corresponds to the moving ζ endpoints ξ(x_1)/ξ_c and ξ_R/ξ_c. The upper limit grows as R^(49/16)/[(49/48)H(1)], or equivalently ξ_c/ξ_R∼(49/48)H(1)R^(−49/16). Since H(t)∼t^d/d as t↓0, the lower label satisfies ξ(x_1)/ξ_c∼R^(−47/8)/[dH(1)]. At ζ=1 exactly z=1 and M_R→3π²/8. The three-term matched formula has O(R^(−1/8)) error before division by b, and Q_R has O(R^(−1/5)) error against its fixed-charge profile, on compact positive ζ intervals. Indeed b≍R^(1/8) and the possible Θ correction is O(R^(−9/8)). With the same x_R, exact threshold and supercritical controls use x_c=x(2)=24^(−24)2^24 R^(−24) and x_c=24^(−24)R^(−27), respectively, still with m_R=β(x_c). The effective q values are 45/8 and 135/16. Their lower t bounds are 2^(−24) and R³. Both controls also satisfy β(x_R)²≪m_R≪β(x_R).

The affine-first inner limit of M_R is zero at fixed R, using the fixed-mode tail estimate above and q_eff≤q to bound S_R^ray−S_R by O_(R,ℓ)(x^(2ℓ)(1+|log x|)²). Division by b proportional to x^ℓ makes this vanish. The cutoff-first value is read from the inner profile, so

    lim_(R→∞) lim_(ζ↓0) M_R = 0,    lim_(ζ↓0) lim_(R→∞) M_R = π²/2.

In the outer s chart the fixed-s inverse has x(sξ_R)/x_R→s^(48/49) and z→∞. At each finite R, s↓0 gives Q_R→1 because m_R>0 and both endpoint sums equal S_R. This gives

    lim_(R→∞) lim_(s↓0) Q_R = 1,    lim_(s↓0) lim_(R→∞) Q_R = 4418/2401.

Setting m=0 at finite R before the affine endpoint gives Q_R→8836/2401. The factor of two comes from the directional bulk weight at divergent b, which is absent from the endpoint where the gradient vanishes. In the outer profile 𝒲_R(s)/𝒲_R(1)→s^(2/49). For the unit longitudinal ray with its own normalized affine label the corresponding power is 1/47. Q_R uses the same cosmological slice in its numerator and denominator.

At an absolute affine label 0<ξ<ξ_T(1), where ξ_T(x)=∫₀ˣ a_geom dt with P_⊥=1, dominated convergence gives uniform ξ_(m_R)(x)→ξ_T(x) on the prepared interval. The densities converge pointwise for x>0 and are bounded by a_geom dt/dx. Inverse slices converge to an interior transverse slice and stay in a positive compact subset. At such slices the current gives |u′|²+q_eff|u|²≥sqrt(q_eff). In the box R/4≤n₁,n₂≤R/2, |n₃|≤R/4, there are at least a constant times R³ modes for large R, with both h,K≥R/4. Hence sqrt(q_eff)≳R uniformly in angle there, and G≥G₀ is bounded below on the compact subset. The exact weighting with J²m_ax π/ℓ=ℏ L yields 𝒲_R/R³≳R, so this separate cutoff-first limit diverges. Taking ξ↓0 first gives the endpoint J²S_R/(L²d²) at each R. After division by R³ and passage to the cutoff limit the value is 30/2209. Setting m=0 first gives 120/2401 in the same order and normalization.

## Positive charges tending to zero with a shrinking balance layer

More generally, if ℓ→0, A_c→∞, T_R→∞ and ℓ R A_c→γ∈[0,∞), then on compact positive ζ intervals the same inverse converges to the d=2, ν=1 inverse, and ℓ R A_R(x)→γ, since t^ℓ→1 there. For the above physical fixture take integers j≥2,

    R=j^12,  ℓ=j^(−14),  A_c=j²,  A_+=j³,
    x_c=j^(−24 j^14),  x_R=j^(−23 j^14),  m=β(x_c),
    p_⊥=(1,0),  p₁=m,  T_R=j^(j^14),  γ=1.

Here β(x_R)²≪m≪β(x_R), since the three powers of j in the leading factors are −46ν j^14, −24ν j^14 and −23ν j^14. The lower t bound is j^(−2 j^14). Fixed positive ζ gives A_R≈j², while ℓ R=j^(−2)→0. This resolves the finite angle on an intermediate affine scale ξ_c/ξ_R→0 with a transverse outer angle. At d=2 and ν=1, H(t)=sqrt(1+t²)−1 and B(z)=W(z)/(1+W(z)) by integration. On compact positive ζ intervals the inverse converges uniformly to t=sqrt(Y²−1) with Y=1+(sqrt(2)−1)ζ. Indeed the integrands converge uniformly on compact intervals away from zero and have an integrable common bound near zero, and the log derivative controls inversion. With λ(0)=4/9 and ℓ R b_R→(4/9)γ, the limits are

    M_R → (π²/4)(1+1/Y²),
    S_R^ray/S_R^N → [1+(πγ/9)(1+1/Y²)]/[1+2πγ/9],
    𝒲_R/R² → [Y/(1+Y)]²[1+(πγ/9)(1+1/Y²)],
    Q_R → [2Y/(1+Y)]²[1+(πγ/9)(1+1/Y²)]/[1+2πγ/9].

For the exact γ=1 path the weighted value at ζ=1 is 2(1+π/6)/(1+sqrt(2))². Reversing the inner limit order of M_R again gives 0 and π²/2. For 𝒲_R/R² the affine-first order gives 1/4 by the endpoint sums with ℓ R→0 and d→2. The cutoff-first inner order gives 1/4+π/18 by Y↓1 in the displayed profile. In the outer chart at fixed s>0, x/x_R→s, z→∞ and ℓ R A_R∼j, so 𝒲_R/(j R²)→π/9 and Q_R→2 there. In that chart the finite-cutoff affine endpoint of Q_R is 1, giving ordered limits 1 and 2. All ratios use positive charge at every finite cutoff.

## Replay

Save the supplied intermediate-oblique-check.py and run python3 -IB intermediate-oblique-check.py. The Fraction assertions verify exponents, normalization coefficients, domain inequalities and rational limit constants. The uniform bounds, inverse convergence and limit orders follow from the analytic argument above and the explicitly stated input estimates.
