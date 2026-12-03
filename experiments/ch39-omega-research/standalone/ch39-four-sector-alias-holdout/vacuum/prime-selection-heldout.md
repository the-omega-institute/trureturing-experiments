# Fixed residue and reflection model at the geometric alias

**Result (conditional written proof and directed numerical enclosure).** At the reference zero n=2,852,211,511, the unique pure-prime winner is 2. At the actual alias n=766,838,725,799 and signed difference-clock center, the unique winner at M=M0 is 31. The permitted pure-2 state has a strict descent direction towards another prime. At fixed reference angle the alias's prime-two phase still passes the original preselection test. The phase separation alone therefore supplies neither a prime-selection switch nor a vacuum-stability theorem.

## Fixed inputs and scores

Use the two independent uniform residue registers, one equality projection, nineteen thermal states with multiplicities (7,6,6), T=29/21, λ=1/20000000, τ=Tλ², M0=2·10¹⁶ GeV, equal reflection signs with K=1, b0=d(0,0,1,−1), and the source radial local terms a exp(4x)+c exp(12x) with x=log(M/M0). The source chose a,c once at the reference with V=5·10⁻¹⁶ and Vx=0, and set the exp(8x) coefficient to zero. None of these terms is fitted at the alias. The fixed-source signed angle is the principal representative of γ(θ724−θ804)/(2π), where θj=acos(1−j/1734). These conventions give the same positive angle at the reference as in the source and the negative angle at the alias. The two-phase shell certificate gives the raw-return sup distance below 2·10⁻⁵. Its dyadic height brackets with counts [n−1,n] are the actual-zero inputs of this replay.

Write ω=exp(2πi/3) and

\[
k_{p,j}=\Re\frac{(\exp(2\pi i d)-1)e^{i\gamma\log p}\omega^j}{T\lambda},\quad
Q_p(x)=\frac1{19p}\left(7e^{e^x k_{p,0}}+6e^{e^x k_{p,1}}+6e^{e^x k_{p,2}}\right).
\]

The factor 1/p is the exact equality fraction p/p². The score is log Qp(0). At the reflection center both backgrounds coincide, so the reflected thermal potential in units of M0⁴ equals −τe^{10x} log Qp(x). Shared matter and local terms cancel from comparisons at fixed x,b0.

| Actual point or control | d (nanoturns) | log Q2 | log Q3 | log Q5 | log Q31 | log Q59 | winner |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Reference | 93.41523259 | 6.406548113 | 5.679677508 | 5.715892143 | 3.907860643 | 3.115082311 | 2 |
| Alias | −6485.38108460 | 297.031710575 | 572.732742489 | 310.141271122 | 584.860764612 | 584.798744686 | 31 |
| Alias prime phases at reference angle (control) | 93.41523259 | 6.808677688 | 3.733127990 | 5.733190276 | 0.521552022 | −0.207754089 | 2 |

The underlying enclosures for these and all enumerated primes are in the accompanying JSON. At the alias p=31 is below the p=2 thermal potential by more than 9.93695·10⁻¹³ M0⁴. Its smallest pure-competitor gap is greater than 2.14116·10⁻¹⁶ M0⁴, against p=59. At the reference p=5 is the closest pure competitor and the gap exceeds 2.38440·10⁻¹⁵ M0⁴.

## Exhaustiveness proof

Let s=|(exp(2πid)−1)/(Tλ)| at x=0. The common unnormalized peak (with only the factor 1/19) is Zpeak=(7exp(s)+12exp(−s/2))/19. For each Fourier harmonic of exp(s cos t), the coefficient is nonnegative (this follows by expanding exp((s/2)e^{it})exp((s/2)e^{−it}) in absolutely convergent power series). The weighted three-direction sum has Fourier multiplier 1 for multiples of 3 and 1/19 otherwise. Consequently its maximum occurs when all Fourier cosines equal 1. For every prime, Qp≤Zpeak/p. The script evaluates every prime up to 73, then bounds every omitted prime by log Zpeak−log 79. At the alias this last quantity is less than 584.787799, strictly below the runner-up score 584.798744686. All comparisons use the Arb balls. A finite label distribution α has partition sum Σp αp Qp, and is uniquely maximized at unit mass on the unique winning label. The function −log is strictly decreasing, which proves the pure-label energy ordering and all finite-mixture conclusions.

## Preselection and stability

The signed principal prime-two phases are about +0.3781093632206010 and −0.2488111277543312 turns. Their circular separation is [0.3730795090250678 ± 4.94·10⁻¹⁷] turns. The source's sufficient preselection inequality Q2>Zpeak/3 has log margin about +0.003098361 at the reference and −291.026923429 at the alias. Its failure alone would leave selection undecided. Here the actual p=3 and p=31 comparisons strictly disprove the pure-2 condition. For the explicit phase control, the same sufficient log margin is +0.405227936, hence independently of the other prime phases the alias phase of γ log 2 can still select 2 at the reference angle. The geometric alias does not fix the angle: its |d| is about 69.4 times the reference magnitude and its sign is reversed. The fixed model uses this signed input.

At the alias b0, even allowing the scale to move leaves a strong exclusion on the reference scale neighborhood. Set r=M/M0 and Kp=max_j k_{p,j}. The single largest term of p=3 has multiplicity at least 6, so Q3≥(6/57)e^{rK3}, while Q2≤(1/2)e^{rK2}. Thus

\[
\log(Q_3/Q_2)\ge r(K_3-K_2)+\log(6/19)-\log(3/2).
\]

The enclosed difference K3−K2 exceeds 276.106989, and the bound is greater than 1.20292528 for every r≥0.01. At pure 2 the one-sided derivative along α=(1−ε)δ2+εδ3 is −τe^{10x}(Q3/Q2−1)<0. Hence a pure-2 vacuum with allowed label variations cannot be a local minimum at this center for M≥M0/100. The direction already belongs to the convex set of finite probabilities. Both reflection signs give the same descent at b0, and the original local radial coefficients cancel. A preselected singleton {2} removes this physical variation by assumption. Its conditional angular and radial stability would require a separate analysis of that restricted model and corresponding physical justification.

The thermal piece's radial force at x=0 is W_x=−τ(10 log Qp+⟨k⟩). The operator P=(∂x−4)(∂x−12) gives PW=τ(12 log Qp−5⟨k⟩−Var(k)). Their values for the top two labels and p=2 are recorded in JSON. The p=31 alias thermal force is about −2.22266·10⁻¹¹, versus −2.49668·10⁻¹³ for reference p=2. The force difference of the thermal terms alone is enclosed near −2.19770·10⁻¹¹. Reflection gives angular force zero and mixed radial-angular block zero at the specified center on each smooth branch. The reference angular and radial lower bounds apply to the reference vacuum under the original assumptions. The absolute matter term and derivatives at the alias enter the full fixed-action radial equation. The comparison here determines exact prime ranking and excludes pure-2 local stability in the stated range. A complete p=31 radial root, its vacuum energy and the stability of all fields still require the full action test. The four common-action questions remain open.

## Evidence and replay

- [Actual-zero and geometric-alias certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)
- [Residue projection and all-prime peak](https://github.com/the-omega-institute/trureturing-experiments/blob/487dc7002cad1fda5997de75b3b87a7556da3f4c/experiments/ch39-omega-research/replay/ch39-finite-residue-prime-vacuum.md)
- [Finite equal-sign reflection](https://github.com/the-omega-institute/trureturing-experiments/blob/99c8d8d13fcff0e56e690eac71027fa5a7281b52/experiments/ch39-omega-research/replay/ch39-clock-reflected-sign-vacuum.md)
- [Source shared fixed radial action](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-reflected-shared-radius.md)

Use the [package replay](../README.md#replay) to verify the four small source files and run `prime-selection-heldout.py`. The script uses python-flint 0.9.0, FLINT 3.6.0 and 192-bit directed enclosures. It reads the JSON inputs at the fixed commits and records their SHA-256. It relies on the published actual-zero certificates and independently recomputes the scores, exhaustive label comparisons and scale exclusion. The result has written-proof and interval-computational status.
