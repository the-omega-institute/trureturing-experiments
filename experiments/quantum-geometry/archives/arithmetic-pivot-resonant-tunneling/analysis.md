# Cycle 12 analytic verification

## 1. Shrinking widths and the constrained floor

Write `φ(u) = e^{u/2} f(e^u)` and let `dν(t) = |φ̂(-t)|² dt/(2π‖φ‖²)` with Fourier phase `e^{-itu}`. Then `K(u) = ∫ e^{itu} dν(t)`. For a log profile supported on an interval of length `R`, Cauchy–Schwarz gives `ν([-M,M]) ≤ MR/π` for every `M`. More generally, pointwise decay of the normalized positive-definite correlations at every nonzero separation implies escape from each bounded frequency interval. Integrate `K` against a centered Gaussian and use its positive Fourier transform, which is bounded below on each such interval. This proof needs no moment cancellation or finite spectral variance.

On one prime-power branch the log distances are integer multiples of `log p`. The spectral norm of the off-diagonal block is bounded by the maximum absolute row sum, at most `2∑_{j≥1} sup_{|v|≥j log p} |K_R(v)|`. This vanishes under shrinking compact support or uniform Schwartz bounds on the rescaled profile. The uniform bound covers growing branch sizes. Between the branches, for a closest pair at gap `Δ` with Schur survival factors `η_a,η_b`, the projection contraction gives
```
corr ≥ B_1A = 1 − [1 − Re K_R(Δ)]/sqrt(η_a η_b).
```
For a fixed continuous rescaled correlation with survival bounded below, `Δ/R → 0` forces correlation to tend to one. If `Δ/R → ∞`, the uniform row and column bounds drive the cross block to zero under compact support or Schwartz decay. With only the root eliminated, the diagonal survival terms have uniform positive lower bounds and the rank-one correction tends to zero by the same branch bounds. A finite nonzero `Δ/R` samples the kernel at a nonzero argument and can land in a negative lobe. A desired correlation cap `1−ε` implies `1−Re K_R(Δ) ≥ q = ε√(η_aη_b)`. Since `1−cos(tΔ) ≤ q/2` on `|t| ≤ √q/Δ` and is at most two elsewhere, the mass outside that frequency threshold is at least `q/4`. The numerical table uses `ε=0.01`, giving the nominal thresholds `0.1/Δ` and also the thresholds adjusted for Schur survival.

Rescaling the Cycle 9 Schwartz profile changes the tilt in the two Mellin moments. For `v=u/R`, the corrected profile is proportional to `(v²−1−R²/4) exp(−v²/2)`. Put `b=R²/4` and `D=3/4+b+b²`. The normalized kernel at `x=u/R` is
```
[1 − (3/4+b/2)x²/D + x⁴/(16D)] exp(−x²/4).
```
Here the Fourier density on the scaled line is proportional to `(t²+b)² exp(−t²)`. The fixed rescaled Cycle 9 kernel uses `b=1/4` at every width. They agree at `R=1`.

For real profiles, the Fourier mean is zero by symmetry, so variance equals `‖φ′‖²/‖φ‖²`. The two cancellation moments impose orthogonality to both `cosh(u/2)` and `sinh(u/2)`. Set `a=R/2`, `x=a/2`, `θ=ωa`, and `Q=sinh(2x)/(2x)`. The real minimizer separates by parity. In the even sector the Dirichlet eigenvalues start at `(π/2a)²,(3π/2a)²`. In the odd sector they start at `(π/a)²,(2π/a)²`. All coefficients of the respective tilt against the parity Dirichlet bases are nonzero, as direct integration at the Dirichlet frequencies shows. The rank-one resolvent secular function is strictly increasing between adjacent poles and has one root between the first two poles. At that root the constrained energy is the first constrained eigenvalue by interlacing.

Dirichlet endpoint cancellation holds identically for both proposed profiles. Integrating the orthogonality constraint gives
```
θ sin θ = [A(θ²+x²)−x tanh x] cos θ,  A=(1+Q)/(2cosh² x).
[x coth x−B(θ²+x²)] sin θ = θ cos θ,  B=(Q−1)/(2sinh² x).
```
The first equation is equivalent to the displayed even equation in the request. The integrals of the squared tilts are `a(1+Q)` and `a(Q−1)`. The numerators of the integrals of `cos(ωu) cosh(u/2)` and `sin(ωu) sinh(u/2)` follow by differentiating the antiderivatives
`[ω sin(ωu) cosh(u/2)+(1/2) cos(ωu) sinh(u/2)]/(ω²+1/4)` and
`[(1/2) sin(ωu) cosh(u/2)−ω cos(ωu) sinh(u/2)]/(ω²+1/4)`.
Applying `−d²/du²−ω²` to the constrained function gives a scalar multiple of its tilt. The tilt term vanishes in the energy by orthogonality, so the Rayleigh quotient equals `ω²`. The quadrature checks the squared energy and mass separately.

For the strict even–odd order, the even root is at most `π` when `x²(Q−1)/(Q+1) ≥ π²`, by the even secular sign at `π`. The odd root is above `3π/2` when `x²(Q+1)/(Q−1)<(3π/2)²`, by the odd secular sign there. Since `Q−1≥2x²/3`, the first test holds for `x²≥π²+3`, and the second holds for `x²≤π²+3` because `x²+3≤π²+6<(3π/2)²`. The strict interlacing intervals give the ordering for all widths. At small width the even constraint tends to the constant constraint, and the odd constraint tends to the linear constraint. Their dimensionless equations become `tan θ=θ` and `(3−θ²) sin θ = 3θ cos θ`.

For arbitrary complex profiles the infimum of the centered variance is `π²/R²`. Centering the spectrum corresponds to modulation and gives the lower bound by unconstrained Dirichlet Poincaré. For the upper bound, start with a smooth compactly supported approximation to the Dirichlet ground state and modulate by `e^{ivu}`. Correct the two moments using fixed smooth interior test functions with invertible moment matrix. The moment errors decay faster than any power of `v`, so the corrections tend to zero even after demodulation and differentiation. The even constrained eigenvalue is the sharp real-profile variance floor and the sharp uncentered second-moment floor over real or complex profiles.

## 2. Reciprocal arithmetic mean kernel

Set `g=gcd(m,n)`, `a=m/g` and `b=n/g`. When `a,b` are squarefree, `μ(ar)μ(br)=μ(ab)μ(r)²` for `gcd(r,ab)=1` and vanishes for the other `r`. Either nonsquarefree reduced ratio factor makes all coefficients zero. Summing with weight `(lcm(m,n)r)^{-2σ}` leaves the Euler product `ζ(2σ)/ζ(4σ)` with its factors for primes dividing `ab` removed. Dividing by the square roots of both diagonal values turns each prime factor into `1` on the diagonal, `−c_p = −1/(p^σ+p^{-σ})` on each of the two adjacent diagonals and zero elsewhere. Each finite factor is positive definite by strict diagonal dominance for `σ>0`. The normalized expression extends to `σ=1/2`, where the unnormalized formula has a pole.

For disjoint prime sets the root factorization is `H_AB=H_A1 H_1B`, so root elimination gives an exact zero cross block. In L4 the complete shared `2` coordinate gives the corresponding tensor factorization with `H_II^{-1}`. In L7b all the additional separators belong individually to one of the two branches, and successive Schur complements preserve the original zero block. For L1 on `[1,2,3]`, `H_12=−c₂`, `H_13=−c₃`, `H_23=c₂c₃`. Scalar elimination gives `S_13=−c₃(1−c₂²)`, `S_11=1−c₂²`, and `S_33=1−c₂²c₃²`. The requested canonical correlation follows by division. The direct summation check uses `N=2048` with certified remainder `lcm(m,n)^{-2σ} N^{1−2σ}/(2σ−1)`. The infinite formula identity is exact, while the finite sum retains its remainder.

## 3. Gaussian finite-height kernels

For real `t`, zeta conjugation makes the windowed weight even. The sine term integrates to zero and the cosine formula gives real symmetry for each sign. For either sign, integrate the squared modulus of a finite exponential polynomial with positive weight almost everywhere. Distinct log frequencies are linearly independent, so every finite Gram matrix with finite entries is positive definite. At `σ=1` the direct windowed diagonal diverges because of the zeta pole at `t=0`. The reciprocal integrand has a removable zero there.

### Explicit bound for σ > 1

Use $W_T(t)=e^{-t^2/(2T^2)}/(\sqrt{2\pi}\,T)$, $F=\zeta$ or $1/\zeta$, and $f(k)=1$ or $\mu(k)$, respectively. For $m,n\ge 1$, the entry carries the factor $(mn)^{-\sigma}e^{-it\log(m/n)}$ inside the integral of $\lvert F(\sigma+it)\rvert^2$ against $W_T(t)\,dt$. Write $G^{\mathrm{AP}}_{m,n}$ for the contribution of $mk=nl$. Absolute convergence permits termwise integration, and the Gaussian Fourier transform gives the exact residual

$$
G_{m,n}(\sigma;W_T)-G^{\mathrm{AP}}_{m,n}(\sigma)
=\sum_{mk\ne nl} f(k)f(l)(mk\cdot nl)^{-\sigma}
   e^{-\frac12 T^2\log^2(mk/nl)} .
$$

For each orientation of $mk,nl$, let $a$ denote the larger integer and $b$ the smaller one. The divisibility conditions restrict the sum, with at most one $(k,l)$ for each ordered $(a,b)$ in that orientation. For $a/2\le b<a$ we have $(ab)^{-\sigma}\le 2^\sigma a^{-2\sigma}$ and $\log(a/b)\ge (a-b)/a$. Writing $h=a-b$, extend the sum over $h$ and bound the decreasing Gaussian by its integral over the preceding unit intervals. This gives

$$
\sum_{h=1}^{\infty}e^{-\frac12(Th/a)^2}
\le \int_0^\infty e^{-\frac12(Tx/a)^2}\,dx
=\frac{a}{T}\sqrt{\frac{\pi}{2}} .
$$

Summing over $a\ge 2$ gives $(2^\sigma/T)\sqrt{\pi/2}\,(\zeta(2\sigma-1)-1)$ per orientation. For $b<a/2$ we have $\log(a/b)>\ln 2$, and the unrestricted sum of $(ab)^{-\sigma}$ for positive $a,b$ is $\zeta(\sigma)^2$. The two orientations give the uniform entrywise bound for every $T>0$.

$$
\big|G_{m,n}(\sigma;W_T)-G^{\mathrm{AP}}_{m,n}(\sigma)\big|
\le 2\left[
\frac{2^\sigma\sqrt{\pi/2}\,(\zeta(2\sigma-1)-1)}{T}
+\zeta(\sigma)^2e^{-\frac12 T^2(\ln 2)^2}
\right].
$$

The original certificate script also checks the weaker finite-truncation bound in each entry at $\sigma=5/4$. The new check in `summarize.py` evaluates the displayed bound at 320-bit working precision and verifies a strict interval inequality against the certified maximum entry difference on both L2 and L2b for each sign and each $T=2,4,8,16,32$.

### Conditional rate for 1/2 < σ ≤ 1

Assume RH. Fix $m,n,\sigma$, with $1/2<\sigma<1$ for either kernel or $\sigma=1$ for the reciprocal kernel. Use Littlewood's RH bound $\lvert\zeta(u+iv)\rvert,\lvert1/\zeta(u+iv)\rvert\ll_{\eta,u}(1+|v|)^\eta$ on fixed lines $u>1/2$ away from the direct pole, with the corresponding uniform estimate on closed strips at large $|v|$. At $s=1$ the reciprocal is holomorphic with value zero. The direct window integral at $\sigma=1$ diverges at $t=0$.

Choose $0<\eta<\sigma-1/2$, put $s=\sigma+it$, and use the smoothed series $S_X(s)=\sum_{k\ge1} f(k)k^{-s}e^{-k/X}$ for $X\ge2$. Start from Mellin inversion on $\operatorname{Re} w=c>\max(0,1-\sigma)$, so that $S_X(s)$ is the integral of $F(s+w)\Gamma(w)X^w$ there with the factor $1/(2\pi i)$. Shift to $\operatorname{Re} w=1/2+\eta-\sigma\in(-1,0)$. The horizontal contour integrals vanish by Stirling's exponential decay and the fixed-strip growth bound. The gamma pole at $w=0$ contributes $F(s)$. For the direct kernel, $w=1-s$ also contributes $P_X(s)=X^{1-s}\Gamma(1-s)$. For the reciprocal kernel put $P_X=0$. Thus $S_X=F+P_X+E_X$, where

$$
|E_X(\sigma+it)|\ll_{\sigma,\eta}X^{1/2-\sigma+\eta}(1+|t|)^\eta .
$$

Indeed, along the shifted line use $(1+|t+v|)^\eta\le(1+|t|)^\eta(1+|v|)^\eta$ and the integrability of $|\Gamma(1/2+\eta-\sigma+iv)|(1+|v|)^\eta$ over $v$.

Let $\langle A\rangle_T=\int_{\mathbb R} A(t) W_T(t)\,dt$. The absolute error caused by replacing $\lvert F\rvert^2$ with $\lvert S_X\rvert^2$ in an entry is bounded by $(mn)^{-\sigma}$ times

$$
2\langle |F||E_X|+|F||P_X|\rangle_T
+2\langle |E_X|^2+|P_X|^2\rangle_T .
$$

The $E_X$ terms are $O(T^{2\eta}X^{1/2-\sigma+\eta})$ for $T\ge2$, since the Gaussian moment of $(1+|t|)^{2\eta}$ is $O(T^{2\eta})$ and $1/2-\sigma+\eta<0$. For the direct kernel, Stirling bounds $P_X$ by $X^{1-\sigma}$ times a fixed polynomial in $1+|t|$ times $e^{-\pi |t|/2}$. Using $\sup W_T=1/(\sqrt{2\pi}\,T)$ and integrating the exponentially decaying functions gives $O((X^{1-\sigma}+X^{2-2\sigma})/T)$ for the two pole terms.

Expand the smoothed product by absolute convergence. On the resonant diagonal write $k=(n/g)r$, $l=(m/g)r$, $g=\gcd(m,n)$, and $D=(m+n)/g$. The diagonal smoothing error is bounded by

$$
\operatorname{lcm}(m,n)^{-2\sigma}
\sum_{r\ge1}r^{-2\sigma}\min(Dr/X,1).
$$

Splitting at $\lfloor X\rfloor$ gives $O_{m,n,\sigma}(X^{1-2\sigma})$ for $\sigma<1$ and $O_{m,n}(X^{-1}\log(2X))$ for $\sigma=1$. For the off-diagonal contribution, order $a,b$ as above and put $Q=\max(m,n)$. The smoothing factor is bounded by $e^{-(a+b)/(QX)}$. In the near range keep $e^{-a/(QX)}$ and use the same Gaussian sum for $h\ge1$. This gives a bound proportional to

$$
\frac{1}{T}\sum_{a\ge2} a^{1-2\sigma}e^{-a/(QX)}.
$$

For $\sigma<1$ this sum is $O_{Q,\sigma}(X^{2-2\sigma})$ by the integral against $x^{1-2\sigma}e^{-x/(QX)}$. At $\sigma=1$ it is $O_Q(\log(2X))$ by splitting the harmonic sum at $\lfloor X\rfloor$ and bounding the rest by a rescaled exponential integral. In the far range the bound is at most a constant times $e^{-T^2(\ln 2)^2/2}(\sum_{a\ge1}a^{-\sigma}e^{-a/(QX)})^2$. The squared sum is $O_{Q,\sigma}(X^{2-2\sigma})$ for $\sigma<1$ by integration and $O_Q(\log^2(2X))$ at $\sigma=1$ by the same split.

For $1/2<\sigma<1$, put $A=2/(3-2\sigma)$ and $X=T^A$. Then

$$
X^{1/2-\sigma}=T^{-(2\sigma-1)/(3-2\sigma)}
=\frac{X^{2-2\sigma}}{T},
\qquad
X^{1-2\sigma}=\big(X^{1/2-\sigma}\big)^2 .
$$

For any given $\varepsilon>0$ choose $\eta$ with $(2+A)\eta<\varepsilon$ and $\eta<\sigma-1/2$. The entrywise error is $O_{m,n,\sigma,\varepsilon}(T^{-(2\sigma-1)/(3-2\sigma)+\varepsilon})$. At $\sigma=1$ put $X=T^2$. The shifted-line term is $O(T^{-1+4\eta})$, the near contribution is $O(T^{-1}\log(2T))$, and the diagonal smoothing error is $O(T^{-2}\log(2T))$. Choosing $4\eta<\varepsilon$ gives $O_{m,n,\varepsilon}(T^{-1+\varepsilon})$ for the reciprocal kernel. Continuity of the finite Schur complements and canonical correlation holds at the positive definite arithmetic limits.

### Explicit critical-strip tail

For `t≥4` and `s` in the disk of radius `7/5` about `3/2+it`, Euler summation gives `|ζ(s)|≤M=12(t+4)`. Indeed `ζ(s)=s/(s−1)−s∫₁∞ {u}u^(−s−1)du` and `Re s≥1/10`. The center value has magnitude ≥1/3 by the absolutely convergent inverse series and `ζ(3/2)≤3`.

Jensen bounds the number of zeros in radius `6/5` by `log(3M)/log(7/6)`. Divide out the disk Blaschke factors of these zeros. The quotient has modulus ≤M and is zero-free in that disk. Harnack on `log(M/|quotient|)` at distance ≤1 gives a factor of 11. On RH each removed factor at `σ+it` has modulus ≥`(σ−1/2)/(11/5)`. Thus for `δ=σ−1/2>0`,
```
|1/ζ(σ+it)| ≤ [36(t+4)]^[11 + log(11/(5δ))/log(7/6)].
```
The direct bound uses `M²` for the squared weight. If its polynomial envelope is `[C(t+4)]^P` and `L/T²−P/(L+4)>0`, the log derivative of the Gaussian times the envelope is decreasing. Its integral beyond `L` is bounded above by
```
2[C(L+4)]^P exp(−L²/(2T²)) /
[√(2π) T (L/T²−P/(L+4))].
```
The implant multiplies this tail by at most 16 for either sign at the cutoffs used. This envelope and the finite quadrature error are both included in the reported infinite-height balls. The reciprocal strip tails use external RH. The direct strip and both `σ=5/4` tails are unconditional. The cutoff is selected by the bound, since `e^−128≈2.57×10^−56` alone does not bound a weighted tail.

## 4. Zero sensitivity

For a zero of order `m₀` at `ρ₀=σ₀+iγ₀`, set `D=ζ^(m₀)(ρ₀)/m₀!`. Locally the inverse weight is asymptotic to `W(γ₀)/[|D|²(δ²+(t−γ₀)²)^m₀]`. After multiplying by `δ^(2m₀−1)`, a fixed segment around the zero converges to a point mass by the substitution `t=γ₀+δu`. The conjugate pair contributes the real Gram with scalar coefficient
```
R = 2 W(γ₀) √π Γ(m₀−1/2)/( |D|² Γ(m₀) ).
```
For a simple zero this is `2πW(γ₀)/|D|²`. The normalized Schur trace on two prime nodes is at least the sum of the pair residuals in the limit inferior. In a pair alone, minimization over the root coefficient gives `c=Re(m^−ρ₀)` and residual `R m^(−2σ₀) sin²(γ₀ log m)`. For distinct primes both sine factors cannot vanish at any positive ordinate, since that would force a rational ratio of their logarithms. These give the claimed local exponent and positive lower bounds for both the entry and the Schur trace. An exact full-line asymptotic additionally needs the scaled background to vanish or to be included in the limiting Gram. For the implant under external RH, the remaining zeta zeros are a fixed positive horizontal distance away, so the uniform polynomial tail with the Gaussian gives the needed domination. Any off-axis pair is consequently interpreted here through this mock, with the local calculation applicable hypothetically to zeta.

For real zeta approaching its critical line, use a finite set of simple conjugate pairs. The lower bounds are `∑ R_k` for the root entry and, for the trace,
```
∑_{m=2,3} [m^−1 ∑ R_k
          − (∑ R_k m^−1/2 cos(γ_k log m))² / ∑ R_k].
```
This is the Schur complement of the entire residue Gram. It includes the weighted variance of the pairwise minimizing coefficients, which makes the result larger than the sum of the pairwise minimum residuals unless the coefficients agree. A global equality to the infinite simple-pair sum requires simplicity and control of the scaled tail uniformly as `δ→0`. The finite computation gives partial-residue lower bounds and measurements at the requested positive `δ`.

For the mock, matching both conjugate values using two real coefficients is possible since `Im(2^−ρ₀)≠0`. The interpolated residual is `O(|t−γ₀|)` near each pole and its squared contribution is bounded after dividing by `δ²+(t−γ₀)²`. The uniform far tail and the variational characterization prove `S_33|{1,2}=O(1)`. In fact the root-pair Gram on the separator has positive minimum eigenvalue of order `δ^−1`. The cross term with the chosen interpolated residual is at most `O(log(1/δ))` locally, so optimizing the coefficients changes the finite residual norm by at most `O(δ log²(1/δ))`. This proves convergence to the interpolated residual integral at the implanted line.

For reciprocal quadrature near narrow poles, the finite integration contour is shifted upward in complex `t` and the crossed simple poles are added with `2πi` times their residue. Arb evaluates `ζ(σ+it)ζ(σ−it)` and the implant as meromorphic functions of complex `t`, preserving analyticity for the validated integration. Using an absolute square or projecting to real values within the complex integrator would lose that property.

For several of the longest integrations, an Arb Taylor polynomial encloses zeta on the complex ellipses supplied to the quadrature. If its center is `s_c` and the evaluation point has distance `r<3/4`, the omitted tail from degree 28 onward is bounded by `4(|Im s_c|+4)^2 (4r/3)^28/(1−4r/3)`. The bound on the enclosing circle follows from the Euler–Maclaurin integral with the periodic second Bernoulli polynomial, using `Re s>-1`. Narrow Gauss evaluation nodes use Arb's direct zeta implementation.

An independent, wider contour check for the critical-line integrals shifts up by `3/4`. Its top line has `Re(σ+it)∈[-1/4,-0.15]` and `Re(σ−it)>1` in the original zeta arguments. Reflect the first factor through the zeta functional equation and use absolute Dirichlet convergence on both sides. For `u≥20`, the functional-equation factor satisfies `|χ(x+iu)|≥1` for `-1/4≤x≤0`. At `x=0` its square is `u tanh(πu/2)/(2π)`. In the interval of negative real parts, the derivative of its log modulus is at most `log(2π)−Re ψ(1−x−iu)<0`. The digamma series bounds the latter real part from below by `H₂₀−γ−215/400−1/20>log(2π)`. The reciprocal zeta pole at `s=1` is evaluated using its removable deflation. The overlapping enclosures from the wider and narrower contours are checked in the merge.

### Second separator on the critical line

For $\rho_k=1/2+i\gamma_k$ let $R_k=2\pi W_{10}(\gamma_k)/|\zeta'(\rho_k)|^2$. For the separator $\{1,2\}$, the lower bound for $\liminf_{\delta\to0^+}\delta S^{\mathrm{inv}}_{3,3\mid\{1,2\}}(1/2+\delta;W_{10})$ from the first $N$ pairs is the Schur complement of their combined residue Gram,

$$
L_N=\min_{c_1,c_2\in\mathbb R}
\sum_{k=1}^{N} R_k \left|3^{-\rho_k}-c_1-c_2\,2^{-\rho_k}\right|^2 .
$$

The conjugate-pair symmetry gives a real Gram, so real coefficients suffice. Restricting the defining integral to neighborhoods of these pairs gives a lower bound before taking the limit. The scaled Gram on those neighborhoods converges to the residue Gram. Its separator block is positive definite since $\operatorname{Im}(2^{-\rho_1})\ne0$, so its Schur complement converges as well.

With the coefficients interpolating $\rho_1$ and $\overline{\rho_1}$, the residual $r_2=3^{-\rho_2}-c_1-c_2\,2^{-\rho_2}$ is nonzero. At 320-bit Arb working precision, $\lvert r_2\rvert^2$, $L_2$, and $L_{40}$ have the following outward-rounded decimal enclosures. The bounds use the ordinates and pair weights in `residues-320.json`.

| Quantity | Midpoint | Radius |
| --- | --- | --- |
| $\lvert r_2\rvert^2$ | `0.2719665303501687122888866935740444949996521557190574119511178027052736194124927820393758029629747351903` | `1.55e-94` |
| $L_2$ | `0.005224287815663529986076856211899123690140454197982052434537524977744755367608911446166297046317845580619` | `2.24e-93` |
| $L_{40}$ | `0.007677360555534119646043934200323754839370155546130962935371904319720457098256316078731134500125599513785` | `2.17e-93` |
