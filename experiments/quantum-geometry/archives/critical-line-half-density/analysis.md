# Cycle 14 mathematical results

The decimal values printed here are rounded. The paired CSVs contain outward enclosures at 256 and 320 bits.

## Functional-equation modulus

Put $\delta=\sigma-1/2$, $P=\delta(4\delta^2-1)$ and $Q=\sigma(\sigma-1)(2\sigma-1)=P/2$. For $t>0$ the exact gamma expression is
```text
g = Re[lgamma(1/4 + δ/2 + it/2) − lgamma(1/4 − δ/2 + it/2)] − δ log π.
```
The zeta functional equation and complex conjugation identify this with the log of the left/right zeta modulus ratio wherever the ratio is defined. The Bernoulli-polynomial expansion of $\log\Gamma(z+a)$ has $z^{-n}$ coefficient $(-1)^{n+1}B_{n+1}(a)/(n(n+1))$. Set $z=it/2$ and subtract the two shifts. Odd inverse powers are imaginary, and the leading real term after subtracting $\delta\log\pi$ is $\delta\log(t/(2\pi))$. The next three real coefficients are

| Power | In δ | In σ |
| --- | --- | --- |
| $t^{-2}$ | $P/24$ | $Q/12$ |
| $t^{-4}$ | $-P(12\delta^2-7)/960$ | $-Q(3\sigma^2-3\sigma-1)/120$ |
| $t^{-6}$ | $P(48\delta^4-72\delta^2+31)/8064$ | $Q(3\sigma^4-6\sigma^3+3\sigma+1)/252$ |

The $t^{-2}$ coefficient is also $-\delta\sigma(1-\sigma)/6$, with roots exactly $0,1/2,1$ in σ. At fixed $1/2<\sigma<1$ it gives a negative correction for sufficiently large $t$. At fixed $\sigma>1$ it gives a positive correction for sufficiently large $t$. At $\sigma=1$, $B_{2j+1}(0)=B_{2j+1}(1/2)=0$ for $j\ge1$. The absolute squares of the gamma factors give the exact, strictly negative correction $\tfrac12\log\tanh(\pi t/2)=-\operatorname{atanh}(e^{-\pi t})$. Continuity keeps the correction negative in some right neighborhood of 1 for each fixed $t>0$.

| σ | $g-\delta\log(t/(2\pi))$ at $t=\gamma_1$ | At $t=100$ |
| --- | ---: | ---: |
| 0.62 | −2.36049116053608e-5 | −4.71208042861983e-7 |
| 0.75 | −3.91341295706143e-5 | −7.81262207651840e-7 |
| 0.90 | −3.00506013400362e-5 | −6.00007620369839e-7 |
| 1.00 | −5.18698806331062e-20 | −3.65060307949555e-137 |
| 1.25 | +1.95523548232516e-4 | +3.90625244206753e-6 |
| 1.50 | +6.25264396865252e-4 | +1.24998437526041e-5 |

The CSVs also bound the actual remainder after each of the $t^{-2}$, $t^{-4}$ and $t^{-6}$ truncations at these points. The archive also verifies all six-decimal prime-shell entries for $p=2,3,5,7$, including the radius interchange at 0.38 and 0.62 and exact products $1/p$.

| k | γ to ten decimals | ζ modulus at 0.62 | ζ modulus at 0.38 | ξ modulus at either side |
| --- | ---: | ---: | ---: | ---: |
| 1 | 14.1347251417 | 0.090700 | 0.099965 | 1.66007164119431e-4 |
| 2 | 21.0220396388 | 0.127009 | 0.146815 | 2.13210359055404e-6 |
| 3 | 25.0108575801 | 0.151691 | 0.179040 | 1.52004840311833e-7 |
| 4 | 30.4248761259 | 0.142626 | 0.172347 | 2.89984319648642e-9 |
| 5 | 32.9350615877 | 0.150479 | 0.183574 | 4.91744000612957e-10 |

The exact central ζ moduli are zero. Evaluating at the five displayed ten-decimal ordinates gives residuals from $2.75177\times10^{-11}$ to $6.26722\times10^{-11}$. The five historical 80-decimal residual labels depend on the finite ordinates used. The chapter does not record those inputs. The archive includes a separate set of explicit mpmath 80-decimal-work-precision inputs and their 320-bit Arb evaluations, all below $4\times10^{-79}$. The corresponding 256-bit enclosures are too wide to resolve residuals on that scale.

| k | Certified ratio | Leading | Through $t^{-2}$ | Through $t^{-4}$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1.10215493211769 | 1.10218094869450 | 1.10215495438265 | 1.10215493217610 |
| 2 | 1.15593859782503 | 1.15595092775361 | 1.15593860259085 | 1.15593859783067 |
| 3 | 1.18029501668987 | 1.18030390990720 | 1.18029501911775 | 1.18029501669190 |
| 4 | 1.20838037368927 | 1.20838652591877 | 1.20838037482408 | 1.20838037368991 |
| 5 | 1.21993178397867 | 1.21993708418987 | 1.21993178481292 | 1.21993178397907 |

## Two-prime polygon closure

Two arms with lengths $a,b$ can form any resultant length in $[|a-b|,a+b]$ by the cosine law. Pair the four arms and aim the two resultants in opposite directions. The two attainable intervals intersect exactly when each lower endpoint is at most the opposite upper endpoint. This is equivalent to each radius being at most the sum of the other three. Reflection $\sigma\mapsto1-\sigma$ permutes the radii.

For $1/2\le\sigma\le1$, the largest radius is $p^{\sigma-1}$, up to ties at the endpoints. For $\sigma>1$, it is $q^{\sigma-1}$. With $x=\sigma-1\ge0$, the closure test becomes
```text
(p/q)^x + (pq)^(-x)/p + q^(-2x)/q ≥ 1.
```
The left side is strictly decreasing from $1+1/p+1/q$ to zero. Its unique point of equality gives the outermost positive-side threshold $\sigma_*=1+x_*>1$ for every pair. At equality the equation is $q^{\sigma_*-1}=p^{-\sigma_*}+q^{-\sigma_*}+p^{\sigma_*-1}$. The five listed pairs also pass a certified interval cover of the entire half strip, so their closure sets are the full symmetric intervals $|\sigma-1/2|\le\sigma_*-1/2$.

| $(p,q)$ | $\sigma_*$ |
| --- | ---: |
| (2,3) | 1.65556131290326 |
| (2,5) | 1.36003796827691 |
| (2,7) | 1.27473186376497 |
| (3,5) | 1.38165094030803 |
| (5,7) | 1.32459071423526 |

For $(2,1009)$ at $\sigma=0.75$, the sum of the other three radii minus the largest is $-0.0632770423758222$. Both endpoints of the half strip admit closure, so this pair has a gap. For $(2,3)$ at $\sigma=0.62$, the chosen phases in radians are $(\alpha_2,\beta_2,\alpha_3,\beta_3)\approx(0.876280521625854,-0.708385236717386,3.76419279578182,2.67707403161602)$. The cosine law gives the two resultants exactly $+1$ and $-1$. Their computed sum encloses zero at both precisions.

## Davenport–Heilbronn

The odd primitive character modulo 5 takes $(1,i,-i,-1,0)$ on residues $(1,2,3,4,0)$. Its Gauss sum is $\tau=-2\sin(4\pi/5)+2i\sin(2\pi/5)$, with $|\tau|^2=5$. For $\epsilon=\tau/(i\sqrt5)$, the positive $\kappa=0.284079043840412296\ldots$ in the question satisfies $(1-i\kappa)/(1+i\kappa)=\overline\epsilon$. Its minimal polynomial is $X^4+2X^3-6X^2-2X+1$. Put $A=(1-i\kappa)/2$ and $B=\overline A$. The character functional equations exchange the two completed L-functions with root numbers $\epsilon$ and $\overline\epsilon$. Since $A\epsilon=B$, the mixture is invariant under $s\mapsto1-s$. Its Dirichlet coefficients are the real periodic sequence $(1,\kappa,-\kappa,-1,0)$, so it respects conjugation and its completion is real on the critical line. The Hurwitz zeta representation follows by grouping these coefficients by residue and the pole at $s=1$ cancels. The defects are $a(2)^2-a(4)=\kappa^2+1$ and $a(2)a(3)-a(6)=-\kappa^2-1$. The second uses coprime 2 and 3 and rules out multiplicative coefficients.

| Right-strip real part | Positive height | Common component modulus on right | Common component modulus on reflected left |
| ---: | ---: | ---: | ---: |
| 0.808517182456637 | 85.6993484853776 | 0.702197345818187 | 2.58349451254650 |
| 0.650830080609737 | 114.163342730757 | 0.421907700980672 | 0.832895172419659 |
| 0.574356050450806 | 166.479305913168 | 0.431901307508269 | 0.621125262047536 |

Each of the 12 quartet boxes has exact winding 1. The box half-widths are $2^{-102}$ and $2^{-136}$ at 256 and 320 bits, respectively. The entire strip rectangle $0<\operatorname{Re}s<1$, $0<\operatorname{Im}s<167$ has winding 104. The 98 critical-line sign changes and six positive-height off-line boxes exhaust the count, establishing that these are the first three positive-height right-strip zeros. Each component remains strictly nonzero on all 12 boxes. At the zeros their ratio is exactly $-B/A=-\epsilon$, with modulus 1. The external result `LFunction_eq_zero_re : DirichletLZerosOnLine` applies separately to the two L-functions in the open critical strip. [Spira](https://doi.org/10.1090/S0025-5718-1994-1254148-8) · [External Lean statement](https://github.com/the-omega-institute/riemann-hypothesis/blob/b14f2bd19e5e12a4ba6b1d207e3c5fbb06e49ed6/src/Statements.lean)

The exploratory grid at $\sigma=1.005$, $t=1,1.125,\ldots,50000.875$, used double-precision Euler–Maclaurin values and Newton refinement of its strongest candidates. It yielded no $\operatorname{Re}s>1$ candidate. The strongest sampled minimum was near $t=49688.375$ and Newton converged numerically to real part about $0.93706$. The archive establishes neither an explicit right-half-plane box nor zero exclusion above the strip. The 2007 computations reach about height 1109.5 and the public census to height 20,000 reports maximal real part about 0.89775. [Balanzario and Sánchez-Ortiz](https://doi.org/10.1090/S0025-5718-07-01999-0) · [Census](https://doi.org/10.5281/zenodo.23585903)

The existence of zeros to the right of 1 is a theorem. One way to see it is to twist both Euler products by the same completely multiplicative phase $\omega$, choosing $\omega(p)$ so that $\chi_5(p)\omega(p)=-i$ at primes $p\equiv2,3\pmod5$. The ratio of the twisted values at real $\sigma>1$ is $\exp(-2i\sum_{p\equiv2,3}\arctan(p^{-\sigma}))$. The sum is continuous, strictly decreases from infinity to zero, and meets $(\pi-2\arctan\kappa)/2$. This gives a simple zero of the twisted mixture by the strictly negative derivative of the sum. The logarithms of finitely many distinct primes are rationally independent, so Kronecker approximation provides arbitrarily large vertical translates that approximate the twist on any fixed small disk about that simple zero. Absolute convergence gives uniform control of the omitted primes on the disk. Rouché's theorem transfers the zero to those translates. At any such zero the original components are nonzero by absolute Euler-product convergence. [Nakamura, Theorem A](https://arxiv.org/abs/2008.02570)

## Mertens sums and critical-line residues

All 100 positive-height ζ zeros below $t=237$ are simple, and every $|\zeta'(\rho_k)|$ has a positive lower bound. The coefficient of $x^{i\gamma_k}$ is $w_k=(\rho_k\zeta'(\rho_k))^{-1}$. The strictly increasing sum of unrestricted amplitudes $B_K=2\sum_{k\le K}|w_k|$ first exceeds 1 at $K=58$.

| $K$ | $B_K$ |
| ---: | ---: |
| 10 | 0.554890361278814 |
| 25 | 0.767497477799029 |
| 50 | 0.956554172329340 |
| 57 | 0.996688896878822 |
| 58 | 1.00258390139625 |
| 100 | 1.16817232116436 |

| $x$ | $M(x)$ | $M(x)/\sqrt{x}$ | $W_{100}(x)$ |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | −2.00596263584583 |
| 100 | 1 | 0.1 | 0.107371565885462 |
| 1000 | 2 | 0.063245553203368 | 0.045667534758795 |
| 10000 | −23 | −0.23 | −0.257869937249663 |
| 100000 | −48 | −0.151789327688082 | −0.129960883582509 |
| 1000000 | 212 | 0.212 | 0.233198711011050 |

The unique maximizer of $|M(n)|/\sqrt n$ on the specified range is $n=1$, with exact maximum 1. The wave is the requested truncated sum including $-2/\sqrt{x}$. The amplitude budget bounds the finite oscillatory sum by the triangle inequality. It grants no control of the phases as $x$ varies or of the infinite tail.

Littlewood's equivalence and the externally established `riemannHypothesis` give $M(x)=O_\varepsilon(x^{1/2+\varepsilon})$ for every $\varepsilon>0$. The stronger historical Mertens bound is false by Odlyzko and te Riele. The smallest violating integer is an open problem. [External Lean theorem](https://github.com/the-omega-institute/riemann-hypothesis/blob/b14f2bd19e5e12a4ba6b1d207e3c5fbb06e49ed6/src/Main.lean) · [Disproof of the Mertens conjecture](https://doi.org/10.1515/crll.1985.357.138) · [Counterexample bounds](https://arxiv.org/abs/2502.21021)
