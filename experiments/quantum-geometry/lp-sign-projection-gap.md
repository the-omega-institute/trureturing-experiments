# Sign-average lower bounds for the projection constant of l_p^d and the hull-cap gap

## Statement

Write `M_d(x) = E|eps_1 x_1 + ... + eps_d x_d|` for uniform independent signs and
`A_d = M_d(1, ..., 1) = d 2^(1-d) binom(d-1, floor((d-1)/2)) = lambda(l_1^d)`. Set

- `Lambda_{d,p} = A_d` for even `d`,
- `Lambda_{d,p} = A_{d-1} (d/(d-1))^(1/p)` for odd `d`.

For every `5 <= d <= 22` and every `1 <= p <= p_1(d)`, with `p_1(d)` from the table,

    Lambda_{d,p} ||x||_p <= d^(1/p) M_d(x)   for all x in R^d,

hence `lambda(l_p^d) >= Lambda_{d,p}` by the sign-functional trace estimate. In particular
`lambda(l_p^d) >= lambda(l_1^d)` for even `d` and `1 <= p <= p_1(d)`.

| d | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|
| p_1(d) | 1.338 | 1.628 | 1.471 | 1.669 | 1.535 | 1.698 | 1.578 | 1.718 | 1.610 |

| d | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|
| p_1(d) | 1.735 | 1.635 | 1.747 | 1.655 | 1.758 | 1.671 | 1.767 | 1.685 | 1.775 |

Consequence for chordal reconstruction. Let `C_{d,p} = 2 (2d/(d+1))^(1/p)` be the convex-hull
reconstruction cap and `Q_{d,p} = rho/(1-rho)` with `rho^p = 2^(1-p) d/(d+1)` the direct-insertion
cap. Since `log C_{d,p} - log Lambda_{d,p}` is affine in `1/p` with positive slope,
`C_{d,p} < Lambda_{d,p}` exactly when `p > p^C_d`, where

- `p^C_d = log(2d/(d+1)) / log(A_d/2)` for even `d`,
- `p^C_d = log(2(d-1)/(d+1)) / log(A_{d-1}/2)` for odd `d`.

The cap is strictly below `lambda(l_p^d)` on the following new intervals:

| d | cap | new interval | previously known interval |
|---|---|---|---|
| 16 | C | (1.40019, 1.747] | [1.724, 2] |
| 18 | C | (1.24731, 1.758] | [1.704, 2] |
| 20 | C | (1.13757, 1.767] | [1.669, 2] |
| 21 | C | (1.05544, 1.685] | [1.634, 2] |
| 22 | C | (1.05441, 1.775] | [1.617, 2] |
| 15 | C | (1.46210, 1.635] | [1.734, 2] |
| 17 | C | (1.27366, 1.655] | [1.714, 2] |
| 19 | C | (1.14720, 1.671] | [1.691, 2] |
| 14 | Q | [1.5615, 1.735] | [1.746, 2] |
| 13 | Q | [1.5784, 1.610] | [1.759, 2] |
| 12 | Q | [1.6187, 1.718] | [1.774, 2] |
| 10 | Q | [1.6977, 1.698] | [1.808, 2] |

For `d = 16, 18, 20, 21, 22` the two intervals overlap, so a reconstruction cap lies strictly
below `lambda(l_p^d)` for all `p^C_d < p <= 2`. The previously known intervals come from the
direct-insertion comparison and are not re-checked here.

## Method

1. Fourier representation: `M_d(x) = (2/pi) int_0^inf (1 - prod_i cos(t x_i)) t^(-2) dt`.
   Weighted AM-GM applied to `prod_i |cos(t x_i)|` gives, for positive weights `w_i` summing to
   one on the support of `x`,
   `M_d(x) >= sum_i w_i |x_i| g(1/w_i)` with
   `g(s) = (2/pi) int_0^inf (1 - |cos v|^s) v^(-2) dv = s Gamma((s+1)/2) / (sqrt(pi) Gamma(s/2+1))`.
   The closed form follows from `sum_k (v + k pi)^(-2) = sin(v)^(-2)` and an integration by parts.
   For even `d`, `g(d) = A_d`.
2. Put `||x||_p = 1`, `u_i = |x_i|^p`, `w_i = u_i`, `Phi(u) = u^(1+1/p) g(1/u)`, `mu = Lambda_{d,p} d^(-1/p)`,
   `U = mu^p`. If some `|x_i| >= mu`, then `M_d(x) >= |x_i| >= mu`. Otherwise every `u_i < U`.
   - Even `d`: if the tangent `l` of `Phi` at `1/d` satisfies `l(0) < 0` and `Phi >= l` on `(0, U]`,
     then `M_d(x) >= sum_i l(u_i) = d Phi(1/d) = mu`.
   - Odd `d`: combine with `M_d(x) >= (A_d/d) ||x||_1`. For `0 < theta < 1`,
     `M_d(x) >= sum_i [theta Phi(u_i) + (1-theta)(A_d/d) u_i^(1/p)]`. Both terms equal `mu/(d-1)` at
     `u = 1/(d-1)`. Choose `theta` with `H'(d-1) = 0`, where
     `H(s) = s^(1-1/p) (theta r(s) + (1-theta) A_d/d)` and `r(s) = g(s)/s`. If `H >= mu` on
     `[1/U, infinity)`, each term is at least `mu u_i`.
3. The one-dimensional inequalities are verified at `p = p_1(d)` with interval arithmetic.
   `r` is decreasing and `Phi` is increasing, because digamma is increasing. Near the tangency
   point, convexity is checked through explicit lower bounds built from digamma and trigamma
   differences. These differences are monotone, so endpoint values bound them on each piece.
4. `t -> log ||x||_(1/t)` is convex and `t -> log(Lambda_{d,1/t} d^(-t))` is affine. Equality-type
   bounds at `p = 1` (from `M_d(x) >= (A_d/d)||x||_1`) and at `p = p_1(d)` therefore give the
   inequality on all of `[1, p_1(d)]`.

## Replay

Requires Python 3 and mpmath (interval context). From the directory that contains this
description:

    python3 replay/lp-sign-projection-gap-certificate.py

The script prints one `[ok]` line per check: 11 identities `g(d) = A_d`, 18 one-dimensional
certificates, 12 cap comparisons and 5 overlap checks. It ends with `RESULT: as stated` and exits
with a nonzero status on any failure. A run takes roughly one minute.

## Scope

- The exponent `p = 1` is not settled for any `5 <= d <= 22`: a gap there is equivalent to a
  reconstruction cap below `A_d`, and no new cap is proved here.
- For `d <= 9` and `d = 11` no new gap interval is obtained. For `d = 10, 12, ..., 15, 17, 19` a
  gap interval is obtained, but it does not reach the previously known interval.
- The certificate passes at the tabulated `p_1(d)` and fails at `p_1(d) + 0.001`. The interval
  test breaks down for `u` near `U` (for `d = 5` near `u = 1/3`), where `U` lies between `0.41`
  and `0.47`, so one coordinate carries more than two fifths of the `l_p` mass. This is a limit
  of the separable estimate, not a statement about `lambda(l_p^d)`.
- The first step follows the idea behind Haagerup's proof of the optimal Khintchine constant. The
  derivation above is self-contained; that paper was not consulted.
- The trace estimate and `M_d(x) >= (A_d/d)||x||_1` are taken from appendix E.8.1.15.3 of the book,
  where they are hand derivations.
- Steps 1, 2 and 4 and the two threshold formulas were rederived by a second reader. Step 3 rests
  on the interval certificate; a second program written with ball arithmetic gave the same
  values of `theta`, of the tangent slope and of `p^C_d`.
