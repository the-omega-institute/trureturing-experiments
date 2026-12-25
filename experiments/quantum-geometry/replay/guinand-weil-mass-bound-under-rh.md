# A Guinand-Weil bound for the remaining spectral mass under RH, and the range 1000 < N < N_0

Companion note of `explicit-truncation-per-zero-and-n0-certificate.md` (cited below as "the note") and of the
program `explicit-truncation-per-zero-and-n0-certificate.py`, which this work extends.  Section and lemma
numbers such as "Theorem C" and "Proposition B" refer to the note.

## 1. Results

Notation as in the note: `R(T)` is the remaining spectral mass, the sum of `Re 1/(rho(1-rho))` over the nontrivial
zeros `rho` with `|Im rho| > T`, counted with multiplicity; under RH it equals the sum of `1/(1/4 + gamma^2)` over
the ordinates `|gamma| > T`.  `h0 = (1/2) log 2`.  Let `a = 69/200` and

    beta(z) = prod_{j >= 1} sinc(a z / 2^j),   sinc(w) = sin(w)/w,   K(z) = beta(z)^2,
    Mbar = 14.7313110625... >= int_R K,        m_delta <= int_{-delta}^{delta} K,   eps_delta = Mbar/m_delta - 1,

where `Mbar` and `m_delta` are the end points of ball enclosures computed by the program (`acb.integral` on
`[0, 400]`, an explicit tail bound beyond).

**Lemma C2 (RH track).**  Assume the frozen theorem `riemannHypothesis`.  For every
`delta` in `{20, 25, 30, 35, 40, 50, 60, 80, 100, 150}` and every `T >= delta + 500`,

    R(T) <= (1 + eps_delta) (1 + 2e-6) (log((T - delta)/(2 pi)) + 1) / (pi (T - delta)),

with

| delta | 20 | 25 | 30 | 35 | 40 | 50 | 60 | 80 | 100 | 150 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| eps_delta <= | 4.3045e-3 | 1.6048e-3 | 1.7605e-4 | 8.1437e-5 | 7.9949e-5 | 8.6002e-6 | 1.6876e-6 | 2.9061e-7 | 3.8092e-8 | 3.2457e-10 |

**Corollary.**  Under the same assumption, for every `T >= 530`,

    R(T) <= 1.0002 (log(T/(2 pi)) + 1) / (pi (T - 30)).

(Take `delta = 30`: `(1 + 1.7605e-4)(1 + 2e-6) < 1.0002` and `log((T-30)/2pi) <= log(T/2pi)`.)

For comparison, the frozen unit-window count gives (no RH) `R(T) <= 256 [log(T+4)/T + log(T+4)/T^2 +
(1/4) log(1 + 4/T)]`, which at `T = 5000` is about 997 times the function `(log(T/2pi) + 1)/(pi T)`; the bound of
Lemma C2 with the best `delta` of the list is `1.0214`, `1.0124`, `1.0054`, `1.0015`, `1.0004` and `1.00006` times
that function at `T = 1000, 2000, 5000, 20000, 10^5, 10^6`.  That function is the main term of `R(T)` given by
the zero-counting formula (literature, not checked here), so the bound is sharp to within these factors.

**Theorem C with Lemma C2 (RH track, `NUM`).**  Replace the mass bound in Theorem C by Lemma C2 (nothing else
changes).  The smallest point `lambda_0` of the grid `lambda = m/500` from which `Phi < h0` on every ball up to
`lambda = 60`, together with the `lambda >= 60` majorant, gives `N_0 = ceil(e^{lambda_0})`:

| c | 2.38 | 3 | 4 | 6 | 8 | 16 | 24 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| N_0 | 113551 | 5873 | 2456 | 1710 | 1547 | 1449 | 1437 |
| T_{N_0} (rounded) | 360157 | 19163 | 8176 | 5778 | 5270 | 5029 | 5061 |

So for `N >= N_0` and every `K` with `gamma_K >= pi N + g_N`, `g_N = sqrt(2 pi N (log N + log log N + c))`,
the certificate of the book is below `h0` at every node of `[2, N]`.  The `lambda >= 60` majorant is below `h0` for
every `c >= 2.38` (value `0.346219 < h0 = 0.346574` at `c = 2.38`; the asymptotic limit is `c > 2.361`), against
`c >= 15.76` with the frozen count.  With the frozen count the smallest listed `N_0` on the RH track is `24392`.

**Per-interval certificate on `[2, 1546]` (RH track, `NUM`).**  Proposition B of the note with termwise moduli,
`K' = 5200` zeros (`gamma_5200 = 5632.84710000557...`) and the eight parameter sets of the note: the threshold of
`[2, 1546]` is `4484`.  At `K = 4484` every node passes (72 nodes through the per-zero part, the others through the
book certificate); every node passes the book certificate at `K' = 5200`, so every `K >= 4484` is covered; at
`K = 4483` the node `1546` fails for all eight parameter sets and both certificates (all lower end points strictly
above `h0`; the smallest lower end point of the per-zero value is `0.35041854`).  The assumption is that of the note: the first `K'` positive ordinates returned by `acb.zeta_zeros`
are simple and exhaust `(0, gamma_K']`; they lie on the critical line by the frozen RH.

**Consequence (RH track).**  With `c = 8`, `N_0 = 1547 = 1546 + 1`.  So on the RH track every `N >= 2` has an
explicit sufficient number of zeros: `K >= 4484` for `N <= 1546` (and the smaller thresholds of the book for
`N <= 1000`), and every `K` with `gamma_K >= pi N + g_N` (`c = 8`) for `N >= 1547`.  The range `1000 < N < N_0` of
the book is closed on the RH track.  The unconditional track is unchanged (`N_0 = 32345971` with the frozen count);
see Section 7.

Where the hypotheses are used.  RH makes every ordinate real, so every term `h_k(gamma)` of the zero side is
nonnegative and the Jensen step applies to the zeros themselves.  Without RH both fail (Section 7); we do not know
whether a constant close to 1 holds unconditionally.  The restriction `T >= delta + 500` is where the lower-order terms are
bounded (`s0 = T - delta >= 500`); below it they would have to be bounded again, which was not done (Theorem C uses
only `T > 5000`: the smallest `T_{N_0}` is `5028.7`, at `c = 16`).  The factor `(1 + eps_delta)(1 + 2e-6)` cannot be
replaced by a number below 1 for large `T`, by the asymptotics of `R(T)` (literature).

## 2. Existing results used, and how far each was checked

| Item | Source | Use | Checked here |
| :--- | :--- | :--- | :--- |
| Explicit formula `explicitFormula_unconditional (Z : ZeroData) (g : WeilTestFunction)` | trureturing, `D5/S3/Weil/Separator/UnconditionalExplicitFormula`, frozen (kind theorem) | step 2 | statement and the definitions of `zeroSum`, `poleTerm`, `primeTerm`, `archimedeanTerm`, `fourierLaplace`, `spectralParameter`, `WeilTestFunction` read in the Lean source; normalizations checked numerically by one instance (Section 5) |
| Zero data `nonempty_zeroData : Nonempty ZeroData` (`zetaZeroData`) | trureturing, `D5/S3/Weil/ZeroData/UnconditionalCanonicalZeroData`, frozen | step 2 | statement read; the structure `ZeroData` (exhaustive, injective, `HasZetaZeroMultiplicity`) read in `D5/S3/Weil/ZeroSum.lean` |
| `riemannHypothesis : RiemannHypothesis` | trureturing, `D5/S3/Zeros/GRH`, frozen | steps 2, 3 | statement read |
| Theorem C (structure of `Phi`, the `lambda >= 60` majorants) | the note | Section 1 | used unchanged except the mass bound; its own evidence is as stated in the note (partly re-derived there) |
| Proposition B (per-zero certificate) and its assumption on the first `K'` zeros | the note | Section 1 | used unchanged |
| Arb (python-flint 0.9.0): `acb.integral`, `acb.zeta_zeros`, ball arithmetic | library | constants, zeros | not checked; `acb.digamma` is used only in consistency checks |

All three frozen declarations were read at trureturing commit `5a7ca257b9e2907b107478209e5a5c1c0c282ca5` (the commit
pinned by the book at the time of writing) and are byte-identical, with the same statement digests, at
`63feb089493ae2e60635b14e35848a9fec338999`.  The frozen rows carry no `axioms` field.

## 3. Proof of Lemma C2

Write `w(r) = 1/(1/4 + r^2)`.

**Step 1 (digamma majorant).**  For real `r`,

    Omega(r) := Re psi(1/4 + i r/2) - log pi <= U(r) := (1/2) log(r^2 + 1/4) - log(2 pi) + 1/(6 (r^2 + 1/4)).

For `Re z > 0`, Gauss's integral `psi(z) = int_0^inf (e^{-t}/t - e^{-zt}/(1 - e^{-t})) dt`, Frullani's
`log z = int_0^inf (e^{-t} - e^{-zt})/t dt` and `1/z = int_0^inf e^{-zt} dt` give
`psi(z) = log z - 1/(2z) - int_0^inf q(t) e^{-zt} dt` with `q(t) = 1/(e^t - 1) - 1/t + 1/2`.  `q` is smooth on
`[0, inf)`, `q(0) = 0`, `q'(0) = 1/12`, and `q, q', q''` tend to `1/2, 0, 0`.  Two integrations by parts give
`int q e^{-zt} = 1/(12 z^2) + z^{-2} int q'' e^{-zt}`.  Lemma D below shows `q'' < 0` on `(0, inf)`, so
`|int q'' e^{-zt}| <= int |q''| = q'(0) = 1/12`.  Hence
`Re psi(z) <= log|z| - Re(1/(2z)) - Re(1/(12 z^2)) + 1/(12 |z|^2)`.  At `z = 1/4 + i r/2`,
`Re(1/(2z)) = 1/(8|z|^2)` and `Re(1/z^2) = 1/(8|z|^4) - 1/|z|^2`, so the right side is
`log|z| + 1/(24|z|^2) - 1/(96|z|^4)`; with `|z|^2 = (r^2 + 1/4)/4` this is at most `U(r) + log pi`.

**Lemma D.**  `u^3 cosh u < sinh^3 u` for `u > 0`; equivalently `q''(t) < 0` for `t > 0`.  Indeed
`q''(t) = e^t (e^t + 1)/(e^t - 1)^3 - 2/t^3 = (cosh u/sinh^3 u - 1/u^3)/4` with `u = t/2`.  Expand
`sinh^3 u = (sinh 3u - 3 sinh u)/4` and `u^3 cosh u = sum_{m >= 1} u^{2m+1}/(2m-2)!`.  The coefficient of
`u^{2m+1}` in `sinh^3 u` is `(3^{2m+1} - 3)/(4 (2m+1)!)`, and `3^{2m+1} - 3 >= 4 (2m+1)(2m)(2m-1)` with equality for
`m = 1, 2` and strict inequality for `m >= 3` (the left side grows by a factor above 9 from `m` to `m+1`, the right
side by `(2m+3)(2m+2)/((2m)(2m-1)) <= 2.4` for `m >= 3`).  So every coefficient of `sinh^3 u - u^3 cosh u` is
nonnegative and the one of `u^7` is positive.

**Step 2 (the test functions).**  Kernel facts:

* (K1) For complex `w`, `|sinc w| <= cosh(Im w) min(1, 1/|Re w|)` (from `|sin w| <= cosh(Im w)`, `|w| >= |Re w|`
  and `sinc w = int_0^1 cos(tw) dt`).  With `cosh x <= e^{x^2/2}` and `sum_j 4^{-j} = 1/3`:
  `|beta(s + iv)| <= e^{a^2 v^2/6} P(|s|)`, where `P(u) = prod_{j: 2^j < a u} 2^j/(a u)`.  `P` is nonincreasing,
  and the product of any subset of these factors is also an upper bound.  On `[2^m/a, 2^{m+1}/a)`,
  `P(u) = 2^{m(m+1)/2} (a u)^{-m} <= (a u)^{-(m-1)/2}`, so `beta` decays faster than any power on the real line.
* (K2) `beta` is the Fourier transform `int e^{-izx} b(x) dx` of the infinite convolution `b` of the normalized
  boxes `(2^j/(2a)) 1_{[-a/2^j, a/2^j]}`: the partial convolutions are probability measures on `[-a, a]` whose
  transforms converge to `beta`; by (K1) the limit measure has the density `b(x) = (1/2pi) int beta(u) e^{iux} du`,
  which is C^infinity, even, nonnegative and supported in `[-a, a]`, with `int b = 1`.  Then `b * b` is
  C^infinity, even, nonnegative, supported in `[-2a, 2a]`, with transform `K = beta^2 >= 0` on the real line.
* (K3) For `|w| <= 1`, `|sinc w - 1| <= (sinh 1 - 1)|w|^2 < 0.18 |w|^2`; hence for `2^{J+1} > a|z|`,
  `|prod_{j > J} sinc(a z/2^j) - 1| <= exp(0.06 |a z|^2/4^J) - 1` (used to enclose `beta`).

Fix `delta`, `T` with `s0 = T - delta >= 500`, put `t_k = T 1024^k` (`k >= 0`) and
`w_k(r) = w(r)` for `t_k - delta <= |r| <= t_{k+1} + delta`, `w_k(r) = 0` otherwise.  Let
`W_k(x) = int w_k(r) e^{irx} dr` (real, even, entire) and `g_k = W_k (b * b)/m` with `m = m_delta`.  Then `g_k` is
a `WeilTestFunction` (C^infinity, compact support in `[-2a, 2a]`, even), and
`fourierLaplace g_k = h_k := (w_k * K)/m`, by Fubini.  The frozen explicit formula with `Z = zetaZeroData` reads

    sum_rho h_k(gamma_rho) = h_k(-i/2) + h_k(i/2) - sum_n Lambda(n) n^{-1/2} (g_k(log n) + g_k(-log n))
                             + (1/(2 pi)) int Omega(t) h_k(t) dt,

the zero side being the symmetric limit over `|gamma_rho| <= X`, with multiplicity, `gamma_rho = -i(rho - 1/2)`.
The prime term vanishes because `2a = 0.69 < log 2`.  By the frozen RH every `gamma_rho` is real, so every term
`h_k(gamma_rho)` is `>= 0` and the zero side is the sum of a nonnegative series.

**Step 3 (majorization).**  For `t_k <= |r| <= t_{k+1}` and `|u| <= delta`, `w_k(r - u) = w(r - u)`, and `w` is
convex on `|x| > 1/(2 sqrt 3)`; with `K >= 0` even,
`h_k(r) >= (1/m) int_0^delta (w(r-u) + w(r+u)) K(u) du >= w(r) (int_{-delta}^{delta} K)/m >= w(r)`.  The windows
`[t_0, t_1], (t_1, t_2], ...` cover `|gamma| >= T`, and `h_k >= 0` on the real line, so

    R(T) <= sum_{k >= 0} sum_rho h_k(gamma_rho) = sum_{k >= 0} (Pole_k + Arch_k).

**Step 4 (pole terms).**  `|K(+-i/2 - r)| = |beta(r -+ i/2)|^2 <= e^{a^2/12} P(|r|)^2` and
`int w_k <= 2/(t_k - delta)`, so `|Pole_k| <= (4/m) e^{a^2/12} P(t_k - delta)^2/(t_k - delta)`.  Since
`t_k - delta >= 1024^k s0`, the sum over `k` is at most `(4/m) e^{a^2/12} P(500)^2/(s0 (1 - 1/1024))`.

**Step 5 (archimedean terms).**  By Fubini, `K >= 0` and Step 1,
`Arch_k = (1/(2 pi m)) int w_k(r) (K * Omega)(r) dr <= (1/(pi m)) int_{s_k}^{S_k} (K * U)(s) w(s) ds` with
`s_k = t_k - delta`, `S_k = t_{k+1} + delta`.  For `s >= 500` put `u* = (2 s^2 - 1/2)^{1/2} >= s`.  From
`((s-u)^2 + 1/4)((s+u)^2 + 1/4) = (s^2 + 1/4)^2 + u^2 (u^2 - 2 s^2 + 1/2)`, the logarithmic part of `U(s - u)` paired
over `+-u` is at most `log(s^2 + 1/4)` for `|u| <= u*`; for `|u| > u*` each half is at most
`(1/2) log(4 u^2 + 1/4) <= u`.  The rational part is at most `(1/6)(4/s^2)` for `|u| <= s/2` and at most `4/6`
otherwise.  So

    (K * U)(s) <= Mbar L(s) + eps_tail(s),   L(s) = (1/2) log(s^2 + 1/4) - log(2 pi) + 2/(3 s^2) <= log(s/(2 pi)) + (19/24)/s^2,
    eps_tail(s) = 2 int_s^inf u K(u) du + (4/3) int_{s/2}^inf K(u) du,

using `L > 0` and `Mbar >= int K`.  `eps_tail` decreases, and `int_X^inf u^k K <= int_X^inf u^k P^2` is bounded in
closed form piece by piece on `[2^m/a, 2^{m+1}/a)` (`gw_crude`).

**Step 6 (sum over the windows).**  The intervals `[s_k, S_k]` cover `[s0, inf)` and overlap only in
`[t_k - delta, t_k + delta]`, `k >= 1`.  With `w(s) <= s^{-2}`,
`int_{s0}^inf log(s/2pi) s^{-2} ds = (log(s0/2pi) + 1)/s0` and `int_{s0}^inf (19/24) s^{-4} = (19/72)/s0^3`; each
overlap contributes at most `2 delta [k log 1024 + log((T + delta)/2pi) + 1] 1024^{-2k}/s0^2`.  Collecting,

    R(T) <= (Mbar/(pi m)) [ (log(s0/2pi) + 1)/s0 + (19/72)/s0^3 + Ov(T) ] + Q_delta/s0,
    Ov(T) = (2 delta/s0^2) [ log(1024) x/(1 - x)^2 + (log((T + delta)/2pi) + 1) x/(1 - x) ],   x = 1024^{-2},
    Q_delta = (1 - 1/1024)^{-1} [ (4/m) e^{a^2/12} P(500)^2 + (2 int_500^inf u P^2 + (4/3) int_250^inf P^2)/(pi m) ].

**Step 7 (the stated form).**  With `L0 = log(s0/2pi) + 1` the right side equals
`(Mbar/m)(L0/(pi s0)) [1 + A + B + C']` with `A = (19/72)/(s0^2 L0)`, `B = s0 Ov(T)/L0` and
`C' <= pi Q_delta/L0` (because `m <= Mbar`).  Each of `A`, `B`, `C'` decreases in `s0` (for `B`: `2 delta/s0` and
`1/L0` decrease, and `(log((s0 + 2 delta)/2pi) + 1)/L0` decreases).  The program evaluates `A + B + C'` at
`s0 = 500` for every listed `delta`: at most `1.6e-6 < 2e-6`.  Hence `R(T) <= (1 + eps_delta)(1 + 2e-6) L0/(pi s0)`.
`Q_delta <= 2.1e-11` for every listed `delta`.  QED.

**The `lambda >= 60` majorant.**  For `T >= 2 delta`, `1/(T - delta) <= (1 + 2 delta/T)/T`, and on the RH track
`log(T/2pi) + 1 <= lambda + 1 - log 2 + 2 theta` (`T = pi N (1 + 2 theta)`).  So Lemma C2 with `delta = 150` has the
form `R(T) <= Rfac pi/T` with `Rfac = (1 + eps_150)(1 + 2e-6)(lambda + 1 - log 2 + 2 theta)(1 + 2 delta/T)/pi^2`,
the same shape as for the bound of the note under (H) (main constant `(1 + eps_150)(1 + 2e-6) < 1 + 2.1e-6` instead of
`1`), and the
majorants of the note apply unchanged.

## 4. The N_0 computation and where it stops

Only the function that `Phi` calls for `R(T)` was replaced (`R_upper_GW`); the grid, the enclosures and the
majorants are those of the note.  For `c >= 8` the cutoff term `E_n` of the narrow branch (nodes `n < 46 lambda`)
is `0.296` to `0.344` at `lambda_0` and dominates `Phi` (at `c = 8`: `M_w = 0.0485`, `E_w = 8.8e-4`, `E_n = 0.296`,
`Phi(lambda_0) = 0.345276`); so `N_0` hardly decreases beyond `c = 16`.  Below `lambda_0` the enclosure of `Phi` on
the next grid cell has radius about `5e-3` to `7e-3` and is no longer below `h0`; a finer grid, or a sharper narrow
branch, could lower `N_0` a little.  These `N_0` are thresholds of the majorization, not minimal values.

## 5. Recomputation

From the root of the experiments repository, with the program at
`experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py` (python-flint 0.9.0,
standard library only; every mode ends with `RESULT: as stated`, a failure prints `FAIL [...]` and exits with 1):

    python3 experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py --gw
    python3 experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py --gap
    python3 experiments/quantum-geometry/replay/explicit-truncation-per-zero-and-n0-certificate.py

* `--gw` (620 zeros): Lemma C2 constants, `eta` check, the explicit-formula instance, the Jensen check, the zero
  consistency check and the N_0 table of Section 1.  About 33 s of CPU (65 s wall on a loaded 4-core machine).
* `--gap` (5200 zeros): the threshold `4484` of `[2, 1546]`.  About 6 min of CPU (11 to 16 min wall under load).
* default run: everything of the note plus the items of `--gw`.  About 2 min of CPU (264 s wall under load).

What the program checks for Lemma C2:

* constants: `2a < log 2`, `sinh 1 - 1 < 0.18`, `Mbar`, `m_delta`, `eps_delta`, `Q_delta`, and `A + B + C' < 2e-6` at
  `s0 = 500` (this is part of the proof);
* consistency only: `U(r) - Omega(r) > 0` at 101 points of `[0, 10^6]` (smallest `(U - Omega)(r^2 + 1/4)` is
  `0.33333`, the value `1/3` expected from the asymptotics), `q'' < 0` at 399 points, the integer inequality of
  Lemma D for `m < 400`;
* normalizations of the frozen formula: for `hat g(r) = K(r - 50) + K(r + 50)` (so `g = 2 cos(50 x)(b * b)(x)`),
  the zero side over the first 620 zeros (the zeros above bounded by the frozen unit-window count) is
  `9.69335546907 +- 3.1e-12` and the pole plus archimedean side is `9.693355469 +- 8.2e-10`; they overlap;
* Jensen step by an independent quadrature: `h_0(T)/w(T) >= 1.0021348` (`T = 5000`, `delta = 20`), `1.0000907`
  (`5000`, `30`), `1.0000045` (`20000`, `50`);
* consistency with the zeros: `R(gamma_K) < Rbar(gamma_{K+1})` for every `K < 5200` with `gamma_{K+1} >= 520`
  (4916 indices in `--gap`, 336 in `--gw`); the smallest margin `(Rbar - R) gamma^2` is `30.95`, at `K = 288`.

## 6. Control runs

Each run corrupts one step (`--gw --mutate NAME`); each exits with code 1 at the check named.

| Switch | Corruption | First failure |
| :--- | :--- | :--- |
| `gw_wide_support` | `a = 1.02 x 69/200`, so `supp g` meets `log 2` | `FAIL [GW] supp g = [-2a, 2a] meets log 2` |
| `gw_mass_norm` | normalization by `Mbar` instead of `m_delta` | `FAIL [GW Jensen] h_0(T) < w(T) at T = 5000, delta = 20` |
| `gw_two_sides` | factor 2 of `+-r` dropped in the archimedean integral | `FAIL [GW] R(gamma_K) above Rbar_GW(gamma_(K+1)) at K = 284` |

The second switch is not caught by the consistency check with the zeros (the margin there is larger than the
change), only by the Jensen check.

## 7. Scope and what is not done

* **Unconditional track: not done.**  Without RH the spectral parameters are `z = x + iy` with `|y| < 1/2`.  Two
  steps fail: `Re h_k(z)` need not be `>= 0` for zeros outside the window, and the weight is
  `Re(1/(1/4 + z^2)) < w(x)(1 + 1/(4x^2))` instead of `w(x)`.  A route that looks workable: `Re h_k(x + is)` is even
  in `s`, so `Re h_k(x + iy) >= h_k(x) - (y^2/2) sup_{|s| <= |y|} |h_k''(x + is)|`, with `h_k'' = (w_k * K'')/m`.  A
  floating-point estimate gives `(1/8) int |K''(u + is)| du / m = 3.6e-3` to `3.7e-3` for `|s| <= 1/2`, a loss of
  about 0.4 % inside the windows; the zeros near the window edges would be summed with the frozen unit-window
  count, an estimated further loss of about `7/T`.  Missing for a proof: rigorous enclosures of
  `sup_{|s| <= 1/2} int |K''(u + is)| du` and of the tails of `|K''|` on the strip, and the edge sums.  Even then the
  unconditional `N_0` would be of the order of the rows of the note under (H) (`5389` to `16286`), and a
  per-interval certificate on the unconditional track up to about `5400` would need about `2 x 10^4` zeros;
  extrapolating the measured `[2, 1546]` run gives roughly 0.5 to 1.5 CPU hours (estimate, not measured).
* Corollary A4 items that the note marks as using (H) still use (H); a Guinand-Weil lower bound for `R(T)` (a
  minorant of `w 1_{|r| > T}` with the same kernel and a correction for the convexity gain) looks possible but was
  not attempted.
* The per-interval certificate covers `[2, 1546]` on the RH track only; the unconditional track of that interval was
  not computed.
* `Mbar`, `m_delta` and the zeros rest on Arb's `acb.integral` and `acb.zeta_zeros`, whose guarantees were not checked.

## 8. Review

A second reader went through Sections 1 to 4 and reran the program.

* Read and re-derived step by step: the digamma bound of Step 1 (Binet's form, the two integrations by parts, the
  values at `z = 1/4 + i r/2`), Lemma D (the coefficient comparison, with equality for `m = 1, 2`), the kernel facts
  (K1) and (K2), the identity `fourierLaplace g_k = (w_k * K)/m`, the convexity step, the pole bound, the pairing
  identity `((s-u)^2 + 1/4)((s+u)^2 + 1/4) = (s^2 + 1/4)^2 + u^2 (u^2 - 2 s^2 + 1/2)` and the three ranges of `u` in
  Step 5, the window sums of Step 6, and the monotonicity argument of Step 7.  A hand estimate of `A + B + C'` at
  `s0 = 500`, `delta = 150` gives `1.6e-6`.
* Read in the trureturing source at commit `5a7ca257b9e2907b107478209e5a5c1c0c282ca5`: the statement of
  `explicitFormula_unconditional`, and the definitions of `WeilTestFunction`, `fourierLaplace`, `primeSummand`,
  `poleTerm`, `archimedeanIntegrand`, `archimedeanTerm`, `spectralParameter`, `zeroSummand`, `zeroSum` and the
  structure `ZeroData`.  They agree with the form of the formula used in Step 2.
* Independent floating-point checks, with separate code (mpmath; the zeros from `acb.zeta_zeros`):
  `int_R K = 14.731311062494` and the ten values of `eps_delta` agree with the table to the digits shown; the
  instance `hat g(r) = K(r - 50) + K(r + 50)` of the explicit formula gives `9.69335546906699` on the zero side
  (500 zeros) and `9.69335546906663` for pole plus archimedean terms; and with the total
  `2 + Euler - log(4 pi)` of the sum over all zeros (a literature value, used only in this check),
  `R(T)` is below the bound of Lemma C2 at every midpoint between consecutive ordinates from `530` to `1980`, the
  largest ratio being `0.988`, while `R(T)` divided by `(log(T/2 pi) + 1)/(pi T)` stays within `3e-4` of `1` at the
  four points printed.
* Reruns of the program (SHA-256 `ec5c320c07308d5821ce50825978b07a580d96c2938e71911327fe29c3ab5071`): `--gw` exit 0
  in 23 s with 14 checks; default run exit 0 in 150 s with 66 checks; `--gap` exit 0 in 394 s, reporting the
  threshold `4484` and the failure of the node `1546` at `K = 4483`.
* Not rechecked independently: the ball enclosures themselves (Arb), the N_0 table and the threshold `4484`
  (both taken from the program), Theorem C and Proposition B of the companion note beyond what that note records,
  and the three control runs of Section 6.

