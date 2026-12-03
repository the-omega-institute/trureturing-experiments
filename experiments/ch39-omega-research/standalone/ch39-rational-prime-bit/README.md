# One 19:1 sign bit at the original five-return tolerance

Fix the unit-edge-amplitude nineteen-site Behrend shell and the five unnormalized three-step returns at sites `0, 6, 9, 11, 14`. Each return has absolute error at most $\epsilon=10^{-5}$. In the pinned census and its lower-height prefix, among actual positive zeta-zero ordinates $\gamma\le 300\,000\,000\,000$, only ordinal 766,838,725,799 besides the reference ordinal 2,852,211,511 can share a five-return record with the reference. Ordinals count multiplicity. [Full census and original tolerance][census-note] · [Lower-height exclusion][prefix-note]

On the same shell's pole-Dirichlet kinetic matrix, the lowest and highest eigenvalues are 1 and 19. The relative imaginary-power phase at height $\gamma$ is $(19/1)^{i\gamma}$, also when both eigenvalues have a common positive scale. Use its real part $c(\gamma)=\cos(\gamma\log 19)$ and record 0 for a negative real reading and 1 for a nonnegative one. The model uses the fixed pole boundary condition and assumes access to this phase channel. [Pole-Dirichlet spectrum and phase][spectrum]

The source brackets are $(L2^{-52},U2^{-52}]$. The proof uses the closed enlargement $[L2^{-52},U2^{-52}]$. All entries in the last two columns are in units of $10^{-12}$. [Exact dyadic brackets and endpoint counts][census]

| Ordinal | $L$ | $U$ | $c(\gamma)$ | Real reading with additive error $\le 10^{-5}$ in magnitude |
| ---: | ---: | ---: | ---: | ---: |
| 2,852,211,511 | 4512085085374660267600152 | 4512085085374660267600153 | $[-882453126130,-882453126129]$ | $[-882463126130,-882443126129]$ |
| 766,838,725,799 | 934484258580389246494100978 | 934484258580389246494100979 | $[826326457424,826326457425]$ | $[826316457424,826336457425]$ |

## Analytic transfer to cosine

For $0<z<1$, integrate $2/(1-t^2)$ from 0 to $z$. The finite geometric identity gives
$$
\log\frac{1+z}{1-z}
=2\sum_{j=0}^{55}\frac{z^{2j+1}}{2j+1}
 + 2\int_0^z\frac{t^{112}}{1-t^2}\,dt .
$$
The integral term lies between zero and $2z^{113}/(113(1-z^2))$ because $1-t^2\ge 1-z^2$ on the integration interval. Use $z=1/3$ for $\log 2$ and $z=3/35$ for $\log(19/16)$. Add four times the first interval to the second and round outward on the $2^{-192}$ grid to enclose $\log 19$. Multiplying its endpoints by the corresponding positive height bounds encloses the angle $\gamma\log 19$.

Let $x$ and $r$ be the exact dyadic midpoint and radius of the angle interval, $K=100$, $y=x/2^K$, and $M=2^{325}$. Taylor's theorem through degree three at zero gives $|\cos y-(1-y^2/2)|\le |y|^4/24$ since the fourth derivative is bounded by 1. On the grid $M^{-1}\mathbb Z$, let $q_0$ be $1-y^2/2$ rounded down and clamped to $[-1,1]$. Set $q_{j+1}$ to $2q_j^2-1$ with the same rounding and clamp. Rounding changes a value by at most $1/M$. Clamping cannot increase distance to any point in $[-1,1]$. For $a,b$ in that interval, $|2a^2-2b^2|\le 4|a-b|$. The double-angle identity thus yields
$$
|q_K-\cos x|
\le 4^K |y|^4/24 + \frac{4^{K+1}-1}{3M}.
$$
The sum in the second term includes the rounding at initialization and all $K$ steps. Since $|\cos'|\le 1$, the error for any angle in the input interval is at most the displayed bound plus $r$. Outward rounding on the $10^{-12}$ grid yields the stated cosine intervals. [Integer and rational replay](replay.py)

## Conditional finite uniqueness

The closed five-return error boxes for two true vectors meet exactly when their maximum absolute coordinate difference is at most $2\epsilon$. Necessity follows from the triangle inequality, and the coordinatewise midpoint provides a common record when the bound holds. The pinned alias witness has a maximum difference bounded above by $1.912202925\cdot 10^{-5}+5.05\cdot 10^{-15}<2\epsilon$. So the five returns alone can give the same record for these two ordinals. The extra bit is 0 for every permitted reference reading and 1 for every permitted alias reading, including the endpoints of the additive error intervals. Every other ordinal was excluded by the five-return census. Therefore any record consistent with the reference determines that ordinal uniquely under the finite-height and channel assumptions. One binary bit is sufficient and necessary as an additional observation in this worst-case reference-identification problem. [Alias witness and census][census]

The checker proves the finite rational inequalities used in the enclosure and sign argument. The calculus above connects those inequalities to the real logarithm and cosine. The census supplies the actual-zero interpretation of the height brackets and the exhaustive geometric candidate list. Its critical-line exclusions use the frozen `riemannHypothesis` declaration, and its ordinal counts and distance witnesses use FLINT/Arb. The source-checking mode below checks the pinned files, strip ranges, hit list, endpoint-count fields and rational tolerance comparisons. Reproducing the zeta counts and the geometric search is the scope of the census replay. This supplementary result concerns a fixed-model reference readout. Deriving a phase measurement and the four unification results from one common microscopic action remains open. [Frozen RH declaration][rh] · [Census evidence and replay][census-note] · [Four-question research map][research-map]

## Replay

In this directory, run `python3 -B replay.py`. The checker uses Python 3's standard library and exact integer and rational operations. It exits zero and emits JSON with the log enclosure, cosine enclosures and sign bits when its checks pass. Failed checks exit nonzero.

To additionally compare against the public source bytes, retrieve only the two fixed JSON files and pass them in the order below. The checker authenticates both against their embedded SHA-256 digests.

```sh
src=https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay
curl -fsS "$src/ch39-shell-zero-alias-height-300b.json" -o census.json
curl -fsS "$src/ch39-raw-moment-zero-id.json" -o prefix.json
python3 -B replay.py --sources census.json prefix.json
```

[census]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json
[census-note]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md
[prefix-note]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-raw-moment-zero-id.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-pole-dirichlet-prime.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[research-map]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/README.md#统一问题研究图谱
