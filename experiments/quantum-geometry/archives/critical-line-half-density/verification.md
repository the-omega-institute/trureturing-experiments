# Replay the Cycle 14 certificate

The archived run used CPython 3.12, python-flint 0.9.0 with FLINT/Arb 3.6.0, SymPy 1.14.0 and mpmath 1.3.0. Each precision used one Arb thread and enabled Python assertions. The runner uses `/tmp/burnol-cycle8/venv/bin/python` when present. Set `PYTHON` to select a different interpreter.

From the pinned Gist checkout, verify all archive files and then regenerate the paired CSVs and the agreement report.

```sh
shasum -a 256 -c SHA256SUMS
sh ./run.sh "$PWD/replay"
for file in suite[123]-*.csv agreement.json; do
    cmp "$file" "replay/$file"
done
```

The original run and a fresh-directory run produced seven byte-identical outputs. The CSV `exact` rows carry exact textual records. A `ball` row with midpoint $m$, radius $r$ and exponent $e$ encloses the value in $[(m-r)10^e,(m+r)10^e]$. Serialization adds outward padding on the scale of the working precision, including for point intervals. Mathematical assertions use the Arb enclosures before serialization. The comparison checks the serialized endpoints as exact rational numbers and requires strict nesting as well as overlap.

## What the scripts establish

- Suite 1 uses exact SymPy polynomial arithmetic for the Bernoulli coefficients and Acb `lgamma` to bound each remainder at each specified point. At $\sigma=1$ it uses the exact gamma identity evaluated as $-\operatorname{atanh}(e^{-\pi t})$. The quotient and completed zeta modulus identities follow from the functional equation and conjugation. The two-prime roots use sign-change bisection with an independently proved strict monotonicity. An outward dyadic cover checks all smaller offsets for the five listed pairs.
- Suite 2 uses entire $f$ from the pole-cancelled Hurwitz sum. Newton iteration proposes dyadic centers. To certify a contour segment starting at $a$, its entire image is enclosed using an Acb rectangle covering the segment. The accepted enclosure proves $\operatorname{Re}(f(z)/f(a))>0$ throughout. Consequently its continuous change of argument is $\operatorname{Im}\log(f(b)/f(a))$ for endpoint $b$. The sum divided by $2\pi$ encloses the exact integer winding number with no quadrature remainder. The wide rectangle uses the functional equation on its left and a periodic-series tail bound near $s=1$. The tight boxes also use Acb series to bound $f'$ and Arb boxes to bound both L-functions away from zero.
- Suites 1 and 3 use Arb zero locations as seeds for exact dyadic endpoints. The certified Hardy sign change at each pair of endpoints forces a critical-line zero. Independent `zeta_nzeros()` strip counts of 5 below 34 and 100 below 237 certify exhaustion with multiplicities. Acb series enclose each derivative over the whole bracket, and the resulting complex balls propagate through the residues, partial sums and waves.
- Suite 3 computes every Möbius value twice, using a linear sieve and direct divisor-sum inversion. Exact comparison proves equality entry by entry. The five floor-sum identities are additional checks at the stated values of $N$. Both full arrays have SHA-256 commitments in the CSVs. The Möbius byte encoding is unsigned 8-bit $\mu(n)+1$ and the Mertens encoding is signed 32-bit big-endian $M(n)$, both for $1\le n\le10^6$. The maximum is selected by cross multiplying squared rational values.

The historical input-dependent residuals and the exploratory right-half-plane search are described in `analysis.md`. The certified results use the same code at both precisions. Independent analytic proofs give the exact equalities whose numerical residuals enclose zero.
