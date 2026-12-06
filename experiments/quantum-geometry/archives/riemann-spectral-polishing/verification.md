# Cycle 13 · §39.10 verification

The archived run used CPython 3.12.13, python-flint 0.9.0 (FLINT/Arb 3.6.0), SymPy 1.14.0 and mpmath 1.3.0 on macOS 26.6.2 arm64. Arb used one thread. Python assertions were enabled.

## Reproduce the archive

Substitute the Gist ID and the full commit SHA from the pinned URL.

```sh
gh gist clone GIST_ID cycle13-gist
cd cycle13-gist
git checkout --detach REVISION
shasum -a 256 -c SHA256SUMS
replay="$(mktemp -d)"
python3 -m venv "$replay/venv"
"$replay/venv/bin/python" -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0
PYTHON="$replay/venv/bin/python" sh ./run.sh "$replay/results"
cat "$replay/results/precision-agreement.json"
for csv in quartet-spectra.csv channel-energies.csv channel-residues.csv channel-qr-qnr-gaps.csv; do
    cmp "$csv" "$replay/results/$csv" || exit 1
done
```

The runner accepts its output directory as the first argument and the interpreter via `PYTHON`. The default interpreter is `/tmp/burnol-cycle8/venv/bin/python` when present, otherwise `python3`. The `sh ./run.sh` invocation works with the mode stored by the Gist.

Each run writes one JSON certificate per suite and precision. The integer pairs `[m, e]` in `lower` and `upper` encode outward endpoints exactly as $m2^e$. `compare.py` checks exact records for equality and compares the endpoints as rationals. All 11 regenerated outputs matched byte for byte in a fresh environment using the tool versions above. [Manifest with output hashes](summary_manifest.json)

## Dual-precision agreement

| Suite | Exact records agreed | Overlapping balls | 320-bit contained in 256-bit | 320-bit strictly narrower |
|---|---:|---:|---:|---:|
| 1. Curvature | 9 | 470 | 470 | 243 |
| 2. Cayley quartet | 59 | 1,454 | 1,454 | 1,314 |
| 3. Prime channels | 248 | 4,579 | 4,579 | 4,089 |
| **Total** | **316** | **6,503** | **6,503** | **5,646** |

The arithmetic grid uses $q=3,4,5,7,8,12$ and $X=\lfloor e^y\rfloor$ at $y=6,8,10,12,14$. Its 110 residue rows plus six at $q=7,X=e^{10}$ have both $R_3$ enclosures. All 22 character coefficients were checked at each precision, with real and imaginary residuals enclosing zero.

## Certified benchmark enclosures

The tables round the exact 320-bit endpoints outward. The CSV files and manifest carry both precisions.

| Benchmark | Enclosure |
|---|---|
| Lantern area ratio | `[4.7036614348, 4.7036614349]` |
| Lantern normal tilt in radians | `[1.3663568250, 1.3663568251]` |
| Dodecahedron normal jump in radians | `[1.1071487177, 1.1071487178]` |
| Quartet $N=1$, $\delta=1/4$ minimum at $\gamma_1$ | `[0.009988626927, 0.009988626928]` |
| Quartet $N=2$, $\delta=1/4$ minimum at $\gamma_1$ | `[-0.00000002083806741, -0.00000002083806740]` |
| Quartet $N=95$, $\delta=1/4$ minimum at $\gamma_1$ | `[-0.293170109956, -0.293170109955]` |
| Quartet $N=95$, $\delta=2/5$ minimum at $\gamma_1$ | `[-0.750177619267, -0.750177619266]` |
| General four-image counterexample $N=2$ minimum | `[1.414794480086, 1.414794480087]` |
| $q=7$, $X=e^{10}$ maximum relative share deviation in percent | `[1.419878296146, 1.419878296147]` |
| $y=7$ 24-pair explicit-formula head | `[-0.094435176450, -0.094435176449]` |
| $y=7$ sieve side | `[-0.114481467577, -0.114481467576]` |
| $y=7$ signed gap | `[0.020046291126, 0.020046291127]` |
| $y=7$ RH tail bound | `[0.434601147459, 0.434601147460]` |

### Two-term prime-power residuals at $q=7, y=14, X=1202604$

| $a$ | Chebyshev square-only residual | $R_3^{\psi-\theta}$ | Riemann square-only residual | $R_3^{\Pi-\pi}$ |
|---:|---|---|---|---|
| 1 | `[0.046747888285, 0.046747888286]` | `[-0.001738097557, -0.001738097556]` | `[0.041899426177, 0.041899426178]` | `[-0.011391085657, -0.011391085656]` |
| 2 | `[-0.003741740177, -0.003741740176]` | `[-0.003741740177, -0.003741740176]` | `[0.000174857321, 0.000174857322]` | `[0.000174857321, 0.000174857322]` |
| 3 | `[0.002469422431, 0.002469422432]` | `[0.002469422431, 0.002469422432]` | `[0.003600314323, 0.003600314324]` | `[0.003600314323, 0.003600314324]` |
| 4 | `[-0.005671368258, -0.005671368257]` | `[-0.005671368258, -0.005671368257]` | `[0.000818032099, 0.000818032100]` | `[0.000818032099, 0.000818032100]` |
| 5 | `[0.003471227283, 0.003471227284]` | `[0.003471227283, 0.003471227284]` | `[0.004554943121, 0.004554943122]` | `[0.004554943121, 0.004554943122]` |
| 6 | `[0.055554435264, 0.055554435265]` | `[0.007068449422, 0.007068449423]` | `[0.059271841365, 0.059271841366]` | `[0.005981329531, 0.005981329532]` |

The cube offset for $a=1,6$ is [0.048485985841, 0.048485985842] in the Chebyshev normalization and [0.053290511834, 0.053290511835] in the Riemann normalization. It is zero in the other four channels. The magnitude of the $a=1$ Chebyshev residual falls below 0.004. [Full residue data](channel-residues.csv)

### Directional energy at $y=14$

| $q$ | $r_2$ | Exact baseline $r_2X/\varphi(q)$ | $E_{\mathrm{dir}}^\theta$ | $E_{\mathrm{dir}}^\psi$ |
|---:|---:|---:|---|---|
| 3 | 1 | 601302 | `[222712.163685, 222712.163686]` | `[88205.106002, 88205.106003]` |
| 4 | 1 | 601302 | `[323565.912607, 323565.912608]` | `[39377.774213, 39377.774214]` |
| 5 | 1 | 300651 | `[29246.869884, 29246.869885]` | `[165321.888033, 165321.888034]` |
| 7 | 1 | 200434 | `[177503.578196, 177503.578197]` | `[354595.721493, 354595.721494]` |
| 8 | 3 | 901953 | `[842829.682776, 842829.682777]` | `[31747.918499, 31747.918500]` |
| 12 | 3 | 901953 | `[375201.226553, 375201.226554]` | `[111398.932998, 111398.932999]` |

[Full energy data](channel-energies.csv) · [Manifest](summary_manifest.json)
