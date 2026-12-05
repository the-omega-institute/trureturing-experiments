# Cycle 18 · Phase 1 verification

Run `bash run.sh` from the bundle. The run checks CPython 3.12.13, python-flint 0.9.0, FLINT 3.6.0, SymPy 1.14.0, mpmath 1.3.0, and Lean v4.35.0 at commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. Each Arb process sets `ctx.threads = 1` and sets its working precision independently to 256 or 320 bits. The run writes `summary_manifest.json`, `agreement.json`, `lean_audit.txt`, the exact and Arb JSON files, and `SHA256SUMS`.

| Suite | Exact JSON records per precision | Arb enclosures per precision |
|---|---:|---:|
| Projective circle, densities and continued fractions | 52 | 17 |
| Rodrigues–Cayley, half-turns and Taylor factors | 27 | 12 |
| Jets, secants and simplicial cochains | 27 | 7 |
| Total | 106 | 36 |

Suite 1 covers 24 heights and 6,340 cyclic edges, eight density samples with interval comparisons to $3/\pi^2$, and eleven Fibonacci convergent lists. The exact maximum squared gap $4/(M^2+1)$ has four cyclic occurrences for all $M\ge1$. The four minimum-gap edges have squared gap $2$ for $M=1$, $2/5$ for $M=2$, and $4/((2M^2-2M+1)(2M^2-6M+5))$ for $M\ge3$. All minimum and maximum attaining pairs at the 24 tested heights are in the exact records.

Suite 2 verifies composition in the chart $1-\sigma_1\cdot\sigma_2\ne0$ with $Xv=\sigma\times v$, exact sign $+1$, three rational non-commuting pairs, and four half-turn axes. The exact SymPy sign checks isolate the positive roots of $M_k(u)-1$ on $u>0$. They are $3$ and $8$ at $k=3$ and $k=4$ respectively, and $(15\pm\sqrt{65})/2$ at $k=5$. At $k=1,2,6$ the set of positive roots is $\emptyset$. The twelve enclosures per precision are for $M_k(1/2)$ and $M_k(1/2)^{12}$ at $k=1,\ldots,6$.

Suite 3 verifies the inverse jet through degree ten, including exact jets at $x=1/2$ through degree eight. It checks the secant formula and sign factor over real $x,h$ with $h\ne0$, and seven exact rational secant samples. The strict positivity condition with $3x^2\ge1$ and $h>0$ holds on the positive-$x$ branch. The simplicial checks use the full simplex for $n=4,5,6$, the alternating deletion signs $(-1)^i$, and the positive insertion sign for vertex zero. They include cocycle and non-closed rational witnesses on $K_4,K_5$.

## Exact records and saved outward-padded dual-working-precision Arb enclosures

The exact JSON has sorted keys, rational strings in reduced form, and canonical ordering for edges and matrices. The degree checks, real-root isolation and sign checks use exact SymPy arithmetic. The density sign comparison uses rational arithmetic against the saved dyadic endpoints of the Arb limit.

For a finite Arb result at working precision $b$, extract its exact dyadic midpoint and radius and hence its lower and upper endpoints $\ell,h$. The code pads outward with the positive dyadic guard $\max(1,|\ell|,|h|)/2^{b-20}$. It saves both raw and padded dyadic endpoints and the guard as exact rational strings. It checks that the padded endpoints reach at least one guard beyond each raw endpoint. Rational targets are checked against the raw endpoints by exact rational comparison. Every exact JSON file agrees byte-for-byte across the two working precisions, and every saved 320-bit enclosure lies strictly inside its paired 256-bit enclosure. These are enclosures from two working precisions with explicit padding.

## Lean kernel scope

The finite certificate uses no explicit imports (implicit Init only). It evaluates exact integer arithmetic and rational pairs compared by cross multiplication. The tested Boolean statements cover the height counts, unit determinants and four maximal gaps at each height $M=1,\ldots,12$, three Cayley witnesses, four half-turns, the first four Taylor values, the jet recurrence and cleared coefficient identity through degree eight at $x=1$, five secant samples, and both simplicial matrix identities on $K_4,K_5$. The statement uses `by decide +kernel`. The audit must read exactly:

~~~text
'cycle18_math_omega_finite_rational_check' does not depend on any axioms
~~~

The proofs of the general mathematical statements are in `analysis.md`. The numerical records and finite Lean certificate apply to the stated finite scopes.

## Source-only replay

Use the nine files named in `summary_manifest.json` under `source_files`. Copy them into a fresh directory, run `bash run.sh` there, then run `shasum -a 256 -c SHA256SUMS`. Use `cmp` against the original for all sixteen files named in `generated_files`, including `SHA256SUMS` itself. The replay uses the same pinned executables and needs no preexisting output.

## Bibliography

Each endpoint returned HTTP 200 before inclusion.

- Tom M. Apostol, *Introduction to Analytic Number Theory*. [Crossref](https://api.crossref.org/works/10.1007/978-1-4757-5579-4)
- Joan Solà, *Quaternion kinematics for the error-state Kalman filter*. [arXiv](https://arxiv.org/abs/1711.02508)
- Nicholas J. Higham, *Functions of Matrices*. [Crossref](https://api.crossref.org/works/10.1137/1.9780898717778)
- Charles A. Weibel, *An Introduction to Homological Algebra*. [Crossref](https://api.crossref.org/works/10.1017/CBO9781139644136)
