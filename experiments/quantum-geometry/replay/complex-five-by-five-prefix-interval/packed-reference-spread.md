# Packed reference crossing exclusions down to spread 7/20

At trial $`3583/250`$, five reference crossings in the same
least-spread pencil exclude the closed spread interval
$`[7/20,73/200]`$ for every physical $`q,L`$. The physical
coordinates retain their original-mark convention at $`5427/20000`$.
The [accepted lower-spread proof](first-order-reference-spread.md) joins
at $`73/200`$, giving a closed exclusion through $`334/625`$.

| Closed spread interval | Reference square | Closed slack strips |
| --- | ---: | ---: |
| $`[7/20,44/125]`$ | $`11/40`$ | 124 |
| $`[44/125,71/200]`$ | $`547/2000`$ | 77 |
| $`[71/200,359/1000]`$ | $`34/125`$ | 79 |
| $`[359/1000,181/500]`$ | $`27/100`$ | 25 |
| $`[181/500,73/200]`$ | $`67/250`$ | 15 |

Each reference crossing retains the first-order fourth minors in the
two-witness latitude budget. The verifier subdivides the permitted
smallest undeleted reference square. On each cell it charges the
positive marked packing term and checks that the remaining budget
can support neither the two-harmonic deficit nor their joint
trace allowance. Keeping the same $`z`$ in these comparisons
preserves the signed slack.

The replay checks 320 closed slack strips and 1,754 spectral cells.
The least directed excess is $`9872/10^{12}`$. An exact scalar
control records a point where the pair budget alone allows slack
and the combined packing and pair budget excludes it. The global
trial remains open below $`7/20`$.

~~~sh
set -o pipefail
python3 -IBS verify_packed_reference_spread.py | cmp - packed-reference-spread.exact.json
~~~

[Exact replay](packed-reference-spread.exact.json)
