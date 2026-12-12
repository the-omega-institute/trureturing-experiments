# Central closure north to y = 0.355999

At trial $`3583/250`$ and marked square $`5427/20000`$, the guarded crossing
requires $`\mathcal E\le0`$. Five closed regions of the Central evaluator
join the landed East seam and extend the exclusion at every
$`f\in[0,11/2000]`$, $`L\in[0,47/4000]`$, and physical deficit pair.

| Closed $`y`$ interval | Closed $`q`$ interval | Lower bound on $`10^{12}\mathcal E`$ |
| --- | --- | ---: |
| $`[273/800,137/400]`$ | $`[12/25,489999/10^6]`$ | 8,064 |
| $`[137/400,69/200]`$ | $`[12/25,489999/10^6]`$ | 24,337 |
| $`[273/800,69/200]`$ | $`[11/25,12/25]`$ | 1,609 |
| $`[69/200,355999/10^6]`$ | $`[12/25,489999/10^6]`$ | 33,934 |
| $`[69/200,355999/10^6]`$ | $`[11/25,12/25]`$ | 342 |

After joining the East seam, the full rectangle is
$`y\in[273/800,355999/10^6]`$ and $`q\in[11/25,490001/10^6]`$, with a
uniform directed floor of $`342/10^{12}`$. At
$`q\in[12/25,490001/10^6]`$, the landed southern rectangle extends the
lower $`y`$ boundary to $`67/200`$ and gives a uniform floor of
$`2456/10^{12}`$ on that high-$`q`$ rectangle. The replay checks all 441
and 405 endpoint and open-interval strata of the two joins, respectively.
[East seam](central-east-lower-f.exact.json) · [Southern rectangle](central-west-full-f.md)

The five grids share the existing [directed Central floor](README.md)
and cover every point of the normalized ordered deficit triangle.
Transposition exchanges the two deficits. The replay checks
22,680 outer panels and 292,619 positive leaves. It records 28 group
digests and each group's weakest leaf. The full replay took 8 minutes
9 seconds on the verification host. The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_central_north.py | cmp - central-north.exact.json
~~~

[Exact replay](central-north.exact.json)
