# Central lower-q bridge

At trial $`3583/250`$ and marked square $`5427/20000`$, six new grids
exclude the guarded crossing. The accepted
[northern extension](central-north-west-extension.md) and
[southern higher-slack band](central-wide-guards.md) join the grids
on their closed faces.

| Closed $`y`$ interval | Closed $`q`$ interval | Closed $`L`$ interval | Directed lower bound on $`10^{12}\mathcal E`$ |
| --- | --- | --- | ---: |
| $`[67/200,89/250]`$ | $`[1/5,2/5]`$ | $`[7/2500,47/4000]`$ | 5,843 |
| $`[273/800,355999/10^6]`$ | $`[1/20,39/100]`$ | $`[7/2000,47/4000]`$ | 15,626 |

Both joins cover $`f\in[0,11/2000]`$ and every physical deficit pair.
Transposition covers the second deficit order. The verifier uses the
core evaluator's explicit domain argument and recomputes the trace
and shifted-capacity bounds down to $`q=1/20`$. Each grid covers
its ordered deficit triangle.

The six fresh grids contain 12,030 panels and 73,876 positive leaves.
The two joins check 1,155 and 297 coordinate strata, respectively,
including the faces, edges and endpoints. The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_central_lower_q_bridge.py | cmp - central-lower-q-bridge.exact.json
~~~

[Exact replay](central-lower-q-bridge.exact.json)
