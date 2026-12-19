# Join the full-f Central rectangle to the East seam

At trial $`3583/250`$ and marked square $`5427/20000`$, the two new closed
low-$`f`$ bands share $`y\in[67/200,273/800]`$, $`f\in[0,27/5000]`$, and
$`L\in[0,47/4000]`$. Each uses the full ordered-deficit triangle, with
transposition covering the other order.

| Closed $`q`$ interval | Panels | Positive leaves | Lower bound in units of $`10^{-12}`$ |
| --- | ---: | ---: | ---: |
| $`[12/25,97/200]`$ | 1,485 | 12,755 | 65,334 |
| $`[97/200,489999/10^6]`$ | 1,485 | 12,179 | 29,765 |

The lower-$`f`$ bands meet the high-$`f`$ rectangle along $`f=27/5000`$ and
the full-$`f`$ East seam at $`q=489999/10^6`$. The joined Central rectangle
covers

$$
y\in[67/200,273/800],\quad f\in[0,11/2000],\quad
q\in[12/25,490001/10^6],\quad L\in[0,47/4000].
$$

The replay verifies all 315 endpoint and open-cell strata of the join.
The uniform directed floor is $`2456/10^{12}`$. The global trial remains
open. [High-f rectangle](lower-y-slack.exact.json) ·
[East seam](central-east-lower-f.exact.json)

~~~sh
set -o pipefail
python3 -IBS verify_central_west_full_f.py | cmp - central-west-full-f.exact.json
~~~

[Exact transcript](central-west-full-f.exact.json)
