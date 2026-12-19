# Central exclusion at lower q with slack and f guards

At trial $`3583/250`$ and marked square $`5427/20000`$, the guarded crossing
condition requires $`\mathcal E\le0`$. The directed lower bound for
$`\mathcal E`$ is positive on the following three closed slabs. All use
$`y\in[67/200,273/800]`$ and every physical deficit pair
$`a_U,a_V\in[0,1-q/(1-f)]`$.

| $`f`$ | $`q`$ | $`L`$ | Outer panels | Positive leaves | Lower bound on $`10^{12}\mathcal E`$ |
| --- | --- | --- | ---: | ---: | ---: |
| $`[0,11/2000]`$ | $`[250001/10^6,7/20]`$ | $`[3/2000,47/4000]`$ | 144 | 15,252 | 5,843 |
| $`[0,3/2000]`$ | $`[250001/10^6,7/20]`$ | $`[0,47/4000]`$ | 192 | 5,458 | 45,395 |
| $`[0,11/2000]`$ | $`[3/10,7/20]`$ | $`[1/1000,47/4000]`$ | 108 | 21,387 | 2,198 |

The positive trace and capacity guards use the inherited
[Central floor](README.md). Normalize the two deficits by
$`1-q/(1-f)`$. Transposition covers the second order after verification
on the closed triangle $`0\le u\le v\le1`$. The replay subdivides each
closed panel at rational midpoints and keeps both sides of every shared
face. Each leaf with nonempty ordered intersection has a strictly
positive directed lower bound. The recorded dyadic weights and leaf
counts check completeness of each subdivision.

The first two slabs reach $`q=250001/10^6`$, within the strict
$`q\gt1/4`$ guard of the Central evaluator. The third slab lowers the
required slack to $`L=1/1000`$ for $`q\ge3/10`$. These slabs give a
uniform floor of $`2198/10^{12}`$ on their union. Intermediate $`f`$
at lower slack outside this union remains open in this certificate.

~~~sh
set -o pipefail
python3 -IBS verify_central_wide_guards.py | cmp - central-wide-guards.exact.json
~~~

The standard-library replay took 9 minutes 37 seconds on the verification
host and regenerated all 42,097 positive leaves. The directed arithmetic
and input digests are recorded in the [exact replay](central-wide-guards.exact.json).
