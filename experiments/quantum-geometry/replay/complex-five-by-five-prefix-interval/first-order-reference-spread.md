# Lower-spread exclusions using first-order fourth minors

At trial $`3583/250`$, four reference crossings exclude the entire
closed spread interval $`[73/200,4189/10000]`$. They are alternatives
in the same least-spread contraction pencil. Each covers all physical
$`q,L`$, with $`q`$ and the smallest undeleted square $`f`$ understood
at the original mark $`5427/20000`$. The
[accepted reference exclusion](reference-spread.md) extends the closed
union through $`y=334/625`$.

| Closed spread interval | Reference square | Closed slack strips |
| --- | ---: | ---: |
| $`[73/200,3/8]`$ | $`53/200`$ | 167 |
| $`[3/8,389/1000]`$ | $`51/200`$ | 19 |
| $`[389/1000,2/5]`$ | $`47/200`$ | 3 |
| $`[2/5,4189/10000]`$ | $`6/25`$ | 3 |

The endpoint count bounds and the rank obstruction force each reference
crossing over its spread interval. At the crossing, the
[degree-one fourth-minor estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/3647) bounds the
principal and off-diagonal contributions in the same latitude budget
as the two perpendicular Chern witnesses. With reference mark $`u`$,
a Rayleigh bound gives $`R=1-a_0-u-y+z`$ with $`z\ge0`$. The increased
marked cost and the packed residual spectrum bound both $`z`$ and the
smallest undeleted reference square. The remaining budget then uses
the two phase harmonics to bound the witness deficit.

The replay checks 192 closed strips, including all shared faces.
Its least directed excess is $`4801078/10^{12}`$. The global trial
remains open below $`y=73/200`$.

~~~sh
set -o pipefail
python3 -IBS verify_first_order_reference_spread.py | cmp - first-order-reference-spread.exact.json
~~~

[Exact replay](first-order-reference-spread.exact.json)

[Packed reference exclusions through spread 7/20](packed-reference-spread.md)
