# Northern Central extension to q = 0.39

The Central evaluator excludes the guarded crossing at trial $`3583/250`$
and marked square $`5427/20000`$ on the closed box

$$
y\in[273/800,355999/10^6],\qquad f\in[0,11/2000],\qquad
q\in[39/100,11/25],\qquad L\in[7/2500,47/4000].
$$

All 1,600 outer panels close with 4,922 positive ordered-deficit leaves.
The directed lower bound for $`\mathcal E`$ is $`56672/10^{12}`$.
The guard checks cover the full interval $`L\in[0,47/4000]`$ in this box's
other coordinates. Transposition covers the other deficit order.

At $`q=11/25`$ the extension meets the [northern Central certificate](central-north.md).
The joined interval is $`q\in[39/100,490001/10^6]`$ for the same
$`y,f,L`$. The lower bound across that union is $`342/10^{12}`$.
The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_central_north_west_extension.py | cmp - central-north-west-extension.exact.json
~~~

[Exact replay](central-north-west-extension.exact.json)
