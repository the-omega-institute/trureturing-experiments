# A lower reference crossing for the 14.332 trial

At trial $`3583/250`$, the least-spread pencil cannot have
$`y\in[4189/10000,334/625]`$. One reference crossing of square
$`4749/20000`$ in the same pencil handles the entire closed interval
$`[4189/10000,87/200]`$. Its smallest undeleted square enters the local
calculation. The physical parameter $`f`$ in the residual problem
continues to refer to the original mark $`5427/20000`$.

The 291 strips have directed excess at least $`220538/10^{12}`$.
The [accepted high-spread tail](high-spread-and-f-tail.md) takes over at
$`y=87/200`$. Together they exclude every physical $`q,L`$ in the
displayed spread range.

Each strip first uses the strict spectral counts to force a reference
crossing and the perpendicular trace guard to obtain two Chern witness
directions. The marked cost caps the remaining slack $`z`$ and bounds
the smallest undeleted reference square. This certifies a lower bound
on the fourth marked singular square. The phase comparison then uses
both Fourier harmonics to bound the common deficit of the two witnesses.
Their fourth-minor terms contribute to one latitude budget.

For each closed strip the remaining comparison has the form
$`a+bz\gt c\sqrt{(5/4)z(2y-z)}`$. The verifier checks the sign before
squaring and minimizes the resulting quadratic on the closed interval.
Directed rational roots enclose the two-harmonic bounds. A negative
phase ceiling and a positive directed excess are verified separately.
The bottom spread range of the global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_reference_spread.py | cmp - reference-spread.exact.json
~~~

[Exact joined replay](reference-spread.exact.json)

[First-order fourth-minor exclusions at lower spread](first-order-reference-spread.md)
