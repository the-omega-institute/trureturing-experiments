# A closed strip connecting the Central and East crossing exclusions

At trial \(3583/250\) and marked square \(5427/20000\), the directed latitude bound excludes a guarded marked crossing on the closed strip
\[
(y,f,q,L)\in[273/800,89/250]\times[0,11/2000]
\times[489999/10^6,490001/10^6]\times[0,47/4000].
\]
The hypotheses are those of the raw complex Hermitian Gram reduction with unit complex product cap and the fixed least-spread pencil. This strip meets the Central broad region on \(y=273/800\). Its \(y=89/250\) face overlaps the East tiny-slack region for \(q\le49/100\) and \(L\le1/2000\). [Central certificate](../14332-central-positive/README.md) · [East certificate](../14332-east/README.md)

The rational grid gives 1,080 closed panels. For each panel, the existing signed floor, mixed projection bound and retained first-order bound give a positive directed floor on the ordered deficit triangle. Exchanging the marginals covers the other ordering. The minimum on the closed strip is \(40956/10^{12}\). A second replay on the upper \(q=490001/10^6\) face gives \(67941/10^{12}\). The verifier checks the trace sign, entry cap, retained singular squares, slack and crossing counts including the endpoints.

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.json
~~~

The exact record preserves the minimum panel, rounding counts and complete panel digests. The full \(14.332\) trial and Gram realizability of the remaining scalar data stay open. [Rational grid](grid.json) · [Verifier](verify.py) · [Exact transcript](exact.json)
