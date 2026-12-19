# The full guarded q interval for the low-slack strip

At trial $`3583/250`$ and marked square $`5427/20000`$, the new certificate
covers the closed box

$$
y\in[2827/8000,283/800],\quad f\in[0,11/2000],\quad
q\in[33/128,490001/1000000],\quad L\in[0,1/8000].
$$

Split the $`q`$ interval at $`133/512,3/10,17/50,19/50,21/50,23/50`$.
Each band uses the four inherited $`f,L`$ panels. Refine their ordered-deficit
trees until each directed lower bound reaches the predecessor's uniform
floor. All 416 positive leaves pass, with a minimum of $`19767288/10^{12}`$.
The complete ordered triangle includes ties and saturation. Transposition
covers the second deficit order.

The verifier replays the preceding certificate byte for byte and checks
both sides of every shared $`q`$ face, the internal $`f,L`$ faces of each band,
and the four exit faces at the guarded endpoint. Together with #3584 the
closed union covers $`q\in[1/4,490001/1000000]`$ at directed floor
$`12151201/10^{12}`$ with 500 positive leaves over the same $`y,f,L`$ ranges.

The upper endpoint is the evaluator's inherited domain limit. The result
excludes the guarded marked crossing on the stated strip. The global
trial remains open. [Predecessor certificate](next-q.md)

~~~sh
set -o pipefail
python3 -IBS verify_full_q_width.py | cmp - full-q-width.exact.json
~~~

[Exact transcript](full-q-width.exact.json)
