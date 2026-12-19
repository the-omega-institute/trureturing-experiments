# Certify the next low-$q$ strip through $q=33/128$

At trial $3583/250$ and marked square $5427/20000$, the four panels
exclude the marked crossing on the closed strip

$$
y\in[2827/8000,283/800],\quad f\in[0,11/2000],\quad
q\in[131/512,33/128],\quad L\in[0,1/8000].
$$

The verifier replays the pinned #3572 certificate byte for byte and takes
its four ordered-deficit trees. It recalculates the inherited latitude
bounds and paired-entry credit on each adjacent panel. Each tree covers
the closed ordered triangle, including ties and saturation. Transposition
covers the other order. [#3572 certificate](direct-q.md)

| $f$ | $L$ | Positive leaves | Floor in units of $10^{-12}$ |
| --- | --- | ---: | ---: |
| $[0,29/8000]$ | $[0,1/16000]$ | 15 | 68497980 |
| $[0,29/8000]$ | $[1/16000,1/8000]$ | 17 | 79097767 |
| $[29/8000,11/2000]$ | $[0,1/16000]$ | 5 | 208959567 |
| $[29/8000,11/2000]$ | $[1/16000,1/8000]$ | 5 | 110466777 |

The strip adds width $1/512$ and has directed floor $68497980/10^{12}$.
Both incident estimates give positive floors on each of the four shared
$q=131/512$ faces and the four internal $f=29/8000$ and $L=1/16000$ face
pieces. The closed union with #3572 covers $q\in[1/4,33/128]$ at floor
$12151201/10^{12}$ across the same $y,f,L$ ranges. The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_next_q.py | cmp - exact-next-q.json
~~~

[Verifier](verify_next_q.py) · [Exact transcript](exact-next-q.json)
