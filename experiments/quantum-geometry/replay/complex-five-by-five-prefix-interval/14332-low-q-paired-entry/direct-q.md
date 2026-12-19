# Extend the low-$q$ rectangle to $q=131/512$

At trial $3583/250$ and marked square $5427/20000$, the verifier
excludes the marked crossing throughout the closed rectangle

$$
y\in[2827/8000,283/800],\quad f\in[0,11/2000],\quad
q\in[1/4,131/512],\quad L\in[0,1/8000].
$$

Each panel spans $q=65/256$ in its interior and extends the upper
$q$ endpoint by $1/512$ across the full $y,f,L$ ranges. The
verifier replays the pinned #3552 sources and uses their signed evaluator,
latitude guards, and paired-entry credit. It takes the fixed trees from
those sources and their exact fixtures. Each tree covers the closed ordered
deficit triangle, including ties and saturation. Transposition covers the
other order. [Lower-slack proof](README.md) · [Upper-slack proof](larger-slack.md)

| $f$ | $L$ | Positive leaves | Floor in units of $10^{-12}$ |
| --- | --- | ---: | ---: |
| $[0,29/8000]$ | $[0,1/16000]$ | 15 | 27004257 |
| $[0,29/8000]$ | $[1/16000,1/8000]$ | 17 | 12151201 |
| $[29/8000,11/2000]$ | $[0,1/16000]$ | 5 | 174046592 |
| $[29/8000,11/2000]$ | $[1/16000,1/8000]$ | 5 | 75613654 |

The 42 leaves give a directed floor of $12151201/10^{12}$.
Both incident trees give positive floors on each of the four closed
pieces of the $f=29/8000$ and $L=1/16000$ faces. The global trial
remains open.

~~~sh
set -o pipefail
python3 -IBS verify_direct_q.py | cmp - exact-direct-q.json
~~~

[Verifier](verify_direct_q.py) · [Exact transcript](exact-direct-q.json)
