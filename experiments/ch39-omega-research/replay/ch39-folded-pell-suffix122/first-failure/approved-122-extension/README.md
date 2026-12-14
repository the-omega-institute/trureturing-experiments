# Book #8453 · Approved rooted suffix 122 increment

The r543 certificate covers the closed retention band **[0.8192037, 0.819203862]**. Joined to the r544 portable baseline, it establishes strict safety on **[0.819160, 0.819203862]** and places the first-failure infimum in **[0.819203862, 0.8192038750]**, of width **0.0000000130**. The inherited positive witness at the upper endpoint has 160 prefix beats and 163 total beats. Its excess over the cap lies in **[0.0000000000318366, 0.0000000000318367]**. [Original r543 proof](original/predecessor-bound.md) · [Original r543 result](original/verified-envelope.json)

## Exact scope

Start at the native seed \((2,1,1,-2)\) and fix one retention \(c\) for every beat. Quantify over every finite native prefix ending at quotient tag 0, including the empty prefix, followed by every native realization of chronological suffix \(\mathtt{122}\) along \(0\to1\to5\to10\). The bound is \(\lvert S_{\mathrm{lab}}\rvert <2799/1000\) on the certified band. The coefficient chart admits real \(c\). Each rational \(c\) is realized by integer pinch weights \((\operatorname{den}c,\operatorname{num}c)\) because a common scale cancels after squaring and normalization. First failure means the infimum over the search band \([0.819160,0.8192038750]\) of retentions where some history in this scope has \(\lvert S_{\mathrm{lab}}\rvert\ge2799/1000\).

## Proof and exact obstruction

Every nonempty tag-0 return ends in \(\mathtt{21}\) or \(\mathtt{31}\). The new constraint applies to the nonbare \(\mathtt{31}\) case. Its row 3 follows a side row. With \(e=(1-c)/(1+c)\), \(M=3/200\), \(g_*=(e-M)/(1-eM)\), and \(F(s)=4s/(1+s)^2\), let \(\eta\) be the share after row 3 and \(y=\eta/(c^2+(1-c^2)\eta)\) the share before it. As in the baseline, the two squared pinch radii have respective upper bounds

$$
L=\min\!\left(1,\frac{1}{(1-y)/(1-e)^2+y/(1+eM)^2}\right),
\qquad
q=\frac{F(L)}{1+(c^{-2}-1)\eta}.
$$

For the side pinch, the aligned minus coordinates meet \(J\ge e\), \(G\ge g_*\), with \(0<g_*<e\). At squared pinch radius \(s\le L\), the side square gives minus trace at least \((e^2+s g_*^2y)/(1+s)\) and absolute minus imbalance at least \(eg_*\). The trace bound decreases with \(s\). Its value \(T=(e^2+L g_*^2y)/(1+L)\) at \(L\) is at least \(eg_*\sqrt{\eta}\) by \(L\le1\), \(y\ge\eta\), and the arithmetic–geometric mean inequality. Row 3 preserves the pinched minus coordinates. The row-3 square therefore gives \(t_0\ge(T^2+s_3(eg_*)^2\eta)/(1+s_3)\). This lower bound decreases with \(s_3\), so evaluating it at \(q\) gives the additional trace constraint.

The C++ checker covers empty and bare \(\mathtt{31}\) directly and uses closed interval bisection for the \(\mathtt{21}\) and nonbare \(\mathtt{31}\) domains. The original proof gives the interval score comparison, the centered derivative bound, and the inherited PSD bound of 2 for the other tag-10 readout. The rational obstruction at \(c=0.819203862\) is a point of the prior nonbare \(\mathtt{31}\) relaxation, with its score exceeding the cap by \([2.4581,2.4582]\times10^{-9}\). It violates the added trace constraint. [Interval source](original/certify_centered.cpp) · [Exact obstruction](original/check_prior_obstruction.py) · [Obstruction report](original/prior-obstruction.json)

| Prefix case | Boxes | Maximum depth |
| --- | ---: | ---: |
| Empty | 1 | 0 |
| Bare \(\mathtt{31}\) | 1 | 0 |
| Ending \(\mathtt{21}\) | 98,673 | 33 |
| Nonbare ending \(\mathtt{31}\) | 2,555 | 53 |

## Offline replay

From this directory, use Python 3.10+ and GNU C++17 with 128-bit integers and UBSan. The default command verifies SHA-256, builds the original centered interval checker with assertions enabled in ordinary and UBSan modes, and compares both stdout streams and the exact obstruction with the byte-identical r543 reports. The checker uses outward rounding at scale \(10^{12}\). [File manifest](SHA256SUMS) · [Ordinary report](original/increment-replay.txt) · [UBSan report](original/increment-ubsan-replay.txt)

~~~sh
python3 -EBS replay.py
~~~

To replay the entire bracket, supply the `approved-122` directory of the r544 portable baseline. Its pinned manifest covers the proof, native language and interval replays, and the 163-beat upper witness. The extension replay and the baseline can be relocated independently. The original r543 report paths and commands are retained verbatim for provenance.

~~~sh
python3 -EBS replay.py --baseline /path/to/approved-122
~~~
