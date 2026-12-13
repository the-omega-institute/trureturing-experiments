# Pell period-26 exclusion for class (6,1)

For one common retention \(c=1-\eta\) in the closed band
\([0.812880400,0.812899099]\), class \((r,b)=(6,1)\) contains no positive
nonseed period-26 return with \(L=2(u+v)/(1+t)\ge14/5\) in either the
fixed-strength accepted closure \(K_\eta\) or the fiber \(J_\eta\) of the
joint accepted word-graph closure. The band includes the critical retention
by the uniform ceiling and strict finite excess at \(\eta=0.187100901\).
The inequalities in this replay include both retention endpoints and score
equality. [Period and terminal restrictions](ch39-folded-pell-periodic-attainment.md) ·
[Finite excess and exact row map](ch39-folded-pell-period26.md)

## Reproduce

Run from the repository root with standard-library Python 3.10 or newer.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-critical-class-6-1.py
~~~

For a relocated run, place the replay beside the landed native-language
source. The replay uses its DFA and prints a compact JSON summary.
The ledger is recomputed in memory in lexical word order with one ASCII
line per canonical phase, consisting of the word, a space, its final
upward-rounded multiplier numerator on the \(10^{16}\) grid, and a
newline. [Native-language source](ch39-folded-pell-native-language.py)

## Marked phase census

The period bound requires 17 side rows and nine row-3 steps. Here \(r=6\)
counts cyclic row-3 gaps and \(b=1\) counts direct switches between side
rows. Threshold phases end in \(132\) or \(231\). Use \(132\) as the
canonical orientation and begin the cyclic description immediately after
its changing singleton gap, at the first row \(2\). The five other gaps
split eight row-3 steps into positive lengths in \(\binom{7}{4}=35\)
ways. There are six possible positions for the direct switch among these
gaps. Since the cyclic binary side word has an even switch count, an even
subset of the five unmarked gaps changes side. There are 16 such subsets.
Write \(f\in\{1,3,5\}\) for the total number of changing gaps.

The choices leave seven side streaks of total length 17, with
\(\binom{16}{6}\) positive compositions. Moving the first side row to the
end produces the marked phase. The lengths, gaps and signs can be read
back from this phase. Multiple suitable marks on a cyclic word are
indexed by their corresponding phases.

For \(R=v/u\) and \(h=d/v\) oriented to row 2, the row-3 ratio gain is \(c\).
A side row with orientation \(\sigma=+1\) for row 2 or \(-1\) for row 1
has gain \((1+e\sigma h)/(1-e)\), with \(e=(1-c)/(1+c)\). Pulling out the
common factor gives \(F(c)=(1+c)^{17}/(2^{17}c^8)\), decreasing across the
band. Use \(e_{\min}=e(c_{\max})\), \(e_{\max}=e(c_{\min})\), and
\(g_e(x)=(e+x)/(1+ex)\). The side output has \(t\in[T,M]\) and signed
relative minus in \([\lambda,H]\), where \(M=137/10000\),
\(T=e_{\min}^2/2\), \(\lambda=e_{\min}g_{e_{\min}}(-M)\), and
\(H=g_{e_{\max}}(M)^2\). At the final side input in the \(132\) orientation
use the inclusive bounds \(t\ge\theta=51667097/10^{12}\) and
\(h\le-\delta=-47620758/10^{12}\). The relative-minus bound follows from
the inherited signed bound on \(d\) and \(0<v\le1\).

For the seven streak entries, the numerator product is at most
\((1+e_{\max}M^2)^5(1-e_{\min}\delta)(1-e_{\min}\lambda)\).
These factors account for the five unmarked gaps, the marked gap and
the direct switch, respectively. Every repeat numerator is at most
\(P=1+e_{\max}H\). The second row in a streak after a gap has upper
bound \(B_g=1+e_{\max}g_{e_{\max}}(2M^2)g_{e_{\max}}(M^2)\).
After a switch it has upper bound
\(B_s=1+e_{\max}g_{e_{\max}}(M)g_{e_{\max}}(-\lambda)\).
If at least three streaks repeat, at least two such second rows follow
gaps, and \(B_g<B_s<P\). The resulting multiplier bound uses
\(B_g^2B_sP^7\) for the ten repeats and is at most
\(999777823124/10^{12}<1\).

Thus the number \(k\) of nonsingleton streaks is at most two. They are
either one length-11 streak or two ordered lengths at least two summing
to 12. This leaves \(7+9\binom{7}{2}=196\) length choices and 658,560
marked phases per orientation. The first exact filter starts each
streak at the preceding side output bounds and propagates \(t,h\)
through its gap, reflecting the sign at a switch. It intersects the
marked inlet with the two final-side inequalities. The side trace upper
bound uses \(V^2\le Z\le1\), where \(V\) is the pinched \(v\) coordinate
and \(Z=U^2+V^2\). The expression
\((J^2+G^2 Z)/(1+Z)\) is bounded by its maximum at \(Z=0,1\).
Rounding the endpoints and side numerators outward on the \(10^{12}\)
grid and multiplying the upper bounds as rationals excludes 634,860
phases. Their largest multiplier upper bound, rounded up, is
\(999987632424/10^{12}\).

The five unmarked gaps contain eight row-3 steps, so every word contains
\(33\) within the block. In the native DFA this rules out outer accepting
tags 0 and 2 by the same transition property as in the first class.
The replay checks that the 23,700 surviving canonical words fix tag 10,
and that their mirrors end in \(231\) and fix tag 4. Exchanging rows 1
and 2 and reflecting \(d\) preserves \(R,W,t,c,L\) and the multiplier,
so the canonical bounds apply to both orientations.

## Two-pass angular and trace cover

Put \(W=u^2+v^2\). At the mark, \(W\le1\) and \(t\ge T\) imply
\[
L^2\le \frac{4(1+R)^2}{(1+R^2)(1+T)^2}.
\]
The right-hand side is symmetric under \(R\mapsto1/R\) and decreases for
\(R\ge1\). Its value at \(5/4\) is strictly below \(196/25\), so the
initial ratio interval can be \([4/5,5/4]\). The same score gives
\(W\ge(49/50)(1+T)^2\) at the mark. Propagating the ratio bounds forward
and backward from the repeated mark gives an interval for each station.

On every row, the pinch scales both plus coordinates by at least
\(c_{\min}\). Thus \(Z\ge c_{\min}^2 W\) and
\(W'=4Z/(1+Z)^2\). Applying this increasing function on \([0,1]\) at
the predecessor of the minimum \(W>0\) of a positive cycle gives
\(W\ge(2c_{\min}-1)/c_{\min}^2\). Forward propagation from the marked
radius improves the lower bound on \(Z\) at each pinch. The propagation
uses the station ratio to bound the squared fraction
\(P=R^2/(1+R^2)\) of \(v\) in \(W\). On row 3 the lower estimate takes
the upper \(P\), since \(v\) is multiplied by \(c\) and \(u\) is
unchanged. On side rows the lower estimates for the two component gains
are ordered in the opposite direction, so it takes the lower \(P\).

At a side output \(V^2=P'Z\), where \(P'\) is computed from the output
ratio. The trace bound then uses
\(t'=(J^2+G^2P'Z)/(1+Z)\), with \(J=g_e(t)\) and
\(G=g_e(\sigma h)\). Test both endpoints of the interval for \(Z\)
with the upper \(J,G,P'\) values, and take \(J_{\min}^2/2\) as a lower
bound. The signed output is \(h'=\sigma JG\). On row 3 the update
satisfies \(t^2/2\le t'\le 2t^2\) and \(h'=th\).
These steps use the \(10^{16}\) outward integer grid. The second pass
takes the intersection of the original marked \((t,h)\) box and its
first return image.

| \(k\) | \(f\) | Excluded by census filter | Excluded in pass 1 | Excluded in pass 2 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0 | 1,215 | 255 |
| 1 | 3 | 0 | 12,244 | 2,456 |
| 1 | 5 | 0 | 6,125 | 1,225 |
| 2 | 1 | 39,510 | 180 | 0 |
| 2 | 3 | 396,900 | 0 | 0 |
| 2 | 5 | 198,450 | 0 | 0 |
| Total per orientation | | 634,860 | 19,764 | 3,936 |

There are 27,636 canonical passes, 718,536 angular row updates and zero
splits. All surviving phases have a strict upper multiplier below one,
as required to exclude a positive return. The largest final upper
ceiling is \(9999969531790525/10^{16}\). The ledger SHA-256 is
19aa494f3289a3f9b152624e0821329f61c0416c0047cd2aa90141f25b914bef.

The streak bound comes from SSHX R497 flight
6b1ef729e09352044a426048. The census and final ledger reproduce SSHX
R512 flight 6b1f1c09d0dd23ac5eddc9e7 and R513 flight
6b1f1e813fd1e68a16ca21e9, respectively.
