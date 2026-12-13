# Latitude and fifth-square extension at trial 14.29

Use the operator, top-five truncation of mass \(\tau\ge1429/100\),
complex-linear contraction pencil and fixed least-spread slot of #3698.
Keep its coordinates \(y=\sqrt{4h_{\rm slot}/5}\) and \(z=T-m_0+y\), with
\(m_0=1429/500\) and \(T=\sum_j x_j\) at the same unit direction \(w\).
Each bound applies in any matching singular frames, including ties.
[Base hypotheses and inequalities (#3698)](wide-tail.md)

For \(y\in[147/500,153/500]\) and \(z\in[11/200,13/200]\), the guard
\(x_4\le137/1000\) implies \(x_5<57/500\) for every admissible
\(x_2\in[0,1]\). Within these guards, if \(x_4\ge57/500\), exactly one
singular square is below \(57/500\). This is a local necessity at the
trial value. The whole-trial problem remains open.

| Closed latitude interval | Closed ordered tail region | Replay |
| --- | --- | --- |
| \([147/500,153/500]\) | \(57/500\le x_5\le3/25,\ x_5\le x_4\le137/1000\) | R426 strip at the extended R427 latitude |
| \([147/500,59/200]\) and \([61/200,153/500]\) | \(3/25\le x_5\le x_4\le137/1000\) | R427 latitude extensions |
| \([59/200,61/200]\) | \(3/25\le x_5\le x_4\le137/1000\) | #3698 |

The two tail regions share \(x_5=3/25\) for all certified \(y,z,x_2\) and
\(x_4\in[3/25,137/1000]\). The latitude joins include \(59/200\) and \(61/200\).
The first row includes the R426 central strip.

## Exact comparisons

The replay checks the #3698 cube comparisons at the new latitude
endpoint. The fifth-square cube gap above \(B(147/500)\) is \(4457/240000\),
so the same fourth-exterior coefficient applies. The trace is in
\([2607/1000,2629/1000]\), which orders the existing score packets on the
new panels. The score-only panel ends at \(24/25\). The other closed panels
end at \(99/100,9921/10000,1991/2000,1\). A failed cell is bisected into
closed halves on the first coordinate of largest scaled width, using
\((1,2,90,90,3,3)\) on \((y,z,x_1,x_2,x_4,x_5)\). Only strictly empty
order cells are dropped.

The comparisons reuse the #3698 score, rectangle caps, six even-radius
derivative floors, and the stronger charged tail budget at
\(k=211/200\). The charged budget supplies both a derivative floor and
an upper trace bound. Each nonempty leaf closes by strict score,
strict score plus derivative, or a positive marginal trace deficit
whose square exceeds the bounded radicand. The receipt gives exact
minima with their attaining boxes. [Analytic bounds (#3698)](wide-tail.md)

## Actual same-pencil marks

For the same pencil and latitude, define
\(L(y)=m_0-(1531/2500)y\) and \(u(y)=(L(y)-2)/2-49/10000\).
An actual mark is a direction \(c\) at which a squared singular value
equals \(s\in[u(y)-1/100000,u(y)+1/100000]\). The outer band is
\([412991/1250000,417609/1250000]\). The cube bound gives \(x_5(c)<s\).
The least-eigenvalue estimate for the centered slot marginal gives
\(T(c)\ge m_0-y>1+4\max(s)\), so \(x_2(c)>s\). Thus the mark can occur
at index 3 or 4, including a tie.

A guarded \(w\) has \(T(w)<L(y)\) and \(x_3(w)>89/250\) by the new fifth
cutoff and the lower trace bound. If \(z(c)\in[11/200,13/200]\), an
index-3 mark has \(x_4(c)+x_5(c)\ge m_0-y+11/200-2-s\ge172867/625000\).
The last bound evaluates the decreasing affine lower bound in the common
\(y\) at \(153/500\). At an index-4 mark \(x_4(c)=s\).
In either case \(x_4(c)\ge172867/1250000>137/1000\).

For any actual mark and a guarded \(w\), the corresponding singular-value
gap exceeds \(19/1000\) at index 3 and \(1/5\) at index 4. At index 3 the
replay bounds
\[
\sqrt{A(y)}-\sqrt{u(y)+1/100000},\qquad
A(y)=m_0-y+11/200-2-137/1000-57/500
\]
by rationalizing and evaluating the numerator at the upper latitude
endpoint and the denominator at the lower endpoint. The index-4 gap
uses the lower mark and the upper base fourth square. For
\(p=|w^*c|^2\), phase alignment and the pencil cap bound the singular-value
gap by \(\sqrt{2-2\sqrt p}\). Hence \(p<3998556130321/4000000000000\)
and \(p<2401/2500\) at the respective indices. A tie satisfies both bounds.

These mark comparisons assume an actual mark. The inherited R421
existence statement below \(T=L(y)\) retains
\(y\in[299971,300029]/10^6\). The earlier moving-mark estimate at
\(s=u(y)\) assumes \(y\in[299971,300029]/10^6\) and
\(z(c)\in[59642,59700]/10^6\).

## Replay

From this directory run both standard-library commands with assertions
enabled.

    python3 -IBS wide-tail.py
    python3 -IBS wide-tail-extension.py

The first command checks the central wide-tail box at #3698
(`372f7ce1e437b1d9dfb13c95b43257fad62b534b`). The extension checks the
SHA-256 of that commit's generator before loading the same bytes. The
base generator checks and loads the #3695 replay, which supplies the
#3693 directed arithmetic and #3695 capped mass bound. Each command
recomputes its comparisons from rational inputs. The original R426 and
R427 scratch scripts and receipts are provenance for the extension.
[Extension generator](wide-tail-extension.py)

The extension recomputes the exact receipt and compares its SHA-256 with the independently verified value before printing a confirmation.
