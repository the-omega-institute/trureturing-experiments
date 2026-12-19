# Extend the low-\(q\) rectangle to \(f=11/2000\)

At the trial \(3583/250\) and marked square \(5427/20000\), the new
closed box has coordinates

\[
y\in[2827/8000,283/800],\quad f\in[29/8000,11/2000],\quad
q\in[1/4,65/256],\quad L\in[0,1/8000].
\]

The verifier uses two closed slack slabs with shared boundary
\(L=1/16000\). The two depth-four trees cover the ordered deficit
triangle with five positive leaves each. Their weakest directed
bounds are \(181435411/10^{12}\) and \(83004629/10^{12}\),
respectively. Transposition covers the other deficit order.
[Lower-slack proof](README.md#extending-the-certificate-to-a-closed-rectangle) · [Upper-slack proof](larger-slack.md)

The three closed pieces of the face \(f=29/8000\) cover both slack
slabs and the full \(q\) interval. Both incident estimates on each
piece are positive. In the lower slack slab the face is split at
\(q=129/512\). The upper slack slab uses one full face. The replay
also checks both incident estimates on the internal slack face of the
new box. The union with the inherited certificate covers the same
\(y,q,L\) intervals and \(f\in[0,11/2000]\) with lower bound
\(43505633/10^{12}\). The global trial remains open.
[Inherited rectangle and band](exact-larger-slack.json)

~~~sh
set -o pipefail
python3 -IBS verify_wide_f.py | cmp - exact-wide-f.json
~~~

[Exact transcript](exact-wide-f.json)
