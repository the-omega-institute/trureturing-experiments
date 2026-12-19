# Signed endpoint reduction for the rooted Pell words

The R525 signed cut leaves one tagged mirror pair. The R526 independent census
excludes all 29,484 root-0 words in that pair at depths 44–49 over the full closed
strength bracket below. Under the inherited bounds, the finite strict-excess
supremum \(\sigma\) and the full accepted fixed-strength depth-tail crossing
\(\tau\) satisfy \(0\le \sigma-\tau<6\times10^{-48}\).

## Hypotheses

- Use the definite-sheet Pell seed \((2,1,1,-2)\), all 64 native J.5 addresses, and
  one externally supplied retention \(c=1-\eta\) for the entire chronological
  word. Each beat pinches and then squares with trace normalization. Use the
  fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. The native chart inlet is
  \((R,s,t,h)=(3/4,0,0,0)\). The DFA starts at 0 and accepts 0, 2, 4 and 10.
  The Bell arm is realizable on accepted words. The other absolute score
  forms, including those for rejected words, are at most 2. The squared
  threshold is \(T=196/25\) and the empty word ties.
  [Native language and Pauli recurrence](../ch39-folded-pell-native-language.md)
- Use the comparison band \(16257/20000\le c\le203233/250000\), equivalently
  \(46767/453233\le e=\eta/(2-\eta)\le3743/36257\).
  Matched terminal \(R>0\) has a unique inverse for each fixed inlet in the
  invariant rectangle \(|s|\le1/4,\ 0\le t\le137/10000,\ |h|\le137/10000\).
  The squared guide score is \(H=4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\).
  A pure guide starts with transverse inlet zero and freely varying \(R\).
  For the admitted endings 132 and 231, the optimizer lies in
  \(W=[801/800,100193/100000]\). For \(f=\log H,\ x=\log R\), use
  \(-3/4\le f_{xx}\le-3/10\) on \([3/4,4/3]\) and \(f_e\le-2/5\)
  at fixed terminal \(R\in[5/6,6/5]\). Use the #3781 local matched score
  error \(E_v\) at ratios in \(W\), as evaluated by the landed guide helper.
  [Fixed retention](../ch39-folded-pell-fixed-retention.md) ·
  [Curvature](../ch39-folded-pell-profile-curvature.md) ·
  [Matched slope](../ch39-folded-pell-retention-slope.md)
- The landed #3783 certificate gives \(a<\tau<b\), the global finite ceiling
  for \(\eta\in[B,1]\), and the 33 tagged pairs of length 38. Use its
  matched-ratio complement bounds for longer finite guides whenever they
  contain the entire excluded suffix, of length at most 42. The full depth
  tail has strict excess cofinally below \(\tau\) and is at most \(T\) at
  and above \(\tau\) in the band. Fixed-strength realization at each terminal
  tag and ratio, and finite approximation, give \(\sigma\ge\tau\).
  [Landed cover and finite ceiling](../ch39-folded-pell-global-tail/README.md) ·
  [All-tag closure](../ch39-folded-pell-all-tags-closure.md)
- R523's finite replay, audited in R524 seat 0, excludes depths 1–43 on
  \([L,B]\), which contains \([a,b]\). Use R524 seat 0's native superlevel
  localization \(R_w(\eta)\in[5/6,6/5]\) and total derivative
  \(d\log H_w/de<-961/50000\) for depth at least 20 at \(H_w\ge T\)
  and \(\eta\ge\tau\) in the band. The depth-20 bound uses the weighted
  matching error \(5(5/8)^{n_{\rm side}}(17/40)^{n_{\rm center}}\) and the
  chain rule \(f_e+f_x\,dx_w/de\). A side row with sign \(\rho=\pm1\)
  has log-ratio increment \(\log(1+\rho e h)-\log(1-e)\). Its strength
  derivative includes the additive \(1/(1-e)\). A later native strict
  excess transports back to a strict excess at \(\tau\), because an interior
  left boundary at a tie would have strictly negative slope.

All decimals below are exact.

~~~text
L = 0.18710109666216353614423393549948123662834
a = 0.187101096662163536144233935499481236628340844468618
b = 0.187101096662163536144233935499481236628346385448
B = 0.187101096662163536144233935499481236628394184
~~~

## Signed reduction

At fixed strength and terminal \(R\), set \(u=(\kappa,t,h)=(s^2,t,h)\).
For \(w=pv\), let \(u_p\) be the cut state reached by the older rows \(p\).
Write \(H_v(R,u)\) for the suffix score with transverse inlet \(u\) and
matched terminal ratio. The segment \(\lambda u_p\), \(0\le\lambda\le1\),
lies in the rectangle in \((\kappa,t,h)\) and admits the matched inverse.
The fundamental theorem of calculus gives
\[
\log H_w(R)=\log H_v(R,0)+D_p(R),\qquad
D_p(R)=\int_0^1 \nabla_u\log H_v(R,\lambda u_p)\cdot u_p\,d\lambda.
\]

For a row \(x'=x+d_i(u),\ u'=F_i(x,u)\), let
\(a_i=\partial_u d_i,\ J_i=\partial_u F_i,\ b_i=\partial_x F_i\).
At fixed terminal \(x\), differentiate backward with \(K_n=0\) and
\(g_n=(-1/(1-\kappa_n),-2/(1+t_n),0)\).
\[
K_i=\frac{K_{i+1}J_i-a_i}{1-K_{i+1}b_i},\qquad
g_i=g_{i+1}(J_i+b_iK_i).
\]
On a side row the \(h\)-entry of \(a_i\) is \(\rho e/(1+\rho e h)\).
The replay checks positive denominators, encloses matched trajectories by
backward ratio and forward state passes, and integrates the signed products on
four closed subintervals. The row exchange \(1\leftrightarrow2\) sends
\(h\mapsto-h\) and preserves \(R,\kappa,t,H\).

Let \(L_v\) be the trial score lower bound and \(U_v\) the pure-suffix optimum
upper bound at \(a\). At a whole-guide optimizer, the pure-suffix score is at
least \(L_v-2E_v\) by comparing the two profiles there and at the trial ratio.
Curvature bounds the squared log-distance between the two optimizers by
\((20/3)(U_v-L_v+2E_v)/(L_v-2E_v)\). The pure optimizer is within the
absolute trial slope divided by \(3/10\) of the trial log-ratio. These bounds
enclose the terminal ratios for the signed integral. If \(\overline D<1\)
bounds that integral there, the whole-guide optimum is at most
\(U_v/(1-\overline D)\), by \(\exp(y)\le 1/(1-y)\) for \(y<1\).

At the exact pin
\(\texttt{0.1871010966621635361442339354994812366283408444686970436993084599703193}\),
a realized tail has strictly positive excess. The replay checks this witness
and all 99 one-row extensions of the #3783 cover. The unsigned matched bound
is strictly negative for 84 pairs. Transport those 84 bounds to \(\tau\) by
holding the stronger-strength optimizer fixed in \(W\).

At \(a\), the signed calculation excludes 43 of the 45 length-40 pairs from
the 15 retained length-39 pairs. For
\(v=\texttt{311322311322311322311322312312312132132}\) at tag 10, the pure
optimum excess lies in \([2176728188,2176728189]10^{-55}\). A preceding
row 3 gives \(\overline D=-54268689714671\times10^{-60}\) and squared
excess at most \(-2077937085\times10^{-55}\). The remaining first rows
give \(1v\) and \(2v\). Complete older endings
\(\texttt{11},\texttt{31},\texttt{121},\texttt{221},\texttt{321}\) before
\(v\) exhaust and strictly exclude the \(1v\) branch at lengths at least 42.
The nine residual leaves are \(ij2v\) with \(i,j\in\{1,2,3\}\). The cover,
including the mirrors, applies to every eligible word of depth at least 44.

## Finite census and open endpoint

The canonical residual suffix is \(\texttt{2311322311322311322311322312312312132132}\)
at tag 10. Its mirror is \(\texttt{1322311322311322311322311321321321231231}\)
at tag 4. Every DFA step switches parity class. The canonical suffix accepts
exactly the odd class and its mirror exactly the even class, so each free
prefix of length \(n-40\) admits exactly one orientation.

| Depth | Rooted words | Tag |
| --- | ---: | ---: |
| 44 | 81 | 4 |
| 45 | 243 | 10 |
| 46 | 729 | 4 |
| 47 | 2,187 | 10 |
| 48 | 6,561 | 4 |
| 49 | 19,683 | 10 |

Both homogeneous Pauli enclosures are strictly below \(T\) on \([a,b]\)
for every word in the table. The largest R525 upper excess is below
\(-1.84\times10^{-7}\), attained as a reported bound at depth 49 on
\(\texttt{3311113222311322311322311322311322312312312132132}\).
The independent R526 enclosure fits inside the R525 enclosure for each
individual word and tag.

At \(a\), R525 gives the residual whole-guide upper \(T+1.03361264\times10^{-47}\).
Recomposing from R526's outward-rounded score and log-gain bounds gives
\(T+m\) with \(m=1.03361265\times10^{-47}\). For \(S=a+6\times10^{-48}\),
the exact rational inequality
\[
\frac{T+m}{1+(2/5)(e(S)-e(a))}<T
\]
holds. The fixed-ratio slope transports the upper to \([S,B]\),
using the optimizer at the target strength. Above \(\tau\), an excluded
branch cannot regain strict excess by the native superlevel derivative.
Together with the inherited finite bounds, this gives
\(\sigma\le\max(\tau,S)\). Since \(a<\tau\le\sigma\), the gap is strictly
below \(6\times 10^{-48}\).

Under the stated hypotheses, \(\sigma=\tau\) holds exactly when every rooted
accepted word of depth at least 50 in the indicated pair has \(H_w(\tau)\le T\)
at its native terminal ratio. Ties are allowed. A strict hit would persist
above \(\tau\) by continuity. Such a hit requires
\[
|\log(R_w(\tau)/R_{*,w}(a))|<3\times10^{-24},\qquad
|\log(R_w(\tau)/R_{\rm trial})|<10^{-21}.
\]
Here \(R_{*,w}(a)\) is the optimizer of the whole guide and \(R_{\rm trial}\)
is the pure \(v\) trial ratio. At a hit, fixed-ratio transport gives
\(H_w(a,R_w(\tau))>T\), so curvature gives the first bound using \(m\).
The optimizer comparison with \(v\) and its trial-slope bound give the
second. The trial lies inside the following interval, expressed as adjacent
numerators over \(10^{80}\).

~~~text
100155661247005355152590421080527037820301719342742504480594291757019082302764328
100155661247005355152590421080527037820301719342742504480594291757019082302764329
~~~

## Exact replay and provenance

Run with Python 3.10 or later from the experiments repository root.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/check.py
~~~

The replay uses the landed #3783 guide and integer enclosure helpers at
\(10^{120}\) for rational trials and \(10^{60}\) for the signed adjoint
and original Pauli recurrence. The independent Pauli census uses \(2^{256}\)
and its own DFA table, checked against the landed DFA. It compares all rooted
word–tag pairs and every score interval. The program regenerates the R525
signed and endpoint reports in memory and checks their original byte hashes.
It emits the byte-identical R526 full-bracket report. Archived worker paths
in the regenerated JSON are provenance strings. The replay reads only
repository-relative inputs.

| Original output | SHA-256 |
| --- | --- |
| #3783 refined tail report | `8f51c3b5a016d151cd4361b5fe523f8863144c236ca5c73fc0dace4ca82da333` |
| #3783 global finite report | `73cbe798192bdc6ce455e04113bdc80170e4da0fa1e0ce7a106a920c175de8c2` |
| R523 closed bracket through depth 43 | `ffe9a5ee3c4c0e1cfe78b586224384e5507f64f4b284792de069d1c60487d367` |
| R524 length-39 cover | `8d33757a6a4dc3c4e2c26d0e13904249f9ccb771b0ce0362f5c5571689268de7` |
| R525 signed cuts | `73ad21016be548f8b6e139673e5030d0ab69094ebbc1b4377e42626ada9e97d1` |
| R525 native endpoint | `a90d240813321b73d0d8f9670ddca5aa26bb252067c6e74b243cb84c70b6fcec` |
| R526 independent full-bracket census | `f01d11f3152e1126583c7443c79e94ba4dac8e7fd930996f3e2d6f3cdb867447` |

The #3783 base is `5cc8078ebd60cd791d9b75e28456a9876910e1ca`.
The source receipts are R524 seats 0 and 9, R525 seat 5
(`6b1f42822ab73ce37bcdc866`), and R526 seats 0 and 1
(`6b1f45df2f256d8d87ad4566`, `6b1f45df02e5aac08d8a523c`), each at
attempt 1. The original commands replay the length-39 cover, signed reduction,
native ledger, and independent verification from their respective source
directories.

~~~sh
set -o pipefail
python3 -EB check_cover.py 39 cover39.json | cmp - cover39.json
python3 -EB check_budget.py 3 4 0 | cmp - signed-cuts.json
python3 -EB check_endpoint.py | cmp - endpoint.json
python3 -EB census.py full | cmp - native-full.json
~~~
