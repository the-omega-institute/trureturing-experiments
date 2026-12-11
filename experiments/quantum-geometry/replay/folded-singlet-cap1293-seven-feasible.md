# Exact seven-record continuous risk witness at paid cap 1293

This replay extends the [six-record certificate](folded-singlet-cap1293-six-feasible.md)
by one continuation record. It preserves the common child ordering, all 81
size coordinates and 69 of the previous miss coordinates. It raises the 12
miss coordinates excluded by the four seven-record cuts. Both repaired coordinate classes lie strictly
below their incumbent local miss.

## Replay

Run from an extracted bundle root, or add the files sharing the
`folded-singlet-cap1293-seven-feasible` prefix to the existing lab replay
directory. The accepted predecessor files and signed source sections must
be present. The default root is located from the script. A detached
script with its adjacent fixtures and native source directory can use an
explicit `--lab-root`. A relative option path is relative to the invoking
directory. Python 3.10 or newer with assertions enabled is sufficient for
the packed grid. Native regeneration additionally uses a C++17 compiler
with 128-bit unsigned integers and temporary storage in the invoking
directory.

```sh
replay=experiments/quantum-geometry/replay/folded-singlet-cap1293-seven-feasible.py
python3 -IB "$replay" > seven-report.json
python3 -IB "$replay" --regenerate-grid --direct-lines \
  --likelihood-table likelihood-intervals.json > seven-native-report.json
```

The native program uses the pinned action and terminal inputs from the
earlier grid calculation. The C++ change widens the output window to
eight horizons. The update still starts with the deterministic two-record
tail, uses zero projected iterations and performs 1,289 full-action
iterations. A SHA-256 check binds the 256,008 ordered cells from horizons
1284 through 1291 to the archived payload. The default uses the packed
payload. A previous native capture of the same eight rows can also be read
with `--native-capture`. The explicit scan adds the count of tested lines
to each layer report. It gives the same layer minima as the envelope
calculation.

## Exact proof

The model uses the fixed public label at the good pre-active port and the
registered larger-allowance schedule. In the signed $+1$ route and selected
spin, write the lower-left coherence as $c$. The projector
$(I+oY)/2$, with $o=\pm1$ and $Y_{01}=-i$, gives the
term $+2o\sqrt{r_0r_1}\operatorname{Im}c$. The committed instrument
preserves arms and spin before the fresh fair basis draw, including a
basis label on erasures. The null and signal rows in the nine-symbol order
of the accepted replay are
$$
 n=(62,62,124,76,76,200,200,225,225)/1250,\qquad
 s=(7,3,10,6,6,16,16,18,18)/100.
$$
The likelihood tilt is $n_i/s_i$. At seven records, the 330 ratios carry
all $9^7=4{,}782{,}969$ ordered words at each parent. The generated
likelihood table gives 792 exact entries across depths zero through seven,
including the half-open directed-grid and power intervals used in the
independent audit.

For a stored node at horizon $h$, let $A,B$ be the two risk
coordinates and write the ordinary floor as
$$
 g_h(A)=\max\left(0,\max_j
 \left[\frac{c_{h,j}}{2^{48}-1}-\frac{w_j}{10^{18}}A\right]\right).
$$
The finite grid supplies directed lower intercepts. Zero exterior,
downward action weights, integer flooring and maximization over evaluated
admissible actions preserve the lower direction in the native recurrence.
The upper envelope of the resulting affine lines is computed exactly by
increasing their slopes and dropping each line whose intersection precedes
the start of the previous active line. The replay verifies $B\ge g_h(A)$
at every stored node. The direct scan tests all 32,001 nonzero-slope lines
at the least miss for each occupied size, with the zero line checked by
$B\ge0$. Every higher miss at the same size then satisfies the same
inequality.

A single nine-child list at each internal node gives both inequalities
$$
 A\ge\sum_i n_iA_i,\qquad B\ge\sum_i s_iB_i.
$$
For a nonnegative slope $v$, define $S_h(v)=\min_{0\le x\le1}(vx+g_h(x))$. Begin with $H_{1284}=S_{1284}$.
Assuming each child meets its bound at $vn_i/s_i$, multiply by
$s_i$ and sum. The two pasting bounds imply
$$
 vA+B\ge\sum_i s_iH_{h-1}(v n_i/s_i).
$$
The ordinary inequality separately gives $vA+B\ge S_h(v)$.
Induction proves the maximum of the two bounds for every $v\ge0$.
Unrolling pasting gives the ordered flat bounds. The replay also checks
18 explicit parent cuts, with least slack at least
$12741056238959/10^{24}$. It verifies the eight-unit lattice reserve
and positive unused size supply on all 28 root templates.

Each hypothesis has a six-row bank with denominator 2,000. At each
first-record branch, take the maximum of the six inner dots using the
second-record risks. Apply the same six outer rows to the nine maxima and
take their maximum. With risk lattice denominator $10^{24}$, divide by
$2000^2\cdot10^{24}$ and apply the pre-active charge once as
$a+(1-a)r$, where $a=809539/13750809539$. This gives the two exact
charged risks
$$
 R_{\rm size}=\frac{275016130755427431530762447}{27501619078000000000000000000},
 \qquad
 R_{\rm miss}=\frac{275008372819119289344252037}{27501619078000000000000000000}.
$$
Both are strictly below $1/100$. The size risk is identical to the
accepted six-record witness and the miss risk increases by exactly
$109383207828516369/2750161907800000000000000000$.

The certificate concerns the registered finite continuous outer
relaxation using the two attained internal rows under separate
hypothesis-wise rectangular conditional pasting. It covers the 81
ordered parents and 12,532 stored nodes, representing 387,420,489 ordered
leaves by exact multiplicity propagation. Physical application depends
on the registered instrument and its calibration. The deterministic
paid-cap bracket is $[1293,1294]$ and cap 1293 is open.
