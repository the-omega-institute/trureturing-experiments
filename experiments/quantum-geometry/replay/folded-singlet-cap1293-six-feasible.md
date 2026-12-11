# Exact continuous six-record witness at paid cap 1293

R159 slot 4 gives an exact rational witness in the registered continuous
ordered risk-tree relaxation. The first two records give 81 ordered
parents at remaining paid horizon 1291. Each parent has six further
ordered records down to horizon 1285 and 531,441 expanded leaves.
The replay checks 7,541 stored nodes representing 43,046,721 ordered
leaves across all parents. It preserves all R156 parent sizes and 69
misses and increases the 12 other misses.

## Replay

Keep the new Python script and gzip fixture together. With Python 3.10+
and the corrected Lab #3232 inputs, run from the lab root with the new
files in its replay directory.

```sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-cap1293-six-feasible.py
```

From a different directory, pass `--lab-root /path/to/lab` and use the
path to the new script. The required #3232 files at commit
`047a2a8fc267a2ac677b64778b5b43562987d962` are the existing
`folded-singlet-cap1293-six-record.py` and adjacent `.json.gz` under
`experiments/quantum-geometry/replay/`, plus the existing
`experiments/quantum-geometry/folded-singlet-herald-transport.md`.
The replay reuses the pinned #3232 script for the physical rows, the
signed Born-law source check, and exact arithmetic routines. It reuses
its fixture for the baseline witness, incumbent brackets, ordinary
grid cells, inherited cuts, and both root banks.
[Corrected source and exact inputs in Lab #3232](https://github.com/the-omega-institute/trureturing-experiments/pull/3232)

The gzip addition contains the original hash-pinned R159 DAG and 1,501
ordinary grid lines absent from #3232. The preparation audit selected
a full-grid maximizer wherever the #3232 subset understated the exact
ordinary ordinate at a witness coordinate. The combined lines reproduce
the full-grid ordinate at every fixed witness size. The portable script
checks those ordinates and uses the #3232 cut results to cross-check
the support evaluations. A separate preparation replay checks the
original 32,001 lines per horizon directly at each distinct witness
size, for 241,319,541 inequalities in total. The portable artifact's
grid reduction is scoped to this certificate and the referenced cut
queries.

## Model and arithmetic

Fix the registered supported public label, larger-allowance causal
schedule, good pre-active port, ordered route assignment +1, and signed
analyzer frame. The route arms are equally coherent at input, the
corrected spin marginal is \(I_2/2\), and the conditional same-ID joint
herald mass is \(16/25\). The arm- and spin-preserving survival and
coherence instrument commits before a fresh fair conditional X/Y draw.
The basis is retained on erasures and every active record costs one.
The selected Y score under the null has mean at most zero and selected
Y mass at most \(4/25\). Under the signal the selected coherence is
\((4+3i)g/5\) with \(|g-1|\le 1/10\), and total return is at least
\(13/25\).

The symbol order is selected Y+, selected Y−, selected X with signs
summed, joint erasure X/Y, other-spin return X/Y with signs summed,
and nonjoint erasure X/Y. The null uses selected-arm survivals
\((31/50,31/50)\) and coherence \(16/25\). The signal uses selected-arm
survivals \((1/4,1)\) and coherence \(4/5+i/2\), with gain
\(47/50-2i/25\) and exact return \(13/25\). Both rows use other-spin
survivals \((1,1)\). The signed Born rule gives the strictly positive
rows below, so all 81 two-record prefixes are supported in this model.

```text
n = (62,62,124,76,76,200,200,225,225) / 1250
s = (7,3,10,6,6,16,16,18,18) / 100
```

Rectangularity means each hypothesis allows separate pasting of admissible
conditional laws after each supported ordered history. Both inequalities
use the same ordered children, with \(A\ge\sum_i n_i A_i\) and
\(B\ge\sum_i s_i B_i\). An early decision can be frozen along hypothetical
extensions while its actual paid count stays fixed. At each horizon the
unit-square risk pair satisfies the ordinary lower boundary. For any real
slope \(v\ge0\), weighting child support inequalities at slopes
\(vn_i/s_i\) by \(s_i\) and summing gives the pasted support bound.
Combining it with the ordinary bound at each level gives the nested
support recurrence. All 81 parents also pass the 18 retained inherited,
R153 depth-four, R155 depth-five, and R157 depth-six nested, flat, and
interpolated checks. The interpolated values use the two registered
slopes with downward rounding on their valid grid spans.

The root computation takes a separate inner maximum over the six bank rows
at each first-record history, then maximizes over the six outer rows under
each hypothesis. It applies \(a+(1-a)r\) once with
\(a=809539/13750809539\). The exact charged slack below \(1/100\) is

```text
size  60024572568469237553/27501619078000000000000000000
miss  7819054712788940911653/27501619078000000000000000000
```

## Realization and empirical scope

Deterministic cap 1293 remains open within the registered bracket
[1293,1294]. Realization would require a common causal controller on
ordered histories with legal stopping, deterministic terminal decisions,
and both worst-case error guarantees over the admitted conditional laws.
The two #3232 cuts exclude the 12 displayed R156 pairs. A lift made
only to meet those cuts and the charged budgets differs from the R159
witness replayed here.

The calculation is conditional on the finite instrument model. Physical
deployment requires measured or otherwise certified same-ID heralding,
joint source fidelity, coherent arm transfer, the causal timing of
survival and the basis draw, signed analyzer and overlap calibration,
and admission of the stated conditional laws. The evidence here comes
from exact numerical certificate checks.
