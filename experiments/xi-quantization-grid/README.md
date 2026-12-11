# Actual-xi exact grid

The original actual-xi experiment compared candidate GPU classifications with an exact CPU classification at every integer resolution. Its published prefix runs from 1 through 1,399,999. This binary implements the CPU classification from the three inclusive rational enclosures that the Arb phase supplies.

Pipe a JSON object containing `x`, `y` and `beta` into the command. Each value is a three-integer array `[a,b,d]` describing `a/d <= coordinate <= b/d`, with `d > 0` and both endpoints in `[-1,1]`. The command accepts additional fields from the original interval object.

```sh
trureturing-xi-quantization-grid --first 1 --last 1399999 < intervals.json
```

Each complete resolution produces the original ASCII row with six comma-separated fields, ending in a newline. The fields give the resolution, three certified bins, the entrywise class and the Schur class. An ambiguous enclosure produces `m,unresolved`. The historical digest covers only completed rows. Both endpoint roundings use `floor(m*t+1/2)`, including negative ties. The supported range is 1 through 1,400,000, inclusive. Invalid inputs return exit code 2.

The comparison test checks all published prefix rows against the original classification functions, the source report's digest and counts, the two controls, a closed-boundary ambiguity, half-integer ties and invalid input. Verus checks the executable range and class decisions. The upstream experiment supplies Arb enclosures, optional GPU candidates, the independent Schur identity check, witnesses and report publication. [Original report](https://github.com/the-omega-institute/trureturing/blob/51947dfbc1dc3a636019134f9cb889a4886bd6c6/docs/reports/xi-quantization-0908.md) · [Original program](https://github.com/the-omega-institute/trureturing/pull/6445)

The optional `--evidence` argument reads a JSON object with `intervals` and `coarse` from the certified Arb result. It writes the exact coverage, class totals, stream digest, first and last rational witnesses, both controls, and the rational tail bound. The default mode still streams classification rows. The native comparison checks those nine scientific fields against the published paper, partial intervals against the original Python operator and three refusal cases. The exact comparisons use mathematical integers for the Arb endpoints, bounded signed integer arithmetic for each Schur reconstruction and reduced fractions for witnesses and tail bounds.
