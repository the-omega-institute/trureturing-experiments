# Degree-29 exact Pell replay

Use the fixed Pell seed proportional to \(v=(2,1,1,-2)\), laboratory reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), and the pinned alphabet at revision 33b070763fe518b562f133e8d4abe9b2ea54f734. Each row uses the same retention \(1-\eta\). It conjugates, dephases in the laboratory basis, squares, and normalizes by trace.

The signed and absolute normalized losses have the same finite-word infimum expansion \(P_{29}(\eta)+O(\eta^{30})\), with
\[
P_{29}(\eta)=P_{28}(\eta)+\frac{558404099176442216236121586477}{2^{83}}\eta^{29}.
\]
The lower remainder is uniform over all finite words. The positive native upper construction gives a word of length below \(31/\eta\) for every sufficiently small positive real \(\eta\). The ninth phase bank gives one-sided terminal phase accuracy \(O(\eta^{15})\), sufficient for the degree-29 result. The fixed-retention global crossing and finite attainment remain open.

## Replay

Use CPython 3.11.2 with assertions enabled. From the replay registry, supply the output of the [degree-28 launcher](../twenty-eighth-order/README.md).

~~~sh
python3 -B ch39-folded-pell-native-phase/twenty-ninth-order/replay.py \
  'degree 29 receipts' --c28-receipts 'degree 28 receipts'
~~~

The launcher preserves fresh receipts for the two archived calculations. It verifies all 30 coefficients and their degree-28 prefix, and matches the original output streams byte for byte. The proof texts and original receipts are under originals/r625 in the replay output. The input index pins the archived files and reuses exact degree-28 members.
