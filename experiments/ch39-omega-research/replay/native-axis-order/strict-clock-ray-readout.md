# When two paired native updates produce the same ray

Take two ordered pairs of distinct coordinate axes and apply each pair, by left multiplication, to the **same nonzero integer quaternion**. Their outputs represent the same ray exactly when the pairs have the same missing coordinate axis. Reversing an ordered pair therefore preserves the output ray, even though it reverses the sign of the resulting representative. Distinct missing axes produce orthogonal, nonzero outputs on that common input.

The proof uses signed rational proportionality as defined by the Omega ternion library. If nonzero vectors represent the same ray, some nonzero integer multiples of them agree. Taking their dot product with the first vector gives a nonzero multiple of its squared norm, so their mutual dot product cannot vanish. Right multiplication by a common nonzero quaternion preserves the orthogonality test for coordinate vectors. These facts distinguish the three possible coordinate increments. The signed product formula for a pair then identifies its missing axis. [Strict proof](OmegaClockRayReadout.lean) · [Signed pair formula](strict-clock-parity.md)

For two decisions \(u,v\) between successive pairs, equality of their output rays on the common input holds exactly when both decisions are returns. For four decisions \(u,v,w,z\), suppose neither intervening two-decision block consists of two returns. The first and third pairs then give the same output ray exactly when \(u\) and \(z\) differ. These statements compare increments on one input. Allowing different inputs changes the answer even for single gates. For example, applying \(i\) to \(1\) and applying \(j\) to \(k\) both give \(i\).

Run the following from this directory with a trureturing checkout containing revision `3c2b40898227cb21e1bb59aaa3060dec83c488d8`.

```sh
python3 replay-clock-ray-readout.py /path/to/trureturing
```

The mathematical import closure contains 17 modules. The five selected declarations cover the nonvanishing dot product, the single-axis criterion, the ordered-pair criterion and the two decision tests. The verifier replays their 325 distinct declarations in a fresh kernel with zero axioms. [Replay entry point](ReplayClockRayReadout.lean) · [Pinned Omega sources](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8)
