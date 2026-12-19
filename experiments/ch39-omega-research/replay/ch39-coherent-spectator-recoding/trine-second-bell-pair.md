# Second Bell-input correction for the uniform trine

At the calibrated cut \((A,B,S)=(0,32,16)\), the R459 correction lowers the full squared payload Choi residual from approximately \(0.34203429606844427\) to \(0.34156944685722576\). The endpoints have the same 63 mismatching entries out of 256. The full calibrated three-label target remains open. [Landed R457 construction and seed pin](https://github.com/the-omega-institute/trureturing-experiments/pull/3723)

The table gives **open** numerator bounds over \(10^{35}\) for the decrease in squared residual from R458 to R459. Negative values indicate increased error. Each input pair includes both ordered blocks.

| Entries | Lower numerator | Upper numerator |
| --- | ---: | ---: |
| Full payload | 46484921121851816079018735040393 | 46484921121851816079018735040396 |
| Bell inputs 1 and 2 | 925577521469822810632541700563 | 925577521469822810632541700566 |
| Bell inputs 0 and 1 | -15517378683227754668529483894 | -15517378683227754668529483891 |
| Bell input 3 principal block | 665888786975477339093980435 | 665888786975477339093980438 |

The exact residual at either endpoint is \(J_* - C M^{-1}r\) in row-major coordinates. The script constructs the radical response matrix \(C\), the ordered Gram system \(M\), and the rational right-hand side \(r\). It proves nonsingularity by reduction modulo 1009 and uses 256-bit Arb enclosures for the solve and the squared residuals. Choi indices are zero-based and reference-first, with \(4x+a\) pairing input Bell label \(x\) and output label \(a\). The receipt gives signed intervals for differences and uses exact zero for omitted coordinates. The fixed entry \(J[3,3]=24999/100000\) exceeds its target \(59/328\) by \(287459/4100000\). Tensoring with the spectator identity multiplies squared errors by four.

The replay obtains the R457 support from the helpers at the #3723 merge pin `e0da806102130e9a6b374eb0bfa25315781a4cb6`. R458 applies a common Bell-0/1 rotation at Cayley parameter \(1/10^6\) with the decoder action conjugated by the kernel weights. R459 rotates Bell rows 1 and 2 at parameter \(-1/100\), using the reflection determined by the R457 encoder's Bell-0/2 block. Equal kernel weights on Bell rows 1 and 2 make the decoder and encoder actions coincide. The ordered 42 independent reset and trace-preservation rows are joined by \(J[0,0]=153/328\), the fixed \(J[3,3]\), and the alignment with the target-minus-seed Choi matrix. The alignment right-hand side advances by \(1/4000\) at each step from R457.

The endpoint checks use the uniform public weights, the fixed \((I,X,Z,XZ)\) decoration, and fresh conditional environments. They certify all six branches as CPTP, both standalone payload resets as \(I_{16}/4\), and matched payload Choi rank 15 with kernel \(\operatorname{vec}_{\rm ref}\operatorname{diag}(-30,64,64,66)\). The branch ranks are 6 for each encoder and 10 for each decoder. The replay covers the two endpoint witnesses. The differential and continuous-path certificates belong to the independently reviewed R459 evidence.

Run from this directory with assertions enabled, SymPy 1.14 and python-flint 0.8.

```sh
python3 -B trine-second-bell-pair.py
```

The script emits the [endpoint receipt](trine-second-bell-pair.json).
