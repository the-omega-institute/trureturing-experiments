# Fourteenth-order deficit near full retention

Use the fixed Pell seed \(ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\),
and 64 chronological native gates at
`33b070763fe518b562f133e8d4abe9b2ea54f734`, starting from native root 0.
Every gate in the word uses the same retention \(c=1-\eta\).
[Model and dynamics](../phase-envelope/README.md)

For score \(S\), the signed loss \(1-S/(2\sqrt2)\) and absolute loss
\(1-|S|/(2\sqrt2)\) have the same finite-word infimum expansion
\[
 \inf_{w\ \mathrm{finite}}D(w,\eta)
 =P_{13}(\eta)+\frac{4882184322501}{549755813888}\eta^{14}
 +O(\eta^{57/4})\qquad(\eta\downarrow0).
\]
Here \(P_{13}=P_{12}+(173804898101/34359738368)\eta^{13}\).
[Thirteenth-order experiment](../thirteenth-order/README.md)

The R598 lower review approves the bound
\(D\ge P_{13}+(4882184322501/549755813888)\eta^{14}-C\eta^{15}\).
One pair of constants covers both losses at every depth, including the
empty word. The matched transfer over thirteen rows gives the uniform
error. The rational checker independently recovers twelve suffix jets.
The four minima occur at `0010101010120`, `0101010101021`,
`1010101010120` and `1101010101021`. The gap to the next
coefficient is \(3/268435456\).

The R598 upper review approves the finite construction using the inherited
compact-box estimates and initial bracket. The word has length
\(O(\eta^{-1})\) and positive reader score for every sufficiently small
real \(\eta>0\), including count switches, phase resets and equalities.
After an identity-product prefix, the chronological addresses
`(0,0,0,8,8,8,8,8,8,8,8,8,1,37)` give rows `00010101010120`
and reader pullback \(+B\). Their last thirteen rows minimize the
degree-14 loss at the phase shift \(12055/65536\) at order seven.
The phase error \(O(\eta^{57/8})\) contributes \(O(\eta^{57/4})\)
to the quadratic loss.

The fixed-retention global crossing and finite attainment remain open.

## Replay

Run from this directory in the checkout or the extracted Chapter 39
download. Keep the download directory layout. Use Python 3.11 or later
and a fresh output directory for each invocation.

~~~sh
python3 -B replay.py "order-14 receipts"
python3 -B replay.py "order-14 full receipts" --full
~~~

The default uses the standard library to verify the retained member hashes,
compare the shared model against the pinned Lean tables, rerun the
rational lower checker and the R597 phase arithmetic, and check the
native attachments. The full run additionally uses SymPy 1.14.0 and
mpmath 1.3.0 to regenerate the root symbolic calculation and the
independent upper checks. Fresh terminal streams and exits are compared
to the originals. The upper JSON also reports the executing Python
version, so its arithmetic is compared with that informational field
adjusted for the local interpreter.

The original commands, scripts, proof, both approved reviews and
terminal receipts are retained byte for byte. In the output
`originals` tree, start with `PROOF.md` under the proposal source and
`REVIEW.md` under each R598 review source. The `sources` paths in the
manifest locate all three. The analytic reviews supply the uniform
all-word lower argument and the all-real phase construction.
[Original evidence](originals.zip) · [Manifest](inputs.json)
