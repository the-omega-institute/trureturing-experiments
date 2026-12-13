# Chapter 39 selection-law witnesses

Run the three exact checks from the experiment repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-selection-law-witnesses.py
```

The candidate uses the standard library and imports the existing Walsh weights
and rational CHSH enumerators from experiment commit
`45662f612003ce87e8ca4ea28e677e2055a0b0c1`. It uses manuscript commit
`10d972daa8eac89f21e16a8df312bb5229c475d7`, §§39.11–39.13.
[Walsh replay #940](https://github.com/the-omega-institute/trureturing-experiments/pull/940) · [Pell replay #2197](https://github.com/the-omega-institute/trureturing-experiments/pull/2197)

## Q1

Keep the real three-qubit seed `(1,1,1,1,1,1,1,1)`, the computational
pinching basis, and the same Walsh projector onto the seed. The Born value is
`(8−7η)/8`, giving `25/32` at `η=1/4` and `11/32` at `η=3/4`.
The `000` readout gives `1/8` in each case. Both maps are channels on
`M₈(C)` since they are convex combinations of the identity and complete
pinching. The common readout basis specifies the pinching map and leaves the
mixing weight free.

The two-slot seed `(1,1,0,…,0)` gives the manuscript's Born readouts
`5/6` and `2/3` at `η=1/3` and `2/3` on the same plus projector.
For the unequal seed `(2,1,0,…,0)` and `η=1/2`, the dephased block has
diagonal `4/5,1/5` and coherence `1/5`. Its normalized square sends the
first population to `17/19`, using the book's two real purifications with
success probability `19/200`. A fixed postselected CP map that preserves the
two basis projections on success acts diagonally on their span. Preserving
the equal populations of the balanced seed forces equal success weights
for the slots, so the map must preserve the unequal population as well.
[Book derivation](https://github.com/the-omega-institute/trureturing-books/pull/10343)

On `ρ(t)=diag(t,1−t,0,…,0)`, dephasing acts as the identity. For
`t=1,1/2,3/4` the requested normalized-square probabilities of the second
label are `0,1/2,1/10`. The last input is the midpoint of the first two.
An affine channel gives the midpoint readout `1/4`. More generally, let
`a,s>0` be the success traces on the first two inputs of a linear positive
success map `Φ`. With `E₀,E₁` the first two basis projections, the first
two outputs force `Φ(E₁)=(s−a)E₀+sE₁`. The third probability forces
`s/[2(a+s)]=1/10` and hence `a=4s`. The coefficient `−3s` of `E₀`
violates positivity. The manuscript's two-purification protocol supplies
coherent environment labels, a success filter, and an environment projection.
[Independent unknown-copy obstruction](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7418792156) · [Real-purification protocol](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7418858492)

The [mixed spectator experiment](ch39-mixed-spectator-pinching.md) realizes two distinct strengths on the retained four-level register with the same mixed spectator.

## Q2

The supplied cutoff `C=13` gives squared optimum `196/25` at `(3,4,5)`,
with deficit `4/25` from 8. The supplied cutoff `C=29` gives `6724/841`
at `(20,21,29)`, with deficit `4/841`. Euclid enumeration and independent
leg enumeration agree for both. The finite chapter data would need a rule
specifying the physically available Bell directions or imposing a bound on
their primitive hypotenuses. The two case values follow from standard quantum
mechanics with the same supplied settings.
[Frozen theorem](https://github.com/the-omega-institute/trureturing-requests/issues/1800#issuecomment-7517984978) · [Manuscript scope](https://github.com/the-omega-institute/trureturing-books/issues/8450#issuecomment-7531748323)

## Q3

The [curvature length-scale pair](ch39-curvature-length-scale.md) compares common dimensionless readings with distinct dimensional curvature under a supplied metric and source.
