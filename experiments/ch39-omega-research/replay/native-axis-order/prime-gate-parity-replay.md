The module proves that a normalized quaternion of norm minus one over the three-element field changes the sign of the product of the three coordinates of every vector. Induction gives the sign for every finite word of such gates. Each constructor of `Path` carries the norm condition. The finite table covers all 81 quaternions and 27 vectors. Of the quaternions, 24 have the required norm.

Use the strict Omega library and the hosted replay utility of trureturing commit `3c2b40898227cb21e1bb59aaa3060dec83c488d8` with Lean 4.35.0. With `PROOF_DIR` set to the directory holding the two Lean sources, set `TRURETURING_DIR` to the prepared checkout. The local output directory may be removed after replay.

```sh
result_dir="$(mktemp -d)"
strict_lib="$TRURETURING_DIR/.lake/build/omega-strict/lib/lean"
hosted_lib="$TRURETURING_DIR/.lake/build/lib/lean"
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaPrimeGateParity.olean" "$PROOF_DIR/OmegaPrimeGateParity.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayPrimeGateParity.lean" "$result_dir:$strict_lib"
```

The two roots are `Omega.PrimeGateParity.stepFlips` and `Omega.PrimeGateParity.pathProduct`. Their fresh-kernel replay covers 54 transitive declarations with zero axioms and imports only `OmegaInit.Prelude` and `OmegaPrimeGateParity`. For a rational prime gate whose squared spin height is five modulo twelve, reduction of its quaternion and input vector modulo three produces precisely the action used here. The link from these finite-field declarations to rational rotations follows from the integer quaternion formula. The proof sources also apply to vectors having a zero residue, for which the product is zero at every step. [Rational endpoint factorizations](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7333029881)
