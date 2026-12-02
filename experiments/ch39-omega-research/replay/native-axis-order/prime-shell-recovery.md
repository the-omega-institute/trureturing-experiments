The strict Omega theorem `Omega.PrimeShellRecovery.recover` reconstructs a finite list of nonnegative integer shell multiplicities from one observation count per distance stratum. Each entry counts how many copies of each endpoint of that shell occur. A line first present at shell $j$ contributes once per copy at $j$ and twice at every higher shell. If the higher-shell multiplicities sum to $s$ and the current choice is $x$, the recorded count is $x+2s$. Reading strata from the highest down recovers $x$ by natural subtraction. For example the shell multiplicities $(3,0,2)$ yield counts $(7,4,2)$.

These are the individual-line counts for the unoriented axis $(1,1,2)$ at primes $p\equiv5\pmod{24}$. Each oriented coordinate count is twice the corresponding line count after the stratum is fixed. The geometric incidence counts and the infinite-distribution bounds have separate analytic proofs. [Prime-shell incidences](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7334448852) · [Total-variation bounds](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7334817135)

Use Lean 4.35.0 and the prepared strict and hosted libraries from trureturing commit `3c2b40898227cb21e1bb59aaa3060dec83c488d8`. Set `PROOF_DIR` to this source directory and `TRURETURING_DIR` to the prepared checkout.

```sh
result_dir="$(mktemp -d)"
strict_lib="$TRURETURING_DIR/.lake/build/omega-strict/lib/lean"
hosted_lib="$TRURETURING_DIR/.lake/build/lib/lean"
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaPrimeShellRecovery.olean" "$PROOF_DIR/OmegaPrimeShellRecovery.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayPrimeShellRecovery.lean" "$result_dir:$strict_lib"
```

The fresh-kernel replay of the single root checks 49 transitive declarations with zero axioms. The import closure contains `OmegaInit.Prelude`, `OmegaInit.Core`, `OmegaInit.Data.Nat.Basic`, and the module holding the theorem.
