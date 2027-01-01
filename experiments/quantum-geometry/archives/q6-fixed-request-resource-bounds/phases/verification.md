# Phase accounting for the original identity verification

These source files and original receipts extend the [fixed-request resource archive](../verification.md). They use the same original 953-bit [identity request](../../n3-identity-finite-windows/original/identity.nat) and the original six-state table.

Write `packed` for the original encoded integer and `finish` for the actual number of continuing steps between the successful probe boundary and the terminal tag. The phase proof gives one contiguous original path with the following individual bounds.

| Consecutive phase | Bound in continuing steps |
| --- | ---: |
| Original load through marker2128 | At least 7·2^packed |
| After marker2128, through the first successful probe | Strictly more than 2^(2^130) |
| Native finish and arrival at the terminal tag | Actual symbolic count `finish` |
| Terminal divider indexing and entry into right print | At least 34,305,711,676,939,212,176 |

The budget of the first true halt is strictly above the sum of these lower bounds and the symbolic finish count. Each part uses the actual boundary configuration as the next part's input. At that same halt the left tape is empty and the right tape has at least 4·(2^(2^952)+4) explicit cells. The original observation is preserved, as is exhaustion for every budget smaller than the first true halt and identical complete output for every sufficient budget. Exact numeric first-halt and tape sizes and complete production reception still require separate evidence.

[LoadedPrefixLower](proofs/LoadedPrefixLower.lean) puts the known query-copy lower bound on the original path before marker2128. [DisjointTerminalStages](proofs/DisjointTerminalStages.lean) connects the actual successful probe, native finish and divider interval. [StrongTerminalBudget](proofs/StrongTerminalBudget.lean) binds the right-tape floor to the same original halt. [LoadedTerminalBudget](proofs/LoadedTerminalBudget.lean) combines the proved phase bounds without double-counting a step. The post-load expression is parameterized by r≤127, for which r=127 gives the table's double-exponential floor.

The four original checks used Lean 4.35.0 with kernel trust 0, one thread and a 4096 MiB bound. The [original load exit](original/load03.exit), [disjoint phases exit](original/disjoint02.exit), [strong right-tape exit](original/strong04.exit) and [joint result exit](original/full01.exit) are each 0 with empty stderr. The four main proofs use only the standard three axioms. Fixed input positivity has no axioms. The preserved stdout includes the original two line-width warnings. The [object fingerprints](original/input-object-fingerprints.sha256) identify selected local proof objects, and the [manifest](SHA256SUMS) checks all archived source and receipt bytes. The main proofs use their original build context.

[Prior complete-cut capacity proof](https://github.com/the-omega-institute/omega64mmX/issues/128#issuecomment-8281048895) · [Independent phase and original halt evidence](https://github.com/the-omega-institute/omega64mm0/issues/47#issuecomment-8290229880)
