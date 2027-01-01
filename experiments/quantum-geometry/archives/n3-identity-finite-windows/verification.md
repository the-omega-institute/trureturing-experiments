# Finite replay of a six-state typed combinator checker

This record supports the closed-identity example in §38.59.1.1 of *Geometric Intuition for Quantum Computing*. The fixed request asks whether the closed identity at atom 0 has type 0 → 0 and normal form equal to that identity. Its checker and evaluator budgets are 222529 and 155971.

## Verified windows

The first auditor checked boundaries 0 through 512 against the original N2 rows and previously accepted row graphs. The second checked boundaries 512 through 8192 against the original 24-entry transition table and those graphs. Both auditors check every retained cell as the tape advances. The two exports share the exact bytes of boundary 512. They cover 8192 continuing steps and 8193 boundaries, using 16 distinct row graphs. At the final boundary the state is 1, the scanned symbol is 1, and the two retained tape sides contain 513 cells each. The machine is still continuing there.

Four single changes reach the same 512-step window. The Lean sources bind the windows to their original requests and account for the tape outside the window. The two short budgets share one executable audit of the identical window. The separate source-level check gives the verdict codes in the table.

| Request | Single change | Packed bits | Source code | Window receipt |
| --- | --- | ---: | ---: | --- |
| [Identity](original/identity.nat) | None | 953 | 0 | [First 512 steps](original/prefix.stdout), [next 7680 steps](original/continuation.stdout) |
| [Wrong type](original/wrong-type.nat) | Declare atom 0 in place of 0 → 0 | 953 | 6 | [512 steps](original/wrong-type.stdout) |
| [Wrong normal form](original/wrong-normal.nat) | Claim variable 0 as the normal form | 477 | 12 | [512 steps](original/wrong-normal.stdout) |
| [Short checker budget](original/short-check.nat) | Set checker budget to 222528 | 953 | 1 | [Shared 512 steps](original/shared-short-budgets.stdout) |
| [Short evaluator budget](original/short-evaluation.nat) | Set evaluator budget to 155970 | 953 | 7 | [Shared 512 steps](original/shared-short-budgets.stdout) |

[LeanVerdicts.lean](LeanVerdicts.lean) produced the [source outcomes](original/lean-verdicts.stdout). the original `prefix/WindowReceipt.lean` in the replay inputs, [Continuation.lean](Continuation.lean), [WrongType.lean](WrongType.lean), [WrongNormal.lean](WrongNormal.lean) and [ShortBudgets.lean](ShortBudgets.lean) record the window exports and bindings. The executable receipts retain stdout, stderr and exit codes. Three changed boundaries triggered rejection, at [boundary 1 in the prefix](original/prefix-reject.stderr), [boundary 513 in the continuation](original/continuation-reject.stderr), and [boundary 1 in the shared variant window](original/shared-short-budgets-reject.stderr).

The physical evidence ends at the reported continuing boundaries. Codes 0, 6, 12, 1 and 7 describe source-level results. Full execution through the original outer machine's halt and production receipt of the complete terminal tape remain unverified by this archive.

## Reproduce the finite checks

The [package manifest](SHA256SUMS) covers the sources, original receipts and compressed replay inputs. The [input manifest](INPUT-SHA256SUMS) covers the extracted files. Identical windows and row tables are recorded once. The graph index paths refer to the archived relative directories. Graph programs, earlier checker exits, execution outputs, windows and expected graph references retain their original bytes.

Use Rust 1.100.1 (20ddd0171). The auditors regenerate the graph-reference rows in the extracted working copy and reuse stored results from the earlier graph checks, including two proof checkers.

```sh
sha256sum -c SHA256SUMS
archive=$(pwd)
mkdir replay
cd replay
tar -xJf "$archive/replay-inputs.tar.xz"
sha256sum -c "$archive/INPUT-SHA256SUMS"

rustc --edition=2021 -Dwarnings -O "$archive/prefix.rs" -o audit-prefix
rustc --edition=2021 -Dwarnings -O "$archive/continuation.rs" -o audit-continuation
./audit-prefix prefix accept prefix/window.tsv > prefix.stdout
./audit-continuation continuation accept continuation/window.tsv > continuation.stdout
cmp prefix.stdout "$archive/original/prefix.stdout"
cmp continuation.stdout "$archive/original/continuation.stdout"
sha256sum -c "$archive/INPUT-SHA256SUMS"
```

The altered inputs are `prefix/counterexample.tsv`, `continuation/changed-far-cell.tsv` and `prefix/variant-changed-far-cell.tsv`. Pass each to its corresponding auditor in place of `window.tsv` to reproduce exit 1 and the preserved boundary diagnostic.

## Source revisions

- The original export used Lean 4.35.0 with kernel trust 0, Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`, the [fixed N2 source](https://github.com/the-omega-institute/trureturing/blob/53a03864adde892ec85a95f84537e93767b88f1a/D5/S3/Quantum/Algebra/AffineWalsh/TypedSKSixStateAcceptance.lean) and Q6 checkout `e567a3f632bdc059eeb580cb13830054546192f4`.
- The later Lean bindings of the four variants used the fixed N3 candidate `f9eca7cc17b9e73fc88fd29d23adffe61a718379` and Lean 4.35.0 with kernel trust 0. Its N2 and N3 source blobs are `291ad8a0309aefe7765cde3f58c2774199b4d755` and `7bec7b0d0ea3231bc2601ab4f1cbfc86859f5c58`. The finite auditors were unchanged.
