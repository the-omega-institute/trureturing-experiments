import ShortRequests
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace R5.ShortIdentity
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (Request initial table pack unpack)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open ClosedAtomBoundary (controlRequest)
open private start_split window pad safeAdvance verified8192 checked_take
  safe_for_all_suffixes prefix_fuel_exhausted from PrefixTransfer

private theorem short_window_exists :
    ∃ out, safeAdvance table 512 (window 513) = some out := by
  have h := verified8192
  cases full : safeAdvance table 8192 (window 513) with
  | none => rw [full] at h; cases h
  | some out => exact checked_take full 512 (by decide)

theorem both_short_starts :
    ∃ lc rc le re out,
      initial shortCheck = pad (window 513) lc rc ∧
      initial shortEval = pad (window 513) le re ∧
      safeAdvance table 512 (window 513) = some out ∧
      Advances table 512 (initial shortCheck) (pad out lc rc) ∧
      Advances table 512 (initial shortEval) (pad out le re) := by
  obtain ⟨lc, rc, left⟩ := start_split shortCheck
  obtain ⟨le, re, right⟩ := start_split shortEval
  obtain ⟨out, ran⟩ := short_window_exists
  refine ⟨lc, rc, le, re, out, left, right, ran, ?_, ?_⟩
  · rw [left]; exact safe_for_all_suffixes table 512 _ _ ran lc rc
  · rw [right]; exact safe_for_all_suffixes table 512 _ _ ran le re

private theorem future_halt {r : Request} {c : Config}
    (prefixRun : Advances table 512 (initial r) c) : 512 < firstBudget r := by
  obtain ⟨_, halted, _, _⟩ := (first_budget_spec r).2
  by_contra! h
  have prior := prefix_fuel_exhausted prefixRun (firstBudget r) h
  rw [prior] at halted
  exact Option.some_ne_none _ halted.symm

theorem both_outer_budgets_gt_512 : 512 < firstBudget shortCheck ∧ 512 < firstBudget shortEval := by
  obtain ⟨_, _, _, _, _, _, _, _, checkPath, evalPath⟩ := both_short_starts
  exact ⟨future_halt checkPath, future_halt evalPath⟩

private def matchRaw (path label : String) (expectedRaw : Nat) (c e : Nat) : IO Unit := do
  let text ← IO.FS.readFile path
  let some raw := text.trimAscii.toString.toNat?
    | throw (IO.userError "bad decimal in archived request")
  unless raw == expectedRaw && raw.size == 953 do
    throw (IO.userError s!"{label}: raw request changed")
  let some req := unpack raw | throw (IO.userError s!"{label}: original unpack failed")
  unless pack req == raw && req.context.isEmpty && req.declared == controlRequest.declared &&
      inputWord req == inputWord controlRequest && normalFrame req == normalFrame controlRequest &&
      req.evidence.checkingFuel == c && req.evidence.evaluationFuel == e do
    throw (IO.userError s!"{label}: original request fields did not round-trip")
  IO.println s!"{label} raw-bits={raw.size} check={c} evaluation={e} context=0 source-bits={(inputWord req).length} normal-bits={(normalFrame req).length}"

private def offset (c : Config) : Int := 513 - (c.tape.right.length : Int)

private def emitBoundary (f : IO.FS.Handle) (i : Nat) (c : Config) : IO Unit := do
  let digits (side : List Word) := String.ofList (side.map fun x => Char.ofNat (48+x.val))
  f.putStr s!"{i}\t{offset c}\t{c.state.val}\t{digits c.tape.left}\t{digits c.tape.right}\n"

private def physical (out rows : IO.FS.Handle) (i : Nat) (c : Config) : Nat → IO Config
  | 0 => do
    emitBoundary out i c
    return c
  | n+1 => do
    if c.tape.left.isEmpty || c.tape.right.isEmpty then
      throw (IO.userError s!"step {i} would touch an unknown suffix")
    emitBoundary out i c
    match tick table c with
    | .next next =>
      rows.putStr s!"row {i} offset={offset c} q={c.state.val} scan={c.tape.scan.val} next={next.state.val}\n"
      physical out rows (i+1) next n
    | _ => throw (IO.userError s!"early halt or fault at {i}")

def mainWindow : IO Unit := do
  matchRaw "short-check.nat" "short-check" checkRaw 222528 155971
  matchRaw "short-evaluation.nat" "short-evaluation" evalRaw 222529 155970
  let out ← IO.FS.Handle.mk "shared-window-512.tsv" .write
  let rows ← IO.FS.Handle.mk "shared-rows-512.tsv" .write
  let before ← IO.monoNanosNow
  let c ← physical out rows 0 (window 513) 512
  out.flush
  rows.flush
  let after ← IO.monoNanosNow
  IO.println s!"shared-trace-runs=1 ticks=512 offset={offset c} state={c.state.val} next-scan={c.tape.scan.val} left={c.tape.left.length} right={c.tape.right.length} export_ns={after-before}"

#print axioms both_short_starts
#print axioms both_outer_budgets_gt_512
end R5.ShortIdentity

def main (_ : List String) : IO Unit := R5.ShortIdentity.mainWindow
