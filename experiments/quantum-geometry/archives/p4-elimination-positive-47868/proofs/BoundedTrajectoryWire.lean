import TrajectoryWire
import NormalReadoutBudget
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw rows Γ)
open RandomAccessTape (Window)
open GuardBounds (cap subject physical reportArg replayReceipt originalReportRest)
open private pair_at from NormalReceipt

theorem observation_at_cap {last : Word} {final : Window} (l : NormalPath last final) :
    (NormalReadout.output 50).evaln cap
      (Nat.pair LoadedCap.subject (frame 5 0 final)) = some (Nat.pair 5 LoadedCap.subject) := by
  obtain ⟨inv,size,alphabet⟩ := terminal_facts l
  exact NormalReadout.outputAtCap inv size alphabet l.present l.symbols l.delimiter

theorem receipts_at_cap {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final) :
    bothReceipts.evaln cap subject = some replayReceipt := by
  have normal := NormalReadout.normal_receipt l.moves l.halt (observation_at_cap l)
  rw [subject_matches] at normal
  exact pair_at _ _ _ _ _ (by decide +kernel) (checked c) normal

/-- All numeric guards of the two replay programs, including the normal
readout, are discharged. Separate calls still have to fit the same cap. -/
theorem positive_at_cap {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final)
    (table : P4RawTwoRoundReport.prepare.evaln cap raw = some (P4TwoRoundReport.input rows Γ raw))
    (rule : P4TwoRoundReport.produce.evaln cap (P4TwoRoundReport.input rows Γ raw) =
      some 59798117134137131615447479306)
    (frameResult : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (widthResult : ContextWidthRepair.widthCode.evaln cap raw = some 38)
    (guardResult : ((GuardedWire.run 6).evaln cap physical).isSome = true) :
    positive.evaln cap raw = some resultWire := by
  obtain ⟨wire,got⟩ := Option.isSome_iff_exists.mp guardResult
  have same := bounded_answer wire got
  rw [same] at got
  exact GuardBounds.original_full_exact bothReceipts resultWire table rule frameResult widthResult
    (receipts_at_cap c l) got

#print axioms observation_at_cap
#print axioms receipts_at_cap
#print axioms positive_at_cap
end Roadmap45.IndexedWindow
