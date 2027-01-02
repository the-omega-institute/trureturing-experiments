import GuardBounds
import BoundedReceipt
import NormalReceipt

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open P4PreparedEliminationRoot (raw)
open RandomAccessTape (Window)
open Nat.Partrec (Code)
open private pair_at from NormalReceipt
open private id_at from LoadedCap
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM


theorem subject_matches : LoadedCap.subject = GuardBounds.subject := by decide +kernel

theorem receipt_pair
    (produced : P4RawFastFrame.produce.evaln GuardBounds.cap raw = some GuardBounds.subject)
    (checked : (receipt 133425).evaln GuardBounds.cap raw =
      some (Nat.pair 133425 966))
    (normalized : NormalReadout.normalReceipt.evaln GuardBounds.cap GuardBounds.subject =
      some (Nat.pair 103493 (Nat.pair 5 GuardBounds.subject))) :
    (Code.pair (receipt 133425) (.comp NormalReadout.normalReceipt P4RawFastFrame.produce)).evaln
      GuardBounds.cap raw = some GuardBounds.replayReceipt := by
  have subjects : P4RawFastFrame.produce.evaln GuardBounds.cap raw = some GuardBounds.subject →
      (Code.comp NormalReadout.normalReceipt P4RawFastFrame.produce).evaln GuardBounds.cap raw =
        some GuardBounds.normReceipt := by
    intro produced
    rw [P4Radix.Checker.Wide.evaln_comp_frame, produced, Option.bind_some]
    exact normalized
  rw [Bounded.exactCheckerReceipt] at checked
  exact pair_at _ _ _ _ _ (by decide +kernel) checked (subjects produced)


/-- Both checks use the one computed subject. The two numerical source
budgets are diagnostic constants in this program, not external fields. -/
def onSubject (n : Nat) : Code :=
  .comp fromOriginal (.pair Code.id (Scalar.code (constant n)))

def checkOnly : Code :=
  .pair (Scalar.code (constant 133425)) (.comp observation (onSubject 133425))

def bothReceipts : Code := .pair checkOnly NormalReadout.normalReceipt

theorem subject_budget (n : Nat) (within : n ≤ 133425) :
    (onSubject n).evaln GuardBounds.cap GuardBounds.subject =
      fromOriginal.evaln GuardBounds.cap (LoadedCap.packed n) := by
  rw [← subject_matches, GuardBounds.cap, onSubject, P4Radix.Checker.Wide.evaln_comp_frame]
  have clock := Bounded.fixed (k:=2^4096) (x:=LoadedCap.subject) (n:=n)
    (by unfold Bounded.enough; decide +kernel) (by unfold P4Radix.LoadCheck.B; decide +kernel)
    (within.trans_lt (by decide))
  rw [P4Radix.LoadCheck.Hit, constant_value] at clock
  have id := id_at LoadedCap.subject (by decide +kernel)
  rw [pair_at _ _ _ _ _ (by decide +kernel) id clock]
  rfl

theorem checkOnly_exact {w : Window}
    (checked : fromOriginal.evaln GuardBounds.cap (LoadedCap.packed 133425) =
      some (frame 5 0 w))
    (observed : observation.evaln GuardBounds.cap (frame 5 0 w) = some 966) :
    checkOnly.evaln GuardBounds.cap GuardBounds.subject = some GuardBounds.checkReceipt := by
  have clock := Bounded.fixed (k:=2^4096) (x:=GuardBounds.subject) (n:=133425)
    (by unfold Bounded.enough; decide +kernel) (by unfold P4Radix.LoadCheck.B; decide +kernel)
    (by decide)
  rw [P4Radix.LoadCheck.Hit, constant_value] at clock
  have answer : (Code.comp observation (onSubject 133425)).evaln GuardBounds.cap GuardBounds.subject =
      some 966 := by
    rw [P4Radix.Checker.Wide.evaln_comp_frame, subject_budget 133425 le_rfl, checked, Option.bind_some]
    exact observed
  rw [checkOnly, show GuardBounds.checkReceipt = Nat.pair 133425 966 from Bounded.exactCheckerReceipt.symm]
  exact pair_at _ _ _ _ _ (by decide +kernel) clock answer

theorem both_exact {k2 l2 : Window}
    (checked : fromOriginal.evaln GuardBounds.cap (LoadedCap.packed 133425) =
      some (frame 5 0 k2))
    (observed : observation.evaln GuardBounds.cap (frame 5 0 k2) = some 966)
    (normalized : NormalReadout.endpoint.evaln GuardBounds.cap LoadedCap.subject =
      some (frame 5 0 l2))
    (identity : (NormalReadout.output 50).evaln GuardBounds.cap
      (Nat.pair LoadedCap.subject (frame 5 0 l2)) = some (Nat.pair 5 LoadedCap.subject)) :
    bothReceipts.evaln GuardBounds.cap GuardBounds.subject = some GuardBounds.replayReceipt := by
  have clock := Bounded.fixed (k:=2^4096) (x:=LoadedCap.subject) (n:=103493)
    (by unfold Bounded.enough; decide +kernel) (by unfold P4Radix.LoadCheck.B; decide +kernel)
    (by decide)
  rw [P4Radix.LoadCheck.Hit, constant_value] at clock
  have id := id_at LoadedCap.subject (by decide +kernel)
  unfold GuardBounds.cap at normalized
  have out : (Code.comp (NormalReadout.output 50) (.pair Code.id NormalReadout.endpoint)).evaln
      GuardBounds.cap LoadedCap.subject = some (Nat.pair 5 LoadedCap.subject) := by
    rw [GuardBounds.cap, P4Radix.Checker.Wide.evaln_comp_frame, pair_at _ _ _ _ _ (by decide +kernel) id normalized,
      Option.bind_some]
    exact identity
  have norm : NormalReadout.normalReceipt.evaln GuardBounds.cap LoadedCap.subject =
      some (Nat.pair 103493 (Nat.pair 5 LoadedCap.subject)) :=
    pair_at _ _ _ _ _ (by decide +kernel) clock out
  rw [subject_matches] at norm
  exact pair_at _ _ _ _ _ (by decide +kernel) (checkOnly_exact checked observed) norm

#print axioms both_exact
end Roadmap45.IndexedWindow
