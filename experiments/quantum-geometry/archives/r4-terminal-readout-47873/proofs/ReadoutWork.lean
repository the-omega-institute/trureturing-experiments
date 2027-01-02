import SharedCosts
import PositiveMachineV3

set_option autoImplicit false
namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagSixStateUniversal (readValue)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofEvidence (extract)
open TypedSKSixStateAcceptance (observation)
open Roadmap45.Discovery (positive fullRun)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (receipt together cellLimit receipt_exists)

/--
Count one call to the original cell decoder for each visited word.
The count includes the first invalid word if decoding fails.
-/
def cellPass : List Word → Nat × Option (List Complexity.Symbol)
  | [] => (0, some [])
  | w :: ws =>
    match decodeCell w with
    | none => (1, none)
    | some decoded =>
      let rest := cellPass ws
      (rest.1 + 1, rest.2.map (decoded :: ·))

theorem cellPass_result (xs : List Word) :
    (cellPass xs).2 = xs.mapM decodeCell := by
  induction xs with
  | nil => rfl
  | cons w ws ih =>
    cases h : decodeCell w with
    | none => simp [cellPass, List.mapM_cons, h]
    | some a =>
      cases rest : ws.mapM decodeCell <;> simp [cellPass, List.mapM_cons, h, ih, rest]

theorem cellPass_le (xs : List Word) :
    (cellPass xs).1 ≤ xs.length := by
  induction xs with
  | nil => rfl
  | cons w ws ih =>
    cases h : decodeCell w <;> simp [cellPass, h, Nat.succ_le_succ ih]

theorem cellPass_success (xs : List Word) (ys : List Complexity.Symbol)
    (h : xs.mapM decodeCell = some ys) :
    (cellPass xs).1 = xs.length ∧ ys.length = xs.length := by
  induction xs generalizing ys with
  | nil =>
    simp at h
    subst ys
    exact ⟨rfl, rfl⟩
  | cons w ws ih =>
    cases hw : decodeCell w with
    | none => simp [List.mapM_cons, hw] at h
    | some a =>
      cases ht : ws.mapM decodeCell with
      | none => simp [List.mapM_cons, hw, ht] at h
      | some bs =>
        simp [List.mapM_cons, hw, ht] at h
        subst ys
        obtain ⟨count, len⟩ := ih bs ht
        simp [cellPass, hw, count, len]

def tapePass (t : Tape) : Nat × Option Complexity.Tape :=
  let left := cellPass t.left
  match left.2 with
  | none => (left.1, none)
  | some l =>
    let right := cellPass t.right
    (left.1 + right.1, right.2.map fun r => ⟨l,r⟩)

theorem tapePass_result (t : Tape) : (tapePass t).2 = decodeTape t := by
  cases hl : t.left.mapM decodeCell with
  | none => simp [tapePass, decodeTape, cellPass_result, hl]
  | some l =>
    cases hr : t.right.mapM decodeCell <;>
      simp [tapePass, decodeTape, cellPass_result, hl, hr]

theorem tapePass_le (t : Tape) : (tapePass t).1 ≤ t.size := by
  unfold tapePass Tape.size
  cases h : (cellPass t.left).2
  · simp only [h]
    exact Nat.le_trans (cellPass_le t.left) (Nat.le_add_right _ _)
  · simp only [h]
    exact Nat.add_le_add (cellPass_le t.left) (cellPass_le t.right)

theorem tapePass_success (t : Tape) (decoded : Complexity.Tape)
    (success : decodeTape t = some decoded) :
    (tapePass t).1 = t.size ∧ decoded.right.length = t.right.length := by
  unfold decodeTape at success
  cases hl : t.left.mapM decodeCell with
  | none => simp [hl] at success
  | some l =>
    cases hr : t.right.mapM decodeCell with
    | none => simp [hl, hr] at success
    | some r =>
      simp [hl, hr] at success
      subst decoded
      obtain ⟨lc, _⟩ := cellPass_success t.left l hl
      obtain ⟨rc, rl⟩ := cellPass_success t.right r hr
      have leftResult : (cellPass t.left).2 = some l := (cellPass_result t.left).trans hl
      simp [tapePass, leftResult, lc, rc, Tape.size, rl]

/--
The original numerical decoder calls the full tape decoder before processing
the delimited terminal suffix. The front-end count is in cell calls.
The reversal bound counts one traversal of the decoded right list.
-/
theorem original_read_front (t : Tape) (out : Nat) (read : readValue t = some out) :
    ∃ decoded, decodeTape t = some decoded ∧ (tapePass t).1 = t.size ∧
      decoded.right.length = t.right.length ∧
      (tapePass t).1 + decoded.right.length ≤ 2 * t.size := by
  unfold readValue BiTagTerminalReadout.decodeWords at read
  cases h : decodeTape t with
  | none => simp [h] at read
  | some decoded =>
    obtain ⟨count, len⟩ := tapePass_success t decoded h
    refine ⟨decoded, rfl, count, len, ?_⟩
    rw [count, len]
    unfold Tape.size
    omega

/-- The word-decoder calls and the original right-list reversal visits. -/
def frontVisits (t : Tape) : Nat := (tapePass t).1 + t.right.length

/-- Count the terminal front-end for the same executions in the existing cost
receipt, with the second read present exactly on the positive branch. -/
theorem receipt_front (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (result : receipt Γ a scans writes peak) :
    ∃ w s, fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      match extract Γ a with
      | none => frontVisits s ≤ 2 * peak
      | some _ => ∃ v, observation v = some (.ok ()) ∧
          frontVisits s + frontVisits v ≤ 4 * peak := by
  obtain ⟨w,s,trace,read,_,rest⟩ := result
  have bound (t : Tape) : frontVisits t ≤ 2 * t.size := by
    unfold frontVisits Tape.size
    have h := tapePass_le t
    unfold Tape.size at h
    omega
  refine ⟨w,s,trace,read,?_⟩
  cases look : extract Γ a with
  | none =>
    rw [look] at rest
    obtain ⟨_,_,_,hp⟩ := rest
    simpa only [hp] using bound s
  | some pay =>
    rw [look] at rest
    obtain ⟨v,_,_,observed,_,_,_,hp⟩ := rest
    have hs : s.size ≤ peak := by rw [hp]; exact Nat.le_max_left _ _
    have hv : v.size ≤ peak := by rw [hp]; exact Nat.le_max_right _ _
    refine ⟨v, observed, ?_⟩
    have b₁ := bound s
    have b₂ := bound v
    omega

#print axioms cellPass_result
#print axioms tapePass_result
#print axioms original_read_front
#print axioms receipt_front

end Roadmap45.ReadoutWork
