import Sweep
import Wire
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint

open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKValueCodec (bitCode packRun)
open TypedSKProofEvidence (extract extract_valid)
open TypedSKProofAcceptance (Evidence readRun)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open P4FirstReplay (both extract_replay)
open private Scalar Scalar.code Scalar.value Scalar.correct
  from D5.S0.Rewriting.TypedSKRunCode

def fastBoth : Code := .pair (first checkingTarget) (first normalizingTarget)

theorem same_on_extract (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    fastBoth.eval (bitCode (encodeInput Γ t)) = both.eval (bitCode (encodeInput Γ t)) := by
  obtain ⟨yes,checkEarly,normalEarly⟩ := extract_valid Γ a t e found
  obtain ⟨checked,normal⟩ :=
    (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ t a e).mp yes
  rw [extract_replay Γ a t e found]
  simp only [fastBoth, Code.eval.eq_5, Seq.seq, Part.map_eq_map,
    first_exact checkingTarget (encodeInput Γ t) e.checkingFuel (by rw [checked]; rfl) checkEarly,
    first_exact normalizingTarget (encodeInput Γ t) e.evaluationFuel (by rw [normal]; rfl) normalEarly, checked, normal, Part.bind_some, Part.map_some]

def upgraded : Code := .comp (Scalar.code assemble)
  (.pair (.pair .left (.comp (Scalar.code contextWidth) .left))
    (.pair .right (.comp fastBoth .right)))

theorem upgraded_exact (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    upgraded.eval (Nat.pair (TypedSKGoalCodec.encode Γ a) (bitCode (encodeInput Γ t))) =
      Part.some (TypedSKProofWire.encode Γ a t e) := by
  have old := exact_positive Γ a t e found
  have bindEval (v : Part Nat) (c : Code) : v >>= c.eval = v.bind (fun x => c.eval x) := rfl
  simp only [producer, prepared, Code.eval.eq_6, Code.eval.eq_5, Code.eval.eq_3, Code.eval.eq_4,
    PFun.coe_val, Seq.seq, Part.map_eq_map, bindEval, Part.bind_map, Nat.unpair_pair,
    Part.bind_some] at old
  simp only [upgraded, Code.eval.eq_6, Code.eval.eq_5, Code.eval.eq_3, Code.eval.eq_4,
    PFun.coe_val, Seq.seq, Part.map_eq_map, bindEval, Part.bind_map, Nat.unpair_pair,
    Part.bind_some, same_on_extract Γ a t e found]
  exact old

/-- Count only the bounded iterations of the original numeric transition.
The last sweep is counted at its full cap, including the frozen tail. -/
def oldSlots (f : Nat) := f*(f+1)/2 + f
def slots (m : Nat) := 3*2^m - 1

theorem probe_slots (m : Nat) :
    (List.range (m+1)).foldl (fun n j => n + 2^j) 0 + 2^m = slots m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil,
      Nat.pow_succ]
    unfold slots at *
    have := Nat.two_pow_pos m
    omega

theorem bound_slots (f m : Nat) (pos : 0 < f)
    (reached : f ≤ 2^m) (prior : ∀ j < m, 2^j < f) : slots m < 6*f := by
  cases m with
  | zero => simp [slots]; omega
  | succ m =>
    have h := prior m (by omega)
    rw [slots,Nat.pow_succ]
    omega

#eval [(11916,14),(11199,14),(222529,18),(155971,18)].map fun (f,m) =>
  (f, oldSlots f, slots m, 2^m)
#print axioms same_on_extract
#print axioms upgraded_exact
#print axioms bound_slots
end D5.S0.Rewriting.P4PositiveEndpoint
