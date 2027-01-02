import TermFramesV3
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit bound grow subHit)
open GuardBounds (cap)
open P4PreparedEliminationRoot (A C Γ root)
open TypedSKCodec (putTokens termTokens)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (ast)
open private Scalar Scalar.code dispatch_value Scalar.value fst snd arg comp pair lit inc sub sub_value repeatStep add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private powerOfTwo power_value from BitmapRoundCode
open private addBounded from ObservationHit
open private cat cat_exact appendToken from ProofTermFrames
open private variable_at from TermFramesV3

open private hyp varAST from ProofTermAST
open private scalar from FormulaOrdinal
open private hypFrame from PreparedEliminationRoot
open private evaln_comp_at evaln_pair_at left_at right_at from GuardBounds

local notation "V" => P4PreparedEliminationRoot.B


def termFrame := bitCode (putTokens (termTokens root))
private def one := bitCode (putTokens (termTokens (.var 1)))
private def zero := bitCode (putTokens (termTokens (.var 0)))

theorem application_at : P4ProofTermFrames.application.evaln cap (Nat.pair one zero) =
    some termFrame := by
  have h : Hit cap cat (Nat.pair one zero) := by
    rw [show one = Nat.pair 5 10 by decide +kernel, show zero = Nat.pair 4 2 by decide +kernel]
    exact cat_at 5 4 10 2 (by decide) (by decide) (by decide) (by decide) (by decide)
  have merged : Scalar.value cat (Nat.pair one zero) = Nat.pair 9 74 := by
    rw [one, zero, cat_exact]
    decide +kernel
  have finish : Hit cap (appendToken .app) (Scalar.value cat (Nat.pair one zero)) := by
    rw [merged]
    have fit : Nat.pair 9 74 < cap := by decide +kernel
    apply chain (both (idHit fit) (constHit fit (by decide +kernel)))
    simp only [pair, arg, id_eq, lit]
    rw [show bitCode (putTokens [.app]) = Nat.pair 3 5 by decide +kernel]
    exact cat_at 9 3 74 5 (by decide) (by decide) (by decide) (by decide) (by decide)
  have result := chain h finish
  have mem : Scalar.value (comp (appendToken .app) cat) (Nat.pair one zero) ∈
      P4ProofTermFrames.application.eval (Nat.pair one zero) := Code.evaln_sound result
  rw [one, zero, P4ProofTermFrames.app_frame] at mem
  exact result.trans (congrArg some (Part.mem_some_iff.mp mem))

theorem payload_at : P4PreparedEliminationRoot.payload.evaln cap requestArgs = some termFrame := by
  let t := Nat.pair (ast C) (ast V)
  have left := left_at t fields (by decide +kernel)
  have right := right_at t fields (by decide +kernel)
  have a := evaln_comp_at _ _ _ _ _ left (left_at (ast C) (ast V) (by decide +kernel))
  have b := evaln_comp_at _ _ _ _ _ left (right_at (ast C) (ast V) (by decide +kernel))
  have fn := evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ a right)
    (variable_at C (Or.inr rfl) 1 (by decide) (by decide))
  have val := evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ b right)
    (variable_at V (Or.inl rfl) 0 (by decide) (by decide))
  have rest := right_at (TypeFieldSequence.pack P4PreparedEliminationRoot.rows) (Nat.pair fields 4) (by decide +kernel)
  have field := evaln_comp_at _ _ _ _ _ rest (left_at fields 4 (by decide +kernel))
  exact evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ types_at_cap field)
    (evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ fn val) application_at)

#print axioms payload_at
end Roadmap45.ReportRoute
