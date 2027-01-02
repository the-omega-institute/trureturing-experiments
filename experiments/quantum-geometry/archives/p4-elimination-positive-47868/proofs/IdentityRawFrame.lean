import IdentityFrameBuild
import ProofTermIngress

set_option autoImplicit false
namespace D5.S0.Rewriting.IdentityRawFrame

open Nat.Partrec (Code)
open TypedSK (Ty identity)
open TypedSKCodec (encodeInput)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private rest typeTag typeLeft typeRight same headType from ProofTermIngress
open private atomBits assembly atom_exact from IdentityFrameBuild
open IdentityFrameBuild (assemble_exact)
open private equalFlag equalFlag_value from PairBoundaryCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private Scalar Scalar.value Scalar.code Scalar.correct fst snd comp
    lit dispatch dispatch_value comp_eval from D5.S0.Rewriting.TypedSKRunCode

private def zero : Scalar := lit 0
private def atom : Scalar := comp fst typeLeft
private def emit : Scalar := comp assembly (comp atomBits (comp snd typeLeft))
private def route (emitter : Scalar) : Scalar := dispatch rest
  (dispatch typeTag zero (dispatch same zero (dispatch atom emitter zero))) zero

def rawFrame : Code := .comp (Scalar.code (route emit)) GuardedRawIntroduction.read

private theorem nil_atom (emitter : Scalar) (n : Nat) : Scalar.value (route emitter) (pack [.atom n]) = 0 := by
  let pkt := Nat.pair 1 (Nat.pair (Nat.pair 0 n) 0)
  change Scalar.value (route emitter) pkt = 0
  rw [route, dispatch_value, show Scalar.value rest pkt = 0 by simp only [pkt, rest, comp_value, snd, Nat.unpair_pair], ite_eq_left rfl,
    dispatch_value, show Scalar.value typeTag pkt = 0 by simp only [pkt, typeTag, headType, comp_value, fst, snd, Nat.unpair_pair], ite_eq_left rfl]
  rfl

private theorem open_goal (emitter : Scalar) (g h : Ty) (Γ : List Ty) :
    Scalar.value (route emitter) (pack (g::h::Γ)) = 0 := by
  have nonempty := TypeFieldSequence.pack_nonempty h Γ
  let pkt := Nat.pair 1 (Nat.pair (ast g) (pack (h::Γ)))
  change Scalar.value (route emitter) pkt = 0
  rw [route, dispatch_value, show Scalar.value rest pkt = pack (h::Γ) by simp only [pkt, rest, comp_value, snd, Nat.unpair_pair], ite_eq_right nonempty]
  rfl

private theorem empty_implication (emitter : Scalar) (a b : Ty) :
    Scalar.value (route emitter) (pack [.arr a b]) =
      match a, b with
      | .atom i, .atom j => if i = j then Scalar.value emitter (pack [.arr (.atom i) (.atom j)]) else 0
      | _, _ => 0 := by
  let pkt := Nat.pair 1 (Nat.pair (Nat.pair 1 (Nat.pair (ast a) (ast b))) 0)
  change Scalar.value (route emitter) pkt = _
  rw [route, dispatch_value, show Scalar.value rest pkt = 0 by simp only [pkt, rest, comp_value, snd, Nat.unpair_pair], ite_eq_left rfl,
    dispatch_value, show Scalar.value typeTag pkt = 1 by simp only [pkt, typeTag, headType, comp_value, fst, snd, Nat.unpair_pair], ite_eq_right Nat.one_ne_zero,
    dispatch_value]
  have scan : Scalar.value same pkt = if ast a = ast b then 1 else 0 := by
    rw [same, comp_value, pair_value]
    simp only [pkt, typeLeft, typeRight, headType, comp_value, fst, snd, Nat.unpair_pair]
    exact equalFlag_value _ _
  rw [scan]

  by_cases h : a = b
  · subst b
    rw [ite_eq_left rfl, ite_eq_right Nat.one_ne_zero, dispatch_value]
    cases a with
    | atom i =>
      rw [show Scalar.value atom pkt = 0 by simp only [pkt, atom, typeLeft, headType, ast, comp_value, fst, snd, Nat.unpair_pair], ite_eq_left rfl]
      change Scalar.value emitter (pack [.arr (.atom i) (.atom i)]) =
        if i = i then Scalar.value emitter (pack [.arr (.atom i) (.atom i)]) else 0
      simp only [ite_true]
    | arr x y =>
      rw [show Scalar.value atom pkt = 1 by simp only [pkt, atom, typeLeft, headType, ast, comp_value, fst, snd, Nat.unpair_pair], ite_eq_right Nat.one_ne_zero]
      rfl
  · have diff : ast a ≠ ast b := fun same => h (TypeFieldAST.ast_injective same)
    rw [ite_eq_right diff, ite_eq_left rfl]
    cases a <;> cases b
    case atom.atom i j =>
      have ij : i ≠ j := fun p => h (congrArg Ty.atom p)
      exact (ite_eq_right ij).symm
    all_goals rfl
private theorem emit_atom (i : Nat) :
    Scalar.value emit (pack [.arr (.atom i) (.atom i)]) =
      bitCode (encodeInput [] (identity (.atom i))) := by
  rw [emit, comp_value, comp_value]
  have field : Scalar.value (comp snd typeLeft) (pack [.arr (.atom i) (.atom i)]) = i := by
    change Scalar.value (comp snd typeLeft) (Nat.pair 1 (Nat.pair (Nat.pair 1 (Nat.pair (Nat.pair 0 i) (Nat.pair 0 i))) 0)) = i
    simp only [comp_value, typeLeft, headType, fst, snd, Nat.unpair_pair]
  rw [field, atom_exact, assemble_exact]

theorem raw_frame (Γ : List Ty) (g : Ty) :
    rawFrame.eval (encode Γ g) =
      Part.some (match Γ, g with
        | [], .arr (.atom a) (.atom b) =>
          if a = b then bitCode (encodeInput [] (identity (.atom a))) else 0
        | _, _ => 0) := by
  rw [rawFrame, comp_eval, GuardedRawIntroduction.read_same,
    TypeFieldSequenceShell.reader_goal, Part.bind_some, Scalar.correct]

  cases Γ with
  | nil =>
    cases g with
    | atom n => rw [nil_atom]
    | arr a b =>
      rw [empty_implication]
      cases a <;> cases b
      case atom.atom i j =>
        by_cases h : i = j
        · subst j
          simp only [ite_true, emit_atom]
        · simp only [h, ite_false]
      all_goals rfl
  | cons h Γ =>
    rw [open_goal]


#print axioms raw_frame
end D5.S0.Rewriting.IdentityRawFrame
