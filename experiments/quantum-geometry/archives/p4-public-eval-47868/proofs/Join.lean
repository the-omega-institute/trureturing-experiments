import Seam
import Context
import FirstRule
import Positive
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (Bits putTokens contextTokens termTokens encodeInput)
open TypedSKValueCodec (bitCode)
open TypedSKProofEvidence (extract extractTerm)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open P4ProofTermFrames (variableFrame var_frame)
open P4FirstReplay (wire emits)
open private cat cat_exact from ProofTermFrames
open private packets_append from TypeFieldAST
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private mem_project input_mem from D5.S0.Rewriting.TypedSKProofSearch
open P4WorldIndices (world decode_mask mask)

/-- Attach the real ordered context to the object proof payload. -/
def attach : Code := .comp (Scalar.code cat) (.pair (.comp contextFrame .left) .right)

theorem full_frame (Γ : List Ty) (goal : Ty) (t : Term) :
    attach.eval (Nat.pair (encode Γ goal) (bitCode (putTokens (termTokens t)))) =
      Part.some (bitCode (encodeInput Γ t)) := by
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  simp only [attach, useComp, usePair, Code.eval.eq_3, Code.eval.eq_4, PFun.coe_val, Nat.unpair_pair,
    context_frame, Part.bind_some, Part.map_some, Scalar.correct, cat_exact,
    ← packets_append, encodeInput]

/-- Expose the parent wire's exact three fields from just a request and
the term payload. The contextual input frame and width come from the same scan. -/
def prepareWire : Code :=
  .comp (.pair .left (.comp (.pair (Scalar.code cat) (.comp .left .left)) .right))
    (.pair .left (.pair (.comp contextFrame .left) .right))

theorem prepared_wire (Γ : List Ty) (goal : Ty) (t : Term) :
    prepareWire.eval (Nat.pair (encode Γ goal) (bitCode (putTokens (termTokens t)))) =
      Part.some (Nat.pair (encode Γ goal)
        (Nat.pair (bitCode (encodeInput Γ t)) (putTokens (contextTokens Γ)).length)) := by
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  simp only [prepareWire, useComp, usePair, Code.eval.eq_3, Code.eval.eq_4, PFun.coe_val, Nat.unpair_pair,
    context_frame, Part.bind_some, Part.map_some, Scalar.correct, cat_exact, ← packets_append, encodeInput]
  simp only [bitCode, Nat.unpair_pair]

def endpoint : Code := .comp wire prepareWire
def accelerated : Code := .comp upgraded (.pair .left attach)

theorem endpoint_exact (Γ : List Ty) (goal : Ty) (t : Term) (e : Evidence)
    (found : extract Γ goal = some (t,e)) :
    let raw := Nat.pair (encode Γ goal) (bitCode (putTokens (termTokens t)))
    endpoint.eval raw = Part.some (TypedSKProofWire.encode Γ goal t e) ∧
    accelerated.eval raw = Part.some (TypedSKProofWire.encode Γ goal t e) := by
  intro raw
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  constructor
  · rw [endpoint, useComp, prepared_wire, Part.bind_some]
    exact emits Γ goal t e found
  · simp only [raw, accelerated, useComp, usePair, Code.eval.eq_3, PFun.coe_val, full_frame, Part.bind_some, Part.map_some,
      Nat.unpair_pair]
    exact upgraded_exact Γ goal t e found

private def choice : Code := .comp (Scalar.code P4PairPredecessor.fast) (.comp .right P4FirstRule.reader)

def singletonInput : Code := .pair Code.id (.comp variableFrame choice)
def singletonEndpoint : Code := .comp endpoint singletonInput

theorem hyp_reader (a : Ty) :
    ∃ r, P4FirstRule.reader.eval (encode [a] a) = Part.some (Nat.pair r 1) := by
  have yes : TypedSKProofSearch.search [a] a = true := by
    exact (TypedSKProofSearch.search_iff_derives _ _).mpr (.hyp (by simp))
  obtain ⟨before, room, r, rule, report⟩ := P4FirstRule.positive _ _ yes
  have here : a ∈ world (TypedSKProofSearch.formulas [a] a)
      (P4WorldIndices.mask (TypedSKProofSearch.formulas [a] a) [a]) := by
    rw [decode_mask]
    exact (mem_project).mpr ⟨input_mem List.mem_cons_self, by simp⟩
  simp only [P4WorldIndices.numberedRule, here, ite_true, Option.some.injEq] at rule
  subst r
  exact ⟨_, report⟩

theorem singleton_input (a : Ty) :
    singletonInput.eval (encode [a] a) =
      Part.some (Nat.pair (encode [a] a) (bitCode (putTokens (termTokens (.var 0))))) := by
  obtain ⟨r, known⟩ := hyp_reader a
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  have usePair (a b : Code) (x : Nat) :
      (Code.pair a b).eval x = (a.eval x).bind (fun y => (b.eval x).map (Nat.pair y)) := by
    simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]
  simp only [singletonInput, choice, useComp, usePair, Code.eval.eq_4, PFun.coe_val, Code.eval_id, known,
    Part.bind_some, Part.map_some, Nat.unpair_pair, Scalar.correct, P4PairPredecessor.fast_value,
    Nat.sub_self, var_frame]

theorem singleton_exact (a : Ty) (e : Evidence) (found : extract [a] a = some (.var 0,e)) :
    singletonEndpoint.eval (encode [a] a) = Part.some (TypedSKProofWire.encode [a] a (.var 0) e) := by
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  rw [singletonEndpoint, useComp, singleton_input, Part.bind_some]
  exact (endpoint_exact _ _ _ _ found).1

theorem real_hypothesis :
    ∃ e, extract [.atom 0] (.atom 0) = some (.var 0,e) ∧
      singletonEndpoint.eval (encode [.atom 0] (.atom 0)) =
        Part.some (TypedSKProofWire.encode [.atom 0] (.atom 0) (.var 0) e) ∧
      TypedSKExecutableAcceptance.accept [.atom 0] (.var 0) (.atom 0) e = .ok () := by
  let a := Ty.atom 0
  have yes : TypedSKProofSearch.search [a] a = true :=
    (TypedSKProofSearch.search_iff_derives _ _).mpr (.hyp (by simp))
  obtain ⟨⟨t,e⟩, found⟩ := (TypedSKProofEvidence.extract_iff_search _ _).mpr yes
  have computed : extractTerm [a] a = some (.var 0) := rfl
  have same := Option.some.inj ((P4Positive.extracted_term _ _ _ _ found).symm.trans computed)
  subst t
  exact ⟨e,found,singleton_exact _ _ found,(TypedSKProofEvidence.extract_valid _ _ _ _ found).1⟩

#print axioms real_hypothesis
#print axioms endpoint_exact
#print axioms singleton_exact
end D5.S0.Rewriting.P4PositiveEndpoint
