import RequestRootV2

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (formulas trace project search)
open TypedSKProofEvidence (extract extractTerm)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open Nat.Partrec (Code)
open private marked_iff from D5.S0.Rewriting.TypedSKProofSearch
open private replay lookup reindex trace_replayable from D5.S0.Rewriting.TypedSKProofEvidence

def positive : Code := .comp TermTable.endpoint prepared

private theorem recover_input (Γ : List Ty) (a : Ty) (t : Term)
    (found : extractTerm Γ a = some t) :
    ∃ table root,
      replay (formulas Γ a) (trace Γ a) = some table ∧
      lookup table (project (formulas Γ a) Γ,a) = some root ∧
      reindex (project (formulas Γ a) Γ) Γ root = some t := by
  unfold extractTerm at found
  cases h : replay (formulas Γ a) (trace Γ a) with
  | none => simp [h] at found
  | some table =>
    cases look : lookup table (project (formulas Γ a) Γ,a) with
    | none => simp [h,look] at found
    | some root =>
      cases moved : reindex (project (formulas Γ a) Γ) Γ root with
      | none => simp [h,look,moved] at found
      | some raw =>
        by_cases type : TypedSK.infer Γ raw = some a
        · have eq : raw = t := by simpa [h,look,moved,type] using found
          subst t
          exact ⟨table,root,rfl,look,moved⟩
        · simp [h,look,moved,type] at found

/-- A single program consumes only the original goal request, computing every
discovery and replaying the selected proof and the two first machine stops. -/
theorem exact_positive (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    positive.eval (encode Γ a) = Part.some (TypedSKProofWire.encode Γ a t e) := by
  have extracted := P4Positive.extracted_term Γ a t e found
  obtain ⟨table,root,run,hit,moved⟩ := recover_input Γ a t extracted
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  rw [positive, useComp, prepared_exact, Part.bind_some]
  exact TermTable.endpoint_exact Γ a _ table root t e run hit moved found

theorem search_positive (Γ : List Ty) (a : Ty) (ok : search Γ a = true) :
    ∃ t e wire, positive.eval (encode Γ a) = Part.some wire ∧
      TypedSKProofWire.decode Γ a wire = some (t,e) ∧
      TypedSKExecutableAcceptance.accept Γ t a e = .ok () := by
  obtain ⟨⟨t,e⟩,found⟩ := (TypedSKProofEvidence.extract_iff_search Γ a).mpr ok
  exact ⟨t,e,_,exact_positive Γ a t e found,
    (TypedSKProofWire.decode_exact _ _ _ _ _).mpr rfl,
    (TypedSKProofEvidence.extract_valid _ _ _ _ found).1⟩

theorem search_absent (Γ : List Ty) (a : Ty) (absent : search Γ a = false) :
    positive.eval (encode Γ a) = Part.some 0 := by
  obtain ⟨table, run, sound, keys⟩ := trace_replayable Γ a
  let s := (project (formulas Γ a) Γ,a)
  have none : lookup table s = none := by
    cases hit : lookup table s with
    | none => rfl
    | some t =>
      have existsKey : s ∈ table.map Prod.fst := by
        clear keys run sound
        induction table with
        | nil => simp [lookup] at hit
        | cons e rest ih =>
          rcases e with ⟨key,term⟩
          by_cases same : key = s
          · simp [same]
          · simp [lookup, same] at hit
            exact List.mem_cons_of_mem _ (ih hit)
      rw [keys] at existsKey
      have yes : search Γ a = true :=
        marked_iff.mpr existsKey
      rw [absent] at yes
      cases yes
  have useComp (a b : Code) (x : Nat) :
      (Code.comp a b).eval x = (b.eval x).bind (fun y => a.eval y) := rfl
  rw [positive, useComp, prepared_exact, Part.bind_some]
  apply TermTable.missing_root
  rw [run, Option.bind_some]
  exact none

#print axioms exact_positive
#print axioms search_positive
#print axioms search_absent
end Roadmap45.Discovery
