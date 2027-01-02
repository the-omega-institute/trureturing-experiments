import SearchTotal
import VerifiedFixedRequestV2

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (search)
open TypedSKProofEvidence (extract extract_valid)
open TypedSKProofAcceptance (Evidence readRun Target)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget accept)
open TypedSKCodec (encodeInput Bits)
open P4PreparedEliminationRoot (Γ A root raw raw_request extracted_term)
open Roadmap45.ReportRoute (actual_positive_request fixed_budgets)
open Roadmap45.IndexedWindow (resultWire witness)
open TypedSK.Normalization (advance step?)
open private unique from D5.S0.Rewriting.TypedSKTerminal

private theorem first_unique {states : Nat} (target : Target states) (bits : Bits)
    (p q : Nat) (o v : Bool × Bits)
    (one : readRun target p bits = .ok o)
    (two : readRun target q bits = .ok v)
    (beforeP : ∀ k < p, readRun target k bits = .error .fuel)
    (beforeQ : ∀ k < q, readRun target k bits = .error .fuel) : p = q := by
  rcases Nat.lt_trichotomy p q with lt | same | gt
  · rw [beforeQ p lt] at one
    cases one
  · exact same
  · rw [beforeP q gt] at two
    cases two

theorem original_match :
    positive.eval raw = Part.some resultWire := by
  have ok := (TypedSKProofEvidence.extractTerm_iff_search Γ A).mp ⟨root,extracted_term⟩
  obtain ⟨⟨t,e⟩,found⟩ := (TypedSKProofEvidence.extract_iff_search Γ A).mpr ok
  have same : t = root := Option.some.inj ((P4Positive.extracted_term Γ A t e found).symm.trans extracted_term)
  subst t
  have accepted := extract_valid Γ A root e found
  have given := actual_positive_request.2.2
  have first := (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ root A e).mp accepted.1
  have other := (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ root A witness).mp given
  have lows := fixed_budgets CheckerContinuation.continuation NormalFullContinuation.full_continuation
  have check : e.checkingFuel = witness.checkingFuel :=
    first_unique _ _ _ _ _ _ first.1 other.1 accepted.2.1 (fun k h => lows.1 k (Nat.le_of_lt_succ h))
  have eval : e.evaluationFuel = witness.evaluationFuel :=
    first_unique _ _ _ _ _ _ first.2 other.2 accepted.2.2 (fun k h => lows.2 k (Nat.le_of_lt_succ h))
  have a := TypedSKExecutableAcceptance.accept_sound _ _ _ _ accepted.1
  have b := TypedSKExecutableAcceptance.accept_sound _ _ _ _ given
  obtain ⟨n,_,_,an,_⟩ := a.2.2.2
  obtain ⟨m,_,_,bm,_⟩ := b.2.2.2
  have norm := unique an a.2.2.1 bm b.2.2.1
  have equal : e = witness := by
    cases e
    unfold witness at check eval norm ⊢
    exact Evidence.mk.injEq _ _ _ _ _ _ |>.mpr ⟨check,eval,norm⟩
  rw [← raw_request, exact_positive Γ A root e found, equal,
    (TypedSKProofWire.decode_exact _ _ _ _ _).mp actual_positive_request.2.1]

#print axioms original_match
end Roadmap45.Discovery
