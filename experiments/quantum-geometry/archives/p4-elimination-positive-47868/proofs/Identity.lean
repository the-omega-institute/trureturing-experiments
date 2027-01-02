import Entries
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Positive
open Nat.Partrec (Code)
open TypedSK (Ty Term identity)
open TypedSKProofSearch (formulas trace search Entry State Rule project)
open TypedSKProofEvidence (extract extractTerm extract_valid)
open TypedSKProofAcceptance (Evidence)
open TypedSKExecutableAcceptance (accept)
open P4WorldIndices (markedStates addressedTrace)
open D5.S0.Computability.WordNetwork (run Tape)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
  (Request initial table observation pack unpack request_exact)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open private sift discard states rule? from D5.S0.Rewriting.TypedSKProofSearch
open private replay lookup recover from D5.S0.Rewriting.TypedSKProofEvidence

def a : Ty := .atom 0
def claim : Ty := .arr a a
def term : Term := identity a
def originalEvidence : Evidence := ⟨222529,155971,term⟩
def identityRequest : Request := ⟨[],term,claim,originalEvidence⟩

theorem identity_term : extractTerm [] claim = some term := by rfl
theorem identity_mark : (markedStates (formulas [] claim) (addressedTrace [] claim)).testBit
    (root [] claim) = true := by decide +kernel

theorem identity_replay (got : extract [] claim = some (term, originalEvidence)) :
    accept [] term claim originalEvidence = .ok () ∧
    TypedSKProofWire.decode [] claim (TypedSKProofWire.encode [] claim term originalEvidence) =
      some (term,originalEvidence) ∧
    unpack (pack identityRequest) = some identityRequest ∧
    (∀ fuel < firstBudget identityRequest, run table fuel (initial identityRequest) = none) ∧
    ∃ tape, run table (firstBudget identityRequest) (initial identityRequest) =
      some (.inr (true,tape)) ∧ observation tape = some (.ok ()) := by
  have ok := (extract_valid [] claim term originalEvidence got).1
  obtain ⟨early,tape,stopped,_,seen⟩ := first_budget_spec identityRequest
  change observation tape = some (accept [] term claim originalEvidence) at seen
  rw [ok] at seen
  exact ⟨ok, (TypedSKProofWire.decode_exact _ _ _ _ _).mpr rfl, (request_exact _ _).mpr rfl,
    early, tape, stopped, seen⟩

def old : List Entry := sift (formulas [] claim) [] (states (formulas [] claim))
def second : List Entry := sift (formulas [] claim) old (discard old (states (formulas [] claim)))

theorem identity_first_entry :
    markedStates (formulas [] claim) old = 216 ∧
    (markedStates (formulas [] claim) old).testBit (root [] claim) = false ∧
    (markedStates (formulas [] claim) (second ++ old)).testBit (root [] claim) = true ∧
    (second.any fun entry => decide (entry.1 = ([],claim)) &&
      match entry.2 with | .intro => true | _ => false) = true := by decide +kernel

theorem identity_bitmap :
    P4Positive.pairInput.eval (TypedSKGoalCodec.encode [] claim) = Part.some (Nat.pair 221 0) := by
  rw [exact_original]
  have actual : markedStates (formulas [] claim) (addressedTrace [] claim) = 221 ∧ root [] claim = 0 :=
    by decide +kernel
  rw [actual.1, actual.2]

theorem exact_parent_input :
    TypedSKGoalCodec.decode 493937679271 = some ([a],a) ∧
    markedStates (formulas [a] a) (addressedTrace [a] a) = 2 ∧ root [a] a = 1 := by
  exact ⟨(TypedSKGoalCodec.decode_exact _ _ _).mpr (by decide +kernel), by decide +kernel⟩

theorem identity_old_proof :
    ∃ prior, replay (formulas [] claim) old = some prior ∧
      recover (formulas [] claim) prior (([],claim), .intro) = some term := by
  refine ⟨_, rfl, ?_⟩
  rfl

theorem identity_extract_exists :
    ∃ e, extract [] claim = some (term,e) ∧ accept [] term claim e = .ok () := by
  obtain ⟨t,e,got,ht,_,ok⟩ := (marked_extraction [] claim).mp identity_mark
  have same := Option.some.inj (ht.symm.trans identity_term)
  subst t
  exact ⟨e,got,ok⟩

#eval (TypedSKGoalCodec.encode [] claim, root [] claim, (formulas [] claim).length,
  markedStates (formulas [] claim) (addressedTrace [] claim))
#eval (old.length, second.length, (trace [] claim).length)
#eval (TypedSKGoalCodec.encode [a] a, root [a] a, markedStates (formulas [a] a) (addressedTrace [a] a))
#eval pack identityRequest
#eval (pack identityRequest).size
#print axioms identity_replay
#print axioms identity_old_proof
#print axioms identity_extract_exists
end D5.S0.Rewriting.P4Positive
