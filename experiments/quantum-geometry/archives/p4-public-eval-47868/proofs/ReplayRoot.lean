import EvalLaws
import ReplayTableV2

set_option autoImplicit false

namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (Entry State)
open P4Reindex (result)
open Nat.Partrec (Code)
open private replay lookup from D5.S0.Rewriting.TypedSKProofEvidence
open private encoded from ReplayTableV2

def rootCode : Code :=
  .comp find (.pair (.comp .right (.comp replayCode .left)) .right)

/-- Lookup is taken after running the original prepared-entry replay. A failed
recovery leaves an empty table for lookup; a missing root stays zero. -/
theorem root_exact (u : List Ty) (es : List Entry) (s : State) :
    rootCode.eval (Nat.pair (queue u es) (key s)) =
      Part.some (result ((replay u es).bind (fun table => lookup table s))) := by
  rw [rootCode, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair,
    Part.bind_some, replay_exact, Part.bind_some, Roadmap45.EvalLaws.secondProjection, Part.bind_some, Roadmap45.EvalLaws.secondProjection,
    Nat.unpair_pair, Part.map_some, Part.bind_some]
  cases replay u es with
  | none =>
    change find.eval (Nat.pair (pack []) (key s)) = _
    rw [find_exact]
    rfl
  | some table =>
    rw [encoded, Nat.unpair_pair, find_exact]
    rfl

-- Similar roots are joined only by exact original key equality. A successful
-- variable zero has an inhabited tag, distinct from the missing key.
private def a : Ty := .atom 0
private def b : Ty := .atom 1
private def hs : Entry := (([a,b,a], a), .hyp)

theorem original_first_variable :
    rootCode.eval (Nat.pair (queue [a,b] [hs]) (key ([a,b,a],a))) =
      Part.some (result (some (.var 0))) := by
  rw [root_exact]
  rfl

theorem absent_context :
    rootCode.eval (Nat.pair (queue [a,b] [hs]) (key ([b,a,a],a))) =
      Part.some 0 := by
  rw [root_exact]
  rfl

#print axioms root_exact
#print axioms original_first_variable
#print axioms absent_context
end Roadmap45.TermTable
