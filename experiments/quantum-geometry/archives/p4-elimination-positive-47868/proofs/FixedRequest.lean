import TermMaterialV2
import AllArithmetic
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow widen idHit flagHit)
open P4PreparedEliminationRoot (raw Γ A)
open GuardBounds (cap)
open PositiveFrontCapacity (orderedStack contextFrame contextBuildInput readerAtCap)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair guarded positive repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private candidate from BoundedOrderedFields
open private residual expected from ClaimRepair
open private pop pile from Context
open private evaln_comp_at evaln_pair_at left_at from GuardBounds
open private id_at from LoadedCap

open private buildFast catFast cat_fast_exact stepFast from FastContextJoin
open private evaln_pair_at evaln_comp_at right_at from GuardBounds
open TypedSKCodec (contextTokens termTokens putTokens)
open TypedSKValueCodec (bitCode)
open P4PreparedEliminationRoot (root)
open GuardBounds (subject reportArg)

private theorem join_at : FastContextJoin.join.evaln cap (Nat.pair raw termFrame) = some subject := by
  have valid := carrier catFast material (by decide +kernel) (by unfold B; decide +kernel)
    (by decide +kernel) (by decide +kernel) (by decide +kernel)
  rw [cat_at_material] at valid
  have p := evaln_comp_at _ _ _ _ _ (left_at raw termFrame (by decide +kernel)) context_at
  exact evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ p
    (right_at raw termFrame (by decide +kernel))) valid

theorem term_at : FastFromReport.fromReport.evaln cap reportArg = some subject := by
  have left : Code.left.evaln cap reportArg = some raw := by
    have eq : reportArg = Nat.pair raw reportArg.unpair.2 := by decide +kernel
    rw [eq]
    exact left_at _ _ (by decide +kernel : Nat.pair raw reportArg.unpair.2 < cap)
  have both := evaln_pair_at _ _ _ _ _ left take_report_at
  have next := evaln_pair_at _ _ _ _ _ (left_at raw requestArgs (by decide +kernel))
    (evaln_comp_at _ _ _ _ _ (right_at raw requestArgs (by decide +kernel)) payload_at)
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ both next) join_at


open D5.S0.Computability.WordNetwork
open RandomAccessTape (Window)
open IndexedWindow (positive resultWire CheckerPath NormalPath)

theorem fixed_positive_at_cap {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (checker : CheckerPath q w) (normal : NormalPath last final) :
    positive.evaln cap raw = some resultWire :=
  with_term checker normal term_at

#print axioms term_at
#print axioms fixed_positive_at_cap
end Roadmap45.ReportRoute
