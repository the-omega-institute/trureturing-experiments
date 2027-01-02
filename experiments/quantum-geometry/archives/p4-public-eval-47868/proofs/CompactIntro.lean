import EvalLaws
import CompactRowRead
import PairPredecessor
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactIntro

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas)
open P4CompactRowRead (wire read reads_row)
open P4FactoredRules (introTarget introColumns source_intro row)
open private D5.S0.Rewriting.P4AddressCode.introAddress from BitmapRoundCode
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch

private def width : Code := .comp .left (.comp .left .right)
private def column (i : Nat) : Code :=
  .comp P4PairPredecessor.code (.comp read (.pair .right (Code.const i)))
private def columns : Code := .pair (column 0) (column 1)

def readThenIntro : Code := .comp introTarget (.pair (.pair width .left) columns)

private theorem columns_actual (u : List Ty) (a : Ty) :
    (row u a)[0]? = some (introColumns u a).1 ∧
    (row u a)[1]? = some (introColumns u a).2 := by
  cases a <;> exact ⟨rfl, rfl⟩

theorem joined (u : List Ty) (a : Ty) (w : Nat) (distinct : u.Nodup)
    (bound : w < 2 ^ u.length) (domains : ∀ l r, a = .arr l r → l ∈ u) :
    readThenIntro.eval (Nat.pair w (wire u a)) =
      Part.some (D5.S0.Rewriting.P4AddressCode.introAddress u w a) := by
  have exactColumns := columns_actual u a
  have get (i v : Nat) (located : (row u a)[i]? = some v) :
      (column i).eval (Nat.pair w (wire u a)) = Part.some v := by
    rw [column, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, Code.eval_const]
    simp only [Part.bind_some, Part.map_some]
    rw [reads_row, located]
    simp [P4PairPredecessor.code_eval]
  have wRead : width.eval (Nat.pair w (wire u a)) = Part.some u.length := by
    simp only [width, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.secondProjection, Roadmap45.EvalLaws.firstProjection, Part.bind_some, wire, Nat.unpair_pair]
  simp only [readThenIntro, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, wRead, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, columns,
    get 0 _ exactColumns.1, get 1 _ exactColumns.2, Part.bind_some, Part.map_some]
  exact source_intro u w a distinct bound domains

#print axioms joined
end D5.S0.Rewriting.P4CompactIntro
