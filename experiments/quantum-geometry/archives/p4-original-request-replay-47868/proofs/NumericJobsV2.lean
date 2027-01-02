import NumericWorldV4
import ReplayEndpointV4
import ShallowOrdinal

set_option autoImplicit false
namespace Roadmap45.NumericJobs

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry project)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4WorldIndices (world mask)
open P4FactoredRules (expanded insert_world)
open Nat.Partrec (Code)
open Roadmap45.TermTable (job argument key)

open private restored from NumericWorldV4
open P4ShallowOrdinal (rank_value)
open private scalar from ShallowOrdinal
open private grow ranked from FactoredRules
open private formulaIndex from WorldIndices
open private pickScalar got from FormulaTableReads
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value pred sub sub_value from D5.S0.Rewriting.TypedSKRunCode

private def f (x : Scalar) := comp fst x
private def s (x : Scalar) := comp snd x
private def formulaSet := f fst
private def count := f (s fst)
private def w := f (s (s fst))
private def goal := s (s (s fst))
private def article := snd
private def worldAt (n : Scalar) := comp restored (pair formulaSet (pair count n))
private def ambient := worldAt w
private def keyOf (ctx ty : Scalar) := pair ctx ty
private def originalKey := keyOf ambient goal
private def fields := s goal
private def domain := f fields
private def codomain := s fields
private def arrow (a b : Scalar) := pair (lit 1) (pair a b)
private def ord := comp scalar (pair formulaSet (pair domain count))
private def extended := worldAt (comp grow (pair (pair count w) ord))
private def argHyp := pair (lit 0) (pair goal (pair ambient ambient))
private def argIntro :=
  dispatch (f goal) (pair (lit 1) (lit 0))
    (pair (lit 2) (pair (keyOf extended codomain) (pair extended (pair ambient fields))))
private def elimDomain := s (comp pickScalar (pair formulaSet (sub article (lit 3))))
private def argElim := pair (lit 3) (pair (keyOf ambient (arrow elimDomain goal)) (keyOf ambient elimDomain))

private def emitJob : Scalar :=
  pair originalKey (dispatch (sub article (lit 1)) argHyp
    (dispatch (sub article (lit 2)) argIntro argElim))

def prepare : Code := Scalar.code emitJob

def input (u : List Ty) (n : Nat) (b : Ty) (r : Nat) : Nat :=
  Nat.pair (Nat.pair (pack u) (Nat.pair u.length (Nat.pair n (ast b)))) r

private theorem set_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value formulaSet (input u n b r) = pack u := by
  simp [formulaSet, f, comp, fst, input]

private theorem count_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value count (input u n b r) = u.length := by
  simp [count, f, s, comp, fst, snd, input]

private theorem w_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value w (input u n b r) = n := by
  simp [w, f, s, comp, fst, snd, input]

private theorem goal_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value goal (input u n b r) = ast b := by
  simp [goal, s, comp, fst, snd, input]

private theorem article_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value article (input u n b r) = r := by
  simp [article, snd, input]

private theorem at_world (u : List Ty) (n : Nat) (b : Ty) (r : Nat) (addr : Scalar) :
    Scalar.value (worldAt addr) (input u n b r) =
      pack (world u (Scalar.value addr (input u n b r))) := by
  have h := NumericWorld.exact_world u (Scalar.value addr (input u n b r))
  rw [NumericWorld.read, Scalar.correct, Part.some_inj] at h
  simpa only [worldAt, comp, pair, set_value, count_value] using h

private theorem world_value (u : List Ty) (n : Nat) (b : Ty) (r : Nat) :
    Scalar.value ambient (input u n b r) = pack (world u n) := by
  rw [ambient, at_world, w_value]

private theorem decoded_arrow (u : List Ty) (n : Nat) (a b : Ty) (r : Nat) :
    Scalar.value fields (input u n (.arr a b) r) = Nat.pair (ast a) (ast b) := by
  simp only [fields, s, comp, snd, goal_value, ast, Nat.unpair_pair]

theorem hypothesis (u : List Ty) (n : Nat) (b : Ty) :
    prepare.eval (input u n b 1) = Part.some (job u ((world u n,b),.hyp)) := by
  rw [prepare, Scalar.correct]
  simp only [emitJob, pair, originalKey, keyOf, world_value, goal_value,
    dispatch_value, sub_value, article_value, lit, Nat.sub_self, ite_true, argHyp, job, key, argument]
  rfl

private theorem ext_value (u : List Ty) (n : Nat) (a b : Ty)
    (nd : u.Nodup) (range : n < 2 ^ u.length) (present : a ∈ u) :
    Scalar.value extended (input u n (.arr a b) 2) = pack (project u (a :: world u n)) := by
  have num := rank_value u a u.length (Nat.le_refl _)
  have ranked : Scalar.value ord (input u n (.arr a b) 2) = u.idxOf a + 1 := by
    have d : Scalar.value domain (input u n (.arr a b) 2) = ast a := by
      simp only [domain, f, comp, fst, decoded_arrow, Nat.unpair_pair]
    simpa only [ord, comp, pair, set_value, count_value, d, ranked,
      formulaIndex, dif_pos present, Option.elim] using num
  have g := P4FactoredRules.expand_world u.length n (u.idxOf a + 1)
  rw [P4FactoredRules.expandWorld, Scalar.correct, Part.some_inj] at g
  have exactMark : expanded u.length n (u.idxOf a + 1) = mask u (a :: world u n) := by
    rw [insert_world u n a nd range present, expanded]
    have countEq : u.length - (u.idxOf a + 1) = u.length - 1 - u.idxOf a := by omega
    rw [countEq]
  rw [extended, at_world]
  have got : Scalar.value (comp grow (pair (pair count w) ord)) (input u n (.arr a b) 2) =
      mask u (a :: world u n) := by
    rw [← exactMark]
    simpa only [comp, pair, count_value, w_value, ranked] using g
  rw [got, P4WorldIndices.decode_mask]

theorem introduction (u : List Ty) (n : Nat) (a b : Ty)
    (nd : u.Nodup) (range : n < 2 ^ u.length) (present : a ∈ u) :
    prepare.eval (input u n (.arr a b) 2) =
      Part.some (job u ((world u n,.arr a b),.intro)) := by
  have positive : Scalar.value (f goal) (input u n (.arr a b) 2) = 1 := by
    simp only [f, comp, fst, goal_value, ast, Nat.unpair_pair]
  have cod : Scalar.value codomain (input u n (.arr a b) 2) = ast b := by
    simp only [codomain, s, comp, snd, decoded_arrow, Nat.unpair_pair]
  rw [prepare, Scalar.correct]
  simp only [emitJob, pair, originalKey, keyOf, world_value, goal_value, dispatch_value, sub_value,
    article_value, lit, Nat.reduceSub, Nat.succ_ne_zero, Nat.sub_self, ite_false, ite_true,
    argIntro, positive, ext_value u n a b nd range present, cod, decoded_arrow, job, key, argument]
  rfl

theorem elimination (u : List Ty) (n : Nat) (a b : Ty) (present : a ∈ u) :
    prepare.eval (input u n b (u.idxOf a + 3)) =
      Part.some (job u ((world u n,b),.elim a)) := by
  have within := List.idxOf_lt_length_of_mem present
  have aIdx : u[u.idxOf a]? = some a := by
    rw [List.getElem?_eq_getElem within, List.getElem_idxOf]
  have gotType := P4FormulaTableReads.pick_at u (u.idxOf a)
  rw [P4FormulaTableReads.pick, Scalar.correct, Part.some_inj, aIdx, got] at gotType
  have decoded : Scalar.value elimDomain (input u n b (u.idxOf a + 3)) = ast a := by
    simp only [elimDomain, s, comp, snd, pair, set_value, sub_value, article_value, lit,
      Nat.add_sub_cancel, gotType, Nat.unpair_pair]
  have noHyp : u.idxOf a + 3 - 1 ≠ 0 := by omega
  have noIntro : u.idxOf a + 3 - 2 ≠ 0 := by omega
  rw [prepare, Scalar.correct]
  simp only [emitJob, originalKey, keyOf, world_value, goal_value, dispatch_value,
    sub_value, article_value, lit, noHyp, noIntro, ite_false, argElim, arrow, pair, decoded,
    job, key, argument, ast]

#print axioms hypothesis
#print axioms introduction
#print axioms elimination
end Roadmap45.NumericJobs
