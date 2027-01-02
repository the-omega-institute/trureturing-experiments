import WholeRoundV2

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open Roadmap45.TermTable (job queue)
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair inc
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def node (u : List Ty) (e : Entry) (tail : Nat) := Nat.pair (Nat.pair 1 (job u e)) tail

private def cells (u : List Ty) : List Entry → Nat
  | [] => 0
  | e :: tail => node u e (cells u tail)

private def move : Scalar :=
  dispatch fst arg (pair (comp snd fst) (pair (comp fst fst) snd))

private def moveAll : Scalar :=
  comp snd (comp (repeatStep move) (pair arg fst))

private theorem move_one (u : List Ty) (e : Entry) (rest out : Nat) :
    Scalar.value move (Nat.pair (node u e rest) out) = Nat.pair rest (node u e out) := by
  have live : node u e rest ≠ 0 :=
    Nat.ne_of_gt ((Nat.left_le_pair 1 _).trans (Nat.left_le_pair _ _))
  simp only [move, dispatch_value, fst, Nat.unpair_pair, live, ite_false, pair, comp, snd]
  simp only [node, Nat.unpair_pair]

private theorem move_empty (out : Nat) :
    Scalar.value move (Nat.pair 0 out) = Nat.pair 0 out := by
  simp [move, dispatch_value, fst, arg]

private theorem count (u : List Ty) (es : List Entry) : es.length ≤ cells u es := by
  induction es with
  | nil => exact Nat.le_refl 0
  | cons e es ih =>
    have a := Nat.left_le_pair 1 (job u e)
    have h := Nat.add_le_pair (Nat.pair 1 (job u e)) (cells u es)
    rw [cells, node, List.length_cons]
    omega

private theorem moved (u : List Ty) (es : List Entry) (out fuel : Nat) (enough : es.length ≤ fuel) :
    ((Scalar.value move)^[fuel]) (Nat.pair (cells u es) out) =
      Nat.pair 0 (es.foldl (fun acc e => node u e acc) out) := by
  induction es generalizing fuel out with
  | nil => exact Function.iterate_fixed (move_empty out) fuel
  | cons e es ih =>
    cases fuel with
    | zero => simp at enough
    | succ fuel =>
      rw [Function.iterate_succ_apply, cells, move_one, List.foldl_cons]
      exact ih _ _ (by simpa using enough)

private theorem moved_all (u : List Ty) (es : List Entry) (out : Nat) :
    Scalar.value moveAll (Nat.pair (cells u es) out) =
      es.foldl (fun acc e => node u e acc) out := by
  simp only [moveAll, comp, repeatStep, pair, arg, id_eq, fst, snd, Nat.unpair_pair]
  rw [moved _ _ _ _ (count u es), Nat.unpair_pair]

private theorem reverse_pack (u : List Ty) (es : List Entry) :
    cells u es.reverse = queue u es := by
  have eq (xs : List Entry) (acc : List Entry) :
      cells u (xs.reverse ++ acc) =
        xs.foldl (fun tail e => node u e tail) (cells u acc) := by
    induction xs generalizing acc with
    | nil => rfl
    | cons e es ih =>
      rw [List.reverse_cons, List.append_assoc, List.singleton_append, ih, List.foldl_cons]
      rfl
  rw [← List.append_nil es.reverse, eq]
  rfl

private def backward := comp moveAll (pair fst (lit 0))
private def join := comp moveAll (pair backward snd)

def concatenate : Code := Scalar.code join

theorem concatenate_exact (u : List Ty) (old fresh : List Entry) :
    concatenate.eval (Nat.pair (queue u old) (queue u fresh)) =
      Part.some (queue u (fresh ++ old)) := by
  have reversed : Scalar.value backward (Nat.pair (queue u old) (queue u fresh)) =
      cells u old := by
    simp only [backward, comp, pair, fst, lit, Nat.unpair_pair]
    rw [← reverse_pack, moved_all, show (old.reverse.foldl (fun acc e => node u e acc) 0) =
      queue u old.reverse from rfl, ← reverse_pack, List.reverse_reverse]
  rw [concatenate, Scalar.correct]
  simp only [join, comp, pair, reversed, snd, Nat.unpair_pair, moved_all]
  simp only [queue, List.foldl_append]
  rfl

#print axioms concatenate_exact
end Roadmap45.Discovery
