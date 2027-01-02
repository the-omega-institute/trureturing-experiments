import CyclePackedBits

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CycleAtoms

open Nat.Partrec (Code)
open P4Radix.ImportWord (word bit limit)
open P4CyclePackedBits (readIndex at_value)
open P4NegativeConeCode (pack)
open P4StreamRows (walk walk_value atomStream)
open private Scalar Scalar.code Scalar.value Scalar.correct arg inc fst snd comp pair
  dispatch dispatch_value add_value from D5.S0.Rewriting.TypedSKRunCode
open private multiply from BitmapRoundCode
open private markAddress atomId atomPair previous from StreamRows
open private bit_eq from WideDigits

private def guard : Scalar :=
  comp (readIndex 6) (pair markAddress (comp fst (comp snd fst)))

private def effect (emit : Scalar) : Scalar :=
  dispatch (comp fst atomId) (dispatch guard previous (comp emit (pair atomPair previous))) previous

private def row (emit : Scalar) : Scalar :=
  comp (walk (effect emit))
    (pair (pair (comp fst (comp fst fst)) (pair (comp snd (comp fst fst))
      (pair (comp fst snd) (comp fst (comp snd snd)))))
      (pair (comp snd fst) previous))

def write (emit : Scalar) : Scalar := walk (row emit)

theorem write_value (emit : Scalar) (f : Nat → Nat → Nat → Nat)
    (m bitmap : Nat) (asts ws : List Nat) (initial : Nat)
    (fit : ∀ w ∈ ws, ∀ j < asts.length, w*m+j < 64)
    (out : ∀ i j acc, Scalar.value emit (Nat.pair (Nat.pair i j) acc) = f i j acc) :
    Scalar.value (write emit)
      (Nat.pair (Nat.pair (Nat.pair m (word 6 bitmap)) (pack asts)) (Nat.pair (pack ws) initial)) =
      atomStream f m bitmap asts ws initial := by
  -- An irrelevant out-of-range callback cannot occur because the inner
  -- cursor advances precisely through the length of its input AST list.
  have loop {α : Type} (xs : List Nat) (j : Nat) (z : α)
      (left right : Nat → Nat → α → α)
      (agree : ∀ a ∈ xs, ∀ k, j ≤ k → k < j+xs.length → ∀ s, left a k s = right a k s) :
      P4StreamRows.visits left j xs z = P4StreamRows.visits right j xs z := by
    induction xs generalizing j z with
    | nil => rfl
    | cons a xs ih =>
      simp only [P4StreamRows.visits, agree a List.mem_cons_self j (by omega) (by simp)]
      apply ih
      intro x hx k hl hu old
      exact agree x (List.mem_cons_of_mem _ hx) k (by omega) (by simp at hu ⊢; omega) old
  simp only [write, atomStream]
  rw [walk_value _ _ _ _ (fun w i z =>
    Scalar.value (row emit)
      (Nat.pair (Nat.pair (Nat.pair m (word 6 bitmap)) (pack asts))
        (Nat.pair w (Nat.pair i z)))) (by intros; rfl)]
  apply loop
  intro w hw i _ _ z
  simp only [row, comp, pair, fst, snd, Nat.unpair_pair, previous]
  rw [walk_value _ _ _ _ (fun typ k old => Scalar.value (effect emit)
    (Nat.pair (Nat.pair m (Nat.pair (word 6 bitmap) (Nat.pair w i)))
      (Nat.pair typ (Nat.pair k old)))) (by intros; rfl)]
  apply loop
  intro typ _ k _ hk old
  simp only [effect, dispatch_value, guard, atomPair, atomId, previous, comp, pair, fst, snd,
    Nat.unpair_pair, markAddress, multiply, add_value, out, word,
    at_value 6 _ _ (fit w hw k (by simpa using hk)), bit_eq]
  by_cases tag : typ.unpair.1 = 0 <;> cases flag : bitmap.testBit (w*m+k) <;> simp [tag]

#print axioms write_value
end D5.S0.Rewriting.P4CycleAtoms
