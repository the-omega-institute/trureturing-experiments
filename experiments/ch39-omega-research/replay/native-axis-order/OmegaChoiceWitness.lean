module
prelude
public import OmegaMarkAveraging
public import OmegaInit.Data.List.Basic
import all OmegaInit.Data.Nat.Basic

noncomputable section
@[expose] public section
namespace Omega.MarkedCancellation

def heavierOf {α : Type} (weight : α → Nat) (a b : α) : α :=
  Bool.casesOn (motive := fun _ => α) (Nat.ble (weight a) (weight b)) a b

private theorem betterBounds {α : Type} (w : α → Nat) (a b : α) :
    And (Nat.le (w a) (w (heavierOf w a b))) (Nat.le (w b) (w (heavierOf w a b))) :=
  Bool.casesOn (motive := fun k => Eq (Nat.ble (w a) (w b)) k →
      And (Nat.le (w a) (w (Bool.casesOn (motive := fun _ => α) k a b))) (Nat.le (w b) (w (Bool.casesOn (motive := fun _ => α) k a b))))
    (Nat.ble (w a) (w b))
    (fun no =>
      let h := fun ok => Bool.ne_false_of_eq_true (Nat.ble_eq_true_of_le ok) no
      And.intro (Nat.le_refl _) (Nat.le_trans (Nat.le_step (Nat.le_refl _)) (Nat.lt_of_not_ge h)))
    (fun yes => And.intro (Nat.le_of_ble_eq_true yes) (Nat.le_refl _)) rfl

/-- Evaluate the two possible first marks at their best tail assignments. -/
def maximalChoice : (n : Nat) → (Choices n → Nat) → Choices n :=
  Nat.rec (motive := fun n => (Choices n → Nat) → Choices n) (fun _ => Point.star)
    (fun _ tail f =>
      let a := BitRow.mk .leave (tail (fun c => f (BitRow.mk .leave c)))
      let b := BitRow.mk .mark (tail (fun c => f (BitRow.mk .mark c)))
      heavierOf f a b)

theorem maximalChoiceBound : (n : Nat) → ∀ (f : Choices n → Nat) (c : Choices n),
    Nat.le (f c) (f (maximalChoice n f)) :=
  Nat.rec (motive := fun n => ∀ (f : Choices n → Nat) (c : Choices n),
      Nat.le (f c) (f (maximalChoice n f)))
    (fun f c => Point.rec (motive := fun v => Nat.le (f v) (f Point.star)) (Nat.le_refl _) c)
    (fun n ih f c =>
      let left := fun t => f (BitRow.mk .leave t)
      let right := fun t => f (BitRow.mk .mark t)
      let a := BitRow.mk .leave (maximalChoice n left)
      let b := BitRow.mk .mark (maximalChoice n right)
      let best := betterBounds f a b
      Choice.rec (motive := fun k => Nat.le (f (BitRow.mk k c.tail)) (f (heavierOf f a b)))
        (Nat.le_trans (ih left c.tail) best.left)
        (Nat.le_trans (ih right c.tail) best.right) c.choice)

/-- The retained weight for this explicit assignment is at least the number
    of entries in the supplied list, with multiplicities. -/
theorem maximalChoiceCovers {n : Nat} (xs : List (Cube n)) :
    Nat.le (List.length xs) (selectedWeight xs (maximalChoice n (selectedWeight xs))) :=
  lengthLeOfSelectedWeight xs _ (maximalChoiceBound n (selectedWeight xs))

/-- Under this same assignment, listed survivors selected on comparable
    canonical supports have equal supports. -/
theorem survivingChoiceWitness {n : Nat} (cell : Cube n → Prop) (inv : MarkInvariant n cell)
    (conv : IntervalConvex n cell) (xs : List (Cube n))
    (survive : ∀ x, List.Mem x xs → remaining n cell x) :
    let c := maximalChoice n (selectedWeight xs)
    And (Nat.le (List.length xs) (selectedWeight xs c))
      (∀ x y, Eq (erase n x) x → Eq (erase n y) y → Le n x y →
        List.Mem (select n c x) xs → List.Mem (select n c y) xs → Eq x y) :=
  And.intro (maximalChoiceCovers xs) (fun _ _ ex ey le mx my =>
    selectedSupports cell inv conv _ ex ey le (survive _ mx) (survive _ my))

end Omega.MarkedCancellation
