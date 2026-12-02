module
prelude
public import OmegaConsistentMarks
import all OmegaInit.Data.Nat.Lemmas

noncomputable section
@[expose] public section
namespace Omega.MarkedCancellation

/-- Number of complete binary mark assignments in dimension n. -/
def assignmentCount (n : Nat) : Nat := Nat.pow Nat.zero.succ.succ n

/-- Double the weight for each present prime. -/
def supportWeight : (n : Nat) → Cube n → Nat :=
  Nat.rec (motive := fun n => Cube n → Nat) (fun _ => Nat.zero.succ)
    (fun _ tail x =>
      let w := tail x.tail
      Mark.rec (motive := fun _ => Nat) w (Nat.add w w) (Nat.add w w) x.label)

private theorem balancedWeight : (n : Nat) → ∀ x : Cube n,
    Eq (Nat.mul (supportWeight n x) (freeMultiplicity n x)) (assignmentCount n) :=
  Nat.rec (motive := fun n => ∀ x : Cube n,
      Eq (Nat.mul (supportWeight n x) (freeMultiplicity n x)) (assignmentCount n))
    (fun _ => rfl)
    (fun n ih x =>
      let w := supportWeight n x.tail
      let f := freeMultiplicity n x.tail
      let doubled := (congrArg (fun k => Nat.add k k) (ih x.tail)).trans (Nat.two_pow_succ n).symm
      let present := (Nat.add_mul w w f).trans doubled
      Mark.rec (motive := fun i =>
        Eq (Nat.mul (Mark.rec (motive := fun _ => Nat) w (Nat.add w w) (Nat.add w w) i)
          (Mark.rec (motive := fun _ => Nat) (Nat.add f f) f f i)) (assignmentCount n.succ))
        ((Nat.mul_add w f f).trans doubled) present present x.label)

private theorem sumLinear : (n : Nat) → ∀ (w : Nat) (f g : Choices n → Nat),
    Eq (sumChoices n (fun c => Nat.add (Nat.mul w (f c)) (g c)))
       (Nat.add (Nat.mul w (sumChoices n f)) (sumChoices n g)) :=
  Nat.rec (motive := fun n => ∀ (w : Nat) (f g : Choices n → Nat),
      Eq (sumChoices n (fun c => Nat.add (Nat.mul w (f c)) (g c)))
         (Nat.add (Nat.mul w (sumChoices n f)) (sumChoices n g)))
    (fun _ _ _ => rfl)
    (fun n ih w f g =>
      let f₀ := fun t => f (BitRow.mk .leave t)
      let f₁ := fun t => f (BitRow.mk .mark t)
      let g₀ := fun t => g (BitRow.mk .leave t)
      let g₁ := fun t => g (BitRow.mk .mark t)
      let a := ih w f₀ g₀
      let b := ih w f₁ g₁
      let both := (congrArg (fun v => Nat.add v _) a).trans (congrArg (Nat.add _) b)
      both.trans ((Nat.add_add_add_comm _ _ _ _).trans
        (congrArg (fun v => Nat.add v _) (Nat.mul_add w (sumChoices n f₀) (sumChoices n f₁)).symm)))

private theorem sumBound : (n : Nat) → ∀ (f : Choices n → Nat) (bound : Nat),
    (∀ c, Nat.le (f c) bound) → Nat.le (sumChoices n f) (Nat.mul (assignmentCount n) bound) :=
  Nat.rec (motive := fun n => ∀ (f : Choices n → Nat) (bound : Nat),
      (∀ c, Nat.le (f c) bound) → Nat.le (sumChoices n f) (Nat.mul (assignmentCount n) bound))
    (fun f bound h => Eq.subst (motive := Nat.le (f Point.star)) (Nat.one_mul bound).symm (h Point.star))
    (fun n ih f bound h =>
      let h₀ := ih (fun t => f (BitRow.mk .leave t)) bound (fun t => h (BitRow.mk .leave t))
      let h₁ := ih (fun t => f (BitRow.mk .mark t)) bound (fun t => h (BitRow.mk .mark t))
      let scale := (congrArg (fun k => Nat.mul k bound) (Nat.two_pow_succ n)).trans
        (Nat.add_mul (assignmentCount n) (assignmentCount n) bound)
      Eq.subst (motive := Nat.le _) scale.symm (Nat.add_le_add h₀ h₁))

/-- Sum the weights of the listed copies consistent with a single assignment. -/
def selectedWeight {n : Nat} (xs : List (Cube n)) (c : Choices n) : Nat :=
  List.rec Nat.zero (fun x _ tail => Nat.add (Nat.mul (supportWeight n x) (indicator n x c)) tail) xs

/-- The finite sum of selected weights counts every listed copy once per complete assignment
    on average, including repeated entries with their multiplicities. -/
theorem sumSelectedWeight {n : Nat} (xs : List (Cube n)) :
    Eq (sumChoices n (selectedWeight xs)) (Nat.mul (assignmentCount n) (List.length xs)) :=
  List.rec (motive := fun ys => Eq (sumChoices n (selectedWeight ys)) (Nat.mul (assignmentCount n) (List.length ys)))
    (Nat.le_antisymm (sumBound n _ Nat.zero (fun _ => Nat.le_refl Nat.zero)) (Nat.zero_le _))
    (fun x ys ih =>
      let w := supportWeight n x
      let copies := (congrArg (Nat.mul w) (completionCount n x)).trans (balancedWeight n x)
      (sumLinear n w (indicator n x) (selectedWeight ys)).trans
        ((congrArg (fun k => Nat.add k _) copies).trans
          ((congrArg (Nat.add (assignmentCount n)) ih).trans
            (Nat.add_comm (assignmentCount n) (Nat.mul (assignmentCount n) (List.length ys)))))) xs

/-- A uniform bound on all selected weights bounds the number of decorated copies. -/
theorem lengthLeOfSelectedWeight {n : Nat} (xs : List (Cube n)) (bound : Nat)
    (h : ∀ c, Nat.le (selectedWeight xs c) bound) : Nat.le (List.length xs) bound :=
  let scaled := Eq.subst (motive := fun k => Nat.le k (Nat.mul (assignmentCount n) bound))
    (sumSelectedWeight xs) (sumBound n _ bound h)
  let size := List.length xs
  Bool.casesOn (motive := fun b => Eq (Nat.ble size bound) b → Nat.le size bound)
    (Nat.ble size bound)
    (fun isFalse =>
      let tooMany := fun h => Bool.ne_false_of_eq_true (Nat.ble_eq_true_of_le h) isFalse
      False.elim ((Nat.not_le_of_lt
        (Nat.mul_lt_mul_of_pos_left (Nat.lt_of_not_ge tooMany) (Nat.two_pow_pos n))) scaled))
    Nat.le_of_ble_eq_true rfl

end Omega.MarkedCancellation
