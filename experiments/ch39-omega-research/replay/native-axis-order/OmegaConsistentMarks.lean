module
prelude
public import OmegaMarkedCancellation
import all OmegaInit.Data.Nat.Basic

noncomputable section
@[expose] public section
namespace Omega.MarkedCancellation

inductive Choice where
  | leave
  | mark

structure BitRow (α : Type) where
  choice : Choice
  tail : α

def Choices : Nat → Type := Nat.rec Point (fun _ bits => BitRow bits)

def presentLabel : Choice → Mark
  | .leave => .unmarked
  | .mark => .marked

def paint (c : Choice) : Mark → Mark
  | .absent => .absent
  | .unmarked => presentLabel c
  | .marked => presentLabel c

private theorem paintLe (c : Choice) {i j : Mark} (h : Below i j) :
    Below (paint c i) (paint c j) :=
  let add := Choice.rec (motive := fun d => Below .absent (presentLabel d))
    Below.addUnmarked Below.addMarked c
  Below.rec (motive := fun a b _ => Below (paint c a) (paint c b))
    (fun _ => .same _) add add h

private theorem erasePaint (c : Choice) (i : Mark) :
    Eq (eraseMark (paint c i)) (eraseMark i) :=
  let present := Choice.rec (motive := fun d => Eq (eraseMark (presentLabel d)) .unmarked)
    rfl rfl c
  Mark.rec (motive := fun t => Eq (eraseMark (paint c t)) (eraseMark t)) rfl present present i

def select : (n : Nat) → Choices n → Cube n → Cube n :=
  Nat.rec (motive := fun n => Choices n → Cube n → Cube n) (fun _ x => x)
    (fun _ tail c x => Row.mk (paint c.choice x.label) (tail c.tail x.tail))

private theorem selectionLe : (n : Nat) → ∀ (c : Choices n) (x y : Cube n),
    Le n x y → Le n (select n c x) (select n c y) :=
  Nat.rec (motive := fun n => ∀ (c : Choices n) (x y : Cube n),
      Le n x y → Le n (select n c x) (select n c y))
    (fun _ _ _ _ => True.intro)
    (fun _ tail c x y h => And.intro (paintLe c.choice h.left) (tail c.tail x.tail y.tail h.right))

theorem eraseSelection : (n : Nat) → ∀ (c : Choices n) (x : Cube n),
    Eq (erase n (select n c x)) (erase n x) :=
  Nat.rec (motive := fun n => ∀ (c : Choices n) (x : Cube n),
      Eq (erase n (select n c x)) (erase n x))
    (fun _ _ => rfl)
    (fun n tail c x =>
      (congrArg (fun i => Row.mk i (erase n (select n c.tail x.tail))) (erasePaint c.choice x.label)).trans
        (congrArg (Row.mk (eraseMark x.label)) (tail c.tail x.tail)))

/-- A single choice for each prime projects surviving lifts to an antichain
    of ordinary supports, represented by their unmarked canonical records. -/
theorem selectedSupports {n : Nat} (cell : Cube n → Prop) (inv : MarkInvariant n cell)
    (conv : IntervalConvex n cell) (c : Choices n) {x y : Cube n}
    (canonicalX : Eq (erase n x) x) (canonicalY : Eq (erase n y) y) (xy : Le n x y)
    (hx : remaining n cell (select n c x)) (hy : remaining n cell (select n c y)) : Eq x y :=
  let same := remainingAntichain n cell inv conv _ _ (selectionLe n c x y xy) hx hy
  ((eraseSelection n c x).trans canonicalX).symm.trans
    ((congrArg (erase n) same).trans ((eraseSelection n c y).trans canonicalY))


/-- Count assignments with a supplied natural-valued multiplicity. -/
def sumChoices : (n : Nat) → (Choices n → Nat) → Nat :=
  Nat.rec (motive := fun n => (Choices n → Nat) → Nat) (fun f => f Point.star)
    (fun _ tail f =>
      Nat.add (tail (fun t => f (BitRow.mk .leave t))) (tail (fun t => f (BitRow.mk .mark t))))

private theorem zeroSum : (n : Nat) → Eq (sumChoices n (fun _ => Nat.zero)) Nat.zero :=
  Nat.rec (motive := fun n => Eq (sumChoices n (fun _ => Nat.zero)) Nat.zero) rfl
    (fun _ ih => (congrArg (fun z => Nat.add z z) ih).trans (Nat.add_zero Nat.zero))

/-- Only the chosen label on a present prime constrains the assignment. -/
def fitWeight (i : Mark) (c : Choice) (tail : Nat) : Nat :=
  Mark.rec tail (Choice.rec tail Nat.zero c) (Choice.rec Nat.zero tail c) i

def indicator : (n : Nat) → Cube n → Choices n → Nat :=
  Nat.rec (motive := fun n => Cube n → Choices n → Nat) (fun _ _ => (Nat.succ Nat.zero))
    (fun _ tail x c => fitWeight x.label c.choice (tail x.tail c.tail))

private theorem sumByLabel {n : Nat} (tail : Choices n → Nat) (i : Mark) :
    Eq (sumChoices (Nat.succ n) (fun c => fitWeight i c.choice (tail c.tail)))
      (Mark.rec (motive := fun _ => Nat) (Nat.add (sumChoices n tail) (sumChoices n tail)) (sumChoices n tail) (sumChoices n tail) i) :=
  Mark.rec (motive := fun j =>
    Eq (sumChoices (Nat.succ n) (fun c => fitWeight j c.choice (tail c.tail)))
      (Mark.rec (motive := fun _ => Nat) (Nat.add (sumChoices n tail) (sumChoices n tail)) (sumChoices n tail) (sumChoices n tail) j))
    rfl
    ((congrArg (Nat.add (sumChoices n tail)) (zeroSum n)).trans (Nat.add_zero _))
    ((congrArg (fun v => Nat.add v (sumChoices n tail)) (zeroSum n)).trans (Nat.zero_add _)) i

/-- Each absent coordinate doubles the number of compatible complete assignments. -/
def freeMultiplicity : (n : Nat) → Cube n → Nat :=
  Nat.rec (motive := fun n => Cube n → Nat) (fun _ => (Nat.succ Nat.zero))
    (fun _ tail x =>
      let k := tail x.tail
      Mark.rec (motive := fun _ => Nat) (Nat.add k k) k k x.label)

theorem completionCount : (n : Nat) → ∀ x : Cube n,
    Eq (sumChoices n (indicator n x)) (freeMultiplicity n x) :=
  Nat.rec (motive := fun n => ∀ x : Cube n,
      Eq (sumChoices n (indicator n x)) (freeMultiplicity n x))
    (fun _ => rfl)
    (fun n ih x =>
      (sumByLabel (indicator n x.tail) x.label).trans
        (congrArg (fun k => Mark.rec (motive := fun _ => Nat) (Nat.add k k) k k x.label) (ih x.tail)))


private def unitWeight := Nat.succ Nat.zero

private def Agrees (i : Mark) (c : Choice) (v : Nat) : Prop :=
  And (Eq (fitWeight i c v) unitWeight → And (Eq (paint c i) i) (Eq v unitWeight))
      (Eq (paint c i) i → Eq v unitWeight → Eq (fitWeight i c v) unitWeight)

private theorem agreeingLabel {i : Mark} {c : Choice} {v : Nat}
    (painted : Eq (paint c i) i) (accept : Eq (fitWeight i c v) v) : Agrees i c v :=
  And.intro (fun h => And.intro painted (accept.symm.trans h)) (fun _ hv => accept.trans hv)

private theorem disagreeingLabel {i : Mark} {c : Choice} {v : Nat}
    (blocked : Eq (paint c i) i → False) (reject : Eq (fitWeight i c v) Nat.zero) : Agrees i c v :=
  And.intro (fun h => False.elim (Nat.succ_ne_zero _ (h.symm.trans reject)))
    (fun h _ => False.elim (blocked h))

private theorem labelAgrees (i : Mark) (c : Choice) (v : Nat) : Agrees i c v :=
  let flag := Mark.rec (motive := fun _ => Nat) Nat.zero Nat.zero unitWeight
  let distinct := fun (h : Eq Mark.marked Mark.unmarked) => Nat.succ_ne_zero _ (congrArg flag h)
  Mark.rec (motive := fun j => ∀ d : Choice, Agrees j d v)
    (fun _ => agreeingLabel rfl rfl)
    (Choice.rec (motive := fun d => Agrees .unmarked d v)
      (agreeingLabel rfl rfl) (disagreeingLabel distinct rfl))
    (Choice.rec (motive := fun d => Agrees .marked d v)
      (disagreeingLabel (fun h => distinct h.symm) rfl) (agreeingLabel rfl rfl))
    i c

/-- The multiplicity counted by the indicator is precisely the event that the
    common choice reproduces this decorated copy. -/
theorem indicatorSelects : (n : Nat) → ∀ (x : Cube n) (c : Choices n),
    And (Eq (indicator n x c) (Nat.succ Nat.zero) → Eq (select n c x) x)
        (Eq (select n c x) x → Eq (indicator n x c) (Nat.succ Nat.zero)) :=
  Nat.rec (motive := fun n => ∀ (x : Cube n) (c : Choices n),
    And (Eq (indicator n x c) (Nat.succ Nat.zero) → Eq (select n c x) x)
        (Eq (select n c x) x → Eq (indicator n x c) (Nat.succ Nat.zero)))
    (fun _ _ => And.intro (fun _ => rfl) (fun _ => rfl))
    (fun n ih x c =>
      let head := labelAgrees x.label c.choice (indicator n x.tail c.tail)
      let tail := ih x.tail c.tail
      And.intro (fun h =>
        let ok := head.left h
        (congrArg (fun i => Row.mk i (select n c.tail x.tail)) ok.left).trans
          (congrArg (Row.mk x.label) (tail.left ok.right)))
        (fun h => head.right (congrArg Row.label h) (tail.right (congrArg Row.tail h))))

end Omega.MarkedCancellation
