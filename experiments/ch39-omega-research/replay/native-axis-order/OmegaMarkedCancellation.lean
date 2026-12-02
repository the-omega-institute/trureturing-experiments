module
prelude
public import OmegaInit.Prelude

noncomputable section
@[expose] public section
namespace Omega.MarkedCancellation

/-- Labels on the current prime in the marked-support expansion. -/
inductive Mark where
  | absent
  | unmarked
  | marked

inductive Below : Mark → Mark → Prop where
  | same (i : Mark) : Below i i
  | addUnmarked : Below .absent .unmarked
  | addMarked : Below .absent .marked

/-- Interval convexity on the current coordinate and a tail equipped with a relation. -/
def Convex {α : Type u} (le : α → α → Prop) (cell : Mark → α → Prop) : Prop :=
  ∀ {i j k x y z}, Below i j → Below j k → le x y → le y z →
    cell i x → cell k z → cell j y

/-- Remove an absent and an unmarked copy if both have the same tail. -/
def Survivor {α : Type u} (cell : Mark → α → Prop) : Mark → α → Prop
  | .absent, x => And (cell .absent x) (cell .unmarked x → False)
  | .unmarked, x => And (cell .unmarked x) (cell .absent x → False)
  | .marked, x => cell .marked x

/-- Fixing the processed label preserves the interval convexity of the residual tail. -/
theorem residualFiberConvex {α : Type u} {le : α → α → Prop}
    (self : ∀ x, le x x) {cell : Mark → α → Prop} (conv : Convex le cell)
    (i : Mark) {x y z : α} (xy : le x y) (yz : le y z) :
    Survivor cell i x → Survivor cell i z → Survivor cell i y :=
  Mark.rec (motive := fun t =>
    Survivor cell t x → Survivor cell t z → Survivor cell t y)
    (fun hx hz => And.intro (conv (.same _) (.same _) xy yz hx.left hz.left)
      (fun hy => hx.right (conv .addUnmarked (.same _) (self x) xy hx.left hy)))
    (fun hx hz => And.intro (conv (.same _) (.same _) xy yz hx.left hz.left)
      (fun hy => hz.right (conv (.same _) .addUnmarked yz (self z) hy hz.left)))
    (fun hx hz => conv (.same _) (.same _) xy yz hx hz) i

/-- After a cancellation pass, an absent survivor cannot be below either present
    survivor when the two input presence slices coincide. -/
theorem noSurvivorAcrossPresence {α : Type u} {le : α → α → Prop}
    (self : ∀ x, le x x) {cell : Mark → α → Prop} (conv : Convex le cell)
    (forgetMark : ∀ y, cell .marked y → cell .unmarked y)
    {x y : α} (xy : le x y) (hx : Survivor cell .absent x) :
    And (Survivor cell .unmarked y → False) (Survivor cell .marked y → False) :=
  let blocked := fun (hy : cell .unmarked y) =>
    hx.right (conv .addUnmarked (.same _) (self x) xy hx.left hy)
  And.intro (fun hy => blocked hy.left) (fun hy => blocked (forgetMark y hy))

/-- A later relabelling which preserves every input fibre also preserves
    every survivor fibre. Both directions matter in a deleted pair. -/
theorem remainingLabelSymmetry {α : Type u} (cell : Mark → α → Prop)
    {x y : α} (forward : ∀ i, cell i x → cell i y)
    (reverse : ∀ i, cell i y → cell i x) (i : Mark) :
    Survivor cell i x → Survivor cell i y :=
  Mark.rec (motive := fun t => Survivor cell t x → Survivor cell t y)
    (fun hx => And.intro (forward .absent hx.left)
      (fun present => hx.right (reverse .unmarked present)))
    (fun hx => And.intro (forward .unmarked hx.left)
      (fun absent => hx.right (reverse .absent absent)))
    (forward .marked) i

/-- Combine residual tail antichains after processing the current label.
    Comparability in the decorated cube forces equality of label and tail. -/
theorem joinFiberAntichains {α : Type u} {le : α → α → Prop}
    (self : ∀ x, le x x) {cell : Mark → α → Prop} (conv : Convex le cell)
    (forgetMark : ∀ y, cell .marked y → cell .unmarked y)
    (keep : Mark → α → Prop)
    (sub : ∀ i x, keep i x → Survivor cell i x)
    (fiber : ∀ i x y, le x y → keep i x → keep i y → Eq x y)
    {i j : Mark} {x y : α} (order : Below i j) (xy : le x y) :
    keep i x → keep j y → And (Eq i j) (Eq x y) :=
  Below.rec (motive := fun a b _ =>
      keep a x → keep b y → And (Eq a b) (Eq x y))
    (fun t hx hy => And.intro rfl (fiber t x y xy hx hy))
    (fun hx hy => False.elim
      ((noSurvivorAcrossPresence self conv forgetMark xy (sub .absent x hx)).left
        (sub .unmarked y hy)))
    (fun hx hy => False.elim
      ((noSurvivorAcrossPresence self conv forgetMark xy (sub .absent x hx)).right
        (sub .marked y hy)))
    order


inductive Point where
  | star

structure Row (α : Type) where
  label : Mark
  tail : α

/-- Decorated supports on a fixed number of primes. -/
def Cube : Nat → Type := Nat.rec Point (fun _ tail => Row tail)

def Le : (n : Nat) → Cube n → Cube n → Prop :=
  Nat.rec (motive := fun n => Cube n → Cube n → Prop)
    (fun _ _ => True)
    (fun _ tail x y => And (Below x.label y.label) (tail x.tail y.tail))

private theorem leSelf : (n : Nat) → ∀ x : Cube n, Le n x x :=
  Nat.rec (motive := fun n => ∀ x : Cube n, Le n x x)
    (fun _ => True.intro) (fun _ ih x => And.intro (.same _) (ih x.tail))

def eraseMark : Mark → Mark
  | .absent => .absent
  | .unmarked => .unmarked
  | .marked => .unmarked

def erase : (n : Nat) → Cube n → Cube n :=
  Nat.rec (motive := fun n => Cube n → Cube n)
    (fun x => x)
    (fun _ tail x => Row.mk (eraseMark x.label) (tail x.tail))

def MarkInvariant (n : Nat) (cell : Cube n → Prop) : Prop :=
  ∀ x y, Eq (erase n x) (erase n y) → cell x → cell y

def IntervalConvex (n : Nat) (cell : Cube n → Prop) : Prop :=
  ∀ x y z, Le n x y → Le n y z → cell x → cell z → cell y

/-- Successively process the coordinates from left to right, fixing the
    already processed prefix before the next round of pair cancellations. -/
def remaining : (n : Nat) → (Cube n → Prop) → Cube n → Prop :=
  Nat.rec (motive := fun n => (Cube n → Prop) → Cube n → Prop)
    (fun cell x => cell x)
    (fun _ tail cell x =>
      tail (Survivor (fun i t => cell (Row.mk i t)) x.label) x.tail)

private theorem remainingSubset : (n : Nat) → ∀ (cell : Cube n → Prop) (x : Cube n),
    remaining n cell x → cell x :=
  Nat.rec (motive := fun n => ∀ (cell : Cube n → Prop) (x : Cube n),
      remaining n cell x → cell x)
    (fun _ _ h => h) (fun _ ih cell x h =>
      let atHead := ih _ x.tail h
      let recover := Mark.rec (motive := fun i =>
        Survivor (fun j t => cell (Row.mk j t)) i x.tail → cell (Row.mk i x.tail))
        (fun hx => hx.left) (fun hx => hx.left) (fun hx => hx)
      recover x.label atHead)

private theorem baseEq (x y : Point) : Eq x y :=
  Point.rec (motive := fun x => ∀ t : Point, Eq x t)
    (fun t => Point.rec (motive := fun z => Eq Point.star z) rfl t) x y

/-- For every finite dimension, starting from a mark-invariant convex family
    leaves an antichain in the decorated product order. -/
theorem remainingAntichain : (n : Nat) → ∀ (cell : Cube n → Prop),
    MarkInvariant n cell → IntervalConvex n cell → ∀ (x y : Cube n),
    Le n x y → remaining n cell x → remaining n cell y → Eq x y :=
  Nat.rec (motive := fun n => ∀ (cell : Cube n → Prop),
    MarkInvariant n cell → IntervalConvex n cell → ∀ (x y : Cube n),
    Le n x y → remaining n cell x → remaining n cell y → Eq x y)
    (fun _ _ _ x y _ _ _ => baseEq x y)
    (fun n ih cell inv convex x y le hx hy =>
      let slices := fun (i : Mark) (t : Cube n) => cell (Row.mk i t)
      let conv : Convex (Le n) slices := fun {i j k a b c} ij jk ab bc ha hc =>
        convex (Row.mk i a) (Row.mk j b) (Row.mk k c)
          (And.intro ij ab) (And.intro jk bc) ha hc
      let fixedConv := fun i a b c ab bc =>
        residualFiberConvex (leSelf n) conv i (x := a) (y := b) (z := c) ab bc
      let fixedInv := fun i (a b : Cube n) (same : Eq (erase n a) (erase n b)) =>
        remainingLabelSymmetry slices
          (fun j => inv (Row.mk j a) (Row.mk j b) (congrArg (Row.mk (eraseMark j)) same))
          (fun j => inv (Row.mk j b) (Row.mk j a) (congrArg (Row.mk (eraseMark j)) same.symm)) i
      let joined := joinFiberAntichains (leSelf n) conv
        (fun t => inv (Row.mk .marked t) (Row.mk .unmarked t) rfl)
        (fun i => remaining n (Survivor slices i))
        (fun i => remainingSubset n (Survivor slices i))
        (fun i => ih (Survivor slices i) (fixedInv i) (fixedConv i))
        le.left le.right hx hy
      let labelEq := congrArg (fun i => Row.mk i x.tail) joined.left
      labelEq.trans (congrArg (Row.mk y.label) joined.right))

end Omega.MarkedCancellation
