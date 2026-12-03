module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaInit.Prelude
public import OmegaInit.Data.Int.Basic
public import OmegaInit.Data.Int.Lemmas
public import OmegaMath.Data.Int
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.NativeAxisTriples

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

inductive Axis where
  | i | j | k

def coordinate (a : Axis) : Quaternion :=
  Axis.rec ⟨Int.zero, Int.one, Int.zero, Int.zero⟩
    ⟨Int.zero, Int.zero, Int.one, Int.zero⟩ ⟨Int.zero, Int.zero, Int.zero, Int.one⟩ a

def sameAxis (a b : Axis) : Bool :=
  Axis.rec (Axis.rec Bool.true Bool.false Bool.false b)
    (Axis.rec Bool.false Bool.true Bool.false b) (Axis.rec Bool.false Bool.false Bool.true b) a

def readsZero (n : Int) : Bool :=
  Int.rec (fun k => Nat.rec Bool.true (fun _ _ => Bool.false) k) (fun _ => Bool.false) n

private theorem absurdBool {P : Prop} (h : Eq Bool.false Bool.true) : P :=
  @Eq.rec Bool Bool.false (fun b _ => Bool.rec (motive := fun _ => Prop)
     (Eq Bool.false Bool.false) P b) rfl Bool.true h

private theorem eqOfTrue (a b : Bool) (h : Iff (Eq a Bool.true) (Eq b Bool.true)) : Eq a b :=
  Bool.rec (motive := fun c => Iff (Eq c Bool.true) (Eq b Bool.true) → Eq c b)
    (Bool.rec (motive := fun e => Iff (Eq Bool.false Bool.true) (Eq e Bool.true) → Eq Bool.false e)
      (fun _ => rfl) (fun e => absurdBool (e.mpr rfl)) b)
    (Bool.rec (motive := fun e => Iff (Eq Bool.true Bool.true) (Eq e Bool.true) → Eq Bool.true e)
      (fun e => absurdBool (e.mp rfl)) (fun _ => rfl) b) a h

def orthogonal (x y : Quaternion) : Bool := readsZero (x.dot y)

theorem readsZero_iff (n : Int) :
    Iff (Eq (readsZero n) Bool.true) (Eq n Int.zero) :=
  Int.rec (motive := fun m => Iff (Eq (readsZero m) Bool.true) (Eq m Int.zero))
    (fun k => Nat.rec (motive := fun j => Iff (Eq (readsZero (Int.ofNat j)) Bool.true)
      (Eq (Int.ofNat j) Int.zero))
      (Iff.intro (fun _ => rfl) (fun _ => rfl))
      (fun j _ => Iff.intro (fun h => absurdBool h)
        (fun h => False.elim (Int.ofNat_succ_ne_zero j h))) k)
    (fun j => Iff.intro (fun h => absurdBool h) (fun h => False.elim (Int.negSucc_ne_zero j h))) n

theorem orthogonalTransport (q x y : Quaternion) (hq : q.Nonzero) :
    Eq (orthogonal (x.mul q) (y.mul q)) (orthogonal x y) :=
  let norm : Not (Eq (q.dot q) Int.zero) := fun zero =>
    Quaternion.normSq_ne_zero hq (Int.ofNat_inj.mp (q.normSq_cast.trans zero))
  let both : Iff (Eq (orthogonal (x.mul q) (y.mul q)) Bool.true)
      (Eq (orthogonal x y) Bool.true) :=
    Iff.intro (fun h => (readsZero_iff _).mpr
      ((Int.mul_eq_zero.mp ((Quaternion.dot_mul_right q x y).symm.trans
        ((readsZero_iff _).mp h))).resolve_left norm))
      (fun h => (readsZero_iff _).mpr ((Quaternion.dot_mul_right q x y).trans
        ((congrArg (q.dot q).mul ((readsZero_iff _).mp h)).trans (Int.mul_zero _))))
  eqOfTrue _ _ both

def three (x y z : Quaternion) : Bool :=
  (orthogonal x y).and ((orthogonal x z).and (orthogonal y z))

def four (w x y z : Quaternion) : Bool :=
  (three w x y).and ((orthogonal w z).and ((orthogonal x z).and (orthogonal y z)))

private structure Table (α : Type) where
  i : α
  j : α
  k : α

private def tab {α : Type} (f : Axis → α) : Table α := ⟨f .i, f .j, f .k⟩

private theorem atAxis {α : Type} {f g : Axis → α} (h : Eq (tab f) (tab g)) (a : Axis) :
    Eq (f a) (g a) :=
  Axis.rec (motive := fun x => Eq (f x) (g x)) (congrArg Table.i h)
    (congrArg Table.j h) (congrArg Table.k h) a

theorem threeCriterion (a b : Axis) :
    Eq (three Quaternion.one (coordinate a) ((coordinate b).mul (coordinate a))) (sameAxis a b).not :=
  let f := fun a b => three Quaternion.one (coordinate a) ((coordinate b).mul (coordinate a))
  let g := fun a b => (sameAxis a b).not
  let h : Eq (tab (fun a => tab (f a))) (tab (fun a => tab (g a))) := rfl
  atAxis (f := f a) (g := g a) (atAxis (f := fun a => tab (f a)) (g := fun a => tab (g a)) h a) b

def fourAt (a b c : Axis) : Bool :=
  let u := coordinate a
  let v := (coordinate b).mul u
  four Quaternion.one u v ((coordinate c).mul v)

theorem fourCriterion (a b c : Axis) : Eq (fourAt a b c)
    ((sameAxis a b).not.and (sameAxis a c)) :=
  let g := fun a b c => (sameAxis a b).not.and (sameAxis a c)
  let f₂ := fun a b => tab (fourAt a b)
  let g₂ := fun a b => tab (g a b)
  let f₁ := fun a => tab (f₂ a)
  let g₁ := fun a => tab (g₂ a)
  let h : Eq (tab f₁) (tab g₁) := rfl
  atAxis (f := fourAt a b) (g := g a b)
    (atAxis (f := f₂ a) (g := g₂ a) (atAxis (f := f₁) (g := g₁) h a) b) c

private theorem threeTransport (q x y z : Quaternion) (hq : q.Nonzero) :
    Eq (three (x.mul q) (y.mul q) (z.mul q)) (three x y z) :=
  Eq.map₂ Bool.and (orthogonalTransport q x y hq)
    (Eq.map₂ Bool.and (orthogonalTransport q x z hq) (orthogonalTransport q y z hq))

private theorem fourTransport (q w x y z : Quaternion) (hq : q.Nonzero) :
    Eq (four (w.mul q) (x.mul q) (y.mul q) (z.mul q)) (four w x y z) :=
  Eq.map₂ Bool.and (threeTransport q w x y hq)
    (Eq.map₂ Bool.and (orthogonalTransport q w z hq)
      (Eq.map₂ Bool.and (orthogonalTransport q x z hq) (orthogonalTransport q y z hq)))

private theorem threeFromRay (a b : Axis) (q : Quaternion) (hq : q.Nonzero) :
    let u := coordinate a
    let v := (coordinate b).mul u
    Eq (three (Quaternion.one.mul q) (u.mul q) (v.mul q)) (sameAxis a b).not :=
  (threeTransport q _ _ _ hq).trans (threeCriterion a b)

private theorem fourFromRay (a b c : Axis) (q : Quaternion) (hq : q.Nonzero) :
    let u := coordinate a
    let v := (coordinate b).mul u
    let w := (coordinate c).mul v
    Eq (four (Quaternion.one.mul q) (u.mul q) (v.mul q) (w.mul q))
      ((sameAxis a b).not.and (sameAxis a c)) :=
  (fourTransport q _ _ _ _ hq).trans (fourCriterion a b c)

/-- Read three pairwise orthogonal rays along the successive native updates. -/
theorem threeSuccessive (a b : Axis) (q : Quaternion) (hq : q.Nonzero) :
    let q₁ := (coordinate a).mul q
    let q₂ := (coordinate b).mul q₁
    Eq (three q q₁ q₂) (sameAxis a b).not :=
  let u := coordinate a
  let v := coordinate b
  let initial : Eq (Quaternion.one.mul q) q :=
    (Quaternion.scalar_mul Int.one q).trans (Quaternion.scale_one q)
  let reassociate := Quaternion.mul_assoc v u q
  let congr := Eq.map₂ (fun x z => three x (u.mul q) z) initial reassociate
  congr.symm.trans (threeFromRay a b q hq)

/-- Read four pairwise orthogonal rays on the same trajectory. -/
theorem fourSuccessive (a b c : Axis) (q : Quaternion) (hq : q.Nonzero) :
    let q₁ := (coordinate a).mul q
    let q₂ := (coordinate b).mul q₁
    let q₃ := (coordinate c).mul q₂
    Eq (four q q₁ q₂ q₃) ((sameAxis a b).not.and (sameAxis a c)) :=
  let u := coordinate a
  let v := coordinate b
  let w := coordinate c
  let step₂ := Quaternion.mul_assoc v u q
  let step₃ := (Quaternion.mul_assoc w (v.mul u) q).trans (congrArg w.mul step₂)
  let initial : Eq (Quaternion.one.mul q) q :=
    (Quaternion.scalar_mul Int.one q).trans (Quaternion.scale_one q)
  let start := congrArg (fun x => four x (u.mul q) ((v.mul u).mul q) ((w.mul (v.mul u)).mul q)) initial
  let finish := Eq.map₂ (fun y z => four q (u.mul q) y z) step₂ step₃
  (start.trans finish).symm.trans (fourFromRay a b c q hq)

end Omega.NativeAxisTriples
