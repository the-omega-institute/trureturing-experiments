module
prelude
public import OmegaInit.Prelude

/-! The reduction of an integral norm-two-modulo-three quaternion gate. -/
noncomputable section
@[expose] public section
namespace Omega.PrimeGateParity

open _root_.Omega.Bool

inductive Residue where
  | zero | one | minusOne

namespace Residue

def neg (a : Residue) : Residue := Residue.rec .zero .minusOne .one a

def add (a b : Residue) : Residue :=
  Residue.rec b (Residue.rec .one .minusOne .zero b) (Residue.rec .minusOne .zero .one b) a

def mul (a b : Residue) : Residue := Residue.rec .zero b b.neg a

def sub (a b : Residue) : Residue := a.add b.neg

def square (a : Residue) : Residue := a.mul a

def equal (a b : Residue) : Bool :=
  Residue.rec (Residue.rec true false false b)
    (Residue.rec false true false b) (Residue.rec false false true b) a

private theorem impossible {P : Prop} (h : Eq false true) : P :=
  @Eq.rec Bool false (fun b _ => Bool.rec (motive := fun _ => Prop) (Eq false false) P b)
    rfl true h

theorem ofEqual (a b : Residue) : Eq (a.equal b) true → Eq a b :=
  let P := fun a b : Residue => Eq (a.equal b) true → Eq a b
  Residue.rec (motive := fun a => (b : Residue) → P a b)
    (Residue.rec (motive := P .zero) (fun _ => rfl) impossible impossible)
    (Residue.rec (motive := P .one) impossible (fun _ => rfl) impossible)
    (Residue.rec (motive := P .minusOne) impossible impossible (fun _ => rfl)) a b

def both (a b : Bool) : Bool := Bool.rec false b a

private theorem leftTrue (a b : Bool) : Eq (both a b) true → Eq a true :=
  Bool.rec (motive := fun a => Eq (both a b) true → Eq a true) (fun h => h) (fun _ => rfl) a

private theorem rightTrue (a b : Bool) : Eq (both a b) true → Eq b true :=
  Bool.rec (motive := fun a => Eq (both a b) true → Eq b true) impossible (fun h => h) a

def all (f : Residue → Bool) : Bool := both (f .zero) (both (f .one) (f .minusOne))

theorem atValue {f : Residue → Bool} (h : Eq (all f) true) (a : Residue) : Eq (f a) true :=
  Residue.rec (motive := fun a => Eq (f a) true)
    (leftTrue _ _ h) (leftTrue _ _ (rightTrue _ _ h)) (rightTrue _ _ (rightTrue _ _ h)) a

end Residue

structure Vector where
  x : Residue
  y : Residue
  z : Residue

def Vector.product (v : Vector) : Residue := (v.x.mul v.y).mul v.z

structure Spin where
  w : Residue
  x : Residue
  y : Residue
  z : Residue

def Spin.norm (q : Spin) : Residue := ((q.w.square.add q.x.square).add q.y.square).add q.z.square

def row (a b c : Residue) (v : Vector) : Residue :=
  ((a.mul v.x).add (b.mul v.y)).add (c.mul v.z)

/-- Quaternion conjugation divided by norm minus one in the field of three elements. -/
def Spin.act (q : Spin) (v : Vector) : Vector :=
  let a := q.w
  let b := q.x
  let c := q.y
  let d := q.z
  -- Two and the inverse norm are both minus one, cancelling on cross terms.
  ⟨row (((a.square.add b.square).sub c.square).sub d.square).neg
      ((b.mul c).sub (a.mul d)) ((b.mul d).add (a.mul c)) v,
   row ((b.mul c).add (a.mul d)) (((a.square.sub b.square).add c.square).sub d.square).neg
      ((c.mul d).sub (a.mul b)) v,
   row ((b.mul d).sub (a.mul c)) ((c.mul d).add (a.mul b))
      (((a.square.sub b.square).sub c.square).add d.square).neg v⟩

private def test (q : Spin) (v : Vector) : Bool :=
  Residue.rec true true ((q.act v).product.equal v.product.neg) q.norm

private theorem exhaustive :
    Eq (Residue.all fun a => Residue.all fun b => Residue.all fun c => Residue.all fun d =>
      Residue.all fun x => Residue.all fun y => Residue.all fun z => test ⟨a,b,c,d⟩ ⟨x,y,z⟩) true := rfl

theorem stepFlips (q : Spin) (v : Vector) (hn : Eq q.norm .minusOne) :
    Eq (q.act v).product v.product.neg :=
  let cert := Residue.atValue (Residue.atValue (Residue.atValue (Residue.atValue
    (Residue.atValue (Residue.atValue (Residue.atValue exhaustive q.w) q.x) q.y) q.z) v.x) v.y) v.z
  let specialize := congrArg (fun n => Residue.rec (motive := fun _ => Bool)
    true true ((q.act v).product.equal v.product.neg) n) hn
  Residue.ofEqual _ _ (specialize.symm.trans cert)

inductive Path where
  | empty
  | append (p : Path) (q : Spin) (hn : Eq q.norm .minusOne)

def Path.run (p : Path) (v : Vector) : Vector :=
  Path.rec v (fun _ q _ current => q.act current) p

def Path.sign (p : Path) (s : Residue) : Residue :=
  Path.rec s (fun _ _ _ current => current.neg) p

theorem pathProduct (p : Path) (v : Vector) :
    Eq (p.run v).product (p.sign v.product) :=
  Path.rec (motive := fun p => Eq (p.run v).product (p.sign v.product))
    rfl (fun previous q hn ih => (stepFlips q (previous.run v) hn).trans (congrArg Residue.neg ih)) p

end Omega.PrimeGateParity
