prelude
import OmegaMath.Algebra.QuadraticExt.Basic

namespace Ch39EqualActionOmega

open Omega

noncomputable section

abbrev Quad := IntQuadPoly 0 5

def square (a b : Int) : Quad :=
  QuadPoly.square intRing (QuadPoly.pair a b)

theorem alpha_square :
    QuadPoly.square intRing (QuadPoly.alpha intRing : Quad) = QuadPoly.pair 5 0 :=
  rfl

-- The pinned Init integer lemmas for these identities use propext.
-- Reducing on the integer constructors leaves only natural-number identities.
private theorem zero_mul (a : Int) : 0 * a = 0 :=
  Int.rec (motive := fun z => 0 * z = 0)
    (fun n => congrArg Int.ofNat (Nat.zero_mul n))
    (fun n => congrArg Int.negOfNat (Nat.zero_mul n.succ)) a

private theorem mul_comm (a b : Int) : a * b = b * a :=
  Int.rec (motive := fun z => ∀ w : Int, z * w = w * z)
    (fun m => Int.rec
      (fun n => congrArg Int.ofNat (Nat.mul_comm m n))
      (fun n => congrArg Int.negOfNat (Nat.mul_comm m n.succ)))
    (fun m => Int.rec
      (fun n => congrArg Int.negOfNat (Nat.mul_comm m.succ n))
      (fun n => congrArg Int.ofNat (Nat.mul_comm m.succ n.succ))) a b

private theorem two_mul (a : Int) : 2 * a = a + a :=
  Int.rec (motive := fun z => 2 * z = z + z)
    (fun n => congrArg Int.ofNat (Nat.two_mul n))
    (fun n => (congrArg Int.negOfNat (Nat.two_mul n.succ)).trans
      (congrArg Int.negSucc (Nat.succ_add n n))) a

theorem square_coords (a b : Int) :
    (square a b).scalar = a * a + 5 * (b * b) ∧
    (square a b).linear = 2 * (a * b) :=
  have omitZero : a * b + b * a + 0 * (b * b) = a * b + b * a :=
    (congrArg (fun z : Int => a * b + b * a + z) (zero_mul (b * b))).trans
      (Int.add_zero (a * b + b * a))
  have commute := congrArg (fun z : Int => a * b + z) (mul_comm b a)
  ⟨rfl, omitZero.trans (commute.trans (two_mul (a * b)).symm)⟩

def linearReadout (u v : Int) (z : Quad) : Int :=
  intRing.add (intRing.mul u z.scalar) (intRing.mul v z.linear)

def index (z : Quad) : Int := linearReadout 3 21 z

def weightedAction (z : Quad) : Int := linearReadout 1290 510 z

theorem readout_square (u v a b : Int) :
    linearReadout u v (square a b) =
      u * (a * a + 5 * (b * b)) + v * (2 * (a * b)) :=
  Eq.map₂ (fun x y : Int => u * x + v * y) (square_coords a b).1 (square_coords a b).2

def aPlus (m : Int) : Int := 1 + 2 * m + 17 * m
def bPlus (m : Int) : Int := -(43 * m)
def aMinus (m : Int) : Int := 1 + 2 * m - 17 * m
def bMinus (m : Int) : Int := 43 * m

structure Witness (m a b x y i e : Int) : Prop where
  a_mod : Int.emod a m = 1
  b_mod : Int.emod b m = 0
  squared : square a b = QuadPoly.pair x y
  index_eq : index (square a b) = i
  action_eq : weightedAction (square a b) = e

structure EqualAction (q m xPlus yPlus xMinus yMinus iPlus iMinus e : Int) : Prop where
  modulus_eq : m = 2 * (q * q)
  plus : Witness m (aPlus m) (bPlus m) xPlus yPlus iPlus e
  minus : Witness m (aMinus m) (bMinus m) xMinus yMinus iMinus e
  negative_index : iPlus < 0
  positive_index : 0 < iMinus

theorem native_l13 :
    EqualAction 13 338 1097440709 (-186703764) 1081880541 (-147345692)
      (-628456917) 151382091 1320479594970 :=
  ⟨rfl, ⟨rfl, rfl, rfl, rfl, rfl⟩, ⟨rfl, rfl, rfl, rfl, rfl⟩, by decide, by decide⟩

theorem native_l13_and_half_grid :
    EqualAction 26 1352 17558897201 (-2986911408) 17310210321 (-2357879888)
      (-10048447965) 2415153315 21127652571210 :=
  ⟨rfl, ⟨rfl, rfl, rfl, rfl, rfl⟩, ⟨rfl, rfl, rfl, rfl, rfl⟩, by decide, by decide⟩

#print axioms alpha_square
#print axioms square_coords
#print axioms readout_square
#print axioms native_l13
#print axioms native_l13_and_half_grid

end

end Ch39EqualActionOmega
