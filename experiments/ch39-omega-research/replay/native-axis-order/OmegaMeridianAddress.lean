module
prelude
public import OmegaMath.Geometry.BargmannGram.Coordinates

/-! The polar and central octant charts on the integer meridian with equal first two coordinates. -/

noncomputable section
@[expose] public section

namespace Omega.MeridianAddress

open Geometry.BargmannGram

/-- Projective slope represented by height p and equal equatorial coordinates q. -/
structure Slope where
  p : Int
  q : Int

def ray (s : Slope) : Quad4 := ⟨Int.zero, s.q, s.q, s.p⟩

/-- Map a local vector into its parent by the third corner matrix. -/
def polarMap (v : Quad4) : Quad4 :=
  ⟨v.w, v.x, v.y, (v.x.add v.y).add v.z⟩

/-- Map a local vector into its parent by the central matrix J - I. -/
def centralMap (v : Quad4) : Quad4 :=
  ⟨v.w, v.y.add v.z, v.x.add v.z, v.x.add v.y⟩

def polarSlope (s : Slope) : Slope := ⟨(s.q.add s.q).add s.p, s.q⟩
def centralSlope (s : Slope) : Slope := ⟨s.q.add s.q, s.q.add s.p⟩

set_option genCtorIdx false in
inductive Word where
  | empty
  | polar : Word → Word
  | central : Word → Word

def lift (w : Word) (v : Quad4) : Quad4 :=
  Word.rec v (fun _ u => polarMap u) (fun _ u => centralMap u) w

def liftSlope (w : Word) (s : Slope) : Slope :=
  Word.rec s (fun _ t => polarSlope t) (fun _ t => centralSlope t) w

/-- The two integer slope entries recover the full chart product on every meridian word. -/
theorem lift_on_meridian (w : Word) (s : Slope) : Eq (lift w (ray s)) (ray (liftSlope w s)) :=
  Word.rec (motive := fun u => Eq (lift u (ray s)) (ray (liftSlope u s))) rfl
    (fun _ ih => congrArg polarMap ih) (fun _ ih => congrArg centralMap ih) w

end Omega.MeridianAddress
