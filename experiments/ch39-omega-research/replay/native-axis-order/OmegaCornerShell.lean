module
prelude
public import OmegaMath.Geometry.BargmannGram.Coordinates

/-! Marked integer rays in the repeated third corner of the octant subdivision. -/
noncomputable section
@[expose] public section

namespace Omega.CornerShell

open Geometry.BargmannGram

structure Frame where
  a : Quad4
  b : Quad4
  c : Quad4

def pole : Quad4 := ⟨Int.zero, Int.zero, Int.zero, Int.one⟩

def atDepth (j : Nat) : Frame :=
  ⟨⟨Int.zero, Int.one, Int.zero, Int.ofNat j⟩,
   ⟨Int.zero, Int.zero, Int.one, Int.ofNat j⟩, pole⟩

def corner (f : Frame) : Frame := ⟨f.a.add f.c, f.b.add f.c, f.c⟩

def iterate (j : Nat) : Frame :=
  Nat.rec (atDepth Nat.zero) (fun _ f => corner f) j

theorem corner_closed_form (j : Nat) : Eq (iterate j) (atDepth j) :=
  Nat.rec (motive := fun i => Eq (iterate i) (atDepth i)) rfl
    (fun _ ih => congrArg corner ih) j

def pivot (n : Nat) : Quad4 := ⟨Int.zero, Int.one, Int.one, Int.ofNat n⟩

def edge (f : Frame) : Quad4 := f.a.add f.b
def interior (f : Frame) : Quad4 := (edge f).add f.c

theorem measured_rays (j : Nat) :
    And (Eq (edge (iterate j)) (pivot (j.add j)))
        (Eq (interior (iterate j)) (pivot (j.add j).succ)) :=
  ⟨congrArg edge (corner_closed_form j), congrArg interior (corner_closed_form j)⟩

end Omega.CornerShell
