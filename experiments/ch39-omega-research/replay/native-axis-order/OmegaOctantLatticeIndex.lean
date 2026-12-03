module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.BargmannGram.Coordinates

/-! Two primitive, positively oriented pure-quaternion frames with the
same internal Gram reading and different integral volumes. -/
noncomputable section
@[expose] public section

namespace Omega.OctantLatticeIndex

open Geometry.BargmannGram

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Int.subNatNat

def iAxis : Quad4 := ⟨Int.zero, Int.one, Int.zero, Int.zero⟩
def jAxis : Quad4 := ⟨Int.zero, Int.zero, Int.one, Int.zero⟩
def kAxis : Quad4 := ⟨Int.zero, Int.zero, Int.zero, Int.one⟩

def tiltedI : Quad4 := ⟨Int.zero, Int.ofNat 3, Int.ofNat 4, Int.zero⟩
def tiltedJ : Quad4 := ⟨Int.zero, (Int.ofNat 4).neg, Int.ofNat 3, Int.zero⟩

structure OrthogonalFrame (a b c : Quad4) : Prop where
  ab : Eq (a.dot b) Int.zero
  bc : Eq (b.dot c) Int.zero
  ca : Eq (c.dot a) Int.zero

theorem orthogonalFrames :
    And (OrthogonalFrame iAxis jAxis kAxis) (OrthogonalFrame tiltedI tiltedJ kAxis) :=
  ⟨⟨rfl, rfl, rfl⟩, ⟨rfl, rfl, rfl⟩⟩

theorem squaredColumnLengths :
    And (Eq iAxis.normSq 1) (And (Eq jAxis.normSq 1) (And (Eq kAxis.normSq 1)
      (And (Eq tiltedI.normSq 25) (Eq tiltedJ.normSq 25)))) := ⟨rfl, rfl, rfl, rfl, rfl⟩

/-- Each integer row is a Bezout witness for its primitive tilted column. -/
theorem tiltedColumnsPrimitiveWitness :
    And (Eq (tiltedI.y.sub tiltedI.x) Int.one)
        (Eq ((tiltedJ.x.add tiltedJ.y).neg) Int.one) := ⟨rfl, rfl⟩

theorem unitNormalizedDeterminants :
    And (IntRatio.Equivalent (detGram3 iAxis jAxis kAxis) (IntRatio.ofInt Int.one))
        (IntRatio.Equivalent (detGram3 tiltedI tiltedJ kAxis) (IntRatio.ofInt Int.one)) :=
  ⟨rfl, rfl⟩

/-- For two columns in the ij-plane and a third equal to k this is
the oriented determinant in the fixed basis (i,j,k). -/
def orientedVolume (a b : Quad4) := (a.x.mul b.y).sub (a.y.mul b.x)

theorem distinctIntegralVolumes :
    And (Eq (orientedVolume iAxis jAxis) Int.one)
        (Eq (orientedVolume tiltedI tiltedJ) (Int.ofNat 25)) :=
  ⟨rfl, rfl⟩

/-- The integer determinant of the tilted frame vanishes modulo five.
The standard determinant has residue one. -/
theorem moduloFive :
    And (Eq ((orientedVolume iAxis jAxis).natAbs.mod 5) 1)
        (Eq ((orientedVolume tiltedI tiltedJ).natAbs.mod 5) 0) := ⟨rfl, rfl⟩

end Omega.OctantLatticeIndex
