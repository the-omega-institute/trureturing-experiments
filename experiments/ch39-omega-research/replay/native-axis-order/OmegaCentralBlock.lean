module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.Cayley3D.Matrix

/-! Two ordered central octant frames and their integral inverse numerator. -/
noncomputable section
@[expose] public section

namespace Omega.OctantCentralBlock

set_option allowUnsafeReducibility true
attribute [local semireducible] Nat.add Nat.mul Int.subNatNat
set_option maxRecDepth 16000

def symmetricBlock (diag off : Int) : Mat3 :=
  ⟨⟨diag, off, off⟩, ⟨off, diag, off⟩, ⟨off, off, diag⟩⟩

/-- The ordered columns (b+c,c+a,a+b) in the root basis. -/
def center : Mat3 := symmetricBlock Int.zero Int.one

def frame : Mat3 := (center.mul center).mul center

def three : Int := Int.one.add Int.two
def seven : Int := (three.mul Int.two).add Int.one
def twentyOne : Int := three.mul seven
def sixtyFour : Int := (seven.add Int.one).mul (seven.add Int.one)

theorem two_frames :
    Eq (frame.mul frame) (symmetricBlock (twentyOne.add Int.one) twentyOne) := rfl

private theorem inverse_entries :
    Eq ((symmetricBlock (sixtyFour.sub twentyOne) twentyOne.neg).mul (frame.mul frame))
       (Mat3.diagonal sixtyFour) := rfl

/-- Multiplying by the integer inverse numerator yields 64 times the identity. -/
theorem inverse_numerator :
    Eq ((symmetricBlock (sixtyFour.sub twentyOne) twentyOne.neg).mul (frame.mul frame))
       (Mat3.diagonal sixtyFour) := inverse_entries

end Omega.OctantCentralBlock
