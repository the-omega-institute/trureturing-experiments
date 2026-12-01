module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaUndoWord

noncomputable section
@[expose] public section
namespace Omega.NativePrimeDilation
open Geometry.BargmannGram (Quad4)
open NativeUndoWord (Leg Reaches)

def two := Nat.one.succ
def three := two.succ
def five := three.add two
def ten := five.add five
def o := Int.one
def z := Int.zero
def p := Int.ofNat
def target := Quad4.mk o (p two) (p two) (p two)
def initial := Quad4.mk z z z o.neg
def iTwo : Leg := ⟨Quad4.mk o (p two) z z, Nat.succ_ne_zero _⟩
def jThree : Leg := ⟨Quad4.mk (p two) z (p three) z, Nat.succ_ne_zero _⟩
def iOne : Leg := ⟨Quad4.mk o o z z, Nat.succ_ne_zero _⟩
def jTwo : Leg := ⟨Quad4.mk o z (p two) z, Nat.succ_ne_zero _⟩

def undo : SnocList Leg :=
  (((((SnocList.empty.pushBack iOne).pushBack jTwo).pushBack iOne).pushBack jThree).pushBack iTwo)

set_option maxRecDepth 24000 in
set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem fiveTickUndoAtTen :
    Reaches undo (Quad4.scale (p ten) target) initial :=
  (NativeUndoWord.reaches_iff undo (Quad4.scale (p ten) target) initial).mpr rfl

end Omega.NativePrimeDilation
