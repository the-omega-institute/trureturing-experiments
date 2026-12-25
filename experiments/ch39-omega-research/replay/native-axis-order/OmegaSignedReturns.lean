module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.HurwitzTransitions.SignedReturns
open _root_.Omega.Bool
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- Scalar coordinate units contribute ±1, the other 22 states contribute zero. -/
def scalarWeight (state : State) : Int :=
  State.rec (fun a b => Axis.rec (signed b Int.one) Int.zero Int.zero Int.zero a)
    (fun _ _ => Int.zero) state

/-- A half-integer state contributes the sign of its scalar, a coordinate unit zero. -/
def halfWeight (state : State) : Int :=
  State.rec (fun _ _ => Int.zero) (fun b _ => signed b Int.one) state

def sumSignedBit (f : Bool → Int) : Int := (f false).add (f true)

def successorSum (weight : State → Int) (state : State) : Int :=
  sumSignedBit fun i => sumSignedBit fun j => sumSignedBit fun k => weight (next state ⟨i,j,k⟩)

private structure Pair where
  scalar : Int
  half : Int

private def observed (s : State) : Pair := ⟨successorSum scalarWeight s,successorSum halfWeight s⟩
private def predicted (s : State) : Pair := ⟨halfWeight s,((Int.ofNat eight).mul (scalarWeight s)).add
  ((Int.ofNat two).mul (halfWeight s))⟩

private structure Both (α : Type) where
  off : α
  on : α

private def both {α : Type} (f : Bool → α) : Both α := ⟨f false,f true⟩

private theorem atBit {α : Type} {f g : Bool → α}
    (h : Eq (both f) (both g)) (b : Bool) : Eq (f b) (g b) :=
  Bool.rec (motive := fun b => Eq (f b) (g b)) (congrArg Both.off h) (congrArg Both.on h) b

/-- The two signed successor sums at each of the 24 exact Hamilton states. -/
theorem signed_transition (s : State) :
    And (Eq (successorSum scalarWeight s) (halfWeight s))
      (Eq (successorSum halfWeight s) (((Int.ofNat eight).mul (scalarWeight s)).add
        ((Int.ofNat two).mul (halfWeight s)))) :=
  let all : ∀ u : State, Eq (observed u) (predicted u) := fun u =>
    State.rec (motive := fun v => Eq (observed v) (predicted v))
      (fun axis => Axis.rec (motive := fun a => ∀ b : Bool, Eq (observed (.axis a b)) (predicted (.axis a b)))
        (fun b => Bool.rec (motive := fun z => Eq (observed (.axis .scalar z)) (predicted (.axis .scalar z))) rfl rfl b)
        (fun b => Bool.rec (motive := fun z => Eq (observed (.axis .i z)) (predicted (.axis .i z))) rfl rfl b)
        (fun b => Bool.rec (motive := fun z => Eq (observed (.axis .j z)) (predicted (.axis .j z))) rfl rfl b)
        (fun b => Bool.rec (motive := fun z => Eq (observed (.axis .k z)) (predicted (.axis .k z))) rfl rfl b) axis)
      (fun b t =>
        let cert : Eq (both fun c => both fun x => both fun y => both fun z => observed (.half c ⟨x,y,z⟩))
                      (both fun c => both fun x => both fun y => both fun z => predicted (.half c ⟨x,y,z⟩)) := rfl
        atBit (atBit (atBit (atBit cert b) t.x) t.y) t.z) u
  ⟨congrArg Pair.scalar (all s),congrArg Pair.half (all s)⟩

structure Population where
  scalar : Int
  half : Int

def advanceSigned (p : Population) : Population :=
  ⟨p.half,((Int.ofNat eight).mul p.scalar).add ((Int.ofNat two).mul p.half)⟩

def signedWords (k : Nat) : Population :=
  Nat.rec ⟨Int.one,Int.zero⟩ (fun _ previous => advanceSigned previous) k

private theorem transfer (p : Population) :
    let h := p.half
    let e := p.scalar
    let v := advanceSigned p
    And (Eq ((v.half).add ((Int.ofNat two).mul v.scalar))
      ((Int.ofNat four).mul (h.add ((Int.ofNat two).mul e))))
        (Eq (v.half.sub ((Int.ofNat four).mul v.scalar))
      ((Int.ofNat two).neg.mul (h.sub ((Int.ofNat four).mul e)))) :=
  let H := Expr.var Nat.zero
  let E := Expr.var Nat.zero.succ
  let T := Expr.one.double
  let F := T.double
  let V := (F.double.mul E).add (T.mul H)
  let values := Values.cons p.half (.cons p.scalar .nil)
  ⟨(V.add (T.mul H)).sound (F.mul (H.add (T.mul E))) values rfl,
   (V.sub (F.mul H)).sound (T.neg.mul (H.sub (F.mul E))) values rfl⟩

/-- Closed signed-count identities valid at every word depth, including zero. -/
theorem signed_word_counts (k : Nat) :
    let p := signedWords k
    And (Eq (p.half.add ((Int.ofNat two).mul p.scalar))
       ((intPower (Int.ofNat four) k).mul (Int.ofNat two)))
        (Eq (p.half.sub ((Int.ofNat four).mul p.scalar))
       ((intPower (Int.ofNat two).neg k).mul (Int.ofNat four).neg)) :=
  Nat.rec (motive := fun n =>
    let p := signedWords n
    And (Eq (p.half.add ((Int.ofNat two).mul p.scalar)) ((intPower (Int.ofNat four) n).mul (Int.ofNat two)))
        (Eq (p.half.sub ((Int.ofNat four).mul p.scalar)) ((intPower (Int.ofNat two).neg n).mul (Int.ofNat four).neg)))
   ⟨rfl,rfl⟩
   (fun n ih =>
    let tr := transfer (signedWords n)
    ⟨tr.left.trans ((congrArg (Int.ofNat four).mul ih.left).trans
        (Int.mul_assoc (Int.ofNat four) (intPower (Int.ofNat four) n) (Int.ofNat two)).symm),
     tr.right.trans ((congrArg (Int.ofNat two).neg.mul ih.right).trans
        (Int.mul_assoc (Int.ofNat two).neg (intPower (Int.ofNat two).neg n) (Int.ofNat four).neg).symm)⟩)
   k

end Omega.HurwitzTransitions.SignedReturns
