module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaNativeAxisTriples
public import OmegaMath.Ternion.Heap.Core

noncomputable section
@[expose] public section
namespace Omega.ClockParity
open NativeAxisTriples

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- The previous axis, the latest axis and the remaining coordinate axis. -/
inductive Frame where
  | ijk | ikj | jik | jki | kij | kji

def first (f : Frame) : Axis := Frame.rec .i .i .j .j .k .k f
def second (f : Frame) : Axis := Frame.rec .j .k .i .k .i .j f
def missing (f : Frame) : Axis := Frame.rec .k .j .k .i .j .i f

def advance (f : Frame) (back : Bool) : Frame :=
  Bool.rec (Frame.rec .jki .kji .ikj .kij .ijk .jik f)
    (Frame.rec .jik .kij .ijk .kji .ikj .jki f) back

def block (f : Frame) (u v : Bool) : Frame := advance (advance f u) v

def sign (f : Frame) : Int :=
  let minusOne := Int.negSucc Nat.zero
  Frame.rec minusOne Int.one Int.one minusOne minusOne Int.one f

private theorem signedPair (f : Frame) :
    Eq ((coordinate (second f)).mul (coordinate (first f)))
       (Quaternion.scale (sign f) (coordinate (missing f))) :=
  Frame.rec (motive := fun g => Eq ((coordinate (second g)).mul (coordinate (first g)))
    (Quaternion.scale (sign g) (coordinate (missing g)))) rfl rfl rfl rfl rfl rfl f

/-- Each ordered coordinate pair acts on the actual representative by the signed missing axis. -/
theorem signedUpdate (f : Frame) (q : Quaternion) :
    Eq ((coordinate (second f)).mul ((coordinate (first f)).mul q))
       (Quaternion.scale (sign f) ((coordinate (missing f)).mul q)) :=
  (Quaternion.mul_assoc _ _ _).symm.trans ((congrArg (fun u : Quaternion => u.mul q)
    (signedPair f)).trans (Quaternion.scale_mul_left _ _ _))

private theorem coordinateNonzero (a : Axis) : (coordinate a).Nonzero :=
  let h : Eq (coordinate a).normSq (Nat.succ Nat.zero) :=
    Axis.rec (motive := fun x => Eq (coordinate x).normSq (Nat.succ Nat.zero)) rfl rfl rfl a
  Quaternion.nonzero_of_normSq_ne_zero (fun e => Nat.succ_ne_zero Nat.zero (h.symm.trans e))

theorem pairedRay (f : Frame) (q : Quaternion) (hq : q.Nonzero) :
    Ternion.RayEquiv ((coordinate (second f)).mul ((coordinate (first f)).mul q))
      ((coordinate (missing f)).mul q) :=
  let h : Not (Eq (sign f) Int.zero) := Frame.rec (motive := fun g => Not (Eq (sign g) Int.zero))
    (Int.negSucc_ne_zero _) Ternion.int_one_ne_zero Ternion.int_one_ne_zero
    (Int.negSucc_ne_zero _) (Int.negSucc_ne_zero _) Ternion.int_one_ne_zero f
  let target := (coordinate (missing f)).mul q
  let scaleRay := Ternion.ray_scale target (Quaternion.nonzero_mul (coordinateNonzero _) hq) (sign f) h
  @Eq.rec Quaternion _ (fun z _ => Ternion.RayEquiv z target) scaleRay _ (signedUpdate f q).symm

def xorBit (a b : Bool) : Bool := Bool.rec b b.not a

private structure FrameTable (α : Type) where
  ijk : α
  ikj : α
  jik : α
  jki : α
  kij : α
  kji : α

private def frames {α : Type} (p : Frame → α) : FrameTable α :=
  ⟨p .ijk, p .ikj, p .jik, p .jki, p .kij, p .kji⟩

private theorem atFrame {α : Type} {p q : Frame → α}
    (h : Eq (frames p) (frames q)) (f : Frame) : Eq (p f) (q f) :=
  Frame.rec (motive := fun g => Eq (p g) (q g))
    (congrArg FrameTable.ijk h) (congrArg FrameTable.ikj h) (congrArg FrameTable.jik h)
    (congrArg FrameTable.jki h) (congrArg FrameTable.kij h) (congrArg FrameTable.kji h) f

private structure BitPairTable (α : Type) where
  ff : α
  ft : α
  tf : α
  tt : α

private def bitPairs {α : Type} (p : Bool → Bool → α) : BitPairTable α :=
  ⟨p .false .false, p .false .true, p .true .false, p .true .true⟩

private theorem atBits {α : Type} {p q : Bool → Bool → α}
    (h : Eq (bitPairs p) (bitPairs q)) (u v : Bool) : Eq (p u v) (q u v) :=
  Bool.rec (motive := fun b => Eq (p b v) (q b v))
    (Bool.rec (motive := fun b => Eq (p .false b) (q .false b))
      (congrArg BitPairTable.ff h) (congrArg BitPairTable.ft h) v)
    (Bool.rec (motive := fun b => Eq (p .true b) (q .true b))
      (congrArg BitPairTable.tf h) (congrArg BitPairTable.tt h) v) u

theorem nextRepeat (f : Frame) (u v : Bool) :
    Eq (sameAxis (missing f) (missing (block f u v))) (u.and v) :=
  let p := fun g a b => sameAxis (missing g) (missing (block g a b))
  let q := fun (_ : Frame) (a b : Bool) => a.and b
  let h := atFrame (p := fun g => bitPairs (p g)) (q := fun g => bitPairs (q g)) rfl f
  atBits (p := p f) (q := q f) h u v

/-- In a three-tick window with distinct neighbors the paired return bit is the indicated XOR. -/
theorem coarseReturn (f : Frame) (u v w z : Bool) :
    let allowed := (u.and v).not.and (w.and z).not
    Eq (allowed.and (sameAxis (missing f) (missing (block (block f u v) w z))))
       (allowed.and (xorBit u z)) :=
  let valid := fun (a b c d : Bool) => (a.and b).not.and (c.and d).not
  let p := fun g a b c d =>
    (valid a b c d).and (sameAxis (missing g) (missing (block (block g a b) c d)))
  let q := fun (_ : Frame) a b c d => (valid a b c d).and (xorBit a d)
  let rows := fun g a b => bitPairs (p g a b)
  let expected := fun g a b => bitPairs (q g a b)
  let h := atFrame (p := fun g => bitPairs (rows g)) (q := fun g => bitPairs (expected g)) rfl f
  atBits (p := p f u v) (q := q f u v) (atBits (p := rows f) (q := expected f) h u v) w z

end Omega.ClockParity
