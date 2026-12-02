module
prelude
public import OmegaInit.Data.Nat.Basic

/-! Recovery of finite shell multiplicities from per-line prime-camera counts. -/
noncomputable section
@[expose] public section
namespace Omega.PrimeShellRecovery

structure Counts where
  total : Nat
  rows : List Nat

/-- Read a fixed line once at its first possible shell and twice at higher shells. -/
def encodeStep (copies : Nat) (higher : Counts) : Counts :=
  ⟨copies.add higher.total, .cons (copies.add (higher.total.add higher.total)) higher.rows⟩

def encode (shellCopies : List Nat) : Counts :=
  List.rec ⟨Nat.zero, .nil⟩ (fun copies _ higher => encodeStep copies higher) shellCopies

def decodeStep (observed : Nat) (higher : Counts) : Counts :=
  let copies := observed.sub (higher.total.add higher.total)
  ⟨copies.add higher.total, .cons copies higher.rows⟩

/-- Work down from the highest represented shell, subtracting its known contribution. -/
def decode (observed : List Nat) : Counts :=
  List.rec ⟨Nat.zero, .nil⟩ (fun count _ higher => decodeStep count higher) observed

private theorem subtractHigher (copies : Nat) (higher : Counts) :
    Eq (decodeStep (copies.add (higher.total.add higher.total)) higher)
       ⟨copies.add higher.total, .cons copies higher.rows⟩ :=
  congrArg (fun (n : Nat) => Counts.mk (n.add higher.total) (.cons n higher.rows))
    (Nat.add_sub_cancel copies (higher.total.add higher.total))

/-- Any finite choice of shell copies, including zero entries, is reconstructed. -/
theorem recover (shellCopies : List Nat) :
    Eq (decode (encode shellCopies).rows) ⟨(encode shellCopies).total, shellCopies⟩ :=
  List.rec (motive := fun copies =>
    Eq (decode (encode copies).rows) ⟨(encode copies).total, copies⟩) rfl
    (fun copies tail ih =>
      let higher := (encode tail).total
      (congrArg (decodeStep (copies.add (higher.add higher))) ih).trans
        (subtractHigher copies ⟨higher, tail⟩)) shellCopies

end Omega.PrimeShellRecovery
