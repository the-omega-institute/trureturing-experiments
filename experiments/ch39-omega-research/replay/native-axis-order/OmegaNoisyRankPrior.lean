module
prelude
public import OmegaInit.Prelude

/-! Integer likelihoods for three sorted threshold bits with independent flip probability 1/100. -/
noncomputable section
@[expose] public section

namespace Omega.NoisyRankPrior

inductive Bit where
  | zero | one

structure Word where
  first : Bit
  middle : Bit
  last : Bit

def times (a b c : _root_.Nat) : _root_.Nat := _root_.Nat.mul (_root_.Nat.mul a b) c

def sumFour (a b c d : _root_.Nat) : _root_.Nat :=
  _root_.Nat.add (_root_.Nat.add a b) (_root_.Nat.add c d)

def reverse (y : Word) : Word := ⟨y.last, y.middle, y.first⟩

def channel (clean observed : Bit) : _root_.Nat :=
  Bit.rec (Bit.rec 99 1 observed) (Bit.rec 1 99 observed) clean

def likelihood (clean observed : Word) : _root_.Nat :=
  times (channel clean.first observed.first) (channel clean.middle observed.middle)
    (channel clean.last observed.last)

/-- The forward law has all clean zeros before all clean ones. -/
def forward (zeros ones : _root_.Nat) (y : Word) : _root_.Nat :=
  sumFour
    (_root_.Nat.mul (times zeros zeros zeros) (likelihood ⟨.zero, .zero, .zero⟩ y))
    (times 3 (times zeros zeros ones) (likelihood ⟨.zero, .zero, .one⟩ y))
    (times 3 (times zeros ones ones) (likelihood ⟨.zero, .one, .one⟩ y))
    (_root_.Nat.mul (times ones ones ones) (likelihood ⟨.one, .one, .one⟩ y))

def sumWords (f : Word → _root_.Nat) : _root_.Nat :=
  _root_.Nat.add
    (sumFour (f ⟨.zero,.zero,.zero⟩) (f ⟨.zero,.zero,.one⟩)
      (f ⟨.zero,.one,.zero⟩) (f ⟨.zero,.one,.one⟩))
    (sumFour (f ⟨.one,.zero,.zero⟩) (f ⟨.one,.zero,.one⟩)
      (f ⟨.one,.one,.zero⟩) (f ⟨.one,.one,.one⟩))

def smaller (a b : _root_.Nat) : _root_.Nat := _root_.Nat.sub a (_root_.Nat.sub a b)

/-- Prior weights 1 for forward depth and 300 for reversed depth. -/
def loss (zeros ones : _root_.Nat) : _root_.Nat :=
  sumWords (fun y => smaller (forward zeros ones y) (_root_.Nat.mul 300 (forward zeros ones (reverse y))))

theorem parityMass : Eq (sumWords (forward 16 16)) 32768000000 := rfl
theorem rareMass : Eq (sumWords (forward 29 3)) 32768000000 := rfl
theorem parityLoss : Eq (loss 16 16) 32768000000 := rfl
theorem rareLoss : Eq (loss 29 3) 32760660176 := rfl
theorem priorGap : Eq (loss 16 16) (_root_.Nat.add (loss 29 3) 7339824) := rfl

#print axioms priorGap

end Omega.NoisyRankPrior
