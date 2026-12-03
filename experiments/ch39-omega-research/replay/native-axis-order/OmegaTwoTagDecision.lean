module
prelude
public import OmegaInit.Data.Nat.Basic

/-! Finite depth decisions from two ranked native sign words at zero flip noise. -/
noncomputable section
@[expose] public section

namespace Omega.TwoTagDecision

structure Groups where
  first : _root_.Nat
  middle : _root_.Nat
  last : _root_.Nat

structure Four where
  zz : _root_.Nat
  zo : _root_.Nat
  oz : _root_.Nat
  oo : _root_.Nat

def sum3 (a b c : _root_.Nat) := (a.add b).add c

/-- An ordered pair from distinct groups has two original label orders. -/
def mixedPair (left right : Groups) : _root_.Nat :=
  let same := sum3 (left.first.mul right.first) (left.middle.mul right.middle)
    (left.last.mul right.last)
  let distinct := sum3 (left.first.mul right.middle) (left.first.mul right.last)
    (left.middle.mul right.last)
  same.add (distinct.add distinct)

def forward (ones : Groups) : Four :=
  let zeros : Groups := ⟨(32 : _root_.Nat).sub ones.first, (26 : _root_.Nat).sub ones.middle,
    (6 : _root_.Nat).sub ones.last⟩
  let allZeros := sum3 zeros.first zeros.middle zeros.last
  let allOnes := sum3 ones.first ones.middle ones.last
  ⟨allZeros.mul allZeros, mixedPair zeros ones, mixedPair ones zeros, allOnes.mul allOnes⟩

def reverse (v : Four) : Four := ⟨v.zz, v.oz, v.zo, v.oo⟩
def middleTag := forward ⟨0, 1, 0⟩
def outerTag := forward ⟨1, 0, 1⟩

def scale (w : _root_.Nat) (v : Four) : Four :=
  ⟨w.mul v.zz, w.mul v.zo, w.mul v.oz, w.mul v.oo⟩

def smaller (a b : _root_.Nat) := a.sub (a.sub b)

def loss (f r : _root_.Nat) (v : Four) : _root_.Nat :=
  let a := scale f v
  let b := scale r (reverse v)
  ((smaller a.zz b.zz).add (smaller a.zo b.zo)).add
    ((smaller a.oz b.oz).add (smaller a.oo b.oo))

def eventMass (v w : Four) : _root_.Nat :=
  ((v.zz.mul w.zz).add (v.zo.mul w.zo)).add ((v.oz.mul w.oz).add (v.oo.mul w.oo))

theorem middleCounts : Eq middleTag ⟨3969, 89, 37, 1⟩ := rfl
theorem outerCounts : Eq outerTag ⟨3844, 150, 98, 4⟩ := rfl
theorem equalPrior : Eq (loss 1 1 middleTag) (loss 1 1 outerTag) := rfl
theorem priorGap : Eq (loss 49 75 outerTag) ((loss 49 75 middleTag).add 1586) := rfl

/-- Every event randomized from the outer tag satisfies the same likelihood bound. -/
theorem outerEventBound (w : Four) :
    Nat.le (eventMass (scale 49 outerTag) w) (eventMass (scale 75 (reverse outerTag)) w) :=
  Nat.add_le_add
    (Nat.add_le_add
      (Nat.mul_le_mul_right w.zz (Nat.le_of_ble_eq_true rfl))
      (Nat.mul_le_mul_right w.zo (Nat.le_of_ble_eq_true rfl)))
    (Nat.add_le_add
      (Nat.mul_le_mul_right w.oz (Nat.le_of_ble_eq_true rfl))
      (Nat.mul_le_mul_right w.oo (Nat.le_of_ble_eq_true rfl)))

/-- With any positive common denominator, both state masses for the middle tag's
favored pair cannot be obtained from one outer-tag event. -/
theorem noRationalEvent (w : Four) (den : _root_.Nat) (pos : Nat.lt 0 den)
    (hf : Eq (eventMass (scale 49 outerTag) w) (((scale 49 middleTag).zo).mul den))
    (hr : Eq (eventMass (scale 75 (reverse outerTag)) w) (((scale 75 (reverse middleTag)).zo).mul den)) :
    False :=
  have bound : Nat.le (((scale 49 middleTag).zo).mul den)
      (((scale 75 (reverse middleTag)).zo).mul den) :=
    Eq.subst (motive := Nat.le (((scale 49 middleTag).zo).mul den)) hr
      (Eq.subst (motive := fun t => Nat.le t (eventMass (scale 75 (reverse outerTag)) w))
        hf (outerEventBound w))
  have strict : Nat.lt (((scale 75 (reverse middleTag)).zo).mul den)
      (((scale 49 middleTag).zo).mul den) :=
    Nat.mul_lt_mul_of_pos_right (Nat.le_of_ble_eq_true rfl) pos
  Nat.not_le_of_lt strict bound

#print axioms noRationalEvent

end Omega.TwoTagDecision
