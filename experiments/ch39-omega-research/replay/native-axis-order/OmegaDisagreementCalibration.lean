module
prelude
public import OmegaInit.Data.Nat.Basic

/-! A constant tag under two flips with equal marginals one third.
The calibration reports whether the two bits of one fresh mask disagree.
The fresh mask is independent of the signal. Its two bits may be dependent. -/
noncomputable section
@[expose] public section

namespace Omega.DisagreementCalibration

structure Mass where
  zz : _root_.Nat
  zo : _root_.Nat
  oz : _root_.Nat
  oo : _root_.Nat

def add (x y : Mass) : Mass :=
  ⟨x.zz.add y.zz, x.zo.add y.zo, x.oz.add y.oz, x.oo.add y.oo⟩

def scale (n : _root_.Nat) (x : Mass) : Mass :=
  ⟨n.mul x.zz, n.mul x.zo, n.mul x.oz, n.mul x.oo⟩

def total (x : Mass) := (x.zz.add x.zo).add (x.oz.add x.oo)

def absDiff (x y : _root_.Nat) := (x.sub y).add (y.sub x)

def distanceNumerator (x y : Mass) :=
  ((absDiff x.zz y.zz).add (absDiff x.zo y.zo)).add
    ((absDiff x.oz y.oz).add (absDiff x.oo y.oo))

/-- Use six out of twenty-four tickets for the unqueried branch. -/
def idle : Mass := ⟨4, 1, 1, 0⟩

/-- Use the remaining eighteen tickets for a disagreement-bit query. -/
def onAgreement : Mass := ⟨12, 0, 0, 6⟩
def onDisagreement : Mass := ⟨0, 9, 9, 0⟩

def givenAgreement := add idle onAgreement
def givenDisagreement := add idle onDisagreement

/-- At zero disagreement the masked constant-zero pair has law (2,0,0,1)/3. -/
def targetLow : Mass := scale 24 ⟨2, 0, 0, 1⟩
/-- At two-thirds disagreement its law is (1,1,1,0)/3. -/
def targetHigh : Mass := scale 24 ⟨1, 1, 1, 0⟩

def outputLow := scale 3 givenAgreement
def outputHigh := add givenAgreement (scale 2 givenDisagreement)

theorem branchMasses :
    And (Eq (total idle) 6)
      (And (Eq (total onAgreement) 18) (Eq (total onDisagreement) 18)) :=
  ⟨rfl, rfl, rfl⟩

theorem endpointMasses :
    And (Eq outputLow ⟨48, 3, 3, 18⟩) (Eq outputHigh ⟨24, 21, 21, 6⟩) :=
  ⟨rfl, rfl⟩

/-- Both laws use 72 tickets, giving TV = 12/(2*72) = 1/12 at both endpoints. -/
theorem endpointDeviation :
    And (Eq (distanceNumerator targetLow outputLow) 12)
        (Eq (distanceNumerator targetHigh outputHigh) 12) :=
  ⟨rfl, rfl⟩

/-- The common masses couple sixty-six of the seventy-two tickets identically. -/
def commonLow : Mass := ⟨48, 0, 0, 18⟩
def commonHigh : Mass := ⟨24, 21, 21, 0⟩

structure Below (a b : Mass) : Prop where
  zz : Nat.le a.zz b.zz
  zo : Nat.le a.zo b.zo
  oz : Nat.le a.oz b.oz
  oo : Nat.le a.oo b.oo

def mix (l h : _root_.Nat) (a b : Mass) := add (scale l a) (scale h b)

theorem mixBelow (l h : _root_.Nat) {a b c d : Mass} (ha : Below a c) (hb : Below b d) :
    Below (mix l h a b) (mix l h c d) :=
  let weighted {i j k m : _root_.Nat} (p : Nat.le i j) (q : Nat.le k m) :
      Nat.le ((l.mul i).add (h.mul k)) ((l.mul j).add (h.mul m)) :=
    Nat.add_le_add (Nat.mul_le_mul_left l p) (Nat.mul_le_mul_left h q)
  ⟨weighted ha.zz hb.zz, weighted ha.zo hb.zo, weighted ha.oz hb.oz, weighted ha.oo hb.oo⟩

theorem commonInBoth (l h : _root_.Nat) :
    And (Below (mix l h commonLow commonHigh) (mix l h targetLow targetHigh))
        (Below (mix l h commonLow commonHigh) (mix l h outputLow outputHigh)) :=
  ⟨mixBelow l h
      ⟨Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl,
       Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl⟩
      ⟨Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl,
       Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl⟩,
   mixBelow l h
      ⟨Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl,
       Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl⟩
      ⟨Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl,
       Nat.le_of_ble_eq_true rfl, Nat.le_of_ble_eq_true rfl⟩⟩

theorem commonTicketCount (l h : _root_.Nat) :
    Eq ((l.mul (total commonLow)).add (h.mul (total commonHigh))) ((l.add h).mul 66) :=
  (Nat.add_mul l h 66).symm

/-- Let x/d and y/d be the conditional probabilities of output 11 when the
calibration bit reports agreement and disagreement. At the lower endpoint
either x/d is at most 1/4 (target 1/3), or at the upper endpoint the
simulator has at least 1/12 on 11 (target zero). -/
theorem rationalEventObstruction (d x y : _root_.Nat) :
    Or (Nat.le ((4 : _root_.Nat).mul x) d)
       (Nat.le d ((4 : _root_.Nat).mul (x.add ((2 : _root_.Nat).mul y)))) :=
  (Nat.le_total ((4 : _root_.Nat).mul x) d).elim
    (fun h => Or.inl h)
    (fun h => Or.inr (Nat.le_trans h
      (Nat.mul_le_mul_left 4 (Nat.le_add_right x ((2 : _root_.Nat).mul y)))))

end Omega.DisagreementCalibration
