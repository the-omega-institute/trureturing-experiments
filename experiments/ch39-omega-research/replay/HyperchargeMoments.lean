module
prelude
import all OmegaInit.Prelude
import all OmegaInit.Data.Int.Basic
import all OmegaInit.Data.Int.Lemmas
import all OmegaMath.Data.Int

noncomputable section
namespace Omega.ClockProbe.HyperchargeMoments

set_option maxRecDepth 100000
set_option maxHeartbeats 2000000
set_option allowUnsafeReducibility true in
attribute [local reducible] Omega.Int.subNatNat

private abbrev three := Int.two.add Int.one
private abbrev four := Int.two.mul Int.two
private abbrev six := three.mul Int.two
private abbrev five := four.add Int.one
private abbrev charges (f : Int → Int) :=
  ((((three.mul (f (Int.zero.sub Int.two))).add (Int.two.mul (f three))).add
    (three.mul (f four))).add (six.mul (f (Int.zero.sub Int.one)))).add
    (f (Int.zero.sub six))
private abbrev cube (x : Int) := (x.mul x).mul x
private abbrev fifth (x : Int) := ((cube x).mul x).mul x
private abbrev eight := four.mul Int.two
private abbrev magnitude := ((six.mul six).mul (three.mul five)).mul eight

private theorem chargeTrace : Eq (charges (fun x => x)) Int.zero := rfl
private theorem cubicCancellation : Eq (charges cube) Int.zero := rfl
private theorem quinticCharge : Eq (charges fifth) (Int.zero.sub magnitude) := rfl

#print axioms chargeTrace
#print axioms cubicCancellation
#print axioms quinticCharge
end Omega.ClockProbe.HyperchargeMoments
