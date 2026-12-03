prelude
import OmegaMath.Algebra.FiniteDifferences

namespace Ch39Prime19FourthDifference
open Omega
open Omega.FiniteDifferences
open Omega.Polynomial

noncomputable section

variable {A : Type} {rel : A → A → Prop}
variable (r : CommRingOps A rel) (law : r.Laws)
include law

/-- A cubic background in an affine coordinate. -/
def cubicBackground (c0 c1 c2 c3 x h : A) : Nat → A := fun j =>
  r.add c0 (r.add
    (r.mul c1 (r.powNat (affine r x h j) 1))
    (r.add (r.mul c2 (r.powNat (affine r x h j) 2))
      (r.mul c3 (r.powNat (affine r x h j) 3))))

/-- Five readings, zero-extended for evaluation as an Omega sequence. -/
def readings (y0 y1 y2 y3 y4 : A) : Nat → A
  | 0 => y0
  | 1 => y1
  | 2 => y2
  | 3 => y3
  | 4 => y4
  | _ => r.zero

def cube (x : A) : A := r.mul x (r.mul x x)

def four : A := r.add (r.add r.one r.one) (r.add r.one r.one)

/-- The last two samples are the cubic evaluated at q and q+h. -/
def onset (a q h : A) : Nat → A :=
  readings r r.zero r.zero r.zero (r.mul a (cube r q)) (r.mul a (cube r (r.add q h)))

def signal (c0 c1 c2 c3 a x q h : A) : Nat → A :=
  fun j => r.add (cubicBackground r c0 c1 c2 c3 x h j) (onset r a q h j)

/-- Four differences annihilate every cubic background. -/
theorem cubicBackground_fourth (c0 c1 c2 c3 x h : A) (l : Nat) :
    r.eqv (iterDiff r 4 (cubicBackground r c0 c1 c2 c3 x h) l) r.zero := by
  let u := affine r x h
  let f0 : Nat → A := fun _ => c0
  let f1 : Nat → A := fun j => r.mul c1 (r.powNat (u j) 1)
  let f2 : Nat → A := fun j => r.mul c2 (r.powNat (u j) 2)
  let f3 : Nat → A := fun j => r.mul c3 (r.powNat (u j) 3)
  have hu : ∀ j, r.eqv (u j.succ) (r.add (u j) h) :=
    fun j => affine_succ r law x h j
  have h3 : ∀ j, r.eqv (iterDiff r 4 (fun k => r.powNat (u k) 3) j) r.zero :=
    fun j => annihilation_affine_pow r law u h hu 3 j
  have h2' : ∀ j, r.eqv (iterDiff r 3 (fun k => r.powNat (u k) 2) j) r.zero :=
    fun j => annihilation_affine_pow r law u h hu 2 j
  have h2 : ∀ j, r.eqv (iterDiff r 4 (fun k => r.powNat (u k) 2) j) r.zero :=
    fun j => annihilation_succ r law 3 (fun k => r.powNat (u k) 2) h2' j
  have h1' : ∀ j, r.eqv (iterDiff r 2 (fun k => r.powNat (u k) 1) j) r.zero :=
    fun j => annihilation_affine_pow r law u h hu 1 j
  have h1'' : ∀ j, r.eqv (iterDiff r 3 (fun k => r.powNat (u k) 1) j) r.zero :=
    fun j => annihilation_succ r law 2 (fun k => r.powNat (u k) 1) h1' j
  have h1 : ∀ j, r.eqv (iterDiff r 4 (fun k => r.powNat (u k) 1) j) r.zero :=
    fun j => annihilation_succ r law 3 (fun k => r.powNat (u k) 1) h1'' j
  have h0a : ∀ j, r.eqv (iterDiff r 1 f0 j) r.zero :=
    fun j => by
      change r.eqv (difference r f0 j) r.zero
      exact difference_constant r law c0 j
  have h0b : ∀ j, r.eqv (iterDiff r 2 f0 j) r.zero :=
    fun j => annihilation_succ r law 1 f0 h0a j
  have h0c : ∀ j, r.eqv (iterDiff r 3 f0 j) r.zero :=
    fun j => annihilation_succ r law 2 f0 h0b j
  have h0 : ∀ j, r.eqv (iterDiff r 4 f0 j) r.zero :=
    fun j => annihilation_succ r law 3 f0 h0c j
  have t1 : ∀ j, r.eqv (iterDiff r 4 f1 j) r.zero :=
    fun j => law.trans (iterDiff_scale r law 4 c1 (fun k => r.powNat (u k) 1) j)
      (law.trans (law.mul_congr (law.refl c1) (h1 j)) (law.mul_zero c1))
  have t2 : ∀ j, r.eqv (iterDiff r 4 f2 j) r.zero :=
    fun j => law.trans (iterDiff_scale r law 4 c2 (fun k => r.powNat (u k) 2) j)
      (law.trans (law.mul_congr (law.refl c2) (h2 j)) (law.mul_zero c2))
  have t3 : ∀ j, r.eqv (iterDiff r 4 f3 j) r.zero :=
    fun j => law.trans (iterDiff_scale r law 4 c3 (fun k => r.powNat (u k) 3) j)
      (law.trans (law.mul_congr (law.refl c3) (h3 j)) (law.mul_zero c3))
  change r.eqv (iterDiff r 4 (fun j => r.add (f0 j) (r.add (f1 j) (r.add (f2 j) (f3 j)))) l) r.zero
  have h23 : ∀ j, r.eqv (iterDiff r 4 (fun k => r.add (f2 k) (f3 k)) j) r.zero :=
    fun j => law.trans (iterDiff_add r law 4 f2 f3 j)
      (law.trans (law.add_congr (t2 j) (t3 j)) (law.add_zero r.zero))
  have h123 : ∀ j, r.eqv (iterDiff r 4 (fun k => r.add (f1 k) (r.add (f2 k) (f3 k))) j) r.zero :=
    fun j => law.trans (iterDiff_add r law 4 f1 (fun k => r.add (f2 k) (f3 k)) j)
      (law.trans (law.add_congr (t1 j) (h23 j)) (law.add_zero r.zero))
  exact law.trans (iterDiff_add r law 4 f0 (fun j => r.add (f1 j) (r.add (f2 j) (f3 j))) l)
    (law.trans (law.add_congr (h0 l) (h123 l)) (law.add_zero r.zero))



/-- The displayed stencil is exactly Omega's fourth difference. The five
variables stand for the five readings in increasing bandwidth order. -/
theorem stencil (f : Nat → A) (l : Nat) :
    r.eqv (iterDiff r 4 f l)
      (r.add (r.sub (f l) (r.mul (four r) (f l.succ)))
        (r.add
          (r.mul (r.add (four r) (r.add r.one r.one)) (f l.succ.succ))
          (r.sub (f l.succ.succ.succ.succ) (r.mul (four r) (f l.succ.succ.succ))))) := by
  let vars := Variables.cons (f l) (.cons (f l.succ) (.cons (f l.succ.succ)
    (.cons (f l.succ.succ.succ) (.cons (f l.succ.succ.succ.succ) (Variables.nil r)))))
  let diff2 := fun a b c : Expr => (a.sub b).sub (b.sub c)
  let diff3 := fun a b c d : Expr => (diff2 a b c).sub (diff2 b c d)
  let two := Expr.add .one .one
  let k := two.add two
  exact Omega.Polynomial.prove r law vars
    ((diff3 e0 e1 e2 e3).sub (diff3 e1 e2 e3 e4))
    (.add (.sub e0 (.mul k e1)) (.add (.mul (.add k two) e2) (.sub e4 (.mul k e3)))) rfl

/-- With the first three readings clipped to zero, the fourth difference
depends only on the two readings to their right. -/
theorem onset_fourth (a q h : A) :
    r.eqv (iterDiff r 4 (onset r a q h) 0)
      (r.mul a (r.sub (cube r (r.add q h)) (r.mul (four r) (cube r q)))) := by
  let vars := Variables.cons a (.cons q (.cons h (Variables.nil r)))
  let two := Expr.add .one .one
  let k := two.add two
  let cb := fun t : Expr => t.mul (t.mul t)
  exact law.trans (stencil r law (onset r a q h) 0)
    (Omega.Polynomial.prove r law vars
      (.add (.sub .zero (.mul k .zero))
        (.add (.mul (.add k two) .zero)
          (.sub (.mul e0 (cb (.add e1 e2))) (.mul k (.mul e0 (cb e1))))))
      (.mul e0 (.sub (cb (.add e1 e2)) (.mul k (cb e1)))) rfl)

/-- The translation x is the leftmost bandwidth. If the contact lies between
samples 2 and 3 and q is the excess of sample 3 over the contact, this
is the fourth difference of the weighted signal. -/
theorem signal_fourth (c0 c1 c2 c3 a x q h : A) :
    r.eqv (iterDiff r 4 (signal r c0 c1 c2 c3 a x q h) 0)
      (r.mul a (r.sub (cube r (r.add q h)) (r.mul (four r) (cube r q)))) :=
  law.trans
    (iterDiff_add r law 4 (cubicBackground r c0 c1 c2 c3 x h) (onset r a q h) 0)
    (law.trans (law.add_congr (cubicBackground_fourth r law c0 c1 c2 c3 x h 0)
      (onset_fourth r law a q h)) (law.zero_add _))

/-- With the middle bandwidth equal to the contact, the offsets are
-2h, -h, 0, h, 2h and q=h. -/
theorem centered_fourth (c0 c1 c2 c3 a x h : A) :
    r.eqv (iterDiff r 4 (signal r c0 c1 c2 c3 a x h h) 0)
      (r.mul (four r) (r.mul a (cube r h))) := by
  let vars := Variables.cons a (.cons h (Variables.nil r))
  let two := Expr.add .one .one
  let k := two.add two
  let cb := fun t : Expr => t.mul (t.mul t)
  exact law.trans (signal_fourth r law c0 c1 c2 c3 a x h h)
    (Omega.Polynomial.prove r law vars
      (.mul e0 (.sub (cb (.add e1 e1)) (.mul k (cb e1))))
      (.mul k (.mul e0 (cb e1))) rfl)

end

noncomputable section

private abbrev RatRing := rationalRing

private theorem ratio_zero_num (v : FiniteRatio)
    (hv : v.Equivalent FiniteRatio.zero) : v.num = Int.zero := by
  change (v.num.mul Int.one) = (Int.zero.mul (IntRatio.denominator v.denPred)) at hv
  exact (Int.mul_one v.num).symm.trans
    (hv.trans (Int.zero_mul (IntRatio.denominator v.denPred)))

/-- The normalized rational stencil has response 4 for any cubic background. -/
theorem normalized_response (c0 c1 c2 c3 : FiniteRatio) :
    (iterDiff RatRing 4
      (signal RatRing c0 c1 c2 c3 FiniteRatio.one
        (FiniteRatio.ofInt (Int.neg Int.two)) FiniteRatio.one FiniteRatio.one) 0).Equivalent
      (FiniteRatio.ofInt (Int.ofNat 4)) :=
  rationalRingLaws.trans (centered_fourth RatRing rationalRingLaws c0 c1 c2 c3
    FiniteRatio.one (FiniteRatio.ofInt (Int.neg Int.two)) FiniteRatio.one) rfl

/-- For rational samples the centered response is nonzero whenever the
amplitude and spacing are nonzero. -/
theorem centered_nonzero (c0 c1 c2 c3 a x h : FiniteRatio)
    (ha : Not (a.num = Int.zero)) (hh : Not (h.num = Int.zero)) :
    Not ((iterDiff RatRing 4 (signal RatRing c0 c1 c2 c3 a x h h) 0).Equivalent
      FiniteRatio.zero) := by
  intro hz
  have hResult := centered_fourth RatRing rationalRingLaws c0 c1 c2 c3 a x h
  have hzResult := rationalRingLaws.trans (rationalRingLaws.symm hResult) hz
  have hnum := ratio_zero_num _ hzResult
  have h4 : Not (Int.ofNat 4 = Int.zero) := Int.ofNat_succ_ne_zero 3
  exact (Int.mul_ne_zero h4 (Int.mul_ne_zero ha
    (Int.mul_ne_zero hh (Int.mul_ne_zero hh hh)))) hnum

/-- A linear raw background U(B)=B gives B^4 after weighting. Its fourth
difference on the positive grid 1, 2, 3, 4, 5 is 24. -/
theorem raw_linear_background_survives :
    let b := affine RatRing FiniteRatio.one FiniteRatio.one
    (iterDiff RatRing 4 (fun j => RatRing.powNat (b j) 4) 0).Equivalent
      (FiniteRatio.ofInt (Int.ofNat 24)) := rfl

end
end Ch39Prime19FourthDifference

#print axioms Omega.FiniteDifferences.annihilation_affine_pow
#print axioms Ch39Prime19FourthDifference.cubicBackground_fourth
#print axioms Ch39Prime19FourthDifference.stencil
#print axioms Ch39Prime19FourthDifference.onset_fourth
#print axioms Ch39Prime19FourthDifference.signal_fourth
#print axioms Ch39Prime19FourthDifference.centered_fourth
#print axioms Ch39Prime19FourthDifference.normalized_response
#print axioms Ch39Prime19FourthDifference.centered_nonzero
#print axioms Ch39Prime19FourthDifference.raw_linear_background_survives
