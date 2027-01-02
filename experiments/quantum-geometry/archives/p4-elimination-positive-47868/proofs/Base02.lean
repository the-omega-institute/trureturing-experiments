import FastLoad
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep guarded positive choose dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

def B (p x : Nat) : Prop := x < 2^p
theorem grow {p q x : Nat} (h : B p x) (pq : p ≤ q) : B q x :=
  h.trans_le (Nat.pow_le_pow_right (by decide) pq)
theorem bound {p a b : Nat} (ha : B p a) (hb : B p b) : B (p+p) (Nat.pair a b) := by
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  rw [pow_add, pow_two]
  exact Nat.mul_le_mul (Nat.succ_le_of_lt (max_lt ha hb)) (Nat.succ_le_of_lt (max_lt ha hb))

theorem leftB {p x : Nat} (h : B p x) : B p x.unpair.1 := (Nat.unpair_left_le x).trans_lt h
theorem rightB {p x : Nat} (h : B p x) : B p x.unpair.2 := (Nat.unpair_right_le x).trans_lt h

def Hit (k : Nat) (s : Scalar) (x : Nat) : Prop := (Scalar.code s).evaln k x = some (Scalar.value s x)

theorem limit {s : Scalar} {k x : Nat} (h : Hit k s x) : x < k := Code.evaln_bound h
theorem widen {s : Scalar} {k m x : Nat} (h : Hit k s x) (hm : k ≤ m) : Hit m s x :=
  Code.evaln_mono hm h

theorem both {a b : Scalar} {k x : Nat} (ha : Hit k a x) (hb : Hit k b x) : Hit k (pair a b) x := by
  have lt := limit ha
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, pair, Code.evaln, Option.bind_eq_bind, Nat.lt_succ_iff.mp lt, Seq.seq, Option.map_eq_map]
    rw [show (Scalar.code a).evaln (k+1) x = _ from ha, show (Scalar.code b).evaln (k+1) x = _ from hb]
    rfl

theorem chain {a b : Scalar} {k x : Nat} (hb : Hit k b x) (ha : Hit k a (Scalar.value b x)) :
    Hit k (comp a b) x := by
  have lt := limit hb
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, comp, Code.evaln, Option.bind_eq_bind, Nat.lt_succ_iff.mp lt]
    rw [show (Scalar.code b).evaln (k+1) x = _ from hb]
    exact ha

theorem f {k x : Nat} (h : x < k) : Hit k fst x := by
  cases k with
  | zero => omega
  | succ k => simp [Hit, fst, Code.evaln, Nat.lt_succ_iff.mp h]

theorem s {k x : Nat} (h : x < k) : Hit k snd x := by
  cases k with
  | zero => omega
  | succ k => simp [Hit, snd, Code.evaln, Nat.lt_succ_iff.mp h]

theorem i {k x : Nat} (h : x < k) : Hit k inc x := by
  cases k with
  | zero => omega
  | succ k => simp [Hit, inc, Code.evaln, Nat.lt_succ_iff.mp h]

theorem idHit {k x : Nat} (h : x < k) : Hit k arg x := by
  have a := both (f h) (s h)
  simpa only [Hit, pair, fst, snd, arg, Code.id, id_eq, Nat.pair_unpair] using a

theorem constHit {k x n : Nat} (h : x < k) (hn : n < k) : Hit k (lit n) x := by
  induction n with
  | zero =>
    cases k with
    | zero => omega
    | succ k => simp [Hit, lit, Code.const, Code.evaln, Nat.lt_succ_iff.mp h]
  | succ n ih =>
    have lt : n < k := by omega
    exact chain (ih lt) (i lt)

theorem truthHit {k x : Nat} (hx : x < k) (bound : Nat.pair 0 x + 1 < k) :
    Hit k positive x := by
  have v := both (constHit hx (show 0 < k by omega)) (idHit hx)
  have w := chain v (i (show Nat.pair 0 x < k by omega))
  have r := chain w (f bound)
  have exactVal : Scalar.value positive x = (Nat.pair 0 x + 1).unpair.1 := by
    have a := Scalar.correct positive x
    have b := Scalar.correct (comp fst (comp inc (pair (lit 0) arg))) x
    exact Part.some_inj.mp (a.symm.trans b)
  rw [Hit, exactVal]
  exact r

#print axioms truthHit
end D5.S0.Rewriting.P4Radix.LoadCheck
