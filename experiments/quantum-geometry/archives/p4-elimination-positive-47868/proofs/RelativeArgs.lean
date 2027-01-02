import ReportLoop
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (rows)
open P4Radix.LoadCheck (B Hit both chain idHit constHit)
open GuardBounds (cap)
open ReportRoute (rootWorld bit_hit)
open private relativeRule reverseBits from TwoRoundReport
open private Scalar Scalar.code Scalar.value fst snd arg comp pair lit add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value from BitmapRoundCode
open private addBounded from ObservationHit
open private left_at right_at evaln_pair_at evaln_comp_at from GuardBounds

def table := TypeFieldSequence.pack rows
def rowArgs := Nat.pair (Nat.pair table 0) 3
def ruleArgs := Nat.pair rowArgs (Nat.pair 0 6)

theorem cap_enough : IndexedWindow.Bounded.enough cap :=
  (by decide +kernel : 2^2049 ≤ cap)

private theorem bit_exact (j : Nat) (hj : j ≤ 2) :
    Hit cap (comp getBit (pair arg (lit j))) 3 := by
  have fit : 3 < cap := by decide +kernel
  exact chain (both (idHit fit) (constHit fit (hj.trans_lt (by decide +kernel))))
    (bit_hit (k:=cap) (x:=3) (j:=j) (by decide +kernel) (by decide) hj)

theorem reverse_at_cap : (Scalar.code reverseBits).evaln cap 3 = some 6 := by
  let lo := comp getBit (pair arg (lit 0))
  let mid := comp getBit (pair arg (lit 1))
  let hi := comp getBit (pair arg (lit 2))
  have l : Hit cap lo 3 := bit_exact 0 (by decide)
  have m : Hit cap mid 3 := bit_exact 1 (by decide)
  have h : Hit cap hi 3 := bit_exact 2 (by decide)
  have lv : Scalar.value lo 3 = 1 := by simp [lo, comp, pair, arg, lit, id_eq, bit_value]
  have mv : Scalar.value mid 3 = 1 := by simp [mid, comp, pair, arg, lit, id_eq, bit_value]; decide
  have hv : Scalar.value hi 3 = 0 := by simp [hi, comp, pair, arg, lit, id_eq, bit_value]; decide
  have d := addBounded cap_enough l l (by rw [lv]; decide) (by rw [lv]; decide)
  have dv : Scalar.value (add lo lo) 3 = 2 := by rw [add_value, lv]
  have q := addBounded cap_enough d d (by rw [dv]; decide) (by rw [dv]; decide)
  have u := addBounded cap_enough m m (by rw [mv]; decide) (by rw [mv]; decide)
  have uv : Scalar.value (add mid mid) 3 = 2 := by rw [add_value, mv]
  have v := addBounded cap_enough u h (by rw [uv]; decide) (by rw [hv]; decide)
  have qv : Scalar.value (add (add lo lo) (add lo lo)) 3 = 4 := by rw [add_value, dv]
  have vv : Scalar.value (add (add mid mid) hi) 3 = 2 := by rw [add_value, uv, hv]
  have hit := addBounded cap_enough q v (by rw [qv]; decide) (by rw [vv]; decide)
  change (Scalar.code reverseBits).evaln cap 3 =
    some (Scalar.value (add (add (add lo lo) (add lo lo)) (add (add mid mid) hi)) 3) at hit
  rwa [add_value, qv, vv] at hit

theorem ruleArgs_at_cap :
    (Code.pair (.pair (.pair .left .zero) (Code.const 3))
      (.pair .zero (.comp (Scalar.code reverseBits) .right))).evaln cap rootWorld = some ruleArgs := by
  have fit : Nat.pair table 3 < cap := by decide +kernel
  have readTable : Code.left.evaln cap rootWorld = some table := left_at table 3 fit
  have readWorld : Code.right.evaln cap rootWorld = some 3 := right_at table 3 fit
  have zero : Code.zero.evaln cap rootWorld = some 0 := constHit fit (Nat.two_pow_pos _)
  have three : (Code.const 3).evaln cap rootWorld = some 3 := constHit (n:=3) fit (by decide +kernel)
  have marks := evaln_comp_at _ _ _ _ _ readWorld reverse_at_cap
  exact evaln_pair_at _ _ _ _ _
    (evaln_pair_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ readTable zero) three)
    (evaln_pair_at _ _ _ _ _ zero marks)

theorem relative_of_join
    (join : P4ShallowRuleJoin.fromTable.evaln cap ruleArgs = some 4) :
    relativeRule.evaln cap rootWorld = some 4 :=
  evaln_comp_at _ _ _ _ _ ruleArgs_at_cap join

#print axioms reverse_at_cap
#print axioms ruleArgs_at_cap
#print axioms relative_of_join
end Roadmap45.RelativeRuleBudget
