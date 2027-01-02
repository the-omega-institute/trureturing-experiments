import LeafWideDispatch

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f i chain bound ok)
open IndexedWindow.Bounded (enough tinyChoice)
open private Scalar Scalar.code Scalar.value fst comp inc choose lit
  from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag from PairBoundaryCode

theorem equal_at {k a b : Nat} (h : 2^4095 ≤ k) (ha : B 128 a) (hb : B 128 b) :
    Hit k equalFlag (Nat.pair a b) := by
  have bnd : B 256 (Nat.pair a b) := bound ha hb
  have fit : Nat.pair a b < k := ok bnd (by omega)
  have one : Nat.pair a b + 1 < k := by unfold B at bnd; omega
  have test := chain (i fit) (f one)
  have small : B 512 (Scalar.value (comp fst inc) (Nat.pair a b)) := by
    simp only [comp, fst, inc, B]
    have le := Nat.unpair_left_le (Nat.pair a b).succ
    unfold B at bnd
    rw [Nat.succ_eq_add_one] at le ⊢
    omega
  exact tinyChoice (by unfold enough; omega) (P4Radix.LoadCheck.grow bnd (by decide))
    test small 1 0 le_rfl (by decide)

#print axioms equal_at
end Roadmap45.RelativeRuleBudget
