import BoundedDigit

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork (Program Word)
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.P4Radix.Checker (chooseAt chooseAt_value lookup lookupTable)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open private Scalar Scalar.code Scalar.value fst snd lit pair comp dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private constant constant_value entry from SharedROM
open private leftOf from IndexedTapeBlock

/-- Traversal of the exact generated tree from SharedROM. Only the leaf at
the input index needs a hit and a bounded result. -/
theorem chooseAtHit {k x : Nat} (h : enough k) (hx : B 1024 x)
    (idx : Scalar) (hi : Hit k idx x) (get : Nat → Scalar)
    (d offset : Nat) (limit : offset+2^d ≤ 2^24)
    (lower : offset ≤ Scalar.value idx x) (upper : Scalar.value idx x < offset+2^d)
    (leaf : Hit k (get (Scalar.value idx x)) x)
    (out : B 512 (Scalar.value (get (Scalar.value idx x)) x)) :
    Hit k (chooseAt d offset idx get) x ∧ B 512 (Scalar.value (chooseAt d offset idx get) x) := by
  constructor
  · induction d generalizing offset with
    | zero =>
      have equal : offset = Scalar.value idx x := by simp at upper; omega
      rw [chooseAt, equal]
      exact leaf
    | succ d ih =>
      let mid := offset+2^d
      have sides : 2^(d+1) = 2^d+2^d := by rw [Nat.pow_succ, Nat.mul_two]
      have idxSmall : Scalar.value idx x < 2^24 := upper.trans_le limit
      have midSmall : mid < 2^24 := by
        have pos : 0 < 2^d := Nat.two_pow_pos _
        rw [sides] at limit
        unfold mid
        omega
      obtain ⟨test, value⟩ := cutoff h hx idx hi mid idxSmall midSmall
      rw [chooseAt]
      change Hit k
        (dispatch (leftOf idx mid)
          (chooseAt d mid idx get) (chooseAt d offset idx get)) x
      have testSmall : B 512 (Scalar.value (leftOf idx mid) x) := by rw [value]; unfold B; split <;> decide
      rw [sides] at limit upper
      have rightLimit : mid+2^d ≤ 2^24 := by unfold mid; omega
      have leftLimit : offset+2^d ≤ 2^24 := midSmall.le
      apply dispatchWide h hx test testSmall
      · intro zero
        have rightOf : mid ≤ Scalar.value idx x := by
          rw [value] at zero
          split at zero <;> omega
        have inRight : Scalar.value idx x < mid+2^d := by unfold mid; omega
        exact ⟨ih mid rightLimit rightOf inRight,
          (chooseAt_value d mid idx get x rightOf inRight).symm ▸ out⟩
      · intro nonzero
        have inLeft : Scalar.value idx x < offset+2^d := by
          rw [value] at nonzero
          unfold mid at nonzero
          split at nonzero <;> omega
        exact ⟨ih offset leftLimit lower inLeft,
          (chooseAt_value d offset idx get x lower inLeft).symm ▸ out⟩
  · rw [chooseAt_value d offset idx get x lower upper]
    exact out

private theorem validKey (q : Fin 4008) (sym : Fin 4) : B 24 (Nat.pair q.val sym.val) :=
  bound (p:=12) (q.isLt.trans_le (by decide)) (sym.isLt.trans_le (by decide))

private theorem validEntry {k x : Nat} (h : enough k) (hx : B 1024 x)
    (net : Program 4008) (q : Fin 4008) (sym : Fin 4) :
    Hit k (entry net.wordTable q.val sym.val) x ∧
      B 512 (Scalar.value (entry net.wordTable q.val sym.val) x) := by
  let first := (net.wordTable[q.val][sym.val]).1
  let second := (net.wordTable[q.val][sym.val]).2
  have val1 : B 12 first.val := first.isLt
  have val2 : B 12 second.val := second.isLt
  simp only [entry, dite_eq_left q.isLt, dite_eq_left sym.isLt]
  change Hit k (pair (constant first.val) (lit second.val)) x ∧
    B 512 (Scalar.value (pair (constant first.val) (lit second.val)) x)
  refine ⟨both (fixed h hx (grow val1 (by decide)))
    (constHit (big h hx) (big h (grow val2 (by decide)))), ?_⟩
  simp only [pair, constant_value, lit]
  exact grow (bound val1 val2) (by decide)

theorem lookupHit {k : Nat} (h : enough k) (net : Program 4008)
    (q : Fin 4008) (sym : Fin 4) :
    Hit k (lookup net) (Nat.pair q.val sym.val) ∧
      B 512 (Scalar.value (lookup net) (Nat.pair q.val sym.val)) := by
  let x := Nat.pair q.val sym.val
  let symbols (q : Nat) := chooseAt 2 0 snd (entry net.wordTable q)
  have hx : B 1024 x := grow (validKey q sym) (by decide)
  have qValue : Scalar.value fst x = q.val := by simp only [x, fst, Nat.unpair_pair]
  have sValue : Scalar.value snd x = sym.val := by simp only [x, snd, Nat.unpair_pair]
  have qUpper : Scalar.value fst x < 0+2^12 := by
    rw [qValue, Nat.zero_add]
    exact q.isLt.trans_le (by decide)
  have sUpper : Scalar.value snd x < 0+2^2 := by
    rw [sValue, Nat.zero_add]
    exact sym.isLt.trans_le (by decide)
  have sLeaf : Hit k (entry net.wordTable q.val (Scalar.value snd x)) x ∧
      B 512 (Scalar.value (entry net.wordTable q.val (Scalar.value snd x)) x) := by
    rw [sValue]
    exact validEntry h hx net q sym
  have sTree : Hit k (symbols q.val) x ∧ B 512 (Scalar.value (symbols q.val) x) :=
    chooseAtHit h hx snd (s (big h hx)) (entry net.wordTable q.val) 2 0
      (by decide) (Nat.zero_le _) sUpper sLeaf.1 sLeaf.2
  have qLeaf : Hit k (symbols (Scalar.value fst x)) x ∧
      B 512 (Scalar.value (symbols (Scalar.value fst x)) x) := by
    rw [qValue]
    exact sTree
  have stateTree := @chooseAtHit k x h hx fst (f (big h hx)) symbols 12 0
    (by decide) (Nat.zero_le _) qUpper qLeaf.1 qLeaf.2
  with_reducible
    simpa only [x, symbols, lookup, lookupTable] using stateTree

private theorem dispatch_pass {k x : Nat} (test failure success : Scalar)
    (h : enough k) (hx : B 1024 x) (hit : Hit k test x) (one : Scalar.value test x = 1)
    (selected : Hit k success x ∧ B 512 (Scalar.value success x)) :
    Hit k (dispatch test failure success) x ∧ B 512 (Scalar.value (dispatch test failure success) x) := by
  have flagOne : B 512 1 := by unfold B; decide
  refine ⟨dispatchWide h hx hit (one.symm ▸ flagOne)
    (fun zero => (Nat.one_ne_zero (one.symm.trans zero)).elim) (fun _ => selected), ?_⟩
  simpa only [dispatch_value, one, Nat.one_ne_zero, ite_false] using selected.2

private theorem selector_shape (net : Program 4008) :
    selector net = dispatch (leftOf fst 4008) (lit (Nat.pair 0 14))
      (dispatch (comp lessFlag (pair snd (lit 4))) (lit (Nat.pair 0 15)) (lookup net)) := rfl

/-- The exact state guard, then the exact symbol guard, then the original tree. -/
theorem selectorHit {k : Nat} (h : enough k) (net : Program 4008)
    (q : Fin 4008) (sym : Fin 4) :
    Hit k (selector net) (Nat.pair q.val sym.val) := by
  let x := Nat.pair q.val sym.val
  let symbolTest := comp lessFlag (pair snd (lit 4))
  have hx : B 1024 x := grow (validKey q sym) (by decide)
  have stateSmall : Scalar.value fst x < 2^24 := by
    simp only [x, fst, Nat.unpair_pair]
    exact q.isLt.trans_le (by decide)
  obtain ⟨stateHit, stateFlag⟩ := cutoff h hx fst (f (big h hx)) 4008 stateSmall (by decide)
  have statePass : Scalar.value (leftOf fst 4008) x = 1 := by
    simpa only [x, fst, Nat.unpair_pair, ite_eq_left q.isLt] using stateFlag
  have symbolHit : Hit k symbolTest x := by
    have four : B 1024 4 := by unfold B; decide
    apply chain (both (s (big h hx)) (constHit (big h hx) (big h four)))
    simp only [pair, x, snd, lit, Nat.unpair_pair]
    exact lessHit h (sym.isLt.trans_le (by decide)) (by decide)
  have symbolPass : Scalar.value symbolTest x = 1 := by
    simp only [symbolTest, x, comp, pair, snd, lit, Nat.unpair_pair, lessFlag_value,
      ite_eq_left sym.isLt]
  have selected : Hit k (lookup net) x ∧ B 512 (Scalar.value (lookup net) x) := by
    with_reducible simpa only [x] using lookupHit h net q sym
  have symResult : Hit k (dispatch symbolTest (lit (Nat.pair 0 15)) (lookup net)) x ∧
      B 512 (Scalar.value (dispatch symbolTest (lit (Nat.pair 0 15)) (lookup net)) x) := by
    with_reducible
      exact @dispatch_pass k x symbolTest (lit (Nat.pair 0 15)) (lookup net)
        h hx symbolHit symbolPass selected
  have result := @dispatch_pass k x (leftOf fst 4008) (lit (Nat.pair 0 14))
    (dispatch symbolTest (lit (Nat.pair 0 15)) (lookup net)) h hx stateHit statePass symResult
  have key : x = Nat.pair q.val sym.val := rfl
  rw [← key]
  rw [selector_shape]
  with_reducible exact result.1

/-- Fixed K2 ROM. This is a return of the actual Code.evaln evaluator. -/
theorem k2SelectorEvaln (k : Nat) (capMargin : 2^4096-133425 ≤ k)
    (q sym : Word) (hq : q.val < 4008) (hs : sym.val < 4) :
    (Scalar.code (selector checkingTarget.program)).evaln k (Nat.pair q.val sym.val) =
      some (Nat.pair (checkingTarget.program.wordTable[q.val][sym.val]).1.val
                     (checkingTarget.program.wordTable[q.val][sym.val]).2.val) := by
  have h : enough k := (show 2^2049 ≤ 2^4096-133425 by decide +kernel).trans capMargin
  have hit : Hit k (selector checkingTarget.program) (Nat.pair q.val sym.val) :=
    selectorHit h checkingTarget.program ⟨q.val,hq⟩ ⟨sym.val,hs⟩
  rw [Hit, selector_exact checkingTarget.program q sym, row, dite_eq_left hq, dite_eq_left hs] at hit
  exact hit

theorem k2SelectorOutputBound (q sym : Word) (hq : q.val < 4008) (hs : sym.val < 4) :
    Scalar.value (selector checkingTarget.program) (Nat.pair q.val sym.val) < 2^24 := by
  rw [selector_exact checkingTarget.program q sym, row, dite_eq_left hq, dite_eq_left hs]
  exact bound (p:=12) (checkingTarget.program.wordTable[q.val][sym.val]).1.isLt
    (checkingTarget.program.wordTable[q.val][sym.val]).2.isLt

#print axioms chooseAtHit
#print axioms lookupHit
#print axioms selectorHit
#print axioms k2SelectorEvaln
#print axioms k2SelectorOutputBound

end Roadmap45.IndexedWindow.Bounded
