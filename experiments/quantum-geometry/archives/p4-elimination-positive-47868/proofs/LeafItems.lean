import LeafBase

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open GuardBounds (cap)
open P4Radix.LoadCheck (B Hit f s i both chain constHit subHit)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit inc add add_value
  sub sub_value choose from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value premises selectedHead selectedTail from BitmapRoundCode
open private base domain arrow offset readOld hit from CompactPremise
open private item column from CompactPriority
open private P4CompactRowRead.select from CompactRowRead

private theorem room {k : Nat} (fuel : 2^4095 ≤ k) {x : Nat} (hx : B 1024 x) : x < k :=
  IndexedWindow.Bounded.big (show IndexedWindow.Bounded.enough k by unfold IndexedWindow.Bounded.enough; omega) hx

private theorem pairProjection {k x : Nat} (fit : x < k) :
    Hit k (comp fst snd) x ∧ Hit k (comp snd snd) x :=
  ⟨chain (s fit) (f ((Nat.unpair_right_le _).trans_lt fit)),
    chain (s fit) (s ((Nat.unpair_right_le _).trans_lt fit))⟩

private theorem zero_base {k x : Nat} (h : 2^4095 ≤ k) (fit : B 1024 x) :
    Hit (k-1) (lit 0) x := by
  have a : x < k-1 := by unfold B at fit; omega
  exact constHit a (by omega)

private theorem paired_choice {k x : Nat} {p y : Scalar} (h : 2^4095 ≤ k) (fit : B 1024 x)
    (test : Hit k p x) (flag : B 512 (Scalar.value p x))
    (next : Scalar.value p x ≠ 0 → Hit k y x) :
    Hit k (choose p (lit 0) y) x :=
  choose_small (by omega) fit test flag (zero_base h fit)
    (by change 0 < 2^500; decide) next

private theorem premise_bits {k u v : Nat} (h : 2^4095 ≤ k) (a : u ≤ 2) (b : v ≤ 2) :
    Hit k premises (Nat.pair 6 (Nat.pair u v)) := by
  let x := Nat.pair 6 (Nat.pair u v)
  have uv : B 512 (Nat.pair u v) :=
    P4Radix.LoadCheck.bound (p:=256) (a.trans_lt (by decide)) (b.trans_lt (by decide))
  have fit : B 1024 x := P4Radix.LoadCheck.bound (p:=512) (by unfold B; decide) uv
  have full := room h fit
  have p : Hit k selectedHead x := by
    apply chain (both (f full) (pairProjection full).1)
    simp only [pair, fst, snd, comp, x, Nat.unpair_pair]
    exact ReportRoute.bit_hit (by omega) (by decide) a
  have q : Hit k selectedTail x := by
    apply chain (both (f full) (pairProjection full).2)
    simp only [pair, fst, snd, comp, x, Nat.unpair_pair]
    exact ReportRoute.bit_hit (by omega) (by decide) b
  unfold premises
  apply paired_choice h fit p ?_ (fun _ => q)
  simp only [selectedHead, comp, pair, fst, snd, x, Nat.unpair_pair, bit_value]
  unfold B
  split <;> decide

private theorem old_bits {k d a : Nat} (h : 2^4095 ≤ k) (dd : d ≤ 2) (aa : a ≤ 3) :
    Hit k readOld (Nat.pair (Nat.pair 6 0) (Nat.pair d a)) := by
  let x := Nat.pair (Nat.pair 6 0) (Nat.pair d a)
  have da : B 512 (Nat.pair d a) :=
    P4Radix.LoadCheck.bound (p:=256) (dd.trans_lt (by decide)) (aa.trans_lt (by decide))
  have fit : B 1024 x := P4Radix.LoadCheck.bound (p:=512) (by unfold B; decide) da
  have full := room h fit
  have left : Scalar.value fst x < k := (Nat.unpair_left_le _).trans_lt full
  have b : Hit k base x := chain (f full) (s left)
  have old : Hit k (comp fst fst) x := chain (f full) (f left)
  have r : Hit k domain x := (pairProjection full).1
  have ar : Hit k arrow x := (pairProjection full).2
  have base_zero : Scalar.value base x = 0 := by simp only [base, comp, fst, snd, x, Nat.unpair_pair]
  have arrow_a : Scalar.value arrow x = a := by simp only [arrow, comp, snd, x, Nat.unpair_pair]
  have domain_d : Scalar.value domain x = d := by simp only [domain, comp, fst, snd, x, Nat.unpair_pair]
  have enough : 2^2049 ≤ k := by omega
  have subtract : Hit k offset x :=
    subHit enough ar (constHit full (by omega))
      (by rw [arrow_a]; omega) (by change 1 ≤ 64; decide)
  have offset_a : Scalar.value offset x = a-1 := by simp only [offset, sub_value, arrow_a, lit]
  have first := plus_at enough b subtract (by rw [base_zero]; decide) (by rw [offset_a]; omega)
  have second := plus_at enough b r (by rw [base_zero]; decide) (by rw [domain_d]; omega)
  apply chain (both old (both first second))
  simp only [pair, add_value, base_zero, offset_a, domain_d, Nat.zero_add, comp, fst, x, Nat.unpair_pair]
  exact premise_bits h (by omega) dd

theorem hit_at {k d a : Nat} (h : 2^4095 ≤ k) (dd : d ≤ 2) (aa : a ≤ 3) :
    Hit k hit (Nat.pair (Nat.pair 6 0) (Nat.pair d a)) := by
  let x := Nat.pair (Nat.pair 6 0) (Nat.pair d a)
  have da : B 512 (Nat.pair d a) :=
    P4Radix.LoadCheck.bound (p:=256) (dd.trans_lt (by decide)) (aa.trans_lt (by decide))
  have fit : B 1024 x := P4Radix.LoadCheck.bound (p:=512) (by unfold B; decide) da
  have full := room h fit
  have arrow_a : Scalar.value arrow x = a := by simp only [arrow, comp, snd, x, Nat.unpair_pair]
  have domain_d : Scalar.value domain x = d := by simp only [domain, comp, fst, snd, x, Nat.unpair_pair]
  have ar : Hit k arrow x := (pairProjection full).2
  have num := plus_at (by omega : 2^2049 ≤ k) (show Hit k domain x from (pairProjection full).1)
    (constHit (n:=3) full (by omega)) (by rw [domain_d]; omega) (by change 3 ≤ 64; decide)
  have read := old_bits h dd aa
  unfold hit
  apply paired_choice h fit ar (by rw [arrow_a]; unfold B; omega)
  intro _
  apply paired_choice h fit read ?_ (fun _ => num)
  have eq : Scalar.value readOld x = Scalar.value premises (Nat.pair 6 (Nat.pair (a-1) d)) := by
    simp only [readOld, comp, pair, add_value, base, offset, sub_value, lit, arrow, domain,
      fst, snd, x, Nat.unpair_pair, Nat.zero_add]
  rw [eq]
  simp only [premises, choose, selectedHead, selectedTail, comp, pair, fst, snd, lit,
    Nat.unpair_pair, bit_value]
  cases Nat.testBit 6 (a-1) <;> cases Nat.testBit 6 d <;> unfold B <;> decide

def rowDigit (j : Nat) := ([0,0,2,3,0] : List Nat)[j]?.getD 0

theorem item_of_column (j : Nat) (hj : j < 3)
    (col : P4CompactRowRead.read.evaln (cap-4) (columnArgs (j+2)) =
      some (rowDigit (j+2)+1)) :
    (Scalar.code item).evaln (cap-4) (itemArgs j) = some (itemAnswer j) := by
  let k := cap - 4
  let x := itemArgs j
  have margin : 2^4095 ≤ k := by decide +kernel
  have small : B 1024 x := by dsimp only [x]; interval_cases j <;> unfold B <;> decide +kernel
  have fit := room margin small
  have value : x = Nat.pair (Nat.pair 6 0) (Nat.pair rowWire j) := by
    dsimp only [x]
    interval_cases j <;> decide +kernel
  have codeIn : (Scalar.code (pair (comp fst snd) (comp (comp inc inc) (comp snd snd)))).evaln k x =
      some (columnArgs (j+2)) := by
    have t := (pairProjection fit).2
    have n : Scalar.value (comp snd snd) x = j := by simp only [value, comp, snd, Nat.unpair_pair]
    have two : Hit k (comp (comp inc inc) (comp snd snd)) x := by
      apply chain t
      have inner : Scalar.value (comp snd snd) x < k := by rw [n]; omega
      exact chain (i inner) (i (by simp only [inc, n]; omega))
    have a := both (pairProjection fit).1 two
    change _ = some (Scalar.value (pair (comp fst snd) (comp (comp inc inc) (comp snd snd))) x) at a
    rw [show Scalar.value (pair (comp fst snd) (comp (comp inc inc) (comp snd snd))) x =
      columnArgs (j+2) from by simp only [pair, comp, inc, fst, snd, columnArgs, value, Nat.unpair_pair]] at a
    exact a
  have raw : (Scalar.code (comp P4CompactRowRead.select (pair (comp fst snd)
      (comp (comp inc inc) (comp snd snd))))).evaln k x = some (rowDigit (j+2)+1) := by
    change (Code.comp P4CompactRowRead.read _).evaln k x = _
    rw [P4Radix.Checker.Wide.evaln_comp_frame, codeIn, Option.bind_some]
    exact col
  have pred := pred_exact (rowDigit (j+2)+1)
    (by interval_cases j <;> decide +kernel) margin
  have colOut : (Scalar.code column).evaln k x = some (rowDigit (j+2)) := by
    change (Code.comp P4PairPredecessor.code (Scalar.code (comp P4CompactRowRead.select
      (pair (comp fst snd) (comp (comp inc inc) (comp snd snd)))))).evaln k x = _
    rw [P4Radix.Checker.Wide.evaln_comp_frame, raw, Option.bind_some]
    simpa only [Nat.add_sub_cancel] using pred
  have packed : (Scalar.code (pair fst (pair (comp snd snd) column))).evaln k x =
      some (Nat.pair (Nat.pair 6 0) (Nat.pair j (rowDigit (j+2)))) := by
    have colV := Code.evaln_sound (show rowDigit (j+2) ∈ (Scalar.code column).evaln k x from colOut)
    rw [Scalar.correct] at colV
    have colEq := (Part.mem_some_iff.mp colV).symm
    have colHit : Hit k column x := colOut.trans (congrArg some colEq.symm)
    have packHit := both (f fit) (both (pairProjection fit).2 colHit)
    change _ = some (Scalar.value (pair fst (pair (comp snd snd) column)) x) at packHit
    rw [show Scalar.value (pair fst (pair (comp snd snd) column)) x =
        Nat.pair (Nat.pair 6 0) (Nat.pair j (rowDigit (j+2))) from by
      simp only [pair, comp]; rw [colEq]; simp only [fst, snd, value, Nat.unpair_pair]] at packHit
    exact packHit
  have exactHit := hit_at (d:=j) (a:=rowDigit (j+2)) margin (by omega)
    (by interval_cases j <;> decide +kernel)
  have semantic :
      Scalar.value hit (Nat.pair (Nat.pair 6 0) (Nat.pair j (rowDigit (j+2)))) = itemAnswer j := by
    interval_cases j <;> decide +kernel
  change _ = some (Scalar.value hit (Nat.pair (Nat.pair 6 0) (Nat.pair j (rowDigit (j+2))))) at exactHit
  rw [semantic] at exactHit
  change (Code.comp (Scalar.code hit) (Scalar.code (pair fst (pair (comp snd snd) column)))).evaln k x = _
  rw [P4Radix.Checker.Wide.evaln_comp_frame, packed, Option.bind_some]
  exact exactHit

#print axioms item_of_column
end Roadmap45.RelativeRuleBudget
