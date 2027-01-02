import FixedSemantic
import BoundedDigit
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open P4Radix.LoadCheck
open P4PreparedEliminationRoot (A Γ raw)
open Roadmap45.IndexedWindow.Bounded (enough big tinyChoice dispatchWide guardedWide)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open P4Radix.Checker.Wide (evaln_comp_frame)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit inc comp pair
  arg positive choose guarded repeatStep dispatch dispatch_value add add_value divide divide_value from D5.S0.Rewriting.TypedSKRunCode
open private literal literal_value from StreamJoin
open private powerAt power_at from GoalFieldGuarded
open private lessFlag lessFlag_value equalFlag equalFlag_value bNext raisedPair afterPair from PairBoundaryCode
open private branch from AtomSingleTest
open private select negativeAt once invertBit from UnifiedDispatch
open private candidate withinWindow fitsWidth width_value fits_value from BoundedOrderedFields
open private boot scan finish from WideElimFrame
open private buildFast from FastContextJoin
open private cap_split left_at right_at evaln_pair_at evaln_comp_at from GuardBounds
open private id_at from LoadedCap
open private capLow from Loop

private theorem litHit {k x a : Nat} (hx : x < k) (ha : a < k) :
    ∀ d, Hit k (literal d a) x := by
  intro d
  induction d generalizing a with
  | zero => exact constHit hx ha
  | succ d ih =>
    rw [literal]
    split
    · exact constHit hx ha
    · have hA := ih (Nat.unpair_left_le a |>.trans_lt ha)
      have hB := ih (Nat.unpair_right_le a |>.trans_lt ha)
      exact both hA hB

private theorem compareAdmissible {k a b : Nat} (h : enough k)
    (ha : B 128 a) (hb : B 128 b) : Hit k lessFlag (Nat.pair a b) := by
  have inB : B 256 (Nat.pair a b) := bound ha hb
  have hx := big h (grow inB (by decide))
  have liftB : B 129 (b+1) := by unfold B at hb ⊢; omega
  have up : B 258 (Nat.pair a (b+1)) := bound (grow ha (by decide)) liftB
  have up1 : B 259 (Nat.pair a (b+1)+1) := by unfold B at up ⊢; omega
  have second : Hit k bNext (Nat.pair a b) :=
    chain (s hx) (i (subR hx))
  have raised : Hit k raisedPair (Nat.pair a b) := both (f hx) second
  have raisedVal : Scalar.value raisedPair (Nat.pair a b) = Nat.pair a (b+1) := by
    simp only [raisedPair, bNext, pair, comp, inc, fst, snd, Nat.unpair_pair]
  have oneMore : Hit k (comp inc raisedPair) (Nat.pair a b) :=
    chain raised (by rw [raisedVal]; exact i (big h (grow up (by decide))))
  have after : Hit k afterPair (Nat.pair a b) :=
    chain oneMore (by
      change Hit k snd (Scalar.value raisedPair (Nat.pair a b)+1)
      rw [raisedVal]
      exact s (big h (grow up1 (by decide))))
  let x := Scalar.value (pair afterPair bNext) (Nat.pair a b)
  have xInput : x = Nat.pair (Nat.pair a (b+1)+1).unpair.2 (b+1) := by
    simp only [x, afterPair, pair, comp, inc, snd, bNext, Nat.unpair_pair, raisedVal]
  have xB : B 518 x := xInput ▸ bound (rightB up1) (grow liftB (by decide))
  have xB1 : B 519 (x+1) := by unfold B at xB ⊢; omega
  have xSmall : B 1024 x := grow xB (by decide)
  have xFit := big h xSmall
  have xFit1 := big h (grow xB1 (by decide))
  refine chain (both after second) ?_
  change Hit k (choose (comp fst inc) (lit 1) (lit 0)) x
  apply tinyChoice h xSmall (chain (i xFit) (f xFit1)) ?_ 1 0 le_rfl (by decide)
  change B 512 (x+1).unpair.1
  have component : (x+1).unpair.1 < 2^260 := by
    have p := Nat.max_sq_add_min_le_pair (x+1).unpair.1 (x+1).unpair.2
    rw [Nat.pair_unpair] at p
    by_contra! contra
    have sq := Nat.pow_le_pow_left (contra.trans (Nat.le_max_left (x+1).unpair.1 (x+1).unpair.2)) 2
    have scale : (2^260 : Nat)^2 = 2^520 := by rw [← pow_mul]
    rw [scale] at sq
    unfold B at xB1
    omega
  exact grow (p:=260) component (by decide)

private theorem powerHit {k : Nat} (h : enough k) (d offset n : Nat)
    (range : offset+2^d ≤ 128) (small : n < 128)
    (start : offset ≤ n) (stop : n < offset+2^d) :
    Hit k (powerAt d offset) n := by
  have n128 : B 128 n := small.trans (by decide)
  have nB : B 1024 n := grow n128 (by decide)
  have full := big h nB
  induction d generalizing offset with
  | zero =>
    have offsetSmall : offset < 128 := by simp at range; omega
    have large : 2^offset < k := (Nat.pow_lt_pow_right (by decide) offsetSmall).trans_le
      (P4Radix.LoadCheck.cap h 128 (by decide))
    rw [powerAt]
    exact litHit full large 5
  | succ d ih =>
    rw [pow_succ, Nat.mul_two] at range stop
    let mid := offset + 2^d
    have mid128 : B 128 mid := by unfold B mid; omega
    have midFit := big h (grow mid128 (by decide))
    have test : Hit k (comp lessFlag (pair arg (lit mid))) n := by
      apply chain (both (idHit full) (constHit full midFit))
      simp only [pair, arg, id_eq, lit]
      exact compareAdmissible h n128 mid128
    have testV : Scalar.value (comp lessFlag (pair arg (lit mid))) n =
        if n < mid then 1 else 0 := by simp only [comp, pair, arg, id_eq, lit, lessFlag_value]
    have result : B 512 (2^n) := by
      unfold B
      exact Nat.pow_lt_pow_right (by decide) (by omega)
    rw [powerAt]
    refine dispatchWide h nB test (by rw [testV]; unfold B; split <;> decide) ?_ ?_
    · intro zero
      rw [testV] at zero
      have notlt : mid ≤ n := by split at zero <;> omega
      have within : n < mid+2^d := by unfold mid; omega
      exact ⟨ih mid (by unfold mid; omega) notlt within, by rw [power_at _ _ _ notlt within]; exact result⟩
    · intro nonzero
      rw [testV] at nonzero
      have lt : n < mid := by split at nonzero <;> omega
      exact ⟨ih offset (by omega) start lt, by rw [power_at _ _ _ start lt]; exact result⟩

private theorem enoughCap : enough ceiling := by unfold enough GuardBounds.cap; decide +kernel
private theorem capBefore : enough (ceiling-1) := by unfold enough GuardBounds.cap; decide +kernel

private theorem fitsWidthHit {k n : Nat} (h : enough k) (hx : B 256 n)
    (window : n.unpair.1 ≤ 80) (data : B 128 n.unpair.2) :
    Hit k fitsWidth n := by
  have full := big h (grow hx (by decide))
  have small : n.unpair.1 < 128 := by omega
  have computed := powerHit h 7 0 n.unpair.1 (by decide) small (Nat.zero_le _) (by simpa using small)
  have power := chain (a:=powerAt 7 0) (f full) computed
  have val : Scalar.value (pair snd (comp (powerAt 7 0) fst)) n =
      Nat.pair n.unpair.2 (2 ^ n.unpair.1) := by
    simp only [pair, comp, snd, fst, power_at 7 0 _ (Nat.zero_le _) (show n.unpair.1 < 0+2^7 from small)]
  have comparison : Hit k lessFlag (Scalar.value (pair snd (comp (powerAt 7 0) fst)) n) :=
    val.symm ▸ compareAdmissible h data (Nat.pow_lt_pow_right (by decide) small)
  exact chain (both (s full) power) comparison

private theorem withinWindowHit {k n : Nat} (h : enough k) (hx : B 256 n)
    (width : n.unpair.1 ≤ 80) : Hit k withinWindow n := by
  have full := big h (grow hx (by decide))
  refine chain (both (f full) (constHit full (n:=81) (by unfold enough at h; omega))) ?_
  simp only [pair, fst, lit]
  exact compareAdmissible h (width.trans_lt (by decide)) (by unfold B; decide)

private theorem branchSelectOne {y : Nat} (hy : B 256 y) (pos neg : Code)
    (zeroCase : (negativeAt neg).evaln (ceiling-1) (Nat.pair y 1) = some 0) :
    (select pos neg).evaln ceiling (Nat.pair y 1) = pos.evaln ceiling y := by
  let x := Nat.pair y 1
  have hx : B 512 x := bound hy (small (by decide) le_rfl)
  have fmt : x < ceiling := big enoughCap (grow hx (by decide))
  have prevFit : Nat.pair x 0 < ceiling-1 :=
    big capBefore (grow (bound hx (small (by decide) (by decide : 0 ≤ 1))) (by decide : 1024 ≤ 1024))
  have idInput := id_at x fmt
  have retained := evaln_pair_at Code.id .right _ _ _ idInput (right_at y 1 fmt)
  let z := Nat.pair x (Nat.pair 0 0)
  have zFit : z < ceiling := by
    change Nat.pair x 0 < ceiling
    omega
  have zLeft : Code.left.evaln ceiling z = some x := left_at _ _ zFit
  have xLeft : Code.left.evaln ceiling x = some x.unpair.1 := by
    simpa only [Nat.pair_unpair] using left_at x.unpair.1 x.unpair.2
      (by rw [Nat.pair_unpair]; exact fmt)
  have after : (Code.comp (.comp pos .left) .left).evaln ceiling z =
      pos.evaln ceiling x.unpair.1 := by
    rw [evaln_comp_frame, zLeft, Option.bind_some, evaln_comp_frame, xLeft, Option.bind_some]
  have base : (Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
      (ceiling-1) (Nat.pair x 0) = some 0 := by
    generalize hk : ceiling-1 = k at zeroCase prevFit ⊢
    cases k with
    | zero => omega
    | succ k =>
      simp only [Code.evaln.eq_8, Nat.lt_succ_iff.mp prevFit, Option.bind_eq_bind,
        Nat.unpaired, Nat.unpair_pair]
      exact zeroCase
  have pairFit : Nat.pair x 1 < ceiling :=
    big enoughCap (bound hx (small (by decide) le_rfl))
  have fmt' : Nat.pair x 1 ≤ ceiling-1 := by omega
  have full : (Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
      ceiling (Nat.pair x 1) = pos.evaln ceiling x.unpair.1 := by
    rw [← cap_split, Code.evaln.eq_8]
    simp only [fmt', Option.bind_eq_bind, Nat.unpaired, Nat.unpair_pair,
      _root_.guard, ite_true, Option.pure_def, Option.bind_some, cap_split]
    change ((Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
      (ceiling-1) (Nat.pair x 0)).bind
      (fun a => (Code.comp (.comp pos .left) .left).evaln ceiling (Nat.pair x (Nat.pair 0 a))) = _
    rw [base, Option.bind_some, after]
  rw [select, evaln_comp_frame, retained, Option.bind_some]
  -- The select's retained value is the whole (x,1). Its final two left
  -- projections remove the step wrapper and that retained value's flag.
  simpa only [x, Nat.unpair_pair] using full

private theorem evaln_pair_of_hits {k a b x : Nat} (p q : Code)
    (first : p.evaln k x = some a) (second : q.evaln k x = some b) :
    (Code.pair p q).evaln k x = some (Nat.pair a b) := by
  have fits := Code.evaln_bound (show a ∈ p.evaln k x from first)
  cases k with
  | zero => omega
  | succ k => simp [Code.evaln.eq_6, Nat.lt_succ_iff.mp fits, first, second]

private theorem onceZero {k x : Nat} {p : Code}
    (entry : Nat.pair x 0 < k) : (once p).evaln k (Nat.pair x 0) = some 0 := by
  have fit := (Nat.left_le_pair _ _).trans_lt entry
  change (Code.prec .zero (.comp p .left)).evaln k (Nat.pair x 0) = _
  cases k with
  | zero => omega
  | succ k =>
    simp [Code.evaln, Nat.lt_succ_iff.mp entry, Nat.unpaired, Nat.unpair_pair,
      Nat.lt_succ_iff.mp fit]

private theorem skippedBase {x : Nat} (hx : B 256 x) (neg : Code) :
    (negativeAt neg).evaln (ceiling-1) (Nat.pair x 1) = some 0 := by
  let input := Nat.pair x 1
  have inputB : B 1024 input := grow (bound hx (small (by decide) le_rfl)) (by decide : 512 ≤ 1024)
  have full := big capBefore inputB
  have h : Hit (ceiling-1) invertBit input :=
    tinyChoice capBefore inputB (s full) (by simp only [input, snd, Nat.unpair_pair]; exact small (by decide) le_rfl)
      1 0 le_rfl (by decide)
  have zero : (Scalar.code invertBit).evaln (ceiling-1) input = some 0 := by
    change _ = some (Scalar.value invertBit input) at h
    simpa only [invertBit, choose, input, snd, Nat.unpair_pair, one_ne_zero, ite_false, lit] using h
  have left : Code.left.evaln (ceiling-1) input = some x := by
    simpa only [Hit, fst, input, Nat.unpair_pair] using (f full)
  have fit : Nat.pair x 0 < ceiling-1 :=
    big capBefore (grow (bound hx (small (by decide) (by decide : 0 ≤ 1))) (by decide : 512 ≤ 1024))
  rw [negativeAt, evaln_comp_frame, evaln_pair_of_hits _ _ left zero, Option.bind_some]
  exact onceZero fit

private theorem enterBranch {x : Nat} {p yes no : Scalar} (hx : B 256 x)
    (test : Hit ceiling p x) (enabled : Scalar.value p x = 1) :
    (Scalar.code (branch p yes no)).evaln ceiling x =
      (Scalar.code no).evaln ceiling x := by
  have fit := big enoughCap (grow hx (by decide))
  have checked : (Code.comp (Scalar.code positive) (Scalar.code p)).evaln ceiling x = some 1 := by
    have pTest : (Scalar.code p).evaln ceiling x = some (Scalar.value p x) := test
    rw [evaln_comp_frame, pTest, Option.bind_some, enabled]
    have positive1 : Hit ceiling positive 1 :=
      flagHit enoughCap (small (by decide) le_rfl)
    exact positive1
  have paired := evaln_pair_at _ _ _ _ _ (id_at x fit) checked
  change (Code.comp (select (Scalar.code no) (Scalar.code yes))
    (.pair .id (.comp (Scalar.code positive) (Scalar.code p)))).evaln ceiling x = _
  rw [evaln_comp_frame, paired, Option.bind_some]
  exact branchSelectOne hx _ _ (skippedBase hx _)

/-- On the actual original request both guards enter the original callback,
with its exact input and its unchanged cap. Equality includes partiality. -/
theorem readerCallback :
    P4BoundedOrderedFields.reader.evaln ceiling raw =
      (Scalar.code (comp finish (comp (scan 0 80) boot))).evaln ceiling raw := by
  have rawB : B 256 raw := by unfold B; decide +kernel
  have size : raw.unpair.1 ≤ 80 := by decide +kernel
  have num : B 128 raw.unpair.2 := by unfold B; decide +kernel
  have widthOne : Scalar.value withinWindow raw = 1 := by
    rw [width_value]
    exact ite_eq_left (by omega)
  have fitsOne : Scalar.value fitsWidth raw = 1 := by
    rw [fits_value raw size]
    exact ite_eq_left (by decide +kernel)
  rw [P4BoundedOrderedFields.reader, candidate,
    enterBranch rawB (withinWindowHit enoughCap rawB size) widthOne,
    enterBranch rawB (fitsWidthHit enoughCap rawB size num) fitsOne]

open P4Radix.ImportWord (word bit limit convert convert_value plus plus_value product product_value trim split_word limit_succ zero)
open private ripple ripple_value from BitsAdd
open private cycle product_loop from Product
open private slide slide_value from Digits
open private pull drop_value from Window
open private shell shell_value extend extend_word merge from Convert01

private theorem wideBits (d : Nat) (h : d ≤ 7) (x : Nat) : B 128 (word d x) := by
  have b := blockB d 1 (bit x) (fun j => Nat.mod_lt _ (by decide))
  exact grow b (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)

private theorem wideDigit (d : Nat) (h : d ≤ 7) (f : Nat → Nat) (hf : ∀ i, f i ≤ 1) :
    B 128 (Digits.block d f) := by
  have b := blockB d 1 f (fun j => small (by decide) (hf j))
  exact grow b (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)

private theorem loopWide (a n k goal : Nat) (step : Scalar) (ha : B 512 a) (hn : n ≤ 128)
    (base : 2^2048 ≤ goal) (hk : goal + n ≤ k)
    (body : ∀ j < n, Hit goal step ((Scalar.value step)^[j] a))
    (size : ∀ j < n, B 512 ((Scalar.value step)^[j] a)) :
    Hit k (repeatStep step) (Nat.pair a n) := by
  induction n generalizing k with
  | zero =>
    have n0 := ok (bound ha (show B 512 0 from (by decide : 0 < 2^512))) (capLow (by omega : 2^2048 ≤ k) 1024 (by decide))
    have base := idHit (ok ha (capLow (by omega : 2^2048 ≤ k) 512 (by decide)))
    cases k with
    | zero => omega
    | succ k =>
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp n0,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_zero_apply]
      exact base
  | succ n ih =>
    have here : 2^2048 ≤ k := by omega
    have capN : B 512 (n+1) := hn.trans_lt (by decide)
    have capA := ok (bound ha capN) (capLow here 1024 (by decide))
    let y := (Scalar.value step)^[n] a
    have ysize : B 512 y := size n (by omega)
    have c1 := bound (show B 512 n from (Nat.lt_succ_self n).trans capN) ysize
    have pack := ok (bound (grow ha (by decide : 512 ≤ 1024)) c1) (capLow here 2048 (by decide))
    have more := widen (body n (by omega)) (show goal ≤ k by omega)
    cases k with
    | zero => omega
    | succ k =>
      have earlier := ih k (by omega) (by omega)
        (fun j hj => body j (by omega))
        (fun j hj => size j (by omega))
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp capA,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_succ_apply']
      change (Code.evaln k _ (Nat.pair a n)).bind _ = _
      simp only [Hit, repeatStep, Nat.unpair_pair] at earlier
      rw [earlier]
      have A : Nat.pair a (Nat.pair n ((Scalar.value step)^[n] a)) ≤ k := Nat.lt_succ_iff.mp pack
      have B' : Nat.pair n ((Scalar.value step)^[n] a) ≤ k :=
        Nat.lt_succ_iff.mp (ok c1 (capLow here 1024 (by decide)))
      simp [Code.evaln.eq_7, Code.evaln.eq_5, A, B']
      exact more

private theorem rippleWide (d x y c : Nat) (depth : d ≤ 7)
    (hx : x < ImportWord.limit d) (hy : y < ImportWord.limit d) (hc : c ≤ 1) :
    Hit (2^2050) (ripple d) (Nat.pair (word d x) (Nat.pair (word d y) c)) := by
  induction d generalizing x y c with
  | zero =>
    let n := Nat.pair (word 0 x) (Nat.pair (word 0 y) c)
    have h : n < 2^2050 := grow (bound (grow (wideBits 0 depth x) (by decide : 128 ≤ 256))
      (bound (wideBits 0 depth y) ((show B 128 _ from (by unfold B; omega))))) (by decide : 512 ≤ 2050)
    have f1 : Scalar.value fst n ≤ 1 := by
      simp only [n, fst, Nat.unpair_pair, word, Digits.block, bit]
      omega
    have f2 : Scalar.value (comp fst snd) n ≤ 1 := by
      simp only [n, comp, fst, snd, Nat.unpair_pair, word, Digits.block, bit]
      omega
    have f3 : Scalar.value (comp snd snd) n ≤ 1 := by simpa [n, comp, snd] using hc
    have a := addHit (k:=2^2050) (by decide) (f h) (left (s h) (subR h)) (by omega) (by omega)
    have v := addHit (k:=2^2050) (by decide) a (right (s h) (subR h)) (by rw [add_value]; omega) (by omega)
    have b : Scalar.value (add (add fst (comp fst snd)) (comp snd snd)) n ≤ 3 := by
      rw [add_value, add_value]
      omega
    apply chain (chain v (halves le_rfl b))
    have l : Scalar.value (comp (divide 2) (add (add fst (comp fst snd)) (comp snd snd))) n < 2^2050 := by
      simp only [comp] at f2 f3
      simp only [comp, divide_value 2 rfl, add_value]
      exact grow (bound ((show B 128 _ from (by unfold B; omega))) ((show B 128 _ from (by unfold B; omega)))) (by decide : 256 ≤ 2050)
    exact both (s l) (f l)
  | succ d ih =>
    let n := Nat.pair (word (d+1) x) (Nat.pair (word (d+1) y) c)
    let lo := pair (comp fst fst) (pair (comp fst (comp fst snd)) (comp snd snd))
    let hi := pair (comp snd (comp fst snd)) (pair (comp snd (comp fst (comp snd snd))) (comp snd fst))
    have nd : B 512 n := bound (grow (wideBits _ depth x) (by decide : 128 ≤ 256))
      (bound (wideBits _ depth y) ((show B 128 _ from (by unfold B; omega))))
    have h : n < 2^2050 := grow nd (by decide)
    have pos := ImportWord.positive d
    have d' : d ≤ 7 := by omega
    have l := both (left (f h) (subL h))
      (both (left (left (s h) (subR h)) (subL (subR h))) (right (s h) (subR h)))
    have lval : Scalar.value lo n = Nat.pair (word d (x%ImportWord.limit d))
        (Nat.pair (word d (y%ImportWord.limit d)) c) := by
      simp only [lo, n, comp, pair, fst, snd, Nat.unpair_pair, split_word, trim]
    have low : Hit (2^2050) (ripple d) (Scalar.value lo n) := by
      rw [lval]
      exact ih _ _ _ d' (Nat.mod_lt _ pos) (Nat.mod_lt _ pos) hc
    have ll := chain l low
    let carry := (x%ImportWord.limit d + y%ImportWord.limit d + c)/ImportWord.limit d
    have cc : carry ≤ 1 := by
      have c1 := Nat.mod_lt x pos
      have c2 := Nat.mod_lt y pos
      unfold carry
      apply Nat.le_of_lt_succ
      rw [Nat.div_lt_iff_lt_mul pos]
      omega
    have v : Scalar.value (comp (ripple d) lo) n =
        Nat.pair (word d (x%ImportWord.limit d + y%ImportWord.limit d + c)) carry := by
      rw [show Scalar.value (comp (ripple d) lo) n = Scalar.value (ripple d) (Scalar.value lo n) from rfl, lval]
      exact ripple_value _ _ _ _ (Nat.mod_lt _ pos) (Nat.mod_lt _ pos)
    have loB : B 256 (Scalar.value (comp (ripple d) lo) n) := by
      rw [v]
      exact bound (wideBits _ d' _) ((show B 128 _ from (by unfold B; omega)))
    have inter : B 1024 (Scalar.value (pair (comp (ripple d) lo) arg) n) :=
      bound (grow loB (by decide : 256 ≤ 512)) nd
    have p : Scalar.value (pair (comp (ripple d) lo) arg) n < 2^2050 := grow inter (by decide)
    have t := both (right (left (s p) (subR p)) (subL (subR p)))
      (both (right (left (right (s p) (subR p)) (subR (subR p))) (subL (subR (subR p))))
        (right (f p) (subL p)))
    have equal : Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n) =
        Nat.pair (word d (x/ImportWord.limit d)) (Nat.pair (word d (y/ImportWord.limit d)) carry) := by
      rw [show Scalar.value (pair (comp (ripple d) lo) arg) n = Nat.pair (Scalar.value (comp (ripple d) lo) n) n from rfl, v]
      simp only [hi, comp, fst, snd, pair, Nat.unpair_pair, n, split_word]
    rw [limit_succ] at hx hy
    have xh := (Nat.div_lt_iff_lt_mul pos).mpr hx
    have yh := (Nat.div_lt_iff_lt_mul pos).mpr hy
    have high : Hit (2^2050) (ripple d) (Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n)) := by
      rw [equal]
      exact ih _ _ _ d' xh yh cc
    have hiB : B 256 (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) := by
      rw [show Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n) = Scalar.value (ripple d) (Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n)) from rfl, equal, ripple_value _ _ _ _ xh yh]
      have c2 : (x / ImportWord.limit d + y / ImportWord.limit d + carry) / ImportWord.limit d ≤ 1 := by
        apply Nat.le_of_lt_succ
        rw [Nat.div_lt_iff_lt_mul pos]
        omega
      exact bound (wideBits _ d' _) ((show B 128 _ from (by unfold B; omega)))
    have q : Nat.pair (Scalar.value (comp (ripple d) lo) n) (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) < 2^2050 := grow (bound loB hiB) (by decide : 512 ≤ 2050)
    have all := chain (both ll (idHit h)) (both (f p) (chain t high))
    have qo : Scalar.value (pair fst (comp (ripple d) hi)) (Scalar.value (pair (comp (ripple d) lo) arg) n) < 2^2050 := by
      rw [show Scalar.value (pair fst (comp (ripple d) hi)) (Scalar.value (pair (comp (ripple d) lo) arg) n) = Nat.pair (Scalar.value fst (Scalar.value (pair (comp (ripple d) lo) arg) n)) (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) from rfl]
      rw [show Scalar.value fst (Scalar.value (pair (comp (ripple d) lo) arg) n) = Scalar.value (comp (ripple d) lo) n by simp only [fst, pair, Nat.unpair_pair]]
      exact q
    exact chain all (both (both (left (f qo) (subL qo)) (left (s qo) (subR qo))) (right (s qo) (subR qo)))

private theorem plusWide (d x y : Nat) (hd : d ≤ 7) :
    Hit (2^2050) (plus d) (Nat.pair (word d x) (word d y)) := by
  let a := Nat.pair (word d x) (word d y)
  have h : a < 2^2050 := grow (bound (wideBits _ hd x) (wideBits _ hd y)) (by decide : 256 ≤ 2050)
  have pre := both (f h) (both (s h) (constHit h (by decide) (n:=0)))
  have z := rippleWide d (x%ImportWord.limit d) (y%ImportWord.limit d) 0 hd
    (Nat.mod_lt _ (ImportWord.positive d)) (Nat.mod_lt _ (ImportWord.positive d)) (by decide)
  rw [trim, trim] at z
  have run := chain pre (by simpa only [pair, fst, snd, lit, a, Nat.unpair_pair] using z)
  apply chain run
  apply f
  simp only [comp, pair, fst, snd, lit, a, Nat.unpair_pair]
  rw [← trim d x, ← trim d y, ripple_value _ _ _ _ (Nat.mod_lt _ (ImportWord.positive d))
    (Nat.mod_lt _ (ImportWord.positive d))]
  have u : (x%ImportWord.limit d + y%ImportWord.limit d + 0)/ImportWord.limit d ≤ 1 := by
    have h1 := Nat.mod_lt x (ImportWord.positive d)
    have h2 := Nat.mod_lt y (ImportWord.positive d)
    apply Nat.le_of_lt_succ
    rw [Nat.div_lt_iff_lt_mul (ImportWord.positive d)]
    omega
  exact grow (bound (wideBits _ hd _) ((show B 128 _ from (by unfold B; omega)))) (by decide : 256 ≤ 2050)

private theorem packedWide (d : Nat) (h : d ≤ 7) (f : Nat → Nat) (hf : ∀ i, f i ≤ 1)
    (z : Nat) (hz : z ≤ 1) : B 256 (Nat.pair (Digits.block d f) z) :=
  bound (wideDigit d h f hf) (hz.trans_lt (by decide))

private theorem pairProject {x : Nat} (h : x < 2^2050) :
    Hit (2^2050) (pair (pair (comp fst fst) (comp fst snd)) (comp snd snd)) x :=
  both (both (left (f h) (subL h)) (left (s h) (subR h))) (right (s h) (subR h))

private theorem slideWide (d : Nat) (h : d ≤ 7) (w : Nat) (hw : w ≤ 1) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    Hit (2^2050) (slide d) (Nat.pair w (Digits.block d g)) := by
  induction d generalizing w g with
  | zero => exact idHit (grow (bound ((show B 128 _ from (by unfold B; omega))) (wideDigit _ h g hg)) (by decide : 256 ≤ 2050))
  | succ d ih =>
    have hd : d ≤ 7 := by omega
    let g' := fun i => g (2^d+i)
    let a := Nat.pair w (Digits.block (d+1) g)
    let x := Nat.pair w (Digits.block d g)
    let lo := comp (slide d) (pair fst (comp fst snd))
    let hi := comp (slide d) (pair (comp snd fst) snd)
    let b := Nat.pair (Scalar.value (slide d) x) (Digits.block d g')
    let carry := g (2^d-1)
    have A : a < 2^2050 := grow (bound ((show B 128 _ from (by unfold B; omega))) (wideDigit _ h _ hg)) (by decide : 256 ≤ 2050)
    have low : Hit (2^2050) lo a := by
      apply chain (both (f A) (left (s A) (subR A)))
      simp only [pair, fst, snd, comp, a, Nat.unpair_pair, Digits.block]
      exact ih hd _ hw _ hg
    have loV : Scalar.value lo a = Scalar.value (slide d) x := by
      simp only [lo, a, x, comp, pair, fst, snd, Nat.unpair_pair, Digits.block]
    have loB : B 256 (Scalar.value (slide d) x) := by
      rw [show x = _ from rfl, slide_value]
      exact packedWide d hd _ (fun i => by cases i with | zero => exact hw | succ i => exact hg i) _ (hg _)
    have B' : b < 2^2050 := grow (bound loB (grow (wideDigit _ hd g' (fun i => hg _)) (by decide : 128 ≤ 256)))
      (by decide : 512 ≤ 2050)
    have atB : Scalar.value (pair lo (comp snd snd)) a = b := by
      rw [show Scalar.value (pair lo (comp snd snd)) a = Nat.pair (Scalar.value lo a) (Scalar.value (comp snd snd) a) from rfl, loV]
      simp only [b, a, comp, snd, Nat.unpair_pair, Digits.block, g']
    have high : Hit (2^2050) hi b := by
      apply chain (both (right (f B') (subL B')) (s B'))
      simp only [pair, comp, fst, snd, b, x, Nat.unpair_pair, slide_value]
      exact ih hd _ (hg _) g' (fun i => hg _)
    have hiB : B 256 (Scalar.value hi b) := by
      simp only [hi, pair, comp, fst, snd, b, x, Nat.unpair_pair, slide_value]
      exact packedWide d hd _ (fun i => by cases i with | zero => exact hg _ | succ i => exact hg _) _ (hg _)
    apply chain (chain (both low (right (s A) (subR A))) (atB.symm ▸ both (f B') high))
    apply pairProject
    change Scalar.value (pair fst hi) (Scalar.value (pair lo (comp snd snd)) a) < 2^2050
    rw [atB]
    simp only [pair, fst, b, Nat.unpair_pair]
    exact grow (bound loB hiB) (by decide : 512 ≤ 2050)

private theorem pullWide (d : Nat) (h : d ≤ 7) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    Hit (2^2050) (pull d) (Nat.pair (Digits.block d g) (g (2^d))) := by
  induction d generalizing g with
  | zero =>
    have a : Nat.pair (Digits.block 0 g) (g (2^0)) < 2^2050 :=
      grow (packedWide _ h _ hg _ (hg _)) (by decide : 256 ≤ 2050)
    apply chain (idHit a)
    exact both (s a) (f a)
  | succ d ih =>
    have hd : d ≤ 7 := by omega
    let g' := fun i => g (2^d+i)
    let a := Nat.pair (Digits.block (d+1) g) (g (2^(d+1)))
    let x := Nat.pair (Digits.block d g') (g' (2^d))
    let hi := comp (pull d) (pair (comp snd fst) snd)
    let lo := comp (pull d) (pair snd (comp snd fst))
    let b := Nat.pair (Scalar.value (pull d) x) (Digits.block d g)
    have A : a < 2^2050 := grow (packedWide _ h _ hg _ (hg _)) (by decide : 256 ≤ 2050)
    have hiVal : Scalar.value (pair (comp snd fst) snd) a = x := by
      simp only [pair, comp, fst, snd, a, x, g', Nat.unpair_pair, Digits.block, pow_succ, Nat.mul_two]
    have high : Hit (2^2050) hi a := by
      apply chain (both (right (f A) (subL A)) (s A))
      rw [hiVal]
      exact ih hd g' (fun i => hg _)
    have hiB : B 256 (Scalar.value (pull d) x) := by
      rw [show x = Nat.pair (Digits.block d g') (g' (2^d)) from rfl, drop_value _ _ _ rfl]
      exact packedWide _ hd _ (fun i => hg _) _ (hg _)
    have B' : b < 2^2050 := grow (bound hiB (grow (wideDigit _ hd g hg) (by decide : 128 ≤ 256)))
      (by decide : 512 ≤ 2050)
    have atB : Scalar.value (pair hi (comp fst fst)) a = b := by
      rw [show Scalar.value (pair hi (comp fst fst)) a = Nat.pair (Scalar.value hi a) (Scalar.value (comp fst fst) a) from rfl]
      change Nat.pair (Scalar.value (pull d) (Scalar.value (pair (comp snd fst) snd) a)) (Scalar.value (comp fst fst) a) = b
      rw [hiVal]
      simp only [a, b, comp, fst, Nat.unpair_pair, Digits.block]
    have low : Hit (2^2050) lo b := by
      apply chain (both (s B') (right (f B') (subL B')))
      simp only [pair, comp, fst, snd, b, x, Nat.unpair_pair, drop_value _ _ _ rfl, g', Nat.add_zero]
      exact ih hd g hg
    have loB : B 256 (Scalar.value lo b) := by
      simp only [lo, pair, comp, fst, snd, b, x, Nat.unpair_pair, drop_value _ _ _ rfl, g', Nat.add_zero]
      exact packedWide _ hd _ (fun i => hg _) _ (hg _)
    apply chain (chain (both high (left (f A) (subL A))) (atB.symm ▸ both (f B') low))
    have q : Scalar.value (pair fst lo) (Scalar.value (pair hi (comp fst fst)) a) < 2^2050 := by
      rw [atB]
      simp only [pair, fst, b, Nat.unpair_pair]
      exact grow (bound hiB loB) (by decide : 512 ≤ 2050)
    exact both (both (left (s q) (subR q)) (left (f q) (subL q))) (right (s q) (subR q))

private theorem cycleWide (d x y z : Nat) (h : d ≤ 7) (hy : y < ImportWord.limit d) :
    Hit (2^2050) (cycle d) (Nat.pair (Nat.pair (word d x) (word d y)) (word d z)) := by
  let n := Nat.pair (Nat.pair (word d x) (word d y)) (word d z)
  let L := comp (slide d) (pair (lit 0) (comp fst fst))
  let R := comp (pull d) (pair (comp snd fst) (lit 0))
  let a := dispatch (comp snd R) (lit 0) (comp fst fst)
  have xb := wideBits d h x
  have yb := wideBits d h y
  have zb := wideBits d h z
  have nb : B 512 n := bound (bound xb yb) (grow zb (by decide : 128 ≤ 256))
  have X : n < 2^2050 := grow nb (by decide)
  have high : bit y (2^d) = 0 := by simp [bit, Nat.div_eq_of_lt (show y < 2^(2^d) from hy)]
  have hl : Hit (2^2050) L n := by
    apply chain (both (constHit X (by decide)) (left (f X) (subL X)))
    simp only [n, pair, lit, comp, fst, Nat.unpair_pair, word]
    exact slideWide d h 0 (by decide) _ (fun i => by unfold bit; omega)
  have hr : Hit (2^2050) R n := by
    apply chain (both (right (f X) (subL X)) (constHit X (by decide)))
    simp only [n, pair, lit, comp, fst, snd, Nat.unpair_pair, word]
    rw [← high]
    exact pullWide d h _ (fun i => by unfold bit; omega)
  have leftB' : Scalar.value L n < 2^2050 := by
    simp only [L, n, pair, comp, lit, fst, Nat.unpair_pair, word, slide_value]
    have z' : B 128 (Digits.block d (Digits.place 0 (bit x))) := by
      apply grow (blockB d 1 _ (fun j => ?_)) (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)
      cases j with
      | zero => exact b0 _
      | succ j => exact Nat.mod_lt _ (by decide)
    exact grow (bound z' ((show B 128 _ from (by unfold B; exact (Nat.mod_lt _ (by decide : 0 < 2)).trans (by decide))))) (by decide : 256 ≤ 2050)
  have rightB' : Scalar.value R n < 2^2050 := by
    simp only [R, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word, drop_value _ _ _ high]
    have z' : B 128 (Digits.block d (fun i => bit y (i+1))) := by
      apply grow (blockB d 1 _ (fun i => Nat.mod_lt _ (by decide))) (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)
    exact grow (bound z' ((show B 128 _ from (by unfold B; exact (Nat.mod_lt _ (by decide : 0 < 2)).trans (by decide))))) (by decide : 256 ≤ 2050)
  have aH : Hit (2^2050) a n := by
    apply dispatchHit (by decide) (grow nb (by decide)) (right hr rightB')
    · simp only [R, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word, drop_value _ _ _ high]
      exact grow ((show B 128 _ from (by unfold B; exact (Nat.mod_lt _ (by decide : 0 < 2)).trans (by decide)))) (by decide)
    · intro _
      exact ⟨constHit X (by decide), b0 _⟩
    · intro _
      refine ⟨left (f X) (subL X), ?_⟩
      simp only [comp, fst, n, Nat.unpair_pair]
      exact grow xb (by decide)
  have addend : Scalar.value a n = word d (x*(y%2)) := by
    simp only [a, R, dispatch_value, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word,
      drop_value _ _ _ high, bit, pow_zero, Nat.div_one]
    by_cases e : y%2 = 0
    · simp only [e, ite_true, Nat.mul_zero]
      exact (zero d).symm
    · have e1 : y%2 = 1 := by omega
      simp [e1]
  have plusH : Hit (2^2050) (plus d) (Scalar.value (pair snd a) n) := by
    rw [show Scalar.value (pair snd a) n = Nat.pair (word d z) (Scalar.value a n) by simp only [pair, snd, n, Nat.unpair_pair], addend]
    exact plusWide d _ _ h
  exact both (both (left hl leftB') (left hr rightB')) (chain (both (s X) aH) plusH)

private theorem productWide (d x y : Nat) (h : d ≤ 7) (hy : y < ImportWord.limit d) :
    Hit (2^4096) (product d) (Nat.pair (word d x) (word d y)) := by
  let input := Nat.pair (word d x) (word d y)
  let a := Nat.pair input 0
  have b : B 256 input := bound (wideBits _ h _) (wideBits _ h _)
  have ab : B 512 a := bound b (b0 _)
  have X : input < 2^4096 := grow b (by decide)
  have count : 2^d ≤ 128 := Nat.pow_le_pow_right (by decide) h
  have pre := both (both (idHit X) (constHit X (n:=0) (by decide))) (constHit X (n:=2^d) (by omega))
  have run : Hit (2^4096) (repeatStep (cycle d)) (Nat.pair a (2^d)) := by
    apply loopWide _ _ _ (2^2050) _ ab count (by decide) (by omega)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact cycleWide _ _ _ _ h ((Nat.div_le_self y (2^j)).trans_lt hy)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact bound (bound (wideBits _ h _) (wideBits _ h _)) (grow (wideBits _ h _) (by decide : 128 ≤ 256))
  apply chain (chain pre run)
  apply s
  simp only [comp, pair, arg, lit, id_eq, repeatStep, Nat.unpair_pair, input]
  rw [product_loop d x y _ hy]
  exact grow (bound (bound (wideBits _ h _) (wideBits _ h _)) (grow (wideBits _ h _) (by decide : 128 ≤ 256))) (by decide : 512 ≤ 4096)

private theorem shellWide (d a b : Nat) (hd : d+1 ≤ 7) (ha : a < ImportWord.limit d)
    (hb : b < ImportWord.limit d) :
    Hit (2^4096) (shell d) (Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b))) := by
  let n := Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b))
  let A := comp extend (comp fst snd)
  let B' := comp extend (comp snd snd)
  have h : d ≤ 7 := by omega
  have aB : B 128 a := grow ha (Nat.pow_le_pow_right (by decide) h)
  have bB : B 128 b := grow hb (Nat.pow_le_pow_right (by decide) h)
  have nB : B 512 n := bound (bound aB bB) (bound (wideBits _ h _) (wideBits _ h _))
  have X : n < 2^4096 := grow nB (by decide)
  have aH : Hit (2^4096) A n := by
    apply chain (left (s X) (subR X))
    have lt := subL (subR X)
    exact both (idHit lt) (constHit lt (by decide))
  have bH : Hit (2^4096) B' n := by
    apply chain (right (s X) (subR X))
    have lt := subR (subR X)
    exact both (idHit lt) (constHit lt (by decide))
  have Aeq : Scalar.value A n = word (d+1) a := by
    simp only [A, comp, extend, fst, snd, arg, id_eq, pair, lit, n, Nat.unpair_pair, extend_word d a ha]
  have Beq : Scalar.value B' n = word (d+1) b := by
    simp only [B', comp, extend, snd, arg, id_eq, pair, lit, n, Nat.unpair_pair, extend_word d b hb]
  have AC : Scalar.value (pair A B') n = Nat.pair (word (d+1) a) (word (d+1) b) := by
    simp only [pair, Aeq, Beq]
  have abH : Hit (2^4096) (comp (plus (d+1)) (pair A B')) n := chain (both aH bH) (by rw [AC]; exact widen (plusWide _ _ _ hd) (by decide))
  have flag : Hit (2^4096) (comp lessFlag fst) n := by
    apply chain (f X)
    simp only [fst, n, Nat.unpair_pair]
    exact compareAdmissible enoughCap aB bB
  change Hit (2^4096) (dispatch (comp lessFlag fst) (pair A (comp (plus (d+1)) (pair A B'))) (pair B' A)) n
  apply dispatchHit (by decide) (grow nB (by decide)) flag
  · simp only [comp, fst, n, Nat.unpair_pair, lessFlag_value]
    apply small (by decide)
    split_ifs <;> decide
  · intro _
    refine ⟨both aH abH, ?_⟩
    rw [pairV, compV (plus (d+1)), Aeq, AC, plus_value]
    exact grow (bound (wideBits _ hd _) (wideBits _ hd _)) (by decide : 256 ≤ 512)
  · intro _
    refine ⟨both bH aH, ?_⟩
    rw [pairV, Beq, Aeq]
    exact grow (bound (wideBits _ hd _) (wideBits _ hd _)) (by decide : 256 ≤ 512)

private theorem mergeWide (d x y : Nat) (hd : d+1 ≤ 7) (hx : x < ImportWord.limit (d+1)) :
    Hit (2^4096) (merge d) (Nat.pair (word (d+1) x) (word (d+1) y)) := by
  let n := Nat.pair (word (d+1) x) (word (d+1) y)
  have X : n < 2^4096 := grow (bound (wideBits _ hd _) (wideBits _ hd _)) (by decide : 256 ≤ 4096)
  have prod : Hit (2^4096) (comp (product (d+1)) (pair fst fst)) n := by
    apply chain (both (f X) (f X))
    simp only [pair, fst, n, Nat.unpair_pair]
    exact productWide _ _ _ hd hx
  apply chain (both prod (s X))
  simp only [pair, comp, fst, snd, n, Nat.unpair_pair, product_value _ _ _ hx]
  exact widen (plusWide _ _ _ hd) (by decide)

private theorem convertWide (d n : Nat) (hd : d ≤ 7) (h : n < ImportWord.limit d) :
    Hit (2^4096) (convert d) n := by
  induction d generalizing n with
  | zero => exact idHit (grow (show B 1 n from h) (by decide))
  | succ d ih =>
    obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = n := ⟨_,_,Nat.pair_unpair n⟩
    have maxB : max a b < ImportWord.limit d := by
      have l := Nat.max_sq_add_min_le_pair a b
      rw [limit_succ, ← pow_two] at h
      by_contra! too
      exact (Nat.pow_le_pow_left too 2).not_gt (by omega)
    rw [max_lt_iff] at maxB
    have d' : d ≤ 7 := by omega
    have X : Nat.pair a b < 2^4096 := grow (show B (2^(d+1)) _ from h)
      ((Nat.pow_le_pow_right (by decide) hd).trans (by decide : 2^7 ≤ 4096))
    have stepA : Hit (2^4096) (comp (convert d) fst) (Nat.pair a b) := chain (f X) (by simpa only [fst, Nat.unpair_pair] using ih a d' maxB.1)
    have stepB : Hit (2^4096) (comp (convert d) snd) (Nat.pair a b) := chain (s X) (by simpa only [snd, Nat.unpair_pair] using ih b d' maxB.2)
    have pre := both (idHit X) (both stepA stepB)
    let child := pair (comp (convert d) fst) (comp (convert d) snd)
    have data : Scalar.value (pair arg child) (Nat.pair a b) =
        Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b)) := by
      simp only [pair, arg, id_eq, child, comp, fst, snd, Nat.unpair_pair, convert_value _ _ maxB.1,
        convert_value _ _ maxB.2]
    have m : Hit (2^4096) (shell d) (Scalar.value (pair arg child) (Nat.pair a b)) := by
      rw [data]
      exact shellWide _ _ _ hd maxB.1 maxB.2
    apply chain (chain pre m)
    rw [compV, data, shell_value _ _ _ maxB.1 maxB.2]
    have growD : ImportWord.limit d ≤ ImportWord.limit (d+1) := by
      rw [limit_succ]
      exact Nat.le_mul_of_pos_right _ (ImportWord.positive _)
    split
    · exact mergeWide _ _ _ hd (maxB.2.trans_le growD)
    · exact mergeWide _ _ _ hd (maxB.1.trans_le growD)

private theorem rawCap : raw < ceiling := by decide +kernel

/-- The real environment and empty ordered reader state assembled by boot. -/
def scanInput : Nat :=
  Nat.pair (Nat.pair raw.unpair.1 (word 7 raw.unpair.2)) (Nat.pair 1 0)

private theorem bootFromConvert {n : Nat} (fit : n < ceiling)
    (run : (Scalar.code (convert 7)).evaln ceiling n.unpair.2 = some (word 7 n.unpair.2)) :
    (Scalar.code boot).evaln ceiling n =
      some (Nat.pair (Nat.pair n.unpair.1 (word 7 n.unpair.2)) (Nat.pair 1 0)) := by
  have h := Nat.pair_unpair n
  have given : Nat.pair n.unpair.1 n.unpair.2 < ceiling := h.symm ▸ fit
  have l : Code.left.evaln ceiling n = some n.unpair.1 := by
    simpa only [Nat.pair_unpair] using left_at _ _ given
  have r : Code.right.evaln ceiling n = some n.unpair.2 := by
    simpa only [Nat.pair_unpair] using right_at _ _ given
  have loaded := evaln_comp_at _ _ _ _ _ r run
  have env := evaln_pair_at _ _ _ _ _ l loaded
  have base : (Scalar.code (lit (Nat.pair 1 0))).evaln ceiling n = some (Nat.pair 1 0) :=
    constHit fit (by decide +kernel)
  exact evaln_pair_at _ _ _ _ _ env base

private theorem convertSeven {n : Nat} (room : n < limit 7) :
    (Scalar.code (convert 7)).evaln ceiling n = some (word 7 n) :=
  (convertWide 7 n le_rfl room).trans (congrArg some (convert_value 7 n room))

theorem bootHit : (Scalar.code boot).evaln ceiling raw = some scanInput :=
  bootFromConvert rawCap (convertSeven (by decide +kernel))

/-- The first remaining call has the original complete scan frame as input.
The equality retains the original finish call and its partiality. -/
theorem readerAfterBoot :
    P4BoundedOrderedFields.reader.evaln ceiling raw =
      ((Scalar.code (scan 0 80)).evaln ceiling scanInput).bind ((Scalar.code finish).evaln ceiling) := by
  rw [readerCallback]
  change (Code.comp (Scalar.code finish) (.comp (Scalar.code (scan 0 80)) (Scalar.code boot))).evaln
    ceiling raw = _
  rw [evaln_comp_frame, evaln_comp_frame, bootHit, Option.bind_some]

#print axioms readerCallback
#print axioms bootHit
#print axioms readerAfterBoot
end Roadmap45.PositiveFrontCapacity
